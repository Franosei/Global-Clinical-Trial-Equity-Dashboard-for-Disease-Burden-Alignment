"""How many WHO ICTRP trials may duplicate ClinicalTrials.gov records.

A trial registered in CTRI or ChiCTR and on ClinicalTrials.gov is counted
twice unless the registries link the two records. Exact links are removed in
:mod:`py.ictrp` in both directions: an ICTRP record citing an NCT number, and
a ClinicalTrials.gov record citing the CTRI or ChiCTR number. This module
estimates the duplicates that remain unlinked.

Method
------
1. Candidates. For each retained ICTRP trial, the ClinicalTrials.gov studies
   in the same registry home country, with a shared disease and a start year
   within one year.
2. Score. Title similarity (Dice coefficient over informative words, best of
   the public and scientific titles against the brief and official titles),
   sponsor similarity, an identical enrolment target and an identical start
   year. Sponsor, enrolment and year count only when title similarity reaches
   ``TITLE_FLOOR``. A trial is flagged when its best candidate scores at
   least ``THRESHOLD``.
3. Chance matches. The same scoring against decoy candidates: studies of the
   same country and disease that started two to four years earlier or later.
   Each decoy window is as wide as the matching window, so the decoy flag
   rate directly estimates how many flags arise by chance, including sister
   trials of the same sponsor programme from adjacent years.
4. Recall. The exactly linked pairs are known duplicates. Scoring them while
   ignoring the link measures the share of real duplicates the matcher finds.
5. Estimate. Hidden duplicates = (flags - expected chance flags) / recall,
   with a 95% bootstrap interval over trials and calibration pairs. With fewer
   than ``MIN_CALIBRATION_PAIRS`` linked pairs, recall is unknown and the
   result is reported as a lower bound.

Flagged pairs are written to a review file. Counts are not changed
automatically: the estimate is shown alongside them in the dashboard.
"""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path
import re
from typing import Iterable

import numpy as np
import pandas as pd


THRESHOLD = 0.6
# Sponsor, enrolment and year only support a match once the titles agree: large
# sponsors run many sister trials, so a shared sponsor alone means little.
TITLE_FLOOR = 0.65
YEAR_WINDOW = 1
# Decoy windows are as wide as the matching window and sit right beside it, so
# sister trials of one sponsor programme, which cluster in time, are included.
DECOY_OFFSETS = ((2, 4), (-4, -2))
MIN_CALIBRATION_PAIRS = 10
BOOTSTRAP_DRAWS = 1000

_STOPWORDS = frozenset("""
a an and are as at be between by compare compared comparing comparison controlled clinical double
effect effects efficacy evaluate evaluating evaluation for from in into is its label multicenter
multicentre multi centre center of on open or patients patient phase pilot placebo prospective
randomised randomized randomly safety single study studies the to trial trials versus vs with
""".split())
_SPONSOR_STOPWORDS = frozenset("""
and the of co company corporation inc ltd limited llc pvt private group pharma pharmaceutical
pharmaceuticals university hospital medical college institute sciences science centre center
""".split())

REGISTRY_ID = re.compile(r"\bCTRI\s*/\s*\d{4}\s*/\s*\d{2,3}\s*/\s*\d{4,6}\b|\bChiCTR[-A-Z]*\d{6,}\b", re.IGNORECASE)


def registry_key(text: str) -> str:
    """Comparable form of a CTRI or ChiCTR number."""
    return re.sub(r"[^A-Z0-9]", "", str(text).upper())


def registry_keys(text: str) -> set[str]:
    return {registry_key(match) for match in REGISTRY_ID.findall(str(text or ""))}


def _tokens(text: str, stopwords: frozenset) -> frozenset:
    words = re.findall(r"[a-z0-9]+", str(text or "").casefold())
    return frozenset(w for w in words if w not in stopwords and (len(w) >= 3 or w.isdigit()))


def dice(a: frozenset, b: frozenset, minimum: int = 3) -> float:
    if len(a) < minimum or len(b) < minimum:
        return 0.0
    return 2 * len(a & b) / (len(a) + len(b))


def _number(value) -> int:
    try:
        return int(float(str(value).replace(",", "").strip()))
    except ValueError:
        return 0


class _Record:
    __slots__ = ("titles", "sponsor", "acronym", "enrollment", "year")

    def __init__(self, titles, sponsor, acronym, enrollment, year):
        self.titles = [_tokens(t, _STOPWORDS) for t in titles if t]
        self.sponsor = _tokens(sponsor, _SPONSOR_STOPWORDS)
        self.acronym = str(acronym or "").strip().casefold()
        self.enrollment = _number(enrollment)
        self.year = year


def pair_score(a: _Record, b: _Record) -> float:
    title = max((dice(x, y) for x in a.titles for y in b.titles), default=0.0)
    if len(a.acronym) >= 3 and a.acronym == b.acronym:
        title = min(1.0, title + 0.2)
    if title < TITLE_FLOOR:
        return round(0.65 * title, 4)
    score = (0.65 * title + 0.2 * dice(a.sponsor, b.sponsor, minimum=1)
             + 0.1 * (a.enrollment > 0 and a.enrollment == b.enrollment)
             + 0.05 * (a.year is not None and a.year == b.year))
    return round(score, 4)


def _ictrp_record(row) -> _Record:
    return _Record([row.public_title, row.scientific_title], row.sponsor, row.acronym, row.target_size, row.year)


def _ctgov_records(details: pd.DataFrame) -> dict[str, _Record]:
    return {row.nct_id: _Record([row.brief_title, row.official_title], row.sponsor, row.acronym,
                                row.enrollment, None if pd.isna(row.start_year) else int(row.start_year))
            for row in details.itertuples()}


class _Pool:
    """ClinicalTrials.gov studies by country, disease and start year."""

    def __init__(self, index: pd.DataFrame):
        self.by_key: dict[tuple, set] = defaultdict(set)
        self.by_country_cause: dict[tuple, set] = defaultdict(set)
        for row in index.drop_duplicates(["nct_id", "country_iso3", "cause_code", "year"]).itertuples():
            self.by_key[(row.country_iso3, row.cause_code, int(row.year))].add(row.nct_id)
            self.by_country_cause[(row.country_iso3, row.cause_code)].add(row.nct_id)

    def candidates(self, countries: Iterable[str], causes: Iterable[str], year: int, low: int, high: int) -> set:
        found: set = set()
        for country in countries:
            for cause in causes:
                for offset in range(low, high + 1):
                    found |= self.by_key.get((country, cause, year + offset), set())
        return found

    def shares_country_and_cause(self, nct: str, countries: Iterable[str], causes: Iterable[str]) -> bool:
        return any(nct in self.by_country_cause.get((c, d), ()) for c in countries for d in causes)


def _scan(record: _Record, candidates: set, ctgov: dict[str, _Record], threshold: float) -> tuple[float, str | None, int, int]:
    """Best score and its study, plus how many candidates were scored and how many cleared the threshold."""
    best, best_id, scored, hits = 0.0, None, 0, 0
    for nct in candidates:
        other = ctgov.get(nct)
        if other is None:
            continue
        score = pair_score(record, other)
        scored += 1
        hits += score >= threshold
        if score > best:
            best, best_id = score, nct
    return best, best_id, scored, hits


def _split(value) -> list[str]:
    return [part for part in str(value or "").split("|") if part]


def assess(trials: pd.DataFrame, linked: pd.DataFrame, details: pd.DataFrame, index: pd.DataFrame,
           threshold: float = THRESHOLD, draws: int = BOOTSTRAP_DRAWS, seed: int = 20261223) -> tuple[dict, pd.DataFrame]:
    """Estimate unlinked duplicates among retained ICTRP trials.

    ``trials`` and ``linked`` come from :func:`py.ictrp.extract`; ``details``
    holds ClinicalTrials.gov titles, sponsors and enrolment; ``index`` is the
    ClinicalTrials.gov study, country, disease and year layer.
    """
    pool = _Pool(index)
    ctgov = _ctgov_records(details)
    lookup = details.set_index("nct_id")
    window = (-YEAR_WINDOW, YEAR_WINDOW)

    n = len(trials)
    flags, chance = np.zeros(n, bool), np.zeros(n)
    rows = []
    for i, row in enumerate(trials.itertuples()):
        countries, causes, record = _split(row.countries), _split(row.causes), _ictrp_record(row)
        score, nct, _, _ = _scan(record, pool.candidates(countries, causes, row.year, *window), ctgov, threshold)
        flags[i] = score >= threshold
        chance[i] = np.mean([_scan(record, pool.candidates(countries, causes, row.year, *offsets), ctgov,
                                   threshold)[0] >= threshold for offsets in DECOY_OFFSETS])
        if flags[i]:
            other = lookup.loc[nct]
            rows.append({"trial_id": row.trial_id, "registry": row.registry, "nct_id": nct, "score": score,
                         "ictrp_title": row.public_title or row.scientific_title,
                         "ctgov_title": other["brief_title"] or other["official_title"],
                         "ictrp_sponsor": row.sponsor, "ctgov_sponsor": other["sponsor"],
                         "ictrp_year": row.year, "ctgov_start_year": other["start_year"],
                         "causes": row.causes, "review_label": ""})

    recalled = []
    for row in linked.itertuples():
        countries, causes = _split(row.countries), _split(row.causes)
        if row.nct_id not in ctgov or not pool.shares_country_and_cause(row.nct_id, countries, causes):
            continue  # the ClinicalTrials.gov side is not counted here, so no double count was possible
        in_window = row.nct_id in pool.candidates(countries, causes, row.year, *window)
        recalled.append(in_window and pair_score(_ictrp_record(row), ctgov[row.nct_id]) >= threshold)
    recalled = np.array(recalled, bool)

    cause_list = sorted({c for value in trials["causes"] for c in _split(value)})
    membership = np.array([[c in _split(value) for c in cause_list] for value in trials["causes"]], bool)
    columns = np.column_stack([np.ones(n, bool), membership.reshape(n, len(cause_list))])
    calibrated = len(recalled) >= MIN_CALIBRATION_PAIRS and bool(recalled.any())

    def estimate(weights: np.ndarray, recall: float) -> tuple[np.ndarray, float]:
        """Estimated duplicates overall (first) and per disease, and expected chance flags overall."""
        excess = np.clip((weights * flags) @ columns - (weights * chance) @ columns, 0, None)
        corrected = excess / recall if calibrated and recall > 0 else excess
        return np.minimum(corrected, weights @ columns), float((weights * chance).sum())

    recall = float(recalled.mean()) if len(recalled) else float("nan")
    point, expected_chance = estimate(np.ones(n), recall)
    rng = np.random.default_rng(seed)
    samples, recalls = [], []
    for _ in range(draws if n else 0):
        weights = np.bincount(rng.integers(n, size=n), minlength=n).astype(float)
        draw_recall = float(rng.choice(recalled, size=len(recalled)).mean()) if calibrated else recall
        recalls.append(draw_recall)
        samples.append(estimate(weights, draw_recall)[0])
    low, high = (np.percentile(samples, [2.5, 97.5], axis=0) if samples
                 else (np.zeros_like(point), np.zeros_like(point)))

    def interval(i: int) -> dict:
        return {"estimated_duplicates": round(float(point[i]), 1),
                "low": round(float(low[i]), 1), "high": round(float(high[i]), 1)}

    summary = {
        "assessed": True,
        "method": "Title, sponsor, enrolment and year matching; chance matches from adjacent decoy years; "
                  "recall from registry-linked pairs",
        "threshold": threshold,
        "trials_assessed": n,
        "flagged": int(flags.sum()),
        "expected_chance_flags": round(expected_chance, 1),
        "chance_flag_rate": round(float(chance.mean()), 4) if n else None,
        "calibration_pairs": int(len(recalled)),
        "recall": None if np.isnan(recall) else round(recall, 3),
        "recall_interval": ([round(float(np.percentile(recalls, q)), 3) for q in (2.5, 97.5)]
                            if calibrated and recalls else None),
        "calibrated": calibrated,
        **interval(0),
        "rate": round(float(point[0]) / n, 4) if n else None,
        "rate_interval": [round(float(low[0]) / n, 4), round(float(high[0]) / n, 4)] if n else None,
        "by_cause": {cause: {"trials": int(membership[:, i].sum()),
                             "flagged": int((flags & membership[:, i]).sum()), **interval(i + 1)}
                     for i, cause in enumerate(cause_list)},
    }
    review = pd.DataFrame(rows, columns=["trial_id", "registry", "nct_id", "score", "ictrp_title", "ctgov_title",
                                         "ictrp_sponsor", "ctgov_sponsor", "ictrp_year", "ctgov_start_year",
                                         "causes", "review_label"])
    return summary, review.sort_values("score", ascending=False).reset_index(drop=True)


# ClinicalTrials.gov details ------------------------

DETAIL_FIELDS = ",".join([
    "protocolSection.identificationModule",
    "protocolSection.sponsorCollaboratorsModule.leadSponsor",
    "protocolSection.statusModule.startDateStruct",
    "protocolSection.designModule.enrollmentInfo",
])
DETAIL_COLUMNS = ["nct_id", "brief_title", "official_title", "acronym", "sponsor", "enrollment", "start_year",
                  "registry_keys"]


def _detail_row(study: dict) -> dict:
    protocol = study.get("protocolSection", {}) or {}
    ident = protocol.get("identificationModule", {}) or {}
    ids = [(ident.get("orgStudyIdInfo") or {}).get("id", "")] + [x.get("id", "") for x in ident.get("secondaryIdInfos") or []]
    start = ((protocol.get("statusModule") or {}).get("startDateStruct") or {}).get("date") or ""
    year = re.search(r"\d{4}", start)
    return {
        "nct_id": ident.get("nctId"),
        "brief_title": ident.get("briefTitle") or "",
        "official_title": ident.get("officialTitle") or "",
        "acronym": ident.get("acronym") or "",
        "sponsor": ((protocol.get("sponsorCollaboratorsModule") or {}).get("leadSponsor") or {}).get("name") or "",
        "enrollment": ((protocol.get("designModule") or {}).get("enrollmentInfo") or {}).get("count"),
        "start_year": int(year.group()) if year else None,
        "registry_keys": "|".join(sorted(set().union(*(registry_keys(i) for i in ids)))),
    }


def fetch_details(nct_ids: Iterable[str], cache_path: Path, batch: int = 200) -> pd.DataFrame:
    """Titles, sponsors, enrolment and cited registry numbers for NCT studies (cached)."""
    from .ctgov import BASE_CT_V2, http_get_json

    wanted = sorted({n for n in nct_ids if n})
    cached = pd.read_parquet(cache_path) if cache_path.exists() else pd.DataFrame(columns=DETAIL_COLUMNS)
    missing = sorted(set(wanted) - set(cached["nct_id"]))
    fetched = []
    for start in range(0, len(missing), batch):
        page = http_get_json(BASE_CT_V2 + "studies", {
            "filter.ids": ",".join(missing[start:start + batch]), "pageSize": str(batch), "fields": DETAIL_FIELDS})
        fetched.extend(_detail_row(study) for study in page.get("studies") or [])
        if start and start % (batch * 20) == 0:
            print(f"[ICTRP overlap] fetched {start:,} of {len(missing):,} ClinicalTrials.gov records")
    if fetched:
        frames = [frame for frame in (cached, pd.DataFrame(fetched, columns=DETAIL_COLUMNS)) if not frame.empty]
        cached = pd.concat(frames, ignore_index=True)
        cached["enrollment"] = pd.to_numeric(cached["enrollment"], errors="coerce")
        cached["start_year"] = pd.to_numeric(cached["start_year"], errors="coerce")
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cached.drop_duplicates("nct_id").to_parquet(cache_path, index=False)
    return cached[cached["nct_id"].isin(wanted)].reset_index(drop=True)


def ctgov_citations(details: pd.DataFrame) -> dict[str, str]:
    """CTRI or ChiCTR number → the ClinicalTrials.gov record that cites it."""
    return {key: row.nct_id for row in details.itertuples() for key in _split(row.registry_keys)}
