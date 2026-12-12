"""Observed recruitment and baseline representation evidence for Atlas cohorts."""

from __future__ import annotations

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from functools import lru_cache
import gzip
import json
from math import isfinite
from pathlib import Path
import re
from tempfile import NamedTemporaryFile

import yaml

from .ctgov import BASE_CT_V2, get_api_version, session_with_retries
from .enrolment import group_counts, participant_denoms, read_snapshot
from .global_health_sources import DISEASE_PATTERNS

ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = ROOT / "data" / "validation" / "trial_evidence.json.gz"
REVIEW = ROOT / "config" / "trial_evidence.yaml"
STOPPED = {"TERMINATED", "WITHDRAWN", "SUSPENDED"}
DIMENSIONS = {"age": "Age bands", "sex": "Sex or gender", "race": "Race", "ethnicity": "Ethnicity"}
FIELDS = ",".join((
    "protocolSection.identificationModule.nctId",
    "protocolSection.statusModule.overallStatus",
    "protocolSection.statusModule.whyStopped",
    "resultsSection.baselineCharacteristicsModule",
    "resultsSection.participantFlowModule.recruitmentDetails",
))
AGGREGATE_LABELS = {"total", "overall", "all participants", "total (all participants)"}


def _category_counts(measure, denominator, aggregate, actual):
    """Require a disjoint count partition, using an explicit published total once."""
    if not actual or not denominator or any(n < 0 for n in denominator.values()):
        return None
    if measure.get("paramType") not in {"NUMBER", "COUNT_OF_PARTICIPANTS"}:
        return None
    if measure.get("unitOfMeasure", "").strip().casefold() not in {"participants", "participant"}:
        return None
    if aggregate in denominator:
        if len(denominator) > 1 and sum(n for key, n in denominator.items() if key != aggregate) != denominator[aggregate]:
            return None
        total = denominator[aggregate]
    else:
        total = sum(denominator.values())
    if not 0 < total <= actual:
        return None

    counts, group_sum = {}, Counter()
    required = {group for group, amount in denominator.items() if amount > 0}
    for block in measure.get("classes", []):
        categories = block.get("categories", [])
        for category in categories:
            label = category.get("title") or (block.get("title") if len(categories) == 1 else None)
            label = " ".join(str(label or "").split()).casefold()
            values = group_counts(category.get("measurements", []))
            if not label or label in counts or values is None or not required <= values.keys() <= denominator.keys():
                return None
            if any(n > denominator[key] for key, n in values.items()):
                return None
            if aggregate in denominator:
                if len(denominator) > 1 and sum(n for key, n in values.items() if key != aggregate) != values.get(aggregate, 0):
                    return None
                counts[label] = values.get(aggregate, 0)
            else:
                counts[label] = sum(values.values())
            group_sum.update(values)
    if not counts or any(group_sum[key] != n for key, n in denominator.items()):
        return None
    return counts if sum(counts.values()) == total else None


def baseline_demographics(baseline: dict, actual: int | None) -> tuple[dict, bool]:
    totals = [group["id"] for group in baseline.get("groups", [])
              if group.get("title", "").strip().casefold() in AGGREGATE_LABELS]
    if len(totals) > 1:
        return {}, False
    aggregate = next(iter(totals), None)
    base = participant_denoms(baseline.get("denoms") or [])
    available = defaultdict(list)
    age_summary = False
    for measure in baseline.get("measures", []):
        title = measure.get("title", "").casefold().strip()
        kind = re.split(r"[\s,:/(-]", title, maxsplit=1)[0]
        kind = "sex" if kind == "gender" else kind
        if kind not in DIMENSIONS:
            continue
        denominator = participant_denoms(measure["denoms"]) if measure.get("denoms") else base
        counts = _category_counts(measure, denominator, aggregate, actual)
        if counts is not None and len(counts) > 1:
            available[kind].append(counts)
        if kind == "age" and denominator and measure.get("paramType") in {"MEAN", "MEDIAN", "GEOMETRIC_MEAN"}:
            unit = measure.get("unitOfMeasure", "").strip().casefold()
            if unit not in {"years", "year", "months", "month", "days", "day"}:
                continue
            for block in measure.get("classes", []):
                for category in block.get("categories", []):
                    groups = set()
                    for value in category.get("measurements", []):
                        try:
                            number = float(value.get("value"))
                        except (ValueError, TypeError):
                            continue
                        if isfinite(number) and number >= 0:
                            groups.add(value.get("groupId"))
                    age_summary |= bool(groups) and {group for group, n in denominator.items() if n > 0} <= groups
    return {
        kind: measures[0]
        for kind, measures in available.items()
        if all(measure == measures[0] for measure in measures)
    }, age_summary


def _fetch_batch(ids, studies):
    request = {"filter.ids": ",".join(ids), "fields": FIELDS, "pageSize": len(ids), "format": "json"}
    found, tokens = {}, set()
    requested = set(ids)
    with session_with_retries(total=3) as session:
        while True:
            response = session.get(BASE_CT_V2 + "studies", params=request, timeout=(15, 65))
            response.raise_for_status()
            page = response.json()
            for study in page.get("studies", []):
                protocol = study["protocolSection"]
                key = protocol["identificationModule"]["nctId"]
                if key not in requested:
                    continue
                status = protocol.get("statusModule", {})
                if status.get("overallStatus") != studies[key]["status"]:
                    raise ValueError(f"Status conflict for {key}")
                results = study.get("resultsSection", {})
                baseline = results.get("baselineCharacteristicsModule", {})
                demographics, age_summary = baseline_demographics(baseline, studies[key]["actual"])
                found[key] = {"reason": (status.get("whyStopped") or "").strip(),
                              "demographics": demographics, "age_summary": age_summary}
                description = results.get("participantFlowModule", {}).get("recruitmentDetails")
                if description:
                    found[key]["recruitment_details"] = description
            token = page.get("nextPageToken")
            if not token:
                break
            if token in tokens:
                raise RuntimeError("Repeated registry page token")
            tokens.add(token)
            request["pageToken"] = token
    if found.keys() != requested:
        raise RuntimeError(f"Could not reconcile {len(requested - found.keys())} requested studies")
    return found


def build_snapshot() -> None:
    snapshots = [read_snapshot(cause) for cause in DISEASE_PATTERNS]
    version = get_api_version()
    timestamp = version["dataTimestamp"]
    if any(s["source_timestamp"] != timestamp for s in snapshots):
        raise RuntimeError("Refresh the enrolment cohorts to the same registry version before building this evidence snapshot.")
    studies = {}
    for snapshot in snapshots:
        for row in snapshot["records"]:
            stored = studies.setdefault(row["nct_id"], row)
            if any(row[key] != stored[key] for key in ("status", "actual", "results_posted")):
                raise RuntimeError(f"Inconsistent enrolment snapshots for {row['nct_id']}")
    ids = sorted(key for key, study in studies.items() if study["status"] in STOPPED or study["results_posted"])
    batches = [ids[start:start + 180] for start in range(0, len(ids), 180)]
    found = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        for i, result in enumerate(pool.map(lambda ids: _fetch_batch(ids, studies), batches), 1):
            found.update(result)
            if i % 15 == 0 or i == len(batches):
                print(f"Read {len(found):,} of {len(ids):,} public records", flush=True)
    if version != get_api_version():
        raise RuntimeError("The registry version changed while building evidence.")
    with NamedTemporaryFile(dir=SNAPSHOT.parent, delete=False) as temp:
        path = Path(temp.name)
    try:
        with gzip.open(path, "wt", encoding="utf-8", compresslevel=6) as stream:
            json.dump({"source_timestamp": timestamp,
                       "cohort_source_timestamps": {row["cause"]: row.get("cohort_source_timestamp") for row in snapshots},
                       "requested_records": len(ids), "stored_records": len(found), "records": found},
                      stream, ensure_ascii=False, sort_keys=True)
        path.replace(SNAPSHOT)
    finally:
        path.unlink(missing_ok=True)


def evidence_snapshot() -> dict:
    try:
        return _read_snapshot(SNAPSHOT.stat().st_mtime_ns)
    except FileNotFoundError:
        return {"source_timestamp": None, "records": {}}


@lru_cache(maxsize=2)
def _read_snapshot(_stamp: int) -> dict:
    with gzip.open(SNAPSHOT, "rt", encoding="utf-8") as stream:
        return json.load(stream)


def reviewed_evidence() -> dict:
    return _read_review(REVIEW.stat().st_mtime_ns)


@lru_cache(maxsize=2)
def _read_review(_stamp: int) -> dict:
    return yaml.safe_load(REVIEW.read_text(encoding="utf-8"))


def comparable_demographics(records: list[dict], dimension: str) -> tuple[dict[str, int], int, int]:
    """Pool only trials that use the same reported categories for a dimension."""
    schemes = defaultdict(list)
    for record in records:
        counts = record.get("demographics", {}).get(dimension)
        if counts:
            schemes[tuple(sorted(counts))].append(counts)
    if not schemes:
        return {}, 0, 0
    best = max(schemes, key=lambda labels: (len(schemes[labels]), labels))
    pooled = Counter()
    for counts in schemes[best]:
        pooled.update(counts)
    return dict(pooled), len(schemes[best]), sum(map(len, schemes.values()))


def reconciled_review_sites(review: dict, trial_id: str, actual: int | None) -> dict:
    sites = {
        label: item if isinstance(item, dict) else {"count": item}
        for label, item in review["sites"].get(trial_id, {}).items()
    }
    counts = [item.get("count") for item in sites.values()]
    if counts and all(type(count) is int and count >= 0 for count in counts) and sum(counts) == actual:
        return sites
    return {}


def site_attainment(site: dict) -> str:
    """Use a dated site count and a site target, with timing anchored by a deadline."""
    target, deadline, observed_on, actual = (site.get(key) for key in ("target", "deadline", "observed_on", "count"))
    if target is None or deadline is None:
        return "Site target or deadline unavailable"
    if actual is None or observed_on is None:
        return "Dated site enrolment unavailable"
    deadline, observation = date.fromisoformat(str(deadline)), date.fromisoformat(str(observed_on))
    if actual >= target and observation <= deadline:
        return "Target met by deadline"
    if actual < target and (observation >= deadline or site.get("final_count")):
        return "Target below plan at deadline" if observation >= deadline else "Closed early below target"
    return "Attainment by deadline unknown"


if __name__ == "__main__":
    build_snapshot()
