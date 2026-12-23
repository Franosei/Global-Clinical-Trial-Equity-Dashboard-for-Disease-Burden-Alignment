"""WHO ICTRP export → country-year-disease interventional study activity.

WHO's International Clinical Trials Registry Platform combines the primary
registries, including the Clinical Trials Registry - India (CTRI) and the
Chinese Clinical Trial Registry (ChiCTR). WHO offers no unattended bulk
download: export the records from the ICTRP Search Portal
(https://trialsearch.who.int/) as CSV or XML and pass the file to this module.

Rules, chosen to keep the counts additive with ClinicalTrials.gov:

- Only the source registers listed in ``config/sources.yaml`` are kept
  (CTRI and ChiCTR by default).
- A record is dropped if it is itself a ClinicalTrials.gov record, if any of
  its identifiers names an NCT number, or if a ClinicalTrials.gov record cites
  its CTRI or ChiCTR number, because that study is already counted.
- Duplicates the registries do not link are estimated, not removed, by
  :mod:`py.registry_overlap`.
- Only interventional studies count; withdrawn records are dropped.
- Diseases are matched with the same matcher as ClinicalTrials.gov, using the
  registered condition text (ICTRP carries no MeSH terms).
- The year is the enrolment start date, else the registration date.
- A record with no listed country is assigned to its registry's home country
  and counted in ``home_country_fallback`` in the provenance file.

ICTRP carries no facility list, so this source adds country activity only; it
never enters the facility-capacity layer.

Outputs:
  data/clean/ictrp_sites.parquet      same schema as ctgov_sites.parquet, plus registry
  data/clean/ictrp_provenance.json    input file, WHO processing date and drop counts
  data/clean/ictrp_overlap.json       estimated unlinked duplicates, overall and by disease
  data/clean/ictrp_overlap_review.csv flagged ICTRP and ClinicalTrials.gov pairs for review

Run:
  python -m py.ictrp --input data/raw/ictrp/ictrp_export.csv
"""

from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
from typing import Iterable, Iterator
import xml.etree.ElementTree as ET

import pandas as pd
import yaml

from .ctgov import MATCHER_VERSION, YEARS, _atomic_write_parquet, match_disease, parse_year_maybe
from .geography import country_code
from .global_health_sources import DISEASE_PATTERNS
from .registry_overlap import assess, ctgov_citations, fetch_details, registry_key


ROOT = Path(__file__).resolve().parents[1]
CFG_PATH = ROOT / "config" / "sources.yaml"
RAW_DIR = ROOT / "data" / "raw" / "ictrp"
OUT_PARQUET = ROOT / "data" / "clean" / "ictrp_sites.parquet"
OUT_PROVENANCE = ROOT / "data" / "clean" / "ictrp_provenance.json"
OUT_OVERLAP = ROOT / "data" / "clean" / "ictrp_overlap.json"
OUT_REVIEW = ROOT / "data" / "clean" / "ictrp_overlap_review.csv"
FACILITY_PATH = ROOT / "data" / "clean" / "ctgov_facilities.parquet"
DETAILS_CACHE = RAW_DIR / "ctgov_details.parquet"

DEFAULT_REGISTERS = {"CTRI": "IND", "ChiCTR": "CHN"}

# Canonical field → accepted spellings (compared case-insensitively, ignoring
# spaces and underscores). ICTRP keeps the misspelling "Date_enrollement".
FIELDS = {
    "trial_id": ["TrialID", "Trial_ID", "Main_ID"],
    "source_register": ["Source_Register", "SourceRegister", "Register"],
    "countries": ["Countries", "Country", "Recruitment_Countries"],
    "condition": ["Condition", "Conditions", "Health_Condition"],
    "study_type": ["Study_type", "StudyType"],
    "phase": ["Phase"],
    "date_enrollment": ["Date_enrollement", "Date_enrollment", "Date_enrolment", "Date_of_first_enrolment"],
    "date_registration": ["Date_registration", "Date_registration3", "Date_of_registration"],
    "recruitment_status": ["Recruitment_Status", "RecruitmentStatus"],
    "secondary_ids": ["Secondary_ID", "SecondaryIDs", "Secondary_IDs", "SecondaryID"],
    "bridged": ["Bridged_type", "Bridging_flag", "Childs", "other_records"],
    "export_date": ["Export_date", "Last_Refreshed_on"],
    "public_title": ["Public_title", "Public_Title", "Title"],
    "scientific_title": ["Scientific_title", "Scientific_Title"],
    "acronym": ["Acronym"],
    "sponsor": ["Primary_sponsor", "Primary_Sponsor", "Sponsor"],
    "target_size": ["Target_size", "Target_Size", "Sample_size"],
}
REQUIRED = ("trial_id", "source_register", "countries", "condition", "study_type")

_NCT = re.compile(r"\bNCT\d{8}\b", re.IGNORECASE)
_LIST_SPLIT = re.compile(r"\s*(?:;|<br\s*/?>|\n)\s*", re.IGNORECASE)


def _key(name: str) -> str:
    return re.sub(r"[\s_]+", "", str(name)).casefold()


def load_registers() -> dict[str, str]:
    """Source registers to import, mapped to their home country code."""
    cfg = yaml.safe_load(CFG_PATH.read_text(encoding="utf-8")) or {}
    registers = (cfg.get("ictrp") or {}).get("source_registers")
    return dict(registers) if registers else dict(DEFAULT_REGISTERS)


# Reading ------------------------

def _read_csv(path: Path) -> pd.DataFrame:
    for encoding in ("utf-8-sig", "cp1252"):
        try:
            return pd.read_csv(path, dtype=str, keep_default_na=False, encoding=encoding)
        except UnicodeDecodeError:
            continue
    raise ValueError(f"Cannot decode {path} as UTF-8 or Windows-1252")


def _iter_xml(path: Path) -> Iterator[dict]:
    for _, element in ET.iterparse(path, events=("end",)):
        if element.tag.rsplit("}", 1)[-1].casefold() == "trial":
            yield {child.tag.rsplit("}", 1)[-1]: (child.text or "").strip() for child in element}
            element.clear()


def read_export(path: Path) -> pd.DataFrame:
    """Read an ICTRP CSV or XML export into canonical columns."""
    path = Path(path)
    raw = pd.DataFrame(list(_iter_xml(path))) if path.suffix.lower() == ".xml" else _read_csv(path)
    lookup = {_key(column): column for column in raw.columns}
    out = pd.DataFrame(index=raw.index)
    for field, spellings in FIELDS.items():
        found = [lookup[_key(name)] for name in spellings if _key(name) in lookup]
        if field == "bridged":
            out[field] = raw[found].astype(str).agg(" ".join, axis=1) if found else ""
        else:
            out[field] = raw[found[0]].astype(str) if found else ""
        if field in REQUIRED and not found:
            raise ValueError(
                f"{path.name} has no {spellings[0]} column. Export the records from the ICTRP Search Portal "
                f"with column headers. Columns found: {', '.join(map(str, raw.columns[:20]))}")
    return out.fillna("")


# Normalising ------------------------

def split_list(value: str) -> list[str]:
    return [part.strip() for part in _LIST_SPLIT.split(value or "") if part and part.strip()]


def register_for(source: str, registers: dict[str, str]) -> str | None:
    """Canonical register name for a Source_Register value, or None."""
    text = _key(source)
    for name in registers:
        if _key(name) == text or text.startswith(_key(name)):
            return name
    return None


def is_interventional(study_type: str) -> bool:
    return _key(study_type).startswith("intervention")


def is_withdrawn(status: str) -> bool:
    return "withdrawn" in str(status).casefold()


_ROMAN = {"i": 1, "ii": 2, "iii": 3, "iv": 4, "1": 1, "2": 2, "3": 3, "4": 4}


def standardize_phase(phase: str) -> str:
    """Free-text registry phase → I, II, III, IV, I/II, II/III, III/IV or NA."""
    text = str(phase or "").casefold()
    if re.search(r"post[\s-]*market", text):
        return "IV"
    text = re.sub(r"phase", " ", text)
    text = re.sub(r"(?<![a-z0-9])(iv|iii|ii|i|[1-4])[ab](?![a-z0-9])", r"\1", text)  # IIb, 2a
    numbers = {_ROMAN[token] for token in re.findall(r"(?<![a-z0-9])(iv|iii|ii|i|[1-4])(?![a-z0-9])", text)}
    for low, high, label in ((1, 2, "I/II"), (2, 3, "II/III"), (3, 4, "III/IV")):
        if {low, high} <= numbers:
            return label
    for number, label in ((4, "IV"), (3, "III"), (2, "II"), (1, "I")):
        if number in numbers:
            return label
    return "NA"


def cited_ncts(record: pd.Series) -> list[str]:
    """NCT numbers an ICTRP record cites as its own identifiers."""
    text = f"{record['trial_id']} {record['secondary_ids']} {record['bridged']}"
    return sorted({match.upper() for match in _NCT.findall(text)})


def countries_for(value: str, unmapped: Counter) -> list[str]:
    codes = []
    for label in split_list(value):
        code = country_code(label)
        if code:
            codes.append(code)
        else:
            unmapped[label] += 1
    return sorted(set(codes))


TRIAL_COLUMNS = ["trial_id", "registry", "year", "causes", "countries", "public_title", "scientific_title",
                 "acronym", "sponsor", "target_size"]


def extract(records: pd.DataFrame, registers: dict[str, str] | None = None, years: Iterable[int] = YEARS,
            ctgov_citations: dict[str, str] | None = None) -> tuple[pd.DataFrame, dict, pd.DataFrame, pd.DataFrame]:
    """Classify an ICTRP export.

    Returns study-country events, drop counts, the retained trials and the
    trials dropped because the registries link them to a ClinicalTrials.gov
    record (``linked``, with that ``nct_id``). ``ctgov_citations`` maps CTRI
    and ChiCTR numbers cited by ClinicalTrials.gov records to their NCT number.
    """
    registers = registers or load_registers()
    citations = ctgov_citations or {}
    years = set(years)
    dropped: Counter = Counter()
    unmapped: Counter = Counter()
    excluded_types: Counter = Counter()
    fallback = 0
    events: list[dict] = []
    trials: list[dict] = []
    linked: list[dict] = []
    seen: set[str] = set()
    for _, record in records.iterrows():
        trial_id = record["trial_id"].strip()
        register = register_for(record["source_register"], registers)
        if register is None:
            dropped["other source register"] += 1
            continue
        if not trial_id or trial_id in seen:
            dropped["duplicate or missing trial id"] += 1
            continue
        seen.add(trial_id)
        own_ncts = cited_ncts(record)
        citing_nct = citations.get(registry_key(trial_id))
        year = parse_year_maybe(record["date_enrollment"]) or parse_year_maybe(record["date_registration"])
        conditions = split_list(record["condition"])
        causes = [cause for cause in DISEASE_PATTERNS if match_disease(cause, conditions)]
        listed = countries_for(record["countries"], unmapped)
        countries = listed or [registers[register]]
        eligible = (is_interventional(record["study_type"]) and not is_withdrawn(record["recruitment_status"])
                    and year is not None and year in years and bool(causes))
        trial = {"trial_id": trial_id, "registry": register, "year": year, "causes": "|".join(causes),
                 "countries": "|".join(countries), **{field: record[field].strip() for field in
                                                      ("public_title", "scientific_title", "acronym", "sponsor",
                                                       "target_size")}}
        if own_ncts or citing_nct:
            dropped["also on ClinicalTrials.gov" if own_ncts else "cited by a ClinicalTrials.gov record"] += 1
            if eligible:
                # A known duplicate pair: used to measure how well title matching finds the unlinked ones.
                linked.append({**trial, "nct_id": own_ncts[0] if own_ncts else citing_nct,
                               "link": "ICTRP record cites NCT" if own_ncts else "ClinicalTrials.gov cites registry ID"})
            continue
        if not is_interventional(record["study_type"]):
            dropped["not interventional"] += 1
            excluded_types[record["study_type"].strip() or "(blank)"] += 1
            continue
        if is_withdrawn(record["recruitment_status"]):
            dropped["withdrawn"] += 1
            continue
        if year is None or year not in years:
            dropped["year missing or out of range"] += 1
            continue
        if not causes:
            dropped["no configured disease"] += 1
            continue
        fallback += not listed
        trials.append(trial)
        phase = standardize_phase(record["phase"])
        for cause in causes:
            for iso3 in countries:
                events.append({"trial_id": trial_id, "registry": register, "country_iso3": iso3,
                               "year": int(year), "cause_code": cause, "cause_name": DISEASE_PATTERNS[cause][0],
                               "phase": phase, "study_type": "INTERVENTIONAL"})
    frame = pd.DataFrame(events, columns=["trial_id", "registry", "country_iso3", "year", "cause_code",
                                          "cause_name", "phase", "study_type"])
    stats = {
        "records_read": int(len(records)),
        "trials_kept": int(frame["trial_id"].nunique()),
        "kept_by_registry": {k: int(v) for k, v in frame.groupby("registry")["trial_id"].nunique().items()},
        "dropped": dict(dropped),
        "excluded_study_types": dict(excluded_types.most_common(20)),
        "home_country_fallback": int(fallback),
        "unmapped_country_labels": dict(unmapped.most_common(30)),
    }
    return (frame, stats, pd.DataFrame(trials, columns=TRIAL_COLUMNS),
            pd.DataFrame(linked, columns=TRIAL_COLUMNS + ["nct_id", "link"]))


def aggregate(events: pd.DataFrame, data_timestamp: str | None) -> pd.DataFrame:
    keys = ["registry", "country_iso3", "year", "cause_code", "cause_name", "phase", "study_type"]
    agg = (events.drop_duplicates(["trial_id", "country_iso3", "year", "cause_code"])
                 .groupby(keys, as_index=False).agg(trial_sites=("trial_id", "nunique")))
    agg["year"] = agg["year"].astype(int)
    agg["trial_sites"] = agg["trial_sites"].astype(int)
    agg["study_country_placements"] = agg["trial_sites"]
    agg["registry_data_timestamp"] = data_timestamp
    agg["classifier_version"] = MATCHER_VERSION
    agg["withdrawn_excluded"] = True
    return agg.sort_values(["cause_code", "year", "country_iso3", "registry", "phase"]).reset_index(drop=True)


def _processing_date(records: pd.DataFrame) -> str | None:
    """Latest WHO export or refresh date found in the file, as YYYY-MM-DD."""
    dates = pd.to_datetime(records["export_date"].replace("", None), errors="coerce", dayfirst=True)
    return None if dates.isna().all() else dates.max().strftime("%Y-%m-%d")


def default_input() -> Path:
    candidates = sorted([*RAW_DIR.glob("*.csv"), *RAW_DIR.glob("*.xml")], key=lambda p: p.stat().st_mtime)
    if not candidates:
        raise FileNotFoundError(
            f"No ICTRP export found in {RAW_DIR}. Export CTRI and ChiCTR records from "
            "https://trialsearch.who.int/ as CSV or XML and save the file there, or pass --input.")
    return candidates[-1]


def _write_json(payload: dict, path: Path) -> None:
    temporary = path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")
    temporary.replace(path)


def candidate_index(registers: dict[str, str], facility_path: Path = FACILITY_PATH) -> pd.DataFrame:
    """ClinicalTrials.gov studies in the registries' home countries, by disease and year."""
    columns = ["nct_id", "country_iso3", "cause_code", "year"]
    if not facility_path.exists():
        return pd.DataFrame(columns=columns)
    frame = pd.read_parquet(facility_path, columns=columns,
                            filters=[("country_iso3", "in", sorted(set(registers.values())))])
    return frame.astype({"country_iso3": str, "cause_code": str}).drop_duplicates().reset_index(drop=True)


def run(path: Path, overlap: bool = True) -> pd.DataFrame:
    path = Path(path)
    registers = load_registers()
    records = read_export(path)
    details = pd.DataFrame(columns=["nct_id"])
    index = candidate_index(registers)
    if overlap:
        cited = {nct for _, record in records.iterrows() for nct in cited_ncts(record)}
        details = fetch_details(set(index["nct_id"]) | cited, DETAILS_CACHE)
    events, stats, trials, linked = extract(records, registers, ctgov_citations=ctgov_citations(details)
                                            if overlap else None)
    processed = _processing_date(records)
    agg = aggregate(events, processed)
    if overlap:
        summary, review = assess(trials, linked, details, index)
        summary["exact_links"] = {str(k): int(v) for k, v in linked["link"].value_counts().items()}
        review.to_csv(OUT_REVIEW, index=False)
    else:
        summary = {"assessed": False, "reason": "Run without --no-overlap to compare with ClinicalTrials.gov"}
    summary["who_processing_date"] = processed
    _atomic_write_parquet(agg, OUT_PARQUET)
    _write_json(summary, OUT_OVERLAP)
    provenance = {
        "source": "WHO International Clinical Trials Registry Platform (ICTRP)",
        "source_url": "https://trialsearch.who.int/",
        "input_file": path.name,
        "input_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "who_processing_date": processed,
        "imported_at": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "source_registers": registers,
        "classifier_version": MATCHER_VERSION,
        "rows": int(len(agg)),
        **stats,
    }
    _write_json(provenance, OUT_PROVENANCE)
    print(json.dumps({key: provenance[key] for key in
                      ("input_file", "who_processing_date", "records_read", "trials_kept",
                       "kept_by_registry", "dropped", "home_country_fallback")}, indent=2))
    print(json.dumps({key: value for key, value in summary.items() if key != "by_cause"}, indent=2))
    print(f"[OK] Wrote {OUT_PARQUET} (rows={len(agg)})")
    return agg


def main() -> None:
    parser = argparse.ArgumentParser(description="Import a WHO ICTRP export (CTRI, ChiCTR).")
    parser.add_argument("--input", type=Path, help="ICTRP CSV or XML export (default: newest file in data/raw/ictrp)")
    parser.add_argument("--if-present", action="store_true",
                        help="Exit quietly when no export is available (used by the full build)")
    parser.add_argument("--no-overlap", action="store_true",
                        help="Skip the ClinicalTrials.gov comparison (no network; duplicates are not estimated)")
    args = parser.parse_args()
    try:
        path = args.input or default_input()
    except FileNotFoundError as exc:
        if args.if_present:
            print(f"[SKIP] {exc}")
            return
        raise SystemExit(str(exc)) from exc
    run(path, overlap=not args.no_overlap)


if __name__ == "__main__":
    main()
