"""Build an audited country-enrolment snapshot for an existing Atlas disease cohort."""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from functools import lru_cache
import gzip
import json
from pathlib import Path
import re
from tempfile import NamedTemporaryFile

import pandas as pd
import pycountry

from .ctgov import BASE_CT_V2, OUT_FACILITIES, get_api_version, session_with_retries, standardize_phase_v2
from .global_health_sources import DISEASE_PATTERNS

SNAPSHOT_DIR = OUT_FACILITIES.parents[1] / "enrolment"
BATCH_SIZE = 150
FIELDS = ",".join((
    "protocolSection.identificationModule",
    "protocolSection.statusModule",
    "protocolSection.designModule",
    "protocolSection.contactsLocationsModule.locations.country",
    "protocolSection.conditionsModule.conditions",
    "derivedSection.conditionBrowseModule.meshes",
    "resultsSection.baselineCharacteristicsModule",
    "derivedSection.miscInfoModule.removedCountries",
))
COUNTRY_ALIASES = {
    "czech republic": "CZE", "south korea": "KOR", "republic of korea": "KOR",
    "russia": "RUS", "taiwan": "TWN", "turkey": "TUR", "turkey (türkiye)": "TUR", "vietnam": "VNM",
    "united states of america": "USA", "great britain": "GBR", "the bahamas": "BHS", "reunion": "REU",
}


@lru_cache(maxsize=1024)
def country_code(label: str) -> str | None:
    """Resolve exact country names and documented aliases. Regions remain unknown."""
    label = label.strip()
    if len(label) < 3:
        return None
    if label.casefold() in COUNTRY_ALIASES:
        return COUNTRY_ALIASES[label.casefold()]
    try:
        return pycountry.countries.lookup(label).alpha_3
    except LookupError:
        return None


def count(value: object) -> int | None:
    if re.fullmatch(r"[0-9]+", str(value)):
        return int(str(value))
    return None


def group_counts(entries: list[dict]) -> dict[str, int] | None:
    result = {}
    for item in entries:
        group_id = item.get("groupId")
        value = count(item.get("value"))
        if not group_id or group_id in result or value is None:
            return None
        result[group_id] = value
    return result


def reconciled_groups(values: dict[str, int], denominator: dict[str, int], total: int) -> int | None:
    """Accept arm sums or an aggregate column that agrees with the arm sums."""
    if values.keys() != denominator.keys() or any(values[key] > denominator[key] for key in values):
        return None
    if sum(denominator.values()) == total:
        return sum(values.values())
    aggregate = [key for key in denominator if denominator[key] == total]
    if len(aggregate) == 1 and sum(denominator.values()) == 2 * total:
        last = aggregate[0]
        if sum(values.values()) == 2 * values[last]:
            return values[last]
    return None


def participant_denoms(raw: list[dict] | dict) -> dict[str, int] | None:
    entries = [raw] if isinstance(raw, dict) else raw
    matches = [entry for entry in entries if str(entry.get("units", "")).casefold() == "participants"]
    return group_counts(matches[0].get("counts", [])) if len(matches) == 1 else None


def observed_countries(baseline: dict, total: int) -> tuple[str, dict[str, int]]:
    # A free-text heading might mention a reported region. Treat near matches as
    # unsupported results, so they cannot be silently overwritten by the model.
    measures = [
        item for item in baseline.get("measures", [])
        if "region of enrollment" in str(item.get("title", "")).casefold().replace("enrolment", "enrollment")
    ]
    if not measures:
        return "No country results", {}
    if len(measures) != 1:
        return "Ambiguous country table", {}
    measure = measures[0]
    if (
        measure.get("paramType") not in {"NUMBER", "COUNT_OF_PARTICIPANTS"}
        or str(measure.get("unitOfMeasure", "")).strip().casefold() not in {"participants", "participant"}
        or measure.get("populationDescription")
    ):
        return "Different or ambiguous analysis population", {}
    denominator = participant_denoms(baseline.get("denoms") or [])
    if not denominator:
        return "Missing or invalid group denominators", {}
    if measure.get("denoms") and participant_denoms(measure["denoms"]) != denominator:
        return "Different or ambiguous analysis population", {}
    result = {}
    by_group = Counter()
    for row in measure.get("classes", []):
        categories = row.get("categories", [])
        if len(categories) != 1:
            return "Ambiguous country table", {}
        iso = country_code(str(row.get("title") or categories[0].get("title") or ""))
        if not iso or iso in result:
            return "Ambiguous or non-country geography", {}
        values = group_counts(categories[0].get("measurements", []))
        value = reconciled_groups(values, denominator, total) if values is not None else None
        if value is None:
            return "Invalid or unreconciled country counts", {}
        result[iso] = value
        by_group.update(values)
    if sum(result.values()) != total or dict(by_group) != denominator:
        return "Invalid or unreconciled country counts", {}
    return "Reported and reconciled", result


def audit_record(study: dict, year: int) -> dict:
    protocol = study["protocolSection"]
    status = protocol.get("statusModule", {})
    design = protocol.get("designModule", {})
    enrolment = design.get("enrollmentInfo", {})
    actual = count(enrolment.get("count")) if enrolment.get("type") == "ACTUAL" else None
    locations = protocol.get("contactsLocationsModule", {}).get("locations", [])
    labels = [str(location.get("country") or "") for location in locations]
    mapped = [country_code(label) for label in labels]
    sites = dict(Counter(code for code in mapped if code))
    removed = study.get("derivedSection", {}).get("miscInfoModule", {}).get("removedCountries", [])
    removed_codes = sorted({country_code(str(label)) or "unknown" for label in removed})
    baseline = study.get("resultsSection", {}).get("baselineCharacteristicsModule", {})
    completion = status.get("completionDateStruct", {})
    reason, observed = "No positive actual study total", {}
    if actual:
        reason, observed = observed_countries(baseline, actual)
    return {
        "nct_id": protocol["identificationModule"]["nctId"],
        "year": year,
        "phase": standardize_phase_v2(design.get("phases")),
        "interventional": design.get("studyType") == "INTERVENTIONAL",
        "status": status.get("overallStatus"),
        "completion": completion.get("date") if completion.get("type") == "ACTUAL" else None,
        "results_posted": status.get("resultsFirstPostDateStruct", {}).get("date"),
        "actual": actual,
        "sites": sites,
        "removed_countries": removed_codes,
        "unmapped_locations": len(mapped) - sum(sites.values()),
        "unmapped_labels": sorted({label for label, iso in zip(labels, mapped) if not iso}),
        "observed": observed,
        "audit": reason,
        "registered_conditions": protocol.get("conditionsModule", {}).get("conditions", []),
        "condition_mesh": {
            entry["id"]: entry["term"]
            for entry in study.get("derivedSection", {}).get("conditionBrowseModule", {}).get("meshes", [])
            if entry.get("id") and entry.get("term")
        },
    }


def cohort_for(cause_code: str) -> dict[str, int]:
    frame = pd.read_parquet(
        OUT_FACILITIES, columns=["nct_id", "year"],
        filters=[("cause_code", "==", cause_code), ("study_type", "==", "INTERVENTIONAL")],
    ).drop_duplicates()
    if frame.empty or frame["nct_id"].duplicated().any():
        raise ValueError(f"No unambiguous Atlas study cohort for {cause_code}.")
    return dict(zip(frame["nct_id"], frame["year"].astype(int)))


def fetch_snapshot(cause_code: str) -> dict:
    cohort = cohort_for(cause_code)
    ids = sorted(cohort)
    version = get_api_version()
    records = {}
    unrequested = set()
    with session_with_retries(total=3) as session:
        for offset in range(0, len(ids), BATCH_SIZE):
            batch = ids[offset:offset + BATCH_SIZE]
            params = {"filter.ids": ",".join(batch), "fields": FIELDS, "pageSize": len(batch), "format": "json"}
            page_tokens = set()
            while True:
                response = session.get(BASE_CT_V2 + "studies", params=params, timeout=(15, 90))
                response.raise_for_status()
                page = response.json()
                for study in page.get("studies", []):
                    nct_id = study["protocolSection"]["identificationModule"]["nctId"]
                    if nct_id not in batch:
                        # The registry can resolve a requested alias to another
                        # primary ID. Keep the requested ID visible as missing.
                        unrequested.add(nct_id)
                        continue
                    record = audit_record(study, cohort[nct_id])
                    if nct_id in records and records[nct_id] != record:
                        raise ValueError(f"Inconsistent registry responses for {nct_id}")
                    records[nct_id] = record
                token = page.get("nextPageToken")
                if not token:
                    break
                if token in page_tokens:
                    raise ValueError("ClinicalTrials.gov repeated a page token.")
                page_tokens.add(token)
                params["pageToken"] = token
            if offset % (BATCH_SIZE * 10) == 0 or offset + BATCH_SIZE >= len(ids):
                print(f"{cause_code}: checked {min(offset + BATCH_SIZE, len(ids)):,}/{len(ids):,} studies", flush=True)
    missing = [dict(nct_id=nct_id, year=cohort[nct_id]) for nct_id in ids if nct_id not in records]
    if version != get_api_version():
        raise RuntimeError("ClinicalTrials.gov changed its dataset during the download. Run the refresh again.")
    return {
        "cause": cause_code,
        "source": BASE_CT_V2,
        "source_timestamp": version.get("dataTimestamp"),
        "fetched_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "missing_from_api": missing,
        "unrequested_api_ids": sorted(unrequested),
        "records": list(records.values()),
    }


def snapshot_path(cause_code: str) -> Path:
    if cause_code not in DISEASE_PATTERNS:
        raise ValueError("Unknown Atlas disease code")
    return SNAPSHOT_DIR / f"{cause_code}.json.gz"


def read_snapshot(cause_code: str) -> dict:
    with gzip.open(snapshot_path(cause_code), "rt", encoding="utf-8") as stream:
        return json.load(stream)


def publish_snapshot(snapshot: dict) -> Path:
    destination = snapshot_path(snapshot["cause"])
    destination.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=destination.parent, delete=False) as temporary:
        path = Path(temporary.name)
    try:
        with gzip.open(path, "wt", encoding="utf-8") as stream:
            json.dump(snapshot, stream, separators=(",", ":"), sort_keys=True)
        path.replace(destination)
    finally:
        path.unlink(missing_ok=True)
    return destination


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cause", required=True, nargs="+", choices=["all", *sorted(DISEASE_PATTERNS)])
    parser.add_argument("--workers", type=int, choices=range(1, 5), default=1)
    args = parser.parse_args()
    causes = list(DISEASE_PATTERNS) if "all" in args.cause else list(dict.fromkeys(args.cause))
    failures = {}
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        pending = {executor.submit(fetch_snapshot, cause): cause for cause in causes}
        for task in as_completed(pending):
            cause = pending[task]
            try:
                snapshot = task.result()
                publish_snapshot(snapshot)
            except (OSError, RuntimeError, ValueError) as exc:
                failures[cause] = exc
                print(f"{cause}: refresh failed: {exc}", flush=True)
                continue
            counts = dict(Counter(row["audit"] for row in snapshot["records"]))
            print(f"{cause}: published {counts}, unavailable={len(snapshot['missing_from_api'])}", flush=True)
    if failures:
        raise SystemExit(f"No snapshot published for: {', '.join(sorted(failures))}")


if __name__ == "__main__":
    main()
