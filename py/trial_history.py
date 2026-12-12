"""Recover original trial plans and dated changes from versioned registry tables.

The official ClinicalTrials.gov v2 API exposes the current record only.  This
module intentionally consumes explicit versioned ``core`` and ``locations``
tables, so current values can never be mistaken for original plans.
"""

from __future__ import annotations

import argparse
from datetime import date
import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
OUT_SUMMARY = ROOT / "data" / "validation" / "trial_history_summary.parquet"
OUT_CHANGES = ROOT / "data" / "validation" / "trial_protocol_changes.parquet"
OUT_AUDIT = ROOT / "data" / "validation" / "trial_history_audit.json"

CORE_REQUIRED = {
    "nct_id", "nct_version", "last_update_post_date", "enrollment_count", "enrollment_type",
}
CHANGE_FIELDS = (
    "enrollment_count", "enrollment_type", "overall_status", "start_date",
    "primary_completion_date", "completion_date", "allocation", "intervention_model",
    "primary_purpose", "masking", "minimum_age", "maximum_age", "sex",
)


def _validate(frame: pd.DataFrame, required: set[str], label: str) -> None:
    missing = required - set(frame.columns)
    if missing:
        raise ValueError(f"{label} is missing required columns: {', '.join(sorted(missing))}")
    if frame.duplicated(["nct_id", "nct_version"]).any() and label == "core":
        raise ValueError("core has duplicate trial-version keys")


def _public_core(core: pd.DataFrame, cohort_ids: set[str] | None) -> pd.DataFrame:
    _validate(core, CORE_REQUIRED, "core")
    public = core.loc[core["last_update_post_date"].notna()].copy()
    if "is_obsolete" in public:
        public = public.loc[~public["is_obsolete"].fillna(False)]
    if cohort_ids is not None:
        public = public.loc[public["nct_id"].isin(cohort_ids)]
    public["nct_version"] = pd.to_numeric(public["nct_version"], errors="raise").astype("int64")
    return public.sort_values(["nct_id", "nct_version"], kind="stable")


def _facility_counts(locations: pd.DataFrame, keys: pd.DataFrame) -> pd.DataFrame:
    required = {"nct_id", "nct_version"}
    _validate(locations, required, "locations")
    locations = locations.merge(keys, on=["nct_id", "nct_version"], how="inner")
    identity = next((name for name in ("ord", "location_ord", "facility_key") if name in locations), None)
    if identity:
        counts = locations.groupby(["nct_id", "nct_version"])[identity].nunique(dropna=False)
    else:
        candidates = [name for name in ("facility", "facility_name", "city", "state", "country", "zip") if name in locations]
        if not candidates:
            raise ValueError("locations needs ord, location_ord, facility_key, or location identity columns")
        counts = locations.drop_duplicates(["nct_id", "nct_version", *candidates]).groupby(["nct_id", "nct_version"]).size()
    return counts.rename("facility_count").reset_index()


def recover_history(
    core: pd.DataFrame,
    locations: pd.DataFrame,
    cohort_ids: set[str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return one original-plan row per trial and field-level dated changes."""
    public = _public_core(core, cohort_ids)
    counts = _facility_counts(locations, public[["nct_id", "nct_version"]])
    public = public.merge(counts, on=["nct_id", "nct_version"], how="left")
    public["facility_count"] = public["facility_count"].fillna(0).astype("int64")
    if public.empty:
        return pd.DataFrame(), pd.DataFrame()

    first = public.groupby("nct_id", sort=False).head(1).copy()
    first["original_enrollment_target"] = first["enrollment_count"].where(
        first["enrollment_type"].astype("string").str.upper().eq("ESTIMATED")
    )
    first["original_target_available"] = first["original_enrollment_target"].notna()
    summary_columns = [
        "nct_id", "nct_version", "last_update_post_date", "original_enrollment_target",
        "original_target_available", "enrollment_type", "facility_count",
    ]
    summary = first[summary_columns].rename(columns={
        "nct_version": "initial_public_version",
        "last_update_post_date": "initial_public_date",
        "enrollment_type": "initial_enrollment_type",
        "facility_count": "initial_facility_count",
    })

    available = [field for field in CHANGE_FIELDS if field in public.columns] + ["facility_count"]
    changes = []
    for nct_id, versions in public.groupby("nct_id", sort=False):
        previous = None
        for row in versions.to_dict("records"):
            if previous is not None:
                for field in available:
                    before, after = previous.get(field), row.get(field)
                    both_missing = pd.isna(before) and pd.isna(after)
                    if not both_missing and (pd.isna(before) != pd.isna(after) or before != after):
                        changes.append({
                            "nct_id": nct_id,
                            "nct_version": row["nct_version"],
                            "posted_date": row["last_update_post_date"],
                            "field": field,
                            "before": None if pd.isna(before) else str(before),
                            "after": None if pd.isna(after) else str(after),
                        })
            previous = row
    return summary.reset_index(drop=True), pd.DataFrame(changes)


def cohort_ids() -> set[str]:
    from .enrolment import read_snapshot
    from .global_health_sources import DISEASE_PATTERNS

    return {row["nct_id"] for cause in DISEASE_PATTERNS for row in read_snapshot(cause)["records"]}


def build_history(core_path: Path, locations_path: Path, source_name: str | None = None) -> dict:
    core = pd.read_parquet(core_path)
    locations = pd.read_parquet(locations_path)
    ids = cohort_ids()
    summary, changes = recover_history(core, locations, ids)
    OUT_SUMMARY.parent.mkdir(parents=True, exist_ok=True)
    summary.to_parquet(OUT_SUMMARY, index=False)
    changes.to_parquet(OUT_CHANGES, index=False)
    audit = {
        "created_on": date.today().isoformat(),
        "source": source_name or str(core_path),
        "cohort_trials": len(ids),
        "trials_with_public_history": int(summary["nct_id"].nunique()) if not summary.empty else 0,
        "original_targets_recovered": int(summary["original_target_available"].sum()) if not summary.empty else 0,
        "initial_facility_counts_recovered": int(len(summary)),
        "protocol_change_rows": int(len(changes)),
        "outputs": [OUT_SUMMARY.relative_to(ROOT).as_posix(), OUT_CHANGES.relative_to(ROOT).as_posix()],
        "notes": [
            "Original target means the earliest public ESTIMATED enrollment count.",
            "Facility count is the number of location entries in the earliest public version, including zero.",
            "Only publicly posted versions are used; failed-review versions are excluded.",
        ],
    }
    OUT_AUDIT.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    return audit


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--core", required=True, type=Path, help="Versioned core Parquet table")
    parser.add_argument("--locations", required=True, type=Path, help="Versioned locations Parquet table")
    parser.add_argument("--source-name", help="Pinned release/commit and provider for the audit record")
    args = parser.parse_args()
    print(json.dumps(build_history(args.core, args.locations, args.source_name), indent=2))


if __name__ == "__main__":
    main()
