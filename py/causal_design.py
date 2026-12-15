"""Target-trial specifications and gates for comparable causal cohorts."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import yaml


ROOT = Path(__file__).resolve().parents[1]
DESIGN_PATH = ROOT / "config" / "causal_design.yaml"
BASE_COLUMNS = {
    "unit_id", "exposure", "exposure_assigned_on", "confounders_measured_on",
    "time_zero", "outcome", "outcome_measured_on",
}


@dataclass(frozen=True)
class CausalDesign:
    key: str
    assignment: str
    unit: str
    exposure_values: tuple[str, str]
    comparison: str
    time_zero: str
    outcome: str
    outcome_cutoff_column: str
    confounders: tuple[str, ...]
    exact_match: tuple[str, ...]
    post_exposure: tuple[str, ...]
    minimum_per_group: int
    site_types: tuple[tuple[str, str], ...] = ()


@lru_cache(maxsize=2)
def _load_designs(_stamp: int) -> dict[str, CausalDesign]:
    raw = yaml.safe_load(DESIGN_PATH.read_text(encoding="utf-8"))
    designs = {}
    for key, item in raw.items():
        exposures = tuple(item["exposure_values"])
        if len(exposures) != 2 or len(set(exposures)) != 2:
            raise ValueError(f"{key} must define two distinct exposure values")
        confounders = tuple(item["confounders"])
        exact = tuple(item["exact_match"])
        if not set(exact) <= set(confounders):
            raise ValueError(f"{key} exact-match fields must be pre-exposure confounders")
        site_types = tuple(item.get("site_types", {}).items())
        if site_types and "site_type" not in exact:
            raise ValueError(f"{key} must match on site_type when site types are defined")
        designs[key] = CausalDesign(
            key=key,
            assignment=item["assignment"],
            unit=item["unit"],
            exposure_values=exposures,
            comparison=item["comparison"],
            time_zero=item["time_zero"],
            outcome=item["outcome"],
            outcome_cutoff_column=item["outcome_cutoff_column"],
            confounders=confounders,
            exact_match=exact,
            post_exposure=tuple(item["post_exposure"]),
            minimum_per_group=int(item["minimum_per_group"]),
            site_types=site_types,
        )
    return designs


def causal_designs() -> dict[str, CausalDesign]:
    return _load_designs(DESIGN_PATH.stat().st_mtime_ns)


def _balance(values: pd.DataFrame, exposure: str, groups: tuple[str, str]) -> float:
    """Absolute SMD for numeric values or total-variation distance otherwise."""
    left = values.loc[values[exposure] == groups[0], "value"]
    right = values.loc[values[exposure] == groups[1], "value"]
    numeric_left = pd.to_numeric(left, errors="coerce")
    numeric_right = pd.to_numeric(right, errors="coerce")
    if numeric_left.notna().all() and numeric_right.notna().all():
        variance = (numeric_left.var(ddof=1) + numeric_right.var(ddof=1)) / 2
        difference = abs(numeric_left.mean() - numeric_right.mean())
        return float(difference / np.sqrt(variance)) if variance > 0 else float(difference > 0)
    levels = sorted(set(left.astype(str)) | set(right.astype(str)))
    p = left.astype(str).value_counts(normalize=True).reindex(levels, fill_value=0)
    q = right.astype(str).value_counts(normalize=True).reindex(levels, fill_value=0)
    return float(0.5 * np.abs(p - q).sum())


def comparable_cohort(records: pd.DataFrame, design: CausalDesign) -> tuple[pd.DataFrame, dict]:
    """Apply temporal, outcome-window and exact-confounder comparability gates."""
    required = BASE_COLUMNS | set(design.confounders) | {design.outcome_cutoff_column}
    missing_columns = required - set(records.columns)
    if missing_columns:
        raise ValueError(f"Missing causal fields: {', '.join(sorted(missing_columns))}")
    forbidden = set(design.post_exposure) & set(design.confounders)
    if forbidden:
        raise ValueError(f"Post-exposure variables cannot be confounders: {', '.join(sorted(forbidden))}")

    frame = records.copy()
    reason = pd.Series("", index=frame.index, dtype="string")
    missing = frame[list(required)].isna().any(axis=1)
    reason.loc[missing] = "missing_required_value"
    if design.site_types:
        valid_site_type = frame["site_type"].isin(dict(design.site_types))
        reason.loc[reason.eq("") & ~valid_site_type] = "unclassified_site_type"
    invalid_exposure = ~frame["exposure"].isin(design.exposure_values)
    reason.loc[reason.eq("") & invalid_exposure] = "invalid_exposure"

    time_zero = pd.to_datetime(frame["time_zero"], errors="coerce")
    assigned = pd.to_datetime(frame["exposure_assigned_on"], errors="coerce")
    baseline = pd.to_datetime(frame["confounders_measured_on"], errors="coerce")
    measured = pd.to_datetime(frame["outcome_measured_on"], errors="coerce")
    cutoff = pd.to_datetime(frame[design.outcome_cutoff_column], errors="coerce")
    invalid_dates = (
        time_zero.isna() | assigned.isna() | baseline.isna() | measured.isna() | cutoff.isna()
        | assigned.ne(time_zero) | baseline.gt(time_zero) | cutoff.lt(time_zero)
    )
    reason.loc[reason.eq("") & invalid_dates] = "invalid_timing"
    wrong_window = measured.ne(cutoff)
    reason.loc[reason.eq("") & ~invalid_dates & wrong_window] = "outcome_not_at_prespecified_cutoff"

    candidate = frame.loc[reason.eq("")].copy()
    if design.exact_match:
        follow_up = (cutoff - time_zero).dt.days.loc[candidate.index]
        comparable_period = follow_up.groupby(
            [candidate[name] for name in design.exact_match], dropna=False,
        ).transform("nunique").eq(1)
        reason.loc[candidate.index[~comparable_period]] = "different_followup_within_stratum"
        candidate = candidate.loc[comparable_period]
        support = candidate.groupby(list(design.exact_match), dropna=False)["exposure"].transform("nunique")
        unmatched = support.ne(2)
        reason.loc[candidate.index[unmatched]] = "no_comparable_exposure_in_stratum"
        candidate = candidate.loc[~unmatched]

    counts = candidate["exposure"].value_counts().reindex(design.exposure_values, fill_value=0)
    remaining = [name for name in design.confounders if name not in design.exact_match]
    balance = {}
    for name in remaining:
        values = candidate[["exposure", name]].rename(columns={name: "value"})
        balance[name] = _balance(values, "exposure", design.exposure_values) if not values.empty else None
    max_imbalance = max((value for value in balance.values() if value is not None), default=0.0)
    enough = bool((counts >= design.minimum_per_group).all())
    ready = enough and max_imbalance <= 0.10
    exclusions = Counter(reason.loc[reason.ne("")])
    report = {
        "design": design.key,
        "input_records": int(len(frame)),
        "eligible_records": int(len(candidate)),
        "group_counts": {key: int(value) for key, value in counts.items()},
        "matched_strata": int(candidate.groupby(list(design.exact_match), dropna=False).ngroups) if design.exact_match and not candidate.empty else 0,
        "exclusions": dict(sorted(exclusions.items())),
        "balance": balance,
        "maximum_imbalance": max_imbalance,
        "minimum_per_group": design.minimum_per_group,
        "causal_estimation_ready": ready,
        "status": "Comparable cohort established" if ready else "Causal estimate withheld",
    }
    return candidate.reset_index(drop=True), report
