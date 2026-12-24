"""Scientific and data-contract validation for planning snapshots.

Run ``python -m py.validation`` after every data rebuild. A passing report means
the implemented analytical contract is internally consistent. It does not turn
registry activity into participant-level evidence or replace protocol-specific
country feasibility review.
"""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from .causal_design import causal_designs
from .global_health_sources import DISEASE_PATTERNS, GHE_CAUSES
from .disease_validation import rules_sha256
from .registries import ICTRP_PATH, describe_missing, large_countries_without_trials, load_trial_activity


ROOT = Path(__file__).resolve().parents[1]
CT_PATH = ROOT / "data" / "clean" / "ctgov_sites.parquet"
FACILITY_PATH = ROOT / "data" / "clean" / "ctgov_facilities.parquet"
WHO_PATH = ROOT / "data" / "clean" / "who_daly_selected.parquet"
GOLD_PATH = ROOT / "data" / "gold" / "country_interval_disease.parquet"
CFG_PATH = ROOT / "config" / "sources.yaml"
ICTRP_OVERLAP_PATH = ROOT / "data" / "clean" / "ictrp_overlap.json"
ICTRP_MAX_DUPLICATE_RATE = 0.05
DISEASE_REVIEW_SUMMARY_PATH = ROOT / "data" / "validation" / "disease_matching" / "metrics_summary.json"
CONSTRUCT_HOLDS = {
    "HHD": "Recorded trial conditions do not cover enough of the WHO hypertensive heart disease construct.",
    "RTI": "Road traffic mechanisms are rarely recorded in trauma trial conditions.",
}
AUDIT_HOLDS = {
    "ANXIETY": "The historical registry extract includes symptom-only studies.",
    "CONGENITAL": "The historical extract misses many qualifying congenital conditions.",
    "LRI": "The historical extract misses qualifying infections and needs a reviewed rebuild.",
}
EXPLORATORY_COHORTS = {
    "CERVIX_CA": "coverage of prevention and prekancerous conditions",
    "COPD": "coverage of chronic bronchitis headings",
    "DEPRESSION": "symptom terms versus diagnosed disorders",
    "DIARR": "confusion with irritable bowel syndrome",
    "LIVER_CA": "primary tumours versus metastases and inverted headings",
    "MENING": "cause attribution of secondary meningitis",
    "NEON": "healthy newborn populations versus neonatal conditions",
}


def _scored_review() -> tuple[dict, Path | None]:
    archived = DISEASE_REVIEW_SUMMARY_PATH
    follow_up = archived.parent / "next_review" / archived.name
    for path in (follow_up, archived):
        try:
            summary = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        if isinstance(summary, dict) and (path == archived or summary.get("rules_sha256") == rules_sha256()):
            return summary, path
    return {}, None


def _review_summary() -> dict:
    return _scored_review()[0]


def disease_review_metrics(cause: str) -> tuple[dict, bool]:
    summary, path = _scored_review()
    if path is None:
        return {}, False
    try:
        metrics = pd.read_csv(path.with_name("metrics.csv"))
    except (OSError, pd.errors.ParserError, pd.errors.EmptyDataError):
        return {}, False
    rows = metrics.loc[metrics["cause_code"].eq(cause)]
    if len(rows) != 1:
        return {}, False
    return rows.iloc[0].to_dict(), summary.get("rules_sha256") == rules_sha256()


def disease_interpretability(cause: str, snapshot_current: bool = False) -> tuple[str, str]:
    if cause in CONSTRUCT_HOLDS:
        return "not interpretable", CONSTRUCT_HOLDS[cause]
    summary = _review_summary()
    current = summary.get("rules_sha256") == rules_sha256()
    approved = yaml.safe_load(CFG_PATH.read_text(encoding="utf-8"))["disease_matching_review"]["independently_verified"]
    state = summary.get("disease_states", {}).get(cause) if current and approved else None
    if state == "passed" and snapshot_current:
        return "validated", "The current classifier and registry cohort pass the disease review thresholds."
    if state == "not interpretable":
        return state, "The lower precision or recall bound falls below the release threshold."
    if cause in AUDIT_HOLDS:
        return "not interpretable", AUDIT_HOLDS[cause]
    if cause in EXPLORATORY_COHORTS:
        return "exploratory", f"The audit found limitations in {EXPLORATORY_COHORTS[cause]}."
    if summary.get("disease_states", {}).get(cause) and not current:
        return "provisional", "Review results are available for the previous matcher. Independent validation of the revised matcher is pending."
    return "provisional", "The current matcher requires independent validation and a matched registry cohort."


@dataclass(frozen=True)
class ValidationReport:
    checks: pd.DataFrame

    @property
    def analytical_ready(self) -> bool:
        return not (self.checks["status"] == "FAIL").any()

    def to_dict(self) -> dict:
        return {
            "analytical_ready": self.analytical_ready,
            "checks": self.checks.to_dict("records"),
        }


def validate_snapshots() -> ValidationReport:
    rows: list[dict[str, str]] = []

    def add(name: str, passed: bool, detail: str, warning: bool = False) -> None:
        rows.append({"check": name, "status": "PASS" if passed else ("WARN" if warning else "FAIL"),
                     "detail": detail})

    required = [CT_PATH, FACILITY_PATH, WHO_PATH, GOLD_PATH]
    missing = [str(path.relative_to(ROOT)) for path in required if not path.exists()]
    add("Required snapshots", not missing, "All required snapshots exist" if not missing else f"Missing: {', '.join(missing)}")
    if missing:
        return ValidationReport(pd.DataFrame(rows))

    ct = load_trial_activity(CT_PATH, ICTRP_PATH)
    has_type = "study_type" in ct
    types = set(ct["study_type"].dropna().astype(str).str.upper()) if has_type else set()
    add("Interventional-only numerator", has_type and types == {"INTERVENTIONAL"},
        f"Observed study types: {sorted(types) if has_type else 'column missing'}")
    expected_causes = set(DISEASE_PATTERNS)
    trial_causes = set(ct["cause_code"].astype(str))
    add("Trial disease coverage", trial_causes == expected_causes,
        f"Expected {len(expected_causes)} diseases; found {len(trial_causes)}")
    add("Non-negative trial activity", bool((pd.to_numeric(ct["trial_sites"], errors="coerce") >= 0).all()),
        f"Rows: {len(ct):,}")
    trial_key = ["registry", "country_iso3", "year", "cause_code", "phase", "study_type"] if has_type else []
    add("Unique trial aggregates", bool(trial_key) and not ct.duplicated(trial_key).any(),
        "One row per registry-country-year-disease-phase-study type")

    facilities = pd.read_parquet(FACILITY_PATH, columns=["nct_id", "cause_code", "facility_key", "study_type"])
    facility_types = set(facilities["study_type"].dropna().astype(str).str.upper())
    add("Interventional-only capacity layer", facility_types == {"INTERVENTIONAL"},
        f"Observed facility study types: {sorted(facility_types)}")
    add("Unique facility records", not facilities.duplicated(["nct_id", "cause_code", "facility_key"]).any(),
        f"Facility rows: {len(facilities):,}")

    who = pd.read_parquet(WHO_PATH)
    expected_codes = {cause: "+".join(str(code) for code in codes) for cause, (codes, _) in GHE_CAUSES.items()}
    observed_codes = who.groupby("cause_code")["ghe_cause_code"].agg(lambda value: set(value.astype(str)))
    code_ok = all(observed_codes.get(cause, set()) == {code} for cause, code in expected_codes.items())
    add("WHO cause-code contract", code_ok, f"Verified {len(expected_codes)} disease mappings")
    missing_large = large_countries_without_trials(ct, who)
    registries = ", ".join(sorted(ct["registry"].unique()))
    add("Large-country trial coverage", missing_large.empty,
        f"Every populous country has trial activity ({registries})" if missing_large.empty else
        f"Zero trials across all diseases and years: {describe_missing(missing_large)}. "
        "Check the country crosswalk in py/geography.py and the registries covering these countries.")
    if ICTRP_PATH.exists():
        try:
            overlap = json.loads(ICTRP_OVERLAP_PATH.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            overlap = {}
        upper = (overlap.get("rate_interval") or [None, None])[1]
        overlap_ok = bool(overlap.get("assessed") and overlap.get("calibrated")
                          and upper is not None and upper <= ICTRP_MAX_DUPLICATE_RATE)
        if not overlap.get("assessed"):
            detail = "Unlinked duplicates with ClinicalTrials.gov were not assessed; rerun python -m py.ictrp"
        elif not overlap.get("calibrated"):
            detail = (f"{overlap.get('flagged', 0)} ICTRP trials resemble ClinicalTrials.gov records, but too few "
                      "registry-linked pairs exist to measure matcher recall")
        else:
            detail = (f"Estimated {overlap['rate']:.1%} of {overlap['trials_assessed']:,} ICTRP trials duplicate "
                      f"ClinicalTrials.gov records (95% interval {overlap['rate_interval'][0]:.1%} to {upper:.1%}); "
                      f"review data/clean/ictrp_overlap_review.csv")
        add("ICTRP overlap with ClinicalTrials.gov", overlap_ok, detail, warning=True)
    else:
        registers = yaml.safe_load(CFG_PATH.read_text(encoding="utf-8")).get("ictrp", {}).get("source_registers") or {}
        add("National registries imported", not registers,
            f"No WHO ICTRP export for {', '.join(registers)}; trial counts for {', '.join(registers.values())} "
            "come from ClinicalTrials.gov only and understate activity there. See README, WHO ICTRP.", warning=True)
    gap_path = ROOT / "data" / "clean" / "registry_gap.json"
    try:
        gap = json.loads(gap_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        gap = {}
    evidence = gap.get("evidence", {})
    uncited = sorted(key for key, item in evidence.items() if not item.get("source"))
    unsourced = sorted(key for key, item in evidence.items() if item.get("source") and item.get("unsourced"))
    current = bool(gap) and gap_path.stat().st_mtime >= GOLD_PATH.stat().st_mtime
    if not gap:
        detail = "No estimate of trials in other registries; run python -m py.registry_gap"
    elif not current:
        detail = "The estimate of trials in other registries predates the gold layer; rerun python -m py.registry_gap"
    else:
        overall = gap["by_cause"]["ALL"]
        detail = (f"About {overall['missing'][1]:,.0f} trials (90% range {overall['missing'][0]:,.0f} to "
                  f"{overall['missing'][2]:,.0f}) are estimated to be registered outside ClinicalTrials.gov"
                  + (f"; no published source for: {', '.join(uncited)}" if uncited else "")
                  + (f"; figures still uncited for: {', '.join(unsourced)}" if unsourced else "")
                  + (" (py/registry_gap.py, EVIDENCE)" if uncited or unsourced else ""))
    add("Trials in other registries", current and not uncited and not unsourced, detail, warning=True)
    ratio = gap.get("year_ratio")
    diagnostics = (ratio or {}).get("diagnostics", {})
    converged = bool(ratio) and diagnostics.get("max_rhat", 9) <= 1.01 and diagnostics.get("divergences", 1) == 0
    add("Yearly ratio of trials in other registries", converged,
        (f"Estimated by MCMC for each WHO region, {ratio['years'][0]} to {ratio['years'][1]}, from WHO counts "
         f"{ratio['years_observed'][0]} to {ratio['years_observed'][1]} read from the Observatory chart; "
         f"largest R-hat {diagnostics.get('max_rhat')}, smallest bulk ESS {diagnostics.get('min_ess_bulk')}, "
         f"{diagnostics.get('divergences')} divergences") if ratio else
        "Not estimated: years outside the measured window assume its ratio, which the registry data contradicts. "
        "Add data/reference/who_observatory_trials_by_region_year.csv and rerun python -m py.registry_gap",
        warning=True)
    dalys = pd.to_numeric(who["dalys"], errors="coerce")
    add("Finite non-negative burden", bool(np.isfinite(dalys).all() and (dalys >= 0).all()),
        f"{who['country_iso3'].nunique()} countries; {who['year'].nunique()} estimate years")

    gold = pd.read_parquet(GOLD_PATH)
    gold_key = ["country_iso3", "interval_start", "cause_code"]
    add("Unique gold cohorts", not gold.duplicated(gold_key).any(),
        "One row per country-interval-disease")
    placements = gold.get("study_country_placements")
    add("Explicit gold placement counts",
        placements is not None and placements.notna().all()
        and placements.eq(gold["trial_sites"]).all(),
        "The canonical count is populated and agrees with the legacy alias")
    displayed = gold.get("equity_ratio_display")
    add("Small-denominator display protection", displayed is not None
        and gold.loc[gold["expected_placements"].lt(5), "equity_ratio_display"].isna().all(),
        "Unstable country ratios are withheld below five expected placements")
    expected_names = {cause: definition[0] for cause, definition in DISEASE_PATTERNS.items()}
    observed_names = gold.groupby("cause_code")["cause_name"].agg(lambda value: set(value.astype(str)))
    names_ok = all(observed_names.get(cause, set()) == {name} for cause, name in expected_names.items())
    add("Canonical disease labels", names_ok,
        "Display labels are metadata keyed by stable disease code")
    grouped = gold.groupby(["interval_start", "cause_code"])[["trial_share", "burden_share"]].sum()
    trial_sum_ok = np.isclose(grouped["trial_share"], 1, atol=1e-9) | np.isclose(grouped["trial_share"], 0, atol=1e-9)
    burden_sum_ok = np.isclose(grouped["burden_share"], 1, atol=1e-9)
    add("Probability-simplex shares", bool(trial_sum_ok.all() and burden_sum_ok.all()),
        f"Checked {len(grouped)} interval-disease cohorts")
    outside = gold["burden_dalys"].fillna(0).le(0)
    add("Burden-cohort denominator", bool(np.isclose(gold.loc[outside, "trial_share"], 0).all()),
        "Countries without measured burden contribute zero trial share")
    gold_types = set(gold.get("study_type", pd.Series(dtype=str)).dropna().astype(str).str.upper())
    add("Gold provenance", gold_types == {"INTERVENTIONAL"}, f"Gold study types: {sorted(gold_types)}")

    cfg = yaml.safe_load(CFG_PATH.read_text(encoding="utf-8"))
    planner_cfg = cfg.get("planner", {})
    cost_keys = ("study_startup_cost", "new_site_cost", "budget")
    bad_costs = [key for key in cost_keys
                 if not isinstance(planner_cfg.get(key), (int, float)) or not planner_cfg.get(key) > 0]
    add("Planner cost inputs", not bad_costs,
        "Default costs are editable starting values; each user enters protocol-specific figures in the dashboard"
        if not bad_costs else f"Missing or non-positive default costs: {', '.join(bad_costs)}")
    review_cfg = cfg.get("disease_matching_review", {})
    review_verified = bool(review_cfg.get("independently_verified", False))
    review_summary = _review_summary()
    current_rules = review_summary.get("rules_sha256") == rules_sha256()
    review_ok = bool(
        review_verified
        and review_summary.get("validation_complete")
        and review_summary.get("diseases_with_precision_and_recall") == len(DISEASE_PATTERNS)
        and all(review_summary.get("disease_states", {}).get(cause) == "passed" for cause in DISEASE_PATTERNS)
        and current_rules
    )
    if review_ok:
        review_detail = (
            f"Independent blinded review covers {len(DISEASE_PATTERNS)} diseases; "
            f"reviewers: {', '.join(review_summary.get('reviewers', []))}"
        )
    elif not review_summary:
        review_detail = "No scored blinded review is present; run python -m py.disease_validation --help"
    elif not current_rules:
        review_detail = (f"The earlier matcher has scored results for "
                         f"{review_summary.get('diseases_with_precision_and_recall', 0)} diseases. "
                         "The revised matcher requires independent validation.")
    elif not review_summary.get("review_complete"):
        review_detail = "The blinded review is incomplete; see docs/disease-matching-validation.md"
    elif not review_verified:
        review_detail = "A review report exists but independent verification is not approved in config/sources.yaml"
    else:
        review_detail = "Some diseases fall below the precision or recall threshold; see the per-disease checks"
    add("External disease-classifier validation", review_ok, review_detail, warning=True)
    for cause in sorted(expected_causes):
        decision, evidence = disease_interpretability(cause)
        if decision == "not interpretable":
            add(f"Equity interpretability ({cause})", False, evidence, warning=True)
    add("Candidate-site feasibility", False,
        "Registry location history is an activity proxy, not evidence of activation, enrolment or spare capacity",
        warning=True)

    causal = causal_designs()
    expected_questions = {"reminder", "multimedia", "trial", "site", "representation"}
    causal_ok = set(causal) == expected_questions and all(
        set(design.exact_match) <= set(design.confounders)
        and not (set(design.post_exposure) & set(design.confounders))
        and design.outcome_cutoff_column not in design.confounders
        for design in causal.values()
    )
    add("Causal identification contract", causal_ok,
        "Five decisions define two exposure groups, time zero, pre-exposure confounders and an outcome cutoff")

    return ValidationReport(pd.DataFrame(rows))


def main() -> None:
    report = validate_snapshots()
    print(json.dumps(report.to_dict(), indent=2))
    if not report.analytical_ready:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
