from dataclasses import replace

import pandas as pd
import pytest

from py.causal_design import causal_designs, comparable_cohort


def _records():
    rows = []
    for exposure in ("full_initial_site_launch", "staged_initial_site_launch"):
        for number in range(3):
            rows.append({
                "unit_id": f"{exposure}-{number}", "exposure": exposure,
                "exposure_assigned_on": "2020-01-01", "confounders_measured_on": "2019-12-15",
                "time_zero": "2020-01-01", "outcome": number % 2,
                "outcome_measured_on": "2021-01-01", "original_recruitment_deadline": "2021-01-01",
                "disease": "stroke", "phase": "III", "intervention_type": "DRUG",
                "sponsor_class": "OTHER", "planned_enrolment_band": "500-999",
                "planned_initial_facility_band": "20-39", "recruitment_window_days": 366,
                "geographic_scope": "multinational",
                "eligibility_breadth": number, "anticipated_recruitment_rate": 2 + number,
                "start_year_band": "2020-2022",
            })
    return pd.DataFrame(rows)


def test_comparable_cohort_requires_both_groups_in_exact_strata_and_same_cutoff():
    design = replace(causal_designs()["trial"], minimum_per_group=2)
    records = _records()
    records.loc[len(records)] = {**records.iloc[0].to_dict(), "unit_id": "unmatched", "phase": "II"}
    records.loc[len(records)] = {
        **records.iloc[0].to_dict(), "unit_id": "late", "outcome_measured_on": "2021-02-01",
    }
    cohort, report = comparable_cohort(records, design)
    assert len(cohort) == 6
    assert report["group_counts"] == {
        "full_initial_site_launch": 3, "staged_initial_site_launch": 3,
    }
    assert report["exclusions"] == {
        "no_comparable_exposure_in_stratum": 1,
        "outcome_not_at_prespecified_cutoff": 1,
    }
    assert report["causal_estimation_ready"]


def test_post_baseline_confounders_and_different_followup_are_excluded():
    design = replace(causal_designs()["trial"], minimum_per_group=2)
    records = _records()
    records.loc[0, "confounders_measured_on"] = "2020-01-02"
    records.loc[1, "outcome_measured_on"] = "2020-12-31"
    records.loc[1, "original_recruitment_deadline"] = "2020-12-31"
    cohort, report = comparable_cohort(records, design)
    assert cohort.empty
    assert report["exclusions"] == {
        "different_followup_within_stratum": 5,
        "invalid_timing": 1,
    }
    assert not report["causal_estimation_ready"]


def test_missing_fields_and_post_exposure_adjustment_are_rejected():
    design = causal_designs()["trial"]
    with pytest.raises(ValueError, match="Missing causal fields"):
        comparable_cohort(pd.DataFrame({"unit_id": ["one"]}), design)
    invalid = replace(design, confounders=(*design.confounders, "sites_added_later"))
    records = _records().assign(sites_added_later=0)
    with pytest.raises(ValueError, match="Post-exposure variables"):
        comparable_cohort(records, invalid)


def test_every_dashboard_question_has_a_complete_causal_specification():
    designs = causal_designs()
    assert set(designs) == {"reminder", "multimedia", "trial", "site", "representation"}
    assert all(design.exact_match for design in designs.values())
    assert all(design.outcome_cutoff_column not in design.confounders for design in designs.values())


def test_activation_comparison_matches_verified_site_type_and_retains_zero_enrolment():
    design = replace(causal_designs()["site"], minimum_per_group=1)
    early, later = design.exposure_values
    records = pd.DataFrame([
        {
            "unit_id": str(i), "exposure": exposure, "site_type": site_type, "outcome": outcome,
            "time_zero": "2025-01-01", "exposure_assigned_on": "2025-01-01",
            "confounders_measured_on": "2024-12-30", "outcome_measured_on": "2025-04-01",
            "common_site_followup_date": "2025-04-01", "source_trial": "NCT01234567",
            "country": "GBR", "planned_site_quota_band": "1-9", "eligible_patient_pool_band": "1-49",
            "staffing_readiness": "ready", "approval_state": "approved", "competing_trial_load": 0,
        }
        for i, (exposure, site_type, outcome) in enumerate([
            (early, "academic_medical_centre", 0), (later, "academic_medical_centre", 1),
            (early, "network_affiliated", 0), (later, "independent_or_part_time", 1),
            (early, "unknown", 0), (later, "unknown", 1),
        ])
    ])
    cohort, report = comparable_cohort(records, design)
    assert cohort["unit_id"].tolist() == ["0", "1"]
    assert report["exclusions"] == {"no_comparable_exposure_in_stratum": 2, "unclassified_site_type": 2}
