import pandas as pd
import pytest

from py.trial_history import recover_history


def test_history_recovers_initial_plan_and_dated_changes_only_from_public_versions():
    core = pd.DataFrame([
        {"nct_id": "NCT1", "nct_version": 0, "last_update_post_date": "2020-01-01",
         "enrollment_count": 100, "enrollment_type": "ESTIMATED", "overall_status": "RECRUITING",
         "primary_completion_date": "2022-01-01"},
        {"nct_id": "NCT1", "nct_version": 1, "last_update_post_date": None,
         "enrollment_count": 80, "enrollment_type": "ESTIMATED", "overall_status": "RECRUITING",
         "primary_completion_date": "2022-06-01"},
        {"nct_id": "NCT1", "nct_version": 2, "last_update_post_date": "2021-01-01",
         "enrollment_count": 80, "enrollment_type": "ESTIMATED", "overall_status": "TERMINATED",
         "primary_completion_date": "2022-06-01"},
        {"nct_id": "NCT2", "nct_version": 0, "last_update_post_date": "2020-01-01",
         "enrollment_count": 12, "enrollment_type": "ACTUAL", "overall_status": "COMPLETED",
         "primary_completion_date": "2020-02-01"},
    ])
    locations = pd.DataFrame([
        {"nct_id": "NCT1", "nct_version": 0, "ord": 0},
        {"nct_id": "NCT1", "nct_version": 0, "ord": 1},
        {"nct_id": "NCT1", "nct_version": 2, "ord": 0},
        {"nct_id": "NCT1", "nct_version": 2, "ord": 1},
        {"nct_id": "NCT1", "nct_version": 2, "ord": 2},
    ])

    summary, changes = recover_history(core, locations)
    nct1 = summary.set_index("nct_id").loc["NCT1"]
    assert nct1["original_enrollment_target"] == 100
    assert nct1["initial_facility_count"] == 2
    assert not summary.set_index("nct_id").loc["NCT2", "original_target_available"]
    assert set(changes["field"]) == {
        "enrollment_count", "overall_status", "primary_completion_date", "facility_count",
    }
    assert set(changes["nct_version"]) == {2}


def test_history_rejects_current_only_or_ambiguous_inputs():
    core = pd.DataFrame([{"nct_id": "NCT1", "nct_version": 0,
                          "last_update_post_date": "2020-01-01", "enrollment_count": 10}])
    with pytest.raises(ValueError, match="enrollment_type"):
        recover_history(core, pd.DataFrame(columns=["nct_id", "nct_version", "ord"]))
