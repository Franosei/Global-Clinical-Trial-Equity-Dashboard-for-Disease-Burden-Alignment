from decimal import Decimal

import numpy as np
import pandas as pd

from py.activation_risk import benchmark_opening_groups, screen_sites, shortlist_sites, simulate_recruitment
from py.trial_planning import TrialAssumptions


def test_site_screen_distinguishes_exact_confirmed_and_unknown_matches():
    columns = ["nct_id", "cause_code", "year", "country_iso3", "facility_key",
               "anonymised", "overall_status", "location_status"]
    history = [
        ("finished", "A", 2024, "GBR", site, False, "COMPLETED", None)
        for site in ("existing", "competing", "unknown", "closed", "newly recruiting", "available")
    ]
    current = [
        ("our protocol", "B", 2026, "GBR", "existing", False, "ACTIVE_NOT_RECRUITING", None),
        ("another protocol", "A", 2026, "GBR", "existing", False, "RECRUITING", "RECRUITING"),
        ("another protocol", "A", 2026, "GBR", "competing", False, "RECRUITING", "RECRUITING"),
        ("unclear", "A", 2026, "GBR", "competing", False, "RECRUITING", None),
        ("unclear", "A", 2026, "GBR", "unknown", False, "RECRUITING", None),
        ("closed", "A", 2026, "GBR", "closed", False, "RECRUITING", "RECRUITING"),
        ("new", "A", 2017, "GBR", "newly recruiting", False, "NOT_YET_RECRUITING", "NOT_YET_RECRUITING"),
        ("elsewhere", "A", 2026, "CAN", "available", False, "RECRUITING", "RECRUITING"),
        ("different disease", "B", 2026, "GBR", "available", False, "RECRUITING", "RECRUITING"),
        ("hidden", "A", 2024, "GBR", "hidden", True, "RECRUITING", "RECRUITING"),
    ]
    rows = pd.DataFrame(history + current, columns=columns).assign(
        facility=lambda frame: frame["facility_key"].str.title(), city="London",
    )
    result = screen_sites(rows, "A", 2024, 2024, "our protocol", {"closed": "COMPLETED", "new": "RECRUITING"})

    assert result.protocol_seen
    assert result.countries.loc["GBR"].to_dict() == {
        "protocol_overlap": 1, "ongoing_same_disease": 2, "unresolved_same_disease": 1,
        "candidates": 6, "without_duplicates": 5, "without_ongoing": 2,
    }
    sites = result.facilities.set_index("facility_key")
    assert set(sites.loc[sites["passes_screen"], "facility"]) == {"Available", "Closed"}
    assert sites.loc["unknown", "unresolved_studies"] == "unclear"
    assert sites.loc["newly recruiting", "ongoing_studies"] == "new"
    assert not screen_sites(rows, "A", 2024, 2024, "absent").protocol_seen
    assert screen_sites(rows, "A", 2011, 2012).countries.empty


def test_ongoing_local_followup_and_unknown_study_status_exclude_named_facilities():
    rows = pd.DataFrame([
        ("followup", "ACTIVE_NOT_RECRUITING", "ACTIVE_NOT_RECRUITING"),
        ("uncertain", "UNKNOWN", None),
        ("localclosed", "RECRUITING", "COMPLETED"),
        ("staleclosed", "COMPLETED", "COMPLETED"),
    ], columns=["nct_id", "overall_status", "location_status"])
    rows = rows.assign(cause_code="A", year=2024, country_iso3="FRA", facility_key=rows["nct_id"], anonymised=False)
    screen = screen_sites(rows, "A", 2024, 2024, newer_study_statuses={"staleclosed": "RECRUITING"})
    sites = screen.facilities.set_index("facility_key")
    assert set(sites.index[sites["passes_screen"]]) == {"localclosed"}
    assert sites.loc["followup", "ongoing_studies"] == "followup"
    assert sites.loc["uncertain", "unresolved_studies"] == "uncertain"
    assert sites.loc["staleclosed", "unresolved_studies"] == "staleclosed"


def test_shortlist_uses_distinct_recent_completed_trials_and_omits_flagged_sites():
    history = [(f"NCT{i:08d}", site, 2024, "COMPLETED", None)
               for site, count in [("Busy", 5), ("Experienced", 4), ("Hospital B", 3),
                                   ("Hospital C", 2), ("Hospital D", 1)]
               for i in range(count)]
    history += [history[5], ("NCT00000020", "Busy", 2020, "RECRUITING", "RECRUITING"),
                ("NCT00000021", "Experienced", 2020, "COMPLETED", "COMPLETED"),
                ("NCT00000022", "New", 2024, "TERMINATED", None)]
    rows = pd.DataFrame(history, columns=["nct_id", "facility", "year", "overall_status", "location_status"])
    rows = rows.assign(cause_code="A", country_iso3="FRA", facility_key=rows["facility"], anonymised=False)
    rows.loc[5, "location_status"] = "COMPLETED"

    sites = shortlist_sites(screen_sites(rows, "A", 2024, 2024).facilities, {"FRA"})

    assert sites["facility"].tolist() == ["Experienced", "Hospital B", "Hospital C"]
    assert sites["completed_trials"].tolist() == [4, 3, 2]
    assert sites.iloc[0]["confirmed_local_completions"] == 1
    assert pd.isna(sites.iloc[1]["confirmed_local_completions"])


def test_recruitment_simulation_quantifies_timing_and_budget_risk():
    assumptions = TrialAssumptions(100, 12, Decimal("1"), 40000, 1000, 100)
    baseline = simulate_recruitment(assumptions, 10)
    identical = simulate_recruitment(assumptions, 10)
    costlier = simulate_recruitment(assumptions, 10, cost_multiplier=4)
    delayed = simulate_recruitment(assumptions, 10, extra_delay=2, rate_multiplier=0.75)
    fast = simulate_recruitment(assumptions, 10, opening_span=1)

    assert np.array_equal(baseline.median, identical.median)
    assert np.all(baseline.lower <= baseline.median) and np.all(baseline.median <= baseline.upper)
    assert np.all(np.diff(baseline.median) >= 0)
    assert baseline.upper[-1] == assumptions.target
    assert 0 < delayed.reached < baseline.reached < fast.reached < 1
    assert costlier.reached == 0 and costlier.budget_shortfall == 1
    assert delayed.recruitment_shortfall > baseline.recruitment_shortfall
    assert baseline.budget_shortfall == delayed.budget_shortfall
    assert delayed.upper[2] == 0
    assert not simulate_recruitment(assumptions, 0).upper.any()


def test_benchmark_activation_covers_only_comparable_country_plans():
    benchmarks = {"GBR": {"days": [27, 63, 129, 210]}, "FRA": {"days": [16, 38, 66, 113]}}
    assumptions = TrialAssumptions(200, 6, Decimal("1"), 100_000, 100, 100)
    groups, matched = benchmark_opening_groups({"GBR": 30, "FRA": 1, "USA": 9}, benchmarks, assumptions.months)

    assert matched == {"GBR": 30}
    assert sum(count for count, _ in groups) == 40
    assert groups[0][1][0] == 1
    assert all(np.isclose(profile.sum(), 1) and (profile >= 0).all() for _, profile in groups)
    assert groups[-1][1][-1] > 0  # Some openings occur beyond the simulated recruitment window.
    staggered = simulate_recruitment(assumptions, 40)
    benchmarked = simulate_recruitment(assumptions, 40, opening_groups=groups)
    assert benchmarked.median[-1] < staggered.median[-1]


def test_effective_stroke_rate_incorporates_between_trial_variability():
    assumptions = TrialAssumptions(500, 10, Decimal("1"), 100_000, 100, 100)
    benchmarked = simulate_recruitment(assumptions, 40, effective_rate_quantiles=(0.16, 0.26, 0.43))
    assert abs(benchmarked.median[-1] - 0.26 * 40 * 10) <= 4
    assert benchmarked.lower[-1] < 0.16 * 40 * 10 < benchmarked.upper[-1]
    assert benchmarked.upper[-1] > 0.43 * 40 * 10


def test_published_baseline_can_be_stressed_without_reapplying_normal_opening_delays():
    assumptions = TrialAssumptions(500, 6, Decimal("1"), 100_000, 100, 100)
    published = simulate_recruitment(assumptions, 40, effective_rate_quantiles=(0.37,) * 3)
    stressed = simulate_recruitment(assumptions, 40, effective_rate_quantiles=(0.37,) * 3,
                                    extra_delay=2, rate_multiplier=0.75)
    assert abs(published.median[-1] - 0.37 * 40 * 6) < 2
    assert abs(stressed.median[-1] - 0.37 * 0.75 * 40 * 4) < 2
    assert stressed.upper[2] == 0
