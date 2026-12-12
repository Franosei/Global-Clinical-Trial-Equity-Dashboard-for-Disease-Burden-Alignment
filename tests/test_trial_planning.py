from decimal import Decimal

import pandas as pd

from py.trial_planning import TrialAssumptions, allocate_trial, listed_site_counts


def test_site_inventory_only_counts_unique_named_sites_for_this_disease_and_window():
    columns = ["cause_code", "year", "country_iso3", "facility_key", "anonymised"]
    facilities = pd.DataFrame([
        ("A", 2023, "USA", "same", False),
        ("A", 2024, "USA", "same", False),
        ("A", 2024, "USA", None, False),
        ("A", 2024, "CAN", "hidden", True),
        ("A", 2018, "CAN", "old", False),
        ("B", 2024, "CAN", "other-disease", False),
    ], columns=columns)

    assert listed_site_counts(facilities, "A", 2023, 2024).to_dict() == {"USA": 1}
    assert listed_site_counts(facilities, "B", 2023, 2024).to_dict() == {"CAN": 1}


def test_allocation_prioritises_equity_within_budget_and_candidate_limits():
    baseline = pd.DataFrame({
        "country_iso3": ["AAA", "BBB", "CCC"],
        "burden_share": [0.55, 0.3, 0.15],
        "trial_share": [0.10, 0.02, 0.88],
    })
    candidates = pd.Series({"AAA": 1, "BBB": 4})
    inputs = TrialAssumptions(42, 10, Decimal("1"), 8700, 1000, 100)
    plan = allocate_trial(baseline, candidates, inputs).set_index("country_iso3")

    assert plan["participants"].to_dict() == {"AAA": 10, "BBB": 30, "CCC": 0}
    assert plan["sites"].sum() == 4
    assert plan["cost_cents"].sum() == 8000
    assert inputs.minimum_cost(41) > inputs.budget


def test_plan_can_incur_extra_site_cost_for_distribution_within_budget():
    baseline = pd.DataFrame({
        "country_iso3": ["AAA", "BBB"],
        "burden_share": [0.8, 0.2],
        "trial_share": [0, 0],
    })
    inputs = TrialAssumptions(12, 12, Decimal("1"), 200, 100, 0)
    plan = allocate_trial(baseline, pd.Series({"AAA": 1, "BBB": 1}), inputs)

    assert plan["participants"].tolist() == [10, 2]
    assert plan["sites"].tolist() == [1, 1]
    assert plan["cost_cents"].sum() == inputs.budget


def test_capacity_and_budget_shortfalls_do_not_generate_sites():
    baseline = pd.DataFrame({"country_iso3": ["AAA"], "burden_share": [1], "trial_share": [0]})
    candidates = pd.Series({"AAA": 1})
    for months, rate, budget in [(1, "0.4", 10000), (12, "1.0", 99)]:
        assumptions = TrialAssumptions(20, months, Decimal(rate), budget, 100, 10)
        plan = allocate_trial(baseline, candidates, assumptions)

        assert plan["participants"].sum() == 0
        assert plan["sites"].sum() == 0
        assert plan["cost_cents"].sum() == 0


def test_fractional_benchmark_rate_is_pooled_across_country_sites():
    baseline = pd.DataFrame({"country_iso3": ["AAA"], "burden_share": [1], "trial_share": [0]})
    candidates = pd.Series({"AAA": 10})

    yearly = TrialAssumptions(25, 12, Decimal("0.16"), 10000, 100, 10)
    plan = allocate_trial(baseline, candidates, yearly).iloc[0]
    assert yearly.affordable(10) == 19
    assert plan["participants"] == 19 and plan["sites"] == 10

    monthly = TrialAssumptions(25, 1, Decimal("0.26"), 10000, 100, 10)
    plan = allocate_trial(baseline, candidates, monthly).iloc[0]
    assert plan["participants"] == 2 and plan["sites"] == 8
