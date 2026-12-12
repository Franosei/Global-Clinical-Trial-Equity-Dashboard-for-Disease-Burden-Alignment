from decimal import Decimal

import numpy as np
import pandas as pd

from py.activation_risk import screen_sites, simulate_recruitment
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
        ("new", "A", 2026, "GBR", "newly recruiting", False, "NOT_YET_RECRUITING", "NOT_YET_RECRUITING"),
        ("elsewhere", "A", 2026, "CAN", "available", False, "RECRUITING", "RECRUITING"),
        ("different disease", "B", 2026, "GBR", "available", False, "RECRUITING", "RECRUITING"),
        ("hidden", "A", 2024, "GBR", "hidden", True, "RECRUITING", "RECRUITING"),
    ]
    rows = pd.DataFrame(history + current, columns=columns)
    result = screen_sites(rows, "A", 2024, 2024, "our protocol", {"closed": "COMPLETED", "new": "RECRUITING"})

    assert result.protocol_seen
    assert result.countries.loc["GBR"].to_dict() == {
        "protocol_overlap": 1, "competing": 1, "possible_overlap": 2,
        "candidates": 6, "without_duplicates": 5, "without_competition": 4,
    }
    assert not screen_sites(rows, "A", 2024, 2024, "absent").protocol_seen
    assert screen_sites(rows, "A", 2011, 2012).countries.empty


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
    assert costlier.reached == 0 and costlier.budget_infeasible > 0
    assert delayed.upper[2] == 0
    assert not simulate_recruitment(assumptions, 0).upper.any()
