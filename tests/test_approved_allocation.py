from dataclasses import replace
from datetime import date
from itertools import combinations

import numpy as np
import pandas as pd
import pytest

from py.approved_allocation import Candidate, ProtocolPlan, allocate_protocol


def _inputs():
    scope = pd.DataFrame({
        "country_iso3": ["USA", "GBR", "CZE", "FRA"],
        "trial_sites": [12, 2, 0, 2],
        "burden_share": [0.35, 0.30, 0.30, 0.05],
    })
    start, end = date(2027, 1, 1), date(2027, 12, 31)
    candidates = tuple(Candidate(
        code, f"S-{code}", 10, 20, 9000, bound, "Finance confirmed", "Site confirmed", start, end,
    ) for code, bound in [("USA", 10000), ("GBR", 19000), ("CZE", 20000), ("FRA", 10000)])
    return scope, ProtocolPlan("Protocol A", "ALZH", start, end, 30000, 20, frozenset(), candidates)


def test_approved_allocation_maximises_alignment_using_upper_costs():
    scope, plan = _inputs()
    result = allocate_protocol(scope, plan, plan.window_from)
    scores = []
    for count in range(5):
        for subset in combinations(plan.candidates, count):
            if sum(row.upper_cents for row in subset) > plan.budget_cents:
                continue
            sites = scope["trial_sites"].to_numpy() + scope["country_iso3"].isin(row.country for row in subset)
            scores.append(100 - 50 * np.abs(sites / sites.sum() - scope["burden_share"]).sum())
    assert result.score_after == pytest.approx(max(scores))
    assert len(result.selected) == 1
    assert result.selected[0].country in {"CZE", "GBR"}
    assert sum(row.upper_cents for row in result.selected) <= plan.budget_cents


def test_registered_capacity_and_cost_gaps_prevent_allocation():
    scope, plan = _inputs()
    usa, gbr, cze, fra = plan.candidates
    plan = replace(
        plan, registered=frozenset({"CZE"}), candidates=(
            replace(usa, valid_through=date(2027, 6, 30)), replace(gbr, confirmed_capacity=5),
            cze, replace(fra, finance_reference=""),
        ),
    )
    result = allocate_protocol(scope, plan, plan.window_from)
    assert result.selected == ()
    assert result.score_before == result.score_after
    assert set(result.excluded) == {"USA", "GBR", "CZE", "FRA"}


def test_approved_allocation_respects_remaining_enrolment():
    scope, plan = _inputs()
    result = allocate_protocol(scope, replace(plan, budget_cents=100000, remaining_participants=10), plan.window_from)
    assert len(result.selected) == 1
    assert sum(row.planned_participants for row in result.selected) == 10
