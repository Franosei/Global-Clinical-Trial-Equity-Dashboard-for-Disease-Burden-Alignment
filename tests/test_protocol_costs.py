from dataclasses import replace
from datetime import date, timedelta
from decimal import Decimal

import pytest

from py.protocol_costs import comparable_site_rates, estimate_rate, load_protocol_costs, scheduled_visit_scenario


def test_public_contract_scenario_uses_only_the_documented_rate():
    study, = load_protocol_costs()
    rows = {line.id: line for line in study.costs}
    assert study.nct_id == "NCT05399888"
    rate = rows["motol-scheduled-visits-2023"]
    assert scheduled_visit_scenario(rate, 10) == Decimal("1244810")
    assert rows["motol-start-up-2023"].amount is None
    assert comparable_site_rates(study, "CZE") == []
    for line in (rows["motol-start-up-2023"], rows["hradec-contract-value-2024"]):
        with pytest.raises(ValueError, match="participant rate"):
            scheduled_visit_scenario(line, 10)


def _dated_rates(amounts):
    example = load_protocol_costs()[0].costs[0]
    return [
        replace(example, id=f"rate-{index}", site_id=f"site-{index}",
                amount=Decimal(amount), source_date=date(2025, 1, 1) + timedelta(days=index),
                comparison_group="reviewed-main-schedule", price_year=2025)
        for index, amount in enumerate(amounts)
    ]


def test_model_checks_newer_comparable_sites_before_publishing():
    rows = _dated_rates([90, 95, 100, 105, 110, 95, 98, 102, 104, 106, 97, 99, 100, 102, 105])
    assert estimate_rate(rows[:14]).rate is None
    estimate = estimate_rate(rows)
    assert estimate.rate == pytest.approx(100)
    assert estimate.interval[0] <= estimate.rate <= estimate.interval[1]
    assert estimate.held_out == 5
    assert estimate.coverage == 1

    changed_market = rows[:10] + [replace(row, amount=Decimal("150")) for row in rows[10:]]
    failed = estimate_rate(changed_market)
    assert failed.rate is None
    assert failed.coverage == 0


def test_model_withholds_mixed_costs_and_duplicate_site_versions():
    rows = _dated_rates([100] * 15)
    incompatible = replace(rows[-1], currency="GBP", country="GBR")
    assert estimate_rate([*rows[:-1], incompatible]).rate is None

    same_site_amendment = replace(rows[-1], site_id=rows[-2].site_id)
    assert estimate_rate([*rows[:-1], same_site_amendment]).rate is None
