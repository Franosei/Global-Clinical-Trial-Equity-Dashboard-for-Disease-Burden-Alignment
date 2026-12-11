"""Source-audited protocol costs and comparable site-rate estimates."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from datetime import date
from decimal import Decimal, InvalidOperation
from math import ceil, exp, isfinite, log
from pathlib import Path
import re
from statistics import median
from urllib.parse import urlsplit

import pycountry
import yaml

from .global_health_sources import DISEASE_PATTERNS

EVIDENCE_PATH = Path(__file__).resolve().parents[1] / "config" / "protocol_cost_evidence.yaml"
EVIDENCE_KINDS = {
    "contracted_rate": "Published contract rate",
    "contract_value": "Declared agreement value",
    "reported_payment": "Reported payment",
    "tariff": "Published benchmark",
    "redacted": "Redacted",
}
UNITS = {
    "per_participant": "per participant",
    "per_visit": "per visit",
    "per_site": "per site",
    "per_agreement": "per agreement",
}
MIN_FIT = 5
MIN_CALIBRATION = 5
MIN_TEST = 5
TARGET_COVERAGE = 0.8
MAX_MEDIAN_PERCENT_ERROR = 0.2


@dataclass(frozen=True)
class CostLine:
    id: str
    site: str
    site_id: str
    country: str
    component: str
    unit: str
    kind: str
    amount: Decimal | None
    currency: str
    source_date: date
    source: str
    note: str
    comparison_group: str | None = None
    price_year: int | None = None


@dataclass(frozen=True)
class ProtocolCosts:
    nct_id: str
    protocol_id: str
    cause_code: str
    title: str
    costs: tuple[CostLine, ...]


@dataclass(frozen=True)
class RateEstimate:
    rate: float | None = None
    interval: tuple[float, float] | None = None
    held_out: int = 0
    coverage: float | None = None
    median_percent_error: float | None = None
    status: str = "Too few dated, comparable site rates"


def read_line(raw: dict) -> CostLine:
    line = dict(raw)
    if pycountry.countries.get(alpha_3=line["country"]) is None:
        raise ValueError(f"{line['id']}: invalid country")
    if pycountry.currencies.get(alpha_3=line["currency"]) is None:
        raise ValueError(f"{line['id']}: invalid currency")
    if line["kind"] not in EVIDENCE_KINDS or line["unit"] not in UNITS:
        raise ValueError(f"{line['id']}: invalid evidence kind or unit")
    parsed = urlsplit(line["source"])
    if parsed.scheme != "https" or not parsed.hostname or not line["note"].strip() or not line["site_id"].strip():
        raise ValueError(f"{line['id']}: source and interpretation required")
    line["source_date"] = date.fromisoformat(str(line["source_date"]))
    raw_amount = line.get("amount")
    try:
        line["amount"] = Decimal(str(raw_amount)) if raw_amount is not None else None
    except InvalidOperation as exc:
        raise ValueError(f"{line['id']}: invalid amount") from exc
    amount = line["amount"]
    if (amount is None) != (line["kind"] == "redacted") or (
        amount is not None and (not amount.is_finite() or amount <= 0 or not isfinite(float(amount)))
    ):
        raise ValueError(f"{line['id']}: amounts must be positive or explicitly redacted")
    if line.get("comparison_group") and (
        line["kind"] != "contracted_rate" or line["unit"] == "per_agreement"
        or not isinstance(line.get("price_year"), int)
    ):
        raise ValueError(f"{line['id']}: comparison requires a contracted unit rate and common price year")
    return CostLine(**line)


def load_protocol_costs(path: Path = EVIDENCE_PATH) -> tuple[ProtocolCosts, ...]:
    with path.open(encoding="utf-8") as stream:
        raw = yaml.safe_load(stream)
    studies = []
    study_ids: set[str] = set()
    line_ids: set[str] = set()
    for item in raw["studies"]:
        nct_id = item["nct_id"]
        if not re.fullmatch(r"NCT[0-9]{8}", nct_id) or nct_id in study_ids or item["cause_code"] not in DISEASE_PATTERNS:
            raise ValueError(f"Invalid or duplicate study: {nct_id}")
        lines = tuple(read_line(line) for line in item["costs"])
        for line in lines:
            if line.id in line_ids:
                raise ValueError(f"Duplicate evidence ID: {line.id}")
            line_ids.add(line.id)
        studies.append(ProtocolCosts(item["nct_id"], item["protocol_id"], item["cause_code"], item["title"], lines))
        study_ids.add(nct_id)
    return tuple(studies)


def scheduled_visit_scenario(line: CostLine, participants: int) -> Decimal:
    """Scale a documented participant rate at the source site."""
    if line.kind != "contracted_rate" or line.unit != "per_participant" or line.amount is None:
        raise ValueError("A contracted participant rate is required")
    if isinstance(participants, bool) or not isinstance(participants, int) or participants < 1:
        raise ValueError("Enter a positive whole number of participants")
    return line.amount * participants


def comparable_site_rates(study: ProtocolCosts, country: str) -> list[list[CostLine]]:
    """Keep protocol, country, cost scope, unit, currency and price year matched."""
    groups = defaultdict(list)
    for line in study.costs:
        if line.country == country and line.comparison_group and line.kind == "contracted_rate":
            key = (line.comparison_group, line.component, line.unit, line.currency, line.price_year)
            groups[key].append(line)
    return list(groups.values())


def estimate_rate(lines: list[CostLine]) -> RateEstimate:
    """Use older sites for the median, intermediate sites for the range and later sites for testing."""
    scopes = {(line.country, line.comparison_group, line.component, line.unit, line.currency, line.price_year)
              for line in lines}
    if len(scopes) > 1 or any(
        line.kind != "contracted_rate" or not line.comparison_group or not line.price_year
        or line.amount is None or line.amount <= 0 for line in lines
    ):
        return RateEstimate(status="The site records have different cost definitions or lack comparability review")
    if len({line.site_id for line in lines}) != len(lines):
        return RateEstimate(status="More than one comparable record per site. Resolve contract versions first.")
    lines = sorted(lines, key=lambda line: line.source_date)
    n = len(lines)
    if n < MIN_FIT + MIN_CALIBRATION + MIN_TEST:
        return RateEstimate()
    train_end = max(MIN_FIT, min(n // 2, n - MIN_CALIBRATION - MIN_TEST))
    calibration_end = max(train_end + MIN_CALIBRATION, min(3 * n // 4, n - MIN_TEST))
    calibration_start = lines[train_end].source_date
    test_start = lines[calibration_end].source_date
    train = [line for line in lines if line.source_date < calibration_start]
    cal = [line for line in lines if calibration_start <= line.source_date < test_start]
    test = [line for line in lines if line.source_date >= test_start]
    if len(train) < MIN_FIT or len(cal) < MIN_CALIBRATION or len(test) < MIN_TEST:
        return RateEstimate(status="Too few independent sites in the dated validation groups")
    center = median(log(float(line.amount)) for line in train)
    errors = sorted(abs(log(float(line.amount)) - center) for line in cal)
    radius = errors[ceil((len(errors) + 1) * TARGET_COVERAGE) - 1]
    logs = [log(float(line.amount)) for line in test]
    coverage = sum(abs(value - center) <= radius for value in logs) / len(test)
    error = median(abs(exp(center - value) - 1) for value in logs)
    if coverage < TARGET_COVERAGE or error > MAX_MEDIAN_PERCENT_ERROR:
        return RateEstimate(
            held_out=len(test), coverage=coverage, median_percent_error=error,
            status="Later-site validation did not meet the required coverage and error limits",
        )
    return RateEstimate(
        rate=exp(center), interval=(exp(center - radius), exp(center + radius)),
        held_out=len(test), coverage=coverage, median_percent_error=error, status="Validated site-rate estimate",
    )
