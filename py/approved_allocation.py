"""Allocate a prospective protocol using documented country feasibility and costs."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import date
from decimal import Decimal, InvalidOperation
from pathlib import Path

import numpy as np
import pandas as pd
import pycountry
import yaml
from scipy.optimize import Bounds, LinearConstraint, milp

from .global_health_sources import DISEASE_PATTERNS


def usd_cents(value) -> int:
    try:
        amount = Decimal(str(value)) * 100
    except InvalidOperation as exc:
        raise ValueError("Enter USD amounts with at most two decimal places.") from exc
    if not amount.is_finite() or amount < 0 or amount != amount.to_integral_value():
        raise ValueError("Enter non-negative USD amounts with at most two decimal places.")
    return int(amount)


@dataclass(frozen=True)
class Candidate:
    country: str
    site: str
    planned_participants: int
    confirmed_capacity: int
    central_cents: int
    upper_cents: int
    finance_reference: str
    feasibility_reference: str
    valid_from: date
    valid_through: date

    def available_through(self, start: date, end: date) -> bool:
        return (
            self.valid_from <= start <= end <= self.valid_through
            and 0 < self.planned_participants <= self.confirmed_capacity
            and bool(self.finance_reference and self.feasibility_reference)
        )


@dataclass(frozen=True)
class ProtocolPlan:
    protocol: str
    cause: str
    window_from: date
    window_through: date
    budget_cents: int
    remaining_participants: int
    registered: frozenset[str]
    candidates: tuple[Candidate, ...]


@dataclass(frozen=True)
class Allocation:
    selected: tuple[Candidate, ...]
    score_before: float
    score_after: float
    excluded: dict[str, str]


def read_approved_plans(path: Path) -> tuple[ProtocolPlan, ...]:
    """Read operator-provided approved summaries in a common USD basis."""
    with path.open(encoding="utf-8") as stream:
        raw = yaml.safe_load(stream)
    if not isinstance(raw, dict) or not isinstance(raw.get("plans"), list):
        raise ValueError("Expected a plans list in the approved input file.")
    plans = []
    seen = set()
    for record in raw["plans"]:
        protocol, cause = record["protocol"].strip(), record["cause"]
        start, end = (date.fromisoformat(str(record[key])) for key in ("window_from", "window_through"))
        remaining = record["remaining_participants"]
        if (not protocol or cause not in DISEASE_PATTERNS or (cause, protocol) in seen or end < start
                or type(remaining) is not int or remaining < 0):
            raise ValueError("Invalid or repeated protocol, disease or planning window.")
        seen.add((cause, protocol))
        registered = frozenset(record["already_registered_countries"])
        candidates = []
        for row in record["candidates"]:
            planned, capacity = row["planned_participants"], row["confirmed_capacity"]
            central, upper = (usd_cents(row[key]) for key in ("central_usd", "upper_usd"))
            first, last = (date.fromisoformat(str(row[key])) for key in ("valid_from", "valid_through"))
            site = row["site"].strip()
            if (not site or type(planned) is not int or type(capacity) is not int
                    or planned <= 0 or capacity < 0 or upper < central or central <= 0 or last < first):
                raise ValueError(f"{protocol}: invalid candidate site, costs, capacity or dates.")
            candidates.append(Candidate(
                row["country"], site, planned, capacity, central, upper,
                row["finance_reference"].strip(), row["feasibility_reference"].strip(), first, last,
            ))
        countries = [row.country for row in candidates]
        if len(set(countries)) != len(countries) or any(
            pycountry.countries.get(alpha_3=code) is None for code in set(countries) | registered
        ):
            raise ValueError(f"{protocol}: use one candidate package per ISO-3 country.")
        plans.append(ProtocolPlan(
            protocol, cause, start, end, usd_cents(record["budget_usd"]), remaining, registered, tuple(candidates),
        ))
    return tuple(plans)


def allocate_protocol(scope: pd.DataFrame, plan: ProtocolPlan, as_of: date) -> Allocation:
    """Maximise study-country alignment subject to the upper-bound protocol budget."""
    if scope.empty or scope["country_iso3"].duplicated().any():
        raise ValueError("Select a non-empty disease and year baseline.")
    if len({row.country for row in plan.candidates}) != len(plan.candidates):
        raise ValueError("Use one candidate package per protocol and country.")
    countries = scope["country_iso3"].tolist()
    sites = scope["trial_sites"].to_numpy(float)
    shares = scope["burden_share"].to_numpy(float)
    n = float(sites.sum())
    if (not np.isfinite(sites).all() or not np.isfinite(shares).all() or (sites < 0).any()
            or (shares < 0).any() or not np.isclose(shares.sum(), 1) or n <= 0):
        raise ValueError("Allocation requires positive measured trial activity and a burden distribution.")
    shares = shares / shares.sum()
    positions = {iso: index for index, iso in enumerate(countries)}
    ready = []
    excluded = {}
    for row in plan.candidates:
        if row.country in plan.registered:
            excluded[row.country] = "Protocol already registered in this country"
        elif row.country not in positions:
            excluded[row.country] = "Country outside the measured burden cohort"
        elif as_of > plan.window_through or not row.available_through(max(as_of, plan.window_from), plan.window_through):
            excluded[row.country] = "Current cost and site-feasibility evidence must cover the allocation window"
        elif row.upper_cents > plan.budget_cents:
            excluded[row.country] = "Upper cost exceeds the available budget"
        elif row.planned_participants > plan.remaining_participants:
            excluded[row.country] = "Planned participants exceed the protocol's remaining slots"
        else:
            ready.append(row)
    residuals = sites - shares * n
    initial_gap = abs(residuals).sum() / n
    if not ready:
        return Allocation((), 100 - 50 * initial_gap, 100 - 50 * initial_gap, excluded)

    # For one protocol, at most one new study-country placement is possible per
    # country. Each |trial count - target share * trial total| has a linear bound.
    country_count, candidate_count = len(countries), len(ready)
    changes = np.repeat(-shares[:, None], candidate_count, axis=1)
    changes[[positions[row.country] for row in ready], np.arange(candidate_count)] += 1
    negative_identity = -np.eye(country_count)
    costs = np.array([row.upper_cents / 100 for row in ready])
    participants = np.array([row.planned_participants for row in ready])
    matrix = np.vstack([
        np.hstack([changes, negative_identity]),
        np.hstack([-changes, negative_identity]),
        np.concatenate([costs, np.zeros(country_count)]),
        np.concatenate([participants, np.zeros(country_count)]),
    ])
    upper = np.concatenate([-residuals, residuals, [plan.budget_cents / 100, plan.remaining_participants]])
    bounds = Bounds(np.zeros(candidate_count + country_count),
                    np.concatenate([np.ones(candidate_count), np.full(country_count, np.inf)]))
    integrality = np.concatenate([np.ones(candidate_count), np.zeros(country_count)])
    constraints = LinearConstraint(matrix, -np.inf, upper)
    gap = initial_gap
    for _ in range(15):
        # Update the denominator in the equity objective after each exact solve.
        objective = np.concatenate([np.full(candidate_count, -gap), np.ones(country_count)])
        result = milp(objective, integrality=integrality, bounds=bounds, constraints=constraints,
                      options={"time_limit": 3.0, "mip_rel_gap": 0.0})
        if not result.success:
            raise RuntimeError("Could not verify the allocation within the solver limit.")
        picked = np.rint(result.x[:candidate_count]).astype(int)
        selected = tuple(row for row, use in zip(ready, picked) if use)
        if sum(row.upper_cents for row in selected) > plan.budget_cents:
            raise RuntimeError("The solution exceeds the upper-bound budget.")
        if sum(row.planned_participants for row in selected) > plan.remaining_participants:
            raise RuntimeError("The solution exceeds the protocol's remaining enrolment slots.")
        next_gap = abs(residuals + changes @ picked).sum() / (n + picked.sum())
        if abs(next_gap - gap) <= 1e-9:
            if next_gap >= initial_gap - 1e-9:
                selected, next_gap = (), initial_gap
            return Allocation(selected, 100 - 50 * initial_gap, 100 - 50 * next_gap, excluded)
        gap = next_gap
    raise RuntimeError("Could not verify the optimal alignment.")
