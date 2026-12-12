"""Budget and geographic allocation scenarios for a single prospective trial."""

from dataclasses import dataclass
from decimal import Decimal
from math import ceil

import numpy as np
import pandas as pd

from .analytics import _largest_remainder


@dataclass(frozen=True)
class TrialAssumptions:
    target: int
    months: int
    per_site_month: Decimal
    budget: int
    startup: int
    per_participant: int

    @property
    def per_site(self) -> Decimal:
        return self.per_site_month * self.months

    def sites_for(self, participants: int) -> int:
        return ceil(Decimal(participants) / self.per_site) if participants else 0

    def minimum_cost(self, participants: int) -> int:
        if participants and not self.per_site:
            raise ValueError("A positive recruitment rate is needed to support enrolment.")
        return self.sites_for(participants) * self.startup + participants * self.per_participant

    def affordable(self, total_sites: int) -> int:
        """Find the enrolment ceiling given the budget and the site shortlist."""
        lower, upper = 0, min(self.target, int(self.per_site * total_sites))
        while lower < upper:
            middle = (lower + upper + 1) // 2
            if self.minimum_cost(middle) <= self.budget:
                lower = middle
            else:
                upper = middle - 1
        return lower


def listed_site_counts(facilities: pd.DataFrame, cause: str, start: int, end: int) -> pd.Series:
    """Count unique named registry facilities in the selected disease and period."""
    scoped = facilities.loc[
        facilities["cause_code"].eq(cause) & facilities["year"].between(start, end)
        & facilities["anonymised"].eq(False) & facilities["facility_key"].notna()
        & facilities["facility_key"].ne("")
    ]
    return scoped.groupby("country_iso3")["facility_key"].nunique()


def allocate_trial(baseline: pd.DataFrame, site_counts: pd.Series, assumptions: TrialAssumptions) -> pd.DataFrame:
    """Assign affordable participants to countries towards their equity targets."""
    plan = baseline[["country_iso3", "burden_share", "trial_share"]].copy().set_index("country_iso3")
    plan["listed_sites"] = site_counts.reindex(plan.index, fill_value=0).astype(int)
    plan["gap"] = plan["burden_share"] - plan["trial_share"].fillna(0)
    plan = plan.sort_values(["gap", "burden_share", "country_iso3"], ascending=[False, False, True])
    site_counts = plan["listed_sites"].to_numpy()
    site_size = assumptions.per_site
    country_capacities = np.array([int(int(count) * site_size) for count in site_counts])
    can_host = country_capacities > 0
    eligible_sites = int(site_counts[can_host].sum())
    total = min(assumptions.affordable(eligible_sites), int(country_capacities.sum()))
    weights = np.where(can_host, plan["gap"].clip(lower=0), 0.0)
    if not weights.any():
        weights = np.where(can_host, plan["burden_share"], 0.0)
    goals = _largest_remainder(weights, total)

    assigned = np.zeros(len(plan), dtype=int)
    if total:
        # Allow for fractional accrual across sites and country-level rounding.
        max_sites = min(assumptions.sites_for(total + int(can_host.sum())), eligible_sites)
        if assumptions.startup:
            max_sites = min(max_sites, (assumptions.budget - total * assumptions.per_participant) // assumptions.startup)
        activated = np.zeros(len(plan), dtype=int)
        capacity = np.zeros(len(plan), dtype=float)
        for _ in range(max_sites):
            # Each site's contribution to the country quota diminishes as sites are added.
            # All sites have the same assumed unit costs, so use the largest gains first.
            available = can_host & (site_counts > activated)
            gains = np.where(available, np.clip(goals - capacity, 0, float(site_size)), -1)
            country = int(np.argmax(gains))
            if gains[country] == 0 and sum(int(int(n) * site_size) for n in activated) >= total:
                break
            activated[country] += 1
            capacity[country] = float(int(activated[country]) * site_size)

        usable = np.array([int(int(n) * site_size) for n in activated])
        assigned = np.minimum(usable, goals)
        remaining = total - int(assigned.sum())
        spare = usable - assigned
        added = np.clip(remaining - (np.cumsum(spare) - spare), 0, spare)
        assigned += added

    plan["participants"] = assigned
    plan["sites"] = [assumptions.sites_for(int(n)) for n in assigned]
    plan["cost_cents"] = plan["sites"] * assumptions.startup + plan["participants"] * assumptions.per_participant
    return plan.reset_index()
