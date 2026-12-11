"""Budget and geographic allocation scenarios for a single prospective trial."""

from dataclasses import dataclass
from decimal import Decimal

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
    def per_site(self) -> int:
        return int(self.per_site_month * self.months)

    def minimum_cost(self, participants: int) -> int:
        if participants and not self.per_site:
            raise ValueError("The assumed rate and period yield fewer than one person per site.")
        sites = (participants + self.per_site - 1) // self.per_site if participants else 0
        return sites * self.startup + participants * self.per_participant

    def affordable(self, total_sites: int) -> int:
        """Find the enrolment ceiling given the budget and the site shortlist."""
        lower, upper = 0, min(self.target, self.per_site * total_sites)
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
    can_host = site_counts > 0
    total = assumptions.affordable(int(site_counts.sum()))
    weights = np.where(can_host, plan["gap"].clip(lower=0), 0.0)
    if not weights.any():
        weights = np.where(can_host, plan["burden_share"], 0.0)
    goals = _largest_remainder(weights, total)

    assigned = np.zeros(len(plan), dtype=int)
    if total:
        site_size = assumptions.per_site
        max_sites = min(total, int(site_counts.sum()))
        if assumptions.startup:
            max_sites = min(max_sites, (assumptions.budget - total * assumptions.per_participant) // assumptions.startup)
        usable = np.zeros(len(plan), dtype=int)
        for _ in range(max_sites):
            # Each site's contribution to the country quota diminishes as sites are added.
            # All sites have the same assumed unit costs, so use the largest gains first.
            available = site_counts * site_size > usable
            gains = np.where(available, np.clip(goals - usable, 0, site_size), -1)
            country = int(np.argmax(gains))
            if gains[country] == 0 and usable.sum() >= total:
                break
            usable[country] += site_size

        assigned = np.minimum(usable, goals)
        remaining = total - int(assigned.sum())
        spare = usable - assigned
        added = np.clip(remaining - (np.cumsum(spare) - spare), 0, spare)
        assigned += added

    plan["participants"] = assigned
    plan["sites"] = (assigned + assumptions.per_site - 1) // assumptions.per_site if assumptions.per_site else 0
    plan["cost_cents"] = plan["sites"] * assumptions.startup + plan["participants"] * assumptions.per_participant
    return plan.reset_index()
