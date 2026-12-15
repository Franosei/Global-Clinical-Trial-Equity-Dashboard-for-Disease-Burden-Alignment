"""Site overlap screening and conditional trial recruitment simulations."""

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.special import ndtri

from .trial_planning import TrialAssumptions


RECRUITING = {"RECRUITING", "ENROLLING_BY_INVITATION"}
ONGOING = RECRUITING | {"NOT_YET_RECRUITING", "ACTIVE_NOT_RECRUITING", "SUSPENDED"}
CLOSED = {"COMPLETED", "TERMINATED", "WITHDRAWN"}


@dataclass(frozen=True)
class SiteScreen:
    countries: pd.DataFrame
    protocol_seen: bool
    facilities: pd.DataFrame


def screen_sites(facilities, cause, start, end, protocol="", newer_study_statuses=None):
    """Screen recently listed facilities against same-disease studies in all snapshot years."""
    named = facilities.loc[
        facilities["anonymised"].eq(False) & facilities["facility_key"].notna()
        & facilities["facility_key"].ne("") & facilities["country_iso3"].notna()
    ]
    named = named.loc[named["cause_code"].eq(cause) | named["nct_id"].eq(protocol)]
    current_status = named["overall_status"]
    if newer_study_statuses:
        current_status = named["nct_id"].map(newer_study_statuses).fillna(current_status)
    named = named.assign(latest_study_status=current_status)
    same_disease = named.loc[named["cause_code"].eq(cause)]
    keys = ["country_iso3", "facility_key"]
    recent = same_disease.loc[same_disease["year"].between(start, end)]
    eligible = (recent.loc[~recent["latest_study_status"].isin({"WITHDRAWN"})]
                .sort_values(["year", "nct_id"], ascending=False)
                .drop_duplicates(keys).reindex(columns=[*keys, "facility", "city", "nct_id"])
                .rename(columns={"nct_id": "prior_listing"}).set_index(keys))

    possible = same_disease.loc[~same_disease["latest_study_status"].isin(CLOSED)]
    local_ongoing = possible["location_status"].isin(ONGOING)
    local_closed = possible["location_status"].isin(CLOSED)
    reopened = (possible["overall_status"].isin(CLOSED) & possible["latest_study_status"].isin(ONGOING))

    def trial_ids(rows):
        matched = pd.MultiIndex.from_frame(rows[keys]).isin(eligible.index)
        return rows.loc[matched].groupby(keys, observed=True)["nct_id"].agg(
            lambda ids: ", ".join(sorted(set(ids)))
        ).reindex(eligible.index, fill_value="")

    own_protocol = named.loc[named["nct_id"].eq(protocol) & named["latest_study_status"].isin(ONGOING)]
    eligible["existing_protocol"] = trial_ids(own_protocol)
    eligible["ongoing_studies"] = trial_ids(possible.loc[local_ongoing & possible["nct_id"].ne(protocol)])
    eligible["unresolved_studies"] = trial_ids(possible.loc[~local_ongoing & (~local_closed | reopened)])
    duplicate = eligible["existing_protocol"].ne("")
    ongoing = eligible["ongoing_studies"].ne("")
    unresolved = eligible["unresolved_studies"].ne("")
    eligible = eligible.assign(
        protocol_overlap=duplicate,
        ongoing_same_disease=ongoing & ~duplicate,
        unresolved_same_disease=unresolved & ~duplicate & ~ongoing,
        passes_screen=~(duplicate | ongoing | unresolved),
        candidates=1,
    )
    countries = eligible.groupby(level="country_iso3", observed=True).sum(numeric_only=True)
    countries["without_duplicates"] = countries["candidates"] - countries["protocol_overlap"]
    countries["without_ongoing"] = countries.pop("passes_screen")

    completed = recent.loc[recent["latest_study_status"].eq("COMPLETED")
                           & ~recent["location_status"].isin({"TERMINATED", "WITHDRAWN"})]
    completed = completed.sort_values(["year", "nct_id"], ascending=False)
    completed_groups = completed.groupby(keys, observed=True)
    eligible["completed_trials"] = completed_groups["nct_id"].nunique().reindex(eligible.index, fill_value=0)
    eligible["completed_listing"] = completed_groups["nct_id"].first().reindex(eligible.index)
    eligible["completed_listing_year"] = completed_groups["year"].first().reindex(eligible.index).astype("Int64")
    local_completions = completed.loc[completed["location_status"].eq("COMPLETED")]
    eligible["confirmed_local_completions"] = (
        local_completions.groupby(keys, observed=True)["nct_id"].nunique().reindex(eligible.index).astype("Int64")
    )
    return SiteScreen(countries, bool(protocol and facilities["nct_id"].eq(protocol).any()), eligible.reset_index())


def shortlist_sites(facilities: pd.DataFrame, countries, limit_per_country: int = 3) -> pd.DataFrame:
    """Rank screened facilities by distinct completed trials in the selected window."""
    candidates = facilities.loc[facilities["country_iso3"].isin(countries) & facilities["passes_screen"]
                                & facilities["completed_trials"].gt(0) & facilities["facility"].notna()]
    return (candidates.sort_values(
        ["country_iso3", "completed_trials", "completed_listing_year", "facility", "facility_key"],
        ascending=[True, False, False, True, True],
    ).groupby("country_iso3", observed=True).head(limit_per_country))


@dataclass(frozen=True)
class RecruitmentRisk:
    lower: np.ndarray
    median: np.ndarray
    upper: np.ndarray
    reached: float
    recruitment_shortfall: float
    budget_shortfall: float


def benchmark_opening_groups(sites_by_country, benchmarks, months):
    """Discretise country activation ramps. Uncovered countries keep the assumed opening window."""
    matched = {iso: count for iso, count in sites_by_country.items() if count >= 2 and iso in benchmarks}
    if not matched:
        return (), matched
    bins = max(3, months + 1)
    month_edges = (np.arange(bins - 1) + 0.5) * (365.25 / 12)
    groups = [(len(matched), np.r_[1, np.zeros(bins - 1)])]
    assumed_sites = sum(sites_by_country.values()) - sum(matched.values())
    if assumed_sites:
        groups.append((assumed_sites, np.r_[np.full(3, 1 / 3), np.zeros(bins - 3)]))
    for iso, sites in sorted(matched.items()):
        milestones = np.asarray(benchmarks[iso]["days"], dtype=float)
        if milestones.shape != (4,) or not np.isfinite(milestones).all() or np.any(np.diff(np.r_[0, milestones]) <= 0):
            raise ValueError("The country activation benchmark needs four increasing positive day milestones.")
        cumulative = np.interp(month_edges, np.r_[0, milestones], [0, 0.25, 0.5, 0.75, 1])
        remaining = np.clip((sites * cumulative - 1) / (sites - 1), 0, 1)
        groups.append((sites - 1, np.diff(np.r_[0, remaining, 1])))
    return tuple(groups), matched


def simulate_recruitment(assumptions: TrialAssumptions, sites: int, extra_delay: int = 0,
                         cost_multiplier: float = 1.0, draws: int = 4000, seed: int = 42,
                         opening_span: int = 3, rate_multiplier: float = 1.0,
                         opening_groups=(), effective_rate_quantiles=None) -> RecruitmentRisk:
    """Evaluate a fixed shortlist under explicit recruitment and cost assumptions.

    Sites open uniformly over the opening span, with any additional delay
    applied equally. Independent site rates follow a gamma distribution with
    the entered mean and 50% coefficient of variation. Recruitment is Poisson
    conditional on the active site rates. A common lognormal cost factor has
    median one and log standard deviation 0.15. The budget caps enrolment after
    fixed site costs. Optional opening groups use historical country ramps.
    An effective recruitment rate benchmark already includes start-up exposure,
    so it replaces the site-opening and site-rate components for that scenario.
    """
    if (sites < 0 or extra_delay < 0 or cost_multiplier <= 0 or rate_multiplier < 0 or draws <= 0
            or not 1 <= assumptions.months <= 120 or not 1 <= opening_span <= 120):
        raise ValueError("Simulation requires valid assumptions and a recruitment window of 1–120 months.")
    if not sites:
        zero = np.zeros(assumptions.months + 1, dtype=int)
        budget_floor = assumptions.target * assumptions.per_participant
        budget_shortfall = float(assumptions.budget < budget_floor)
        return RecruitmentRisk(zero, zero, zero, 0.0, 1.0, budget_shortfall)
    rng = np.random.default_rng(seed)
    if effective_rate_quantiles is not None:
        lo, median, hi = effective_rate_quantiles
        if not 0 < lo <= median <= hi or not np.isfinite(hi) or opening_groups:
            raise ValueError("The effective rate comparison needs compatible rate and timing inputs.")
        z = rng.standard_normal(draws)
        # A split lognormal matches the three published trial-level quantiles.
        spread = np.where(z < 0, np.log(median / lo), np.log(hi / median)) / ndtri(0.75)
        rates = sites * median * rate_multiplier * np.exp(z * spread)
        active_rates = rates[:, None] * (np.arange(assumptions.months) >= extra_delay)
    else:
        if opening_groups:
            if sum(count for count, _ in opening_groups) != sites:
                raise ValueError("Opening groups must cover the planned site total.")
            opened = sum(rng.multinomial(count, profile, size=draws) for count, profile in opening_groups)
        else:
            opened = rng.multinomial(sites, [1 / opening_span] * opening_span, size=draws)
        cohorts = rng.gamma(4.0 * opened, float(assumptions.per_site_month) * rate_multiplier / 4)
        month = np.arange(assumptions.months) - extra_delay
        active_rates = cohorts.cumsum(axis=1)[:, month.clip(0, opened.shape[1] - 1)] * (month >= 0)
    shocked_cost = cost_multiplier * rng.lognormal(mean=0, sigma=0.15, size=draws)
    arrivals = rng.poisson(active_rates).cumsum(axis=1)
    room = assumptions.budget / shocked_cost - sites * assumptions.startup
    if assumptions.per_participant:
        ceiling = np.floor(np.maximum(room, 0) / assumptions.per_participant)
    else:
        ceiling = np.where(room >= 0, assumptions.target, 0)
    supported = np.minimum(arrivals, np.minimum(ceiling[:, None], assumptions.target))
    lower, median, upper = np.quantile(supported, [0.1, 0.5, 0.9], axis=0, method="inverted_cdf").astype(int)
    return RecruitmentRisk(
        np.r_[0, lower], np.r_[0, median], np.r_[0, upper],
        float(np.mean(supported[:, -1] >= assumptions.target)),
        float(np.mean(arrivals[:, -1] < assumptions.target)),
        float(np.mean(ceiling < assumptions.target)),
    )
