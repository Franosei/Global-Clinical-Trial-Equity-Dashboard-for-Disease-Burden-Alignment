"""Site overlap screening and conditional trial recruitment simulations."""

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .trial_planning import TrialAssumptions


RECRUITING = {"RECRUITING", "ENROLLING_BY_INVITATION"}
ONGOING = RECRUITING | {"NOT_YET_RECRUITING", "ACTIVE_NOT_RECRUITING", "SUSPENDED"}


@dataclass(frozen=True)
class SiteScreen:
    countries: pd.DataFrame
    protocol_seen: bool


def screen_sites(facilities, cause, start, end, protocol="", newer_study_statuses=None):
    """Check named candidates against current location statuses in the same snapshot."""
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
    eligible = same_disease.loc[same_disease["year"].between(start, end), ["country_iso3", "facility_key"]]
    eligible = eligible.drop_duplicates()
    matches = named[named["nct_id"].eq(protocol)]
    recruiters = same_disease.loc[
        same_disease["latest_study_status"].isin(RECRUITING) & same_disease["nct_id"].ne(protocol)
    ]

    def keys(rows):
        return pd.MultiIndex.from_frame(rows[["country_iso3", "facility_key"]].drop_duplicates())

    sites = keys(eligible)
    competing = sites.isin(keys(recruiters[recruiters["location_status"].isin(RECRUITING)]))
    pending_status = recruiters["location_status"].isna() | recruiters["location_status"].isin(["", "UNKNOWN"])
    newly_recruiting = ~recruiters["overall_status"].isin(RECRUITING) & recruiters["location_status"].isin(
        ["NOT_YET_RECRUITING", "ACTIVE_NOT_RECRUITING", "SUSPENDED"]
    )
    unconfirmed = sites.isin(keys(recruiters[pending_status | newly_recruiting]))
    duplicate = sites.isin(keys(matches[matches["latest_study_status"].isin(ONGOING)]))
    eligible = eligible.assign(
        protocol_overlap=duplicate,
        competing=competing & ~duplicate,
        possible_overlap=unconfirmed & ~duplicate & ~competing,
        candidates=1,
    )
    countries = eligible.groupby("country_iso3").sum(numeric_only=True)
    countries["without_duplicates"] = countries["candidates"] - countries["protocol_overlap"]
    countries["without_competition"] = countries["without_duplicates"] - countries["competing"]
    return SiteScreen(countries, bool(protocol and facilities["nct_id"].eq(protocol).any()))


@dataclass(frozen=True)
class RecruitmentRisk:
    lower: np.ndarray
    median: np.ndarray
    upper: np.ndarray
    reached: float
    budget_infeasible: float


def simulate_recruitment(assumptions: TrialAssumptions, sites: int, extra_delay: int = 0,
                         cost_multiplier: float = 1.0, draws: int = 4000, seed: int = 42,
                         opening_span: int = 3, rate_multiplier: float = 1.0) -> RecruitmentRisk:
    """Evaluate a fixed shortlist under explicit recruitment and cost assumptions.

    Sites open uniformly over the opening span, with any additional delay
    applied equally. Independent site rates follow a gamma distribution with
    the entered mean and 50% coefficient of variation. Recruitment is Poisson
    conditional on the active site rates. A common lognormal cost factor has
    median one and log standard deviation 0.15. The budget caps enrolment after
    fixed site costs. Parameters are scenario assumptions, not fitted effects.
    """
    if (sites < 0 or extra_delay < 0 or cost_multiplier <= 0 or rate_multiplier < 0 or draws <= 0
            or not 1 <= assumptions.months <= 120 or not 1 <= opening_span <= 120):
        raise ValueError("Simulation requires valid assumptions and a recruitment window of 1–120 months.")
    if not sites:
        zero = np.zeros(assumptions.months + 1, dtype=int)
        return RecruitmentRisk(zero, zero, zero, 0.0, 0.0)
    rng = np.random.default_rng(seed)
    opened = rng.multinomial(sites, [1 / opening_span] * opening_span, size=draws)
    cohorts = rng.gamma(4.0 * opened, float(assumptions.per_site_month) * rate_multiplier / 4)
    shocked_cost = cost_multiplier * rng.lognormal(mean=0, sigma=0.15, size=draws)
    month = np.arange(assumptions.months) - extra_delay
    active_rates = cohorts.cumsum(axis=1)[:, month.clip(0, opening_span - 1)] * (month >= 0)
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
        float(np.mean(supported[:, -1] >= assumptions.target)), float(np.mean(room < 0)),
    )
