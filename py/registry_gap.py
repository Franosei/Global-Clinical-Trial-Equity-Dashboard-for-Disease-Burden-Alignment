"""Estimate interventional trials missing from the dashboard because they sit in other registries.

The dashboard counts ClinicalTrials.gov only. For each country, this module simulates how many
trials started in the estimate window are registered elsewhere, then recomputes trial shares,
equity ratios and the alignment score with those trials added. Results carry 90% ranges.

    missing = registry trials added in the window x interventional share x 33-disease share
              x (1 - overlap with ClinicalTrials.gov)

Registry totals are documented in ``EVIDENCE``. Ranges marked "assumed" are judgement, not
measurement, and the evidence tier of every country says which kind it is.

Missing trials are known by country, not by facility, so they change country activity only.
Each country's missing trials are split across diseases in proportion to that country's own
ClinicalTrials.gov disease mix, shrunk towards the global mix (``PRIOR_TRIALS`` pseudo-trials)
so that countries with few or no trials still receive a plausible mix. Burden comes from the
WHO estimates already in the gold layer.

Run ``python -m py.registry_gap`` after ``py.indices``.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
FACILITY_PATH = ROOT / "data" / "clean" / "ctgov_facilities.parquet"
GOLD_PATH = ROOT / "data" / "gold" / "country_interval_disease.parquet"
OUT_PATH = ROOT / "data" / "clean" / "registry_gap.parquet"
SUMMARY_PATH = ROOT / "data" / "clean" / "registry_gap.json"
DRAWS_PATH = ROOT / "data" / "clean" / "registry_gap_draws.parquet"
WEIGHTS_PATH = ROOT / "data" / "clean" / "registry_gap_weights.parquet"
PROFILES_PATH = ROOT / "data" / "clean" / "registry_gap_profiles.parquet"
# WHO Global Observatory on Health R&D, "Number of clinical trials by year, country, WHO region and income group":
# trials by country and year (first enrolment, else registration), from WHO ICTRP. Columns: country (name or
# ISO3), year, trials. The Observatory offers no download, so the file is filled from its chart.
WHO_COUNTS_PATH = ROOT / "data" / "reference" / "who_observatory_trials_by_country_year.csv"
WHO_SOURCE = ("https://www.who.int/observatories/global-observatory-on-health-research-and-development/monitoring/"
              "number-of-clinical-trials-by-year-country-who-region-and-income-group")
SAVED_DRAWS = 1000

WINDOW = (2021, 2025)
DRAWS = 20_000
SEED = 20261223
PRIOR_TRIALS = 10.0
SECURE = 0.95
ALL = "ALL"
ESTIMATED_REGISTRY = "Other registries (estimated)"
# Dashboard trials 2000-2019 / all interventional ClinicalTrials.gov trials 2000-2019: the share of
# registered interventional trials that fall in the 33 tracked diseases.
DISEASE_SHARE = 64401 / 245999

AFRICA = frozenset(
    "DZA AGO BEN BWA BFA BDI CPV CMR CAF TCD COM COG COD CIV DJI EGY GNQ ERI SWZ ETH GAB GMB GHA GIN "
    "GNB KEN LSO LBR LBY MDG MWI MLI MRT MUS MAR MOZ NAM NER NGA RWA STP SEN SYC SLE SOM ZAF SSD SDN "
    "TZA TGO TUN UGA ZMB ZWE".split())
EUROPE = frozenset(
    "AUT BEL BGR HRV CYP CZE DNK EST FIN FRA GRC HUN IRL ITA LVA LTU LUX MLT NLD POL PRT ROU SVK SVN "
    "ESP SWE ISL NOR GBR".split())

TIER_A = "A: direct published evidence"
TIER_B = "B: registry totals, partly assumed"
TIER_AFRICA = "C: Africa-wide total, country split assumed"
TIER_EUROPE = "C: regional range"
TIER_D = "D: no registry evidence, assumed 0-50%"

# Every registry figure the model uses. ``source`` cites the published figures; ``assumed`` names the ranges
# that are judgement around them; ``unsourced`` names figures presented as measurements that still lack a
# citation. Validation warns while any entry has no source or an unsourced figure.
NEJM_2016 = ("Zarin DA, Tse T, Williams RJ, Rajakannan T. Update on Trial Registration 11 Years after the ICMJE "
             "Policy Was Established. N Engl J Med. doi:10.1056/NEJMsr1601330 (trials on two registries: 14% for "
             "India, 29.1% for Germany, 0.5% for Iran)")
SABERWAL_2024 = "Saberwal, J Biosci 2024 (size of each registry)"
WHO_OBSERVATORY = ("WHO Global Observatory on Health R&D (totals: China 80,333, Japan 57,754, "
                   "against 157,618 for the USA)")
EVIDENCE = {
    "SHARE": dict(registry="ClinicalTrials.gov",
                  figure="64,401 dashboard trials of 245,999 interventional trials started 2000-2019 (26%)",
                  source="ClinicalTrials.gov analysis (245,999 interventional trials started 2000-2019)",
                  assumed=None, unsourced=None),
    "IND": dict(registry="Clinical Trials Registry - India (CTRI)",
                figure="98,000-106,000 registrations by the end of the window, less 22,000-32,000 before it; "
                       "60-77% interventional; 10-18% also on ClinicalTrials.gov",
                source="Frontiers in Pharmacology (21,739 trials in 2020); Indian J Med Ethics (59,532 in 2023); "
                       "CTRI (123,503, latest count); " + NEJM_2016,
                assumed="the end-of-window range of 98,000-106,000 lies between the 2023 and latest counts; "
                        "the overlap range of 10-18% is set around the published 14%",
                unsourced="interventional share of 60-77%"),
    "CHN": dict(registry="Chinese Clinical Trial Registry (ChiCTR) and other Chinese registration",
                figure="all Chinese trials are 2.2-4.5 times the ClinicalTrials.gov count",
                source="medRxiv preprint (5,841 domestic randomised trials on ChiCTR in 2023, 1,817 on "
                       "ClinicalTrials.gov); " + WHO_OBSERVATORY,
                assumed="the 2.2-4.5 multiplier range is set around the published ratios", unsourced=None),
    "JPN": dict(registry="Japanese registries (jRCT, UMIN-CTR, JAPIC, JMACCT)",
                figure="all Japanese trials are 3-7 times the ClinicalTrials.gov count",
                source=WHO_OBSERVATORY,
                assumed="the 3-7 multiplier range is set around the published total", unsourced=None),
    "IRN": dict(registry="Iranian Registry of Clinical Trials (IRCT)",
                figure="15,000-25,000 trials in the window; 85-100% interventional; 0.5% overlap",
                source=NEJM_2016, assumed=None,
                unsourced="15,000-25,000 trials in the window; 85-100% interventional"),
    "BRA": dict(registry="Brazilian Clinical Trials Registry (ReBEC)",
                figure="14,783 records; 35-60% in the window; 80-95% interventional; 5-30% overlap",
                source=SABERWAL_2024,
                assumed="share in the window, interventional share and overlap ranges", unsourced=None),
    "THA": dict(registry="Thai Clinical Trials Registry (TCTR)",
                figure="9,329 records; 40-65% in the window; 75-95% interventional; 5-30% overlap",
                source=SABERWAL_2024,
                assumed="share in the window, interventional share and overlap ranges", unsourced=None),
    "KOR": dict(registry="Clinical Research Information Service (CRIS)",
                figure="10,000 records; 35-50% in the window; 55-75% interventional; 5-30% overlap",
                source=None, assumed="share in the window, interventional share and overlap ranges",
                unsourced="10,000 records"),
    "DEU": dict(registry="German Clinical Trials Register (DRKS)",
                figure="16,726 records; 40-60% in the window; 45-65% interventional; 25-33% overlap; "
                       "plus 5-30% of the ClinicalTrials.gov count for EU-only drug trials",
                source=SABERWAL_2024 + "; " + NEJM_2016,
                assumed="share in the window and interventional share; the overlap range of 25-33% is set "
                        "around the published 29.1%; the EU-only drug-trial addition", unsourced=None),
    "AUS/NZL": dict(registry="Australian New Zealand Clinical Trials Registry (ANZCTR)",
                    figure="25,584 records; 28-42% in the window; 75-92% interventional; 5-20% overlap; "
                           "split 85% Australia, 15% New Zealand",
                    source=SABERWAL_2024,
                    assumed="share in the window, interventional share, overlap and the country split",
                    unsourced=None),
    "AFRICA": dict(registry="Pan African Clinical Trials Registry (PACTR)",
                   figure="4,659 records; 45-65% in the window; 90-100% interventional; 2-15% overlap; "
                          "30-70% Egypt, the rest split by ClinicalTrials.gov activity",
                   source=SABERWAL_2024,
                   assumed="share in the window, interventional share, overlap and the country split",
                   unsourced=None),
    "EUROPE": dict(registry="EU Clinical Trials Register and CTIS",
                   figure="all trials are 1.1-1.6 times the ClinicalTrials.gov count",
                   source=None, assumed="the whole range", unsourced=None),
    "USA": dict(registry="ClinicalTrials.gov",
                figure="0-6% of US trials are registered elsewhere only",
                source=None, assumed="the whole range", unsourced=None),
}


def inputs(facility_path: Path = FACILITY_PATH, gold_path: Path = GOLD_PATH,
           window: tuple[int, int] = WINDOW) -> tuple[pd.Series, pd.DataFrame, pd.DataFrame]:
    """Trials per country (all diseases), placements per country and disease, and burden per country and disease.

    The all-disease count is unique trial-country pairs in the facility listings. The per-disease counts are
    the gold layer's study-country placements, so that they match the dashboard's own figures.
    """
    gold = pd.read_parquet(gold_path, columns=["country_iso3", "interval_start", "cause_code", "burden_dalys",
                                               "trial_sites"])
    gold = gold[gold["interval_start"] == window[0]]
    burden = gold.pivot_table(index="country_iso3", columns="cause_code", values="burden_dalys",
                              aggfunc="sum", fill_value=0.0).sort_index()
    facilities = pd.read_parquet(facility_path, columns=["nct_id", "country_iso3", "year", "cause_code"])
    facilities = facilities[facilities["year"].between(*window)].astype({"country_iso3": str})
    have = (facilities.drop_duplicates(["nct_id", "country_iso3"]).groupby("country_iso3").size()
            .reindex(burden.index).fillna(0).astype(float))
    by_cause = (gold.pivot_table(index="country_iso3", columns="cause_code", values="trial_sites",
                                 aggfunc="sum", fill_value=0.0)
                .reindex(index=burden.index, columns=burden.columns).fillna(0).astype(float))
    return have, by_cause, burden


def simulate_missing(have: pd.Series, rng: np.random.Generator, draws: int = DRAWS) -> tuple[np.ndarray, dict]:
    """Missing trials per draw and country (draws x countries) and the evidence tier of each country.

    The order of random draws is fixed so that a given seed always reproduces the same estimate.
    """
    def uniform(low, high):
        return rng.uniform(low, high, draws)

    share = DISEASE_SHARE
    add = {
        "IND": (uniform(98e3, 106e3) - uniform(22e3, 32e3)) * uniform(.60, .77) * share * uniform(.15, .70)
               * (1 - uniform(.10, .18)),
        "CHN": have.get("CHN", 0) * (uniform(2.2, 4.5) - 1),
        "JPN": have.get("JPN", 0) * (uniform(3, 7) - 1),
        "IRN": uniform(15e3, 25e3) * uniform(.85, 1) * share * uniform(.4, 1) * .995,
        "BRA": 14783 * uniform(.35, .60) * uniform(.80, .95) * share * uniform(.4, 1) * (1 - uniform(.05, .30)),
        "THA": 9329 * uniform(.40, .65) * uniform(.75, .95) * share * uniform(.4, 1) * (1 - uniform(.05, .30)),
        "KOR": 10000 * uniform(.35, .50) * uniform(.55, .75) * share * uniform(.4, 1) * (1 - uniform(.05, .30)),
        "DEU": 16726 * uniform(.40, .60) * uniform(.45, .65) * share * uniform(.4, 1) * (1 - uniform(.25, .33))
               + have.get("DEU", 0) * uniform(.05, .30),
    }
    anzctr = 25584 * uniform(.28, .42) * uniform(.75, .92) * share * uniform(.5, 1) * (1 - uniform(.05, .20))
    add["AUS"], add["NZL"] = anzctr * .85, anzctr * .15
    pactr = 4659 * uniform(.45, .65) * uniform(.9, 1) * share * uniform(.6, 1.5) * (1 - uniform(.02, .15))
    egypt = uniform(.3, .7)
    rest = [c for c in have.index if c in AFRICA and c != "EGY"]
    weights = (have[rest] + 1) / (have[rest] + 1).sum()
    add["EGY"] = pactr * egypt
    for country in rest:
        add[country] = pactr * (1 - egypt) * weights[country]
    europe = uniform(1.1, 1.6) - 1
    tier = {}
    for country in have.index:
        if country in ("IND", "CHN"):
            tier[country] = TIER_A
        elif country in ("JPN", "IRN", "BRA", "THA", "KOR", "DEU", "AUS", "NZL"):
            tier[country] = TIER_B
        elif country in AFRICA:
            tier[country] = TIER_AFRICA
        elif country in EUROPE:
            tier[country] = TIER_EUROPE
            add[country] = have[country] * europe
        elif country == "USA":
            tier[country] = TIER_A
            add[country] = have[country] * uniform(0, .06)
        else:
            tier[country] = TIER_D
            add[country] = have[country] * uniform(0, .5)
    missing = np.column_stack([np.broadcast_to(add.get(c, 0.0), draws) for c in have.index])
    return missing, tier


def alignment(shares: np.ndarray, burden_share: np.ndarray) -> np.ndarray:
    return 100 * (1 - .5 * np.abs(shares - burden_share).sum(-1))


def summarise(have: np.ndarray, missing: np.ndarray, burden: np.ndarray, countries: pd.Index,
              tier: dict) -> tuple[pd.DataFrame, dict]:
    """Country table and headline figures for one cohort, from simulated missing trials."""
    total = have + missing
    shares = total / total.sum(1, keepdims=True)
    burden_share = burden / burden.sum()
    now = have / have.sum() if have.sum() else np.zeros_like(have)
    q = lambda values: np.percentile(values, [5, 50, 95], axis=0)  # noqa: E731
    m5, m50, m95 = q(missing)
    s5, s50, s95 = q(shares)
    safe_burden = np.where(burden_share > 0, burden_share, np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        c5, c50, c95 = q(100 * (1 - have / total))
    ratio = lambda share: share / safe_burden  # noqa: E731
    under = np.where(burden_share > 0, (shares < burden_share).mean(0), np.nan)
    table = pd.DataFrame({
        "country_iso3": countries, "trials_have": have.astype(int),
        "missing_low": m5, "missing_mid": m50, "missing_high": m95,
        "pct_missing_low": c5, "pct_missing_mid": c50, "pct_missing_high": c95,
        "burden_share": burden_share, "trial_share_now": now,
        "trial_share_adj_low": s5, "trial_share_adj_mid": s50, "trial_share_adj_high": s95,
        "equity_now": ratio(now), "equity_adj_low": ratio(s5), "equity_adj_mid": ratio(s50),
        "equity_adj_high": ratio(s95), "prob_under_represented": under,
        "evidence": [tier[c] for c in countries],
    })
    with_burden = table[table["burden_share"] > 0]
    now_under = with_burden["equity_now"] < 1
    secure = with_burden["prob_under_represented"] >= SECURE
    totals = total.sum(1)
    summary = {
        "trials_have": int(have.sum()),
        "missing": np.percentile(totals - have.sum(), [5, 50, 95]).round(1).tolist(),
        "coverage": np.percentile(have.sum() / totals, [5, 50, 95]).round(4).tolist(),
        "alignment_now": round(float(alignment(now, burden_share)), 2),
        "alignment_adjusted": np.percentile(alignment(shares, burden_share), [5, 50, 95]).round(2).tolist(),
        "countries_under_now": int(now_under.sum()),
        "countries_securely_under": int((now_under & secure).sum()),
        "no_longer_secure": with_burden.loc[now_under & ~secure, "country_iso3"].tolist(),
        # At parity or above today, but below it in at least SECURE of draws once others gain trials.
        "newly_under": with_burden.loc[~now_under & secure, "country_iso3"].tolist(),
    }
    return table, summary


def disease_weights(by_cause: pd.DataFrame) -> np.ndarray:
    """Each country's disease mix, shrunk towards the global mix; rows sum to 1."""
    counts = by_cause.to_numpy()
    world = counts.sum(0) / counts.sum()
    return (counts + PRIOR_TRIALS * world) / (counts.sum(1, keepdims=True) + PRIOR_TRIALS)


def estimate(have: pd.Series, by_cause: pd.DataFrame, burden: pd.DataFrame, seed: int = SEED,
             draws: int = DRAWS, return_draws: bool = False):
    """Country tables and summaries per disease; with ``return_draws``, also the draws and disease weights."""
    rng = np.random.default_rng(seed)
    missing, tier = simulate_missing(have, rng, draws)
    countries = have.index
    tables, summaries = [], {}
    table, summaries[ALL] = summarise(have.to_numpy(), missing, burden.sum(1).to_numpy(), countries, tier)
    tables.append(table.assign(cause_code=ALL))
    weights = disease_weights(by_cause)
    for j, cause in enumerate(by_cause.columns):
        # The dashboard compares shares among countries with a burden estimate for the disease; so does this.
        keep = burden[cause].to_numpy() > 0
        table, summaries[cause] = summarise(by_cause[cause].to_numpy()[keep], missing[:, keep] * weights[keep, j],
                                            burden[cause].to_numpy()[keep], countries[keep], tier)
        tables.append(table.assign(cause_code=cause))
    frame = pd.concat(tables, ignore_index=True)
    frame = frame[["cause_code", *frame.columns.drop("cause_code")]]
    if return_draws:
        return frame, summaries, missing, pd.DataFrame(weights, index=countries, columns=by_cause.columns)
    return frame, summaries


# The estimate is measured for one window; other years need a year profile. The share of trials registered only
# elsewhere changes over time (India's ClinicalTrials.gov placements stayed flat at 53-123 a year since 2007 while
# CTRI grew from about 1,550 registrations a year before 2021 to about 21,000 a year after 2023), so each year has
# its own ratio, estimated by MCMC from WHO Global Observatory counts by region and year (``py.registry_ratio``).
# A country's estimate in a year is its registry placements that year times its region's ratio that year, scaled
# so the window keeps its estimate; a country with no placements follows its disease's yearly registry total.
# Where WHO counts by country and year are loaded, they set that country's profile directly (``who_profiles``).
def year_shares(registry: pd.DataFrame, cause: str, window: tuple[int, int] = WINDOW) -> pd.DataFrame:
    """Each country's registry placements by year over its placements in the window (countries x years).

    This is the profile before the yearly ratio is applied (see :func:`apply_ratio`); rows sum to 1 over the window.
    """
    rows = registry[registry["cause_code"] == cause]
    counts = rows.pivot_table(index="country_iso3", columns="year", values="trial_sites", aggfunc="sum",
                              fill_value=0.0)
    if counts.empty:
        return counts
    in_window = [year for year in counts.columns if window[0] <= year <= window[1]]
    have = counts[in_window].sum(1)
    span = window[1] - window[0] + 1
    totals = counts.sum(0)
    mean_window = totals[in_window].sum() / span if in_window else 0.0
    trend = totals / mean_window / span if mean_window > 0 else totals * 0.0
    shares = counts.div(have.where(have > 0), axis=0)
    return shares.where(have > 0, other=pd.DataFrame([trend] * len(counts), index=counts.index))


def who_profiles(path: Path = WHO_COUNTS_PATH, window: tuple[int, int] = WINDOW) -> pd.DataFrame:
    """Each country's year profile from WHO counts: its trials in a year over its trials in the window.

    Rows are countries, columns years; each row sums to 1 over the window. A country needs WHO counts for every
    window year. The profile covers all diseases together, so each disease is assumed to keep its share of a
    country's trials over time.
    """
    from .geography import country_code

    if not path.exists():
        return pd.DataFrame()
    counts = pd.read_csv(path)
    missing = {"country", "year", "trials"} - set(counts.columns)
    if missing:
        raise ValueError(f"{path.name} needs columns country, year and trials; missing {', '.join(sorted(missing))}")
    counts["country_iso3"] = [value if isinstance(value, str) and len(value) == 3 and value.isupper()
                              else country_code(str(value)) for value in counts["country"]]
    unmapped = sorted(counts.loc[counts["country_iso3"].isna(), "country"].astype(str).unique())
    if unmapped:
        raise ValueError(f"Unrecognised countries in {path.name}: {', '.join(unmapped[:10])}")
    if counts.empty:
        return pd.DataFrame()
    counts["trials"] = pd.to_numeric(counts["trials"], errors="raise").clip(lower=0)
    table = counts.pivot_table(index="country_iso3", columns="year", values="trials", aggfunc="sum")
    years = list(range(window[0], window[1] + 1))
    complete = table.reindex(columns=years).notna().all(1)
    table = table.reindex(columns=sorted(set(table.columns) | set(years)))[complete].fillna(0)
    if table.empty:
        return pd.DataFrame()
    window_total = table[years].sum(1)
    table = table[window_total > 0]
    return table.div(window_total[window_total > 0], axis=0)


def apply_profiles(shares: pd.DataFrame, profiles: pd.DataFrame | None) -> pd.DataFrame:
    """Replace assumed-ratio shares with WHO year profiles for the countries that have one."""
    if profiles is None or profiles.empty:
        return shares
    columns = sorted(set(shares.columns) | set(profiles.columns))
    shares = shares.reindex(columns=columns).fillna(0.0)
    covered = shares.index.intersection(profiles.index)
    shares.loc[covered] = profiles.reindex(index=covered, columns=columns).fillna(0.0).to_numpy()
    return shares


def _trend(registry: pd.DataFrame, cause: str, years, window: tuple[int, int] = WINDOW) -> pd.Series:
    """The disease's yearly registry total over its window yearly average, divided by the window length."""
    totals = registry.loc[registry["cause_code"] == cause].groupby("year")["trial_sites"].sum()
    span = window[1] - window[0] + 1
    mean_window = totals[(totals.index >= window[0]) & (totals.index <= window[1])].sum() / span
    trend = totals / mean_window / span if mean_window else totals * 0.0
    return trend.reindex(years).fillna(0.0)


def base_shares(registry: pd.DataFrame, cause: str, countries: pd.Index,
                window: tuple[int, int] = WINDOW) -> pd.DataFrame:
    """:func:`year_shares` for ``countries``; a country with no placements follows the disease's trend."""
    shares = year_shares(registry, cause, window)
    years = sorted(set(shares.columns) | set(range(window[0], window[1] + 1)))
    shares = shares.reindex(columns=years)
    trend = _trend(registry, cause, years, window)
    out = shares.reindex(countries)
    absent = out.isna().all(1)
    out.loc[absent] = np.tile(trend.to_numpy(), (int(absent.sum()), 1))
    return out.fillna(0.0)


def apply_ratio(shares: pd.DataFrame, ratio: np.ndarray | None, window: tuple[int, int] = WINDOW) -> np.ndarray:
    """Weight each year's share by the yearly ratio and rescale so every window sums to 1.

    ``shares`` is countries x years; ``ratio`` countries x years x draws (``None`` keeps the window's ratio in
    every year). Returns countries x years x draws.
    """
    base = shares.to_numpy(float)[:, :, None]
    weighted = base if ratio is None else base * ratio
    in_window = np.array([window[0] <= year <= window[1] for year in shares.columns])
    total = weighted[:, in_window].sum(1, keepdims=True)
    return np.divide(weighted, total, out=np.zeros_like(weighted), where=total > 0)


def ratio_for(countries: pd.Index, years, ratio_frame: pd.DataFrame | None, median: bool = False) -> np.ndarray | None:
    """Yearly ratio for each country from its WHO region's posterior (countries x years x draws)."""
    from .registry_ratio import country_ratio

    if ratio_frame is None or ratio_frame.empty:
        return None
    frame = ratio_frame.median(axis=1).to_frame("median") if median else ratio_frame
    return country_ratio(frame, countries, list(years))


def range_shares(registry: pd.DataFrame, cause: str, start: int, end: int,
                 countries: pd.Index, window: tuple[int, int] = WINDOW,
                 profiles: pd.DataFrame | None = None, ratio: pd.DataFrame | None = None) -> pd.DataFrame:
    """Share of each country's window estimate that falls in a year range, for every ratio draw.

    Returns countries x draws (one column when no ratio is given). Countries with a WHO country profile follow
    it in every draw.
    """
    shares = base_shares(registry, cause, countries, window)
    if shares.empty:
        return pd.DataFrame(0.0, index=countries, columns=["draw_0"])
    weighted = apply_ratio(shares, ratio_for(countries, shares.columns, ratio), window)
    in_range = np.array([start <= year <= end for year in shares.columns])
    picked = pd.DataFrame(weighted[:, in_range].sum(1), index=countries,
                          columns=[f"draw_{k}" for k in range(weighted.shape[2])])
    if profiles is not None and not profiles.empty:
        covered = countries.intersection(profiles.index)
        years = [year for year in profiles.columns if start <= year <= end]
        picked.loc[covered] = np.repeat(profiles.loc[covered, years].sum(1).to_numpy()[:, None],
                                        picked.shape[1], axis=1)
    return picked


def estimated_activity(registry: pd.DataFrame, path: Path = OUT_PATH, exclude_countries=(),
                       profiles: pd.DataFrame | None = None, ratio: pd.DataFrame | None = None) -> pd.DataFrame:
    """Middle estimate of missing placements as activity rows for every year.

    Each country's window estimate is spread over years by its registry placements weighted by the posterior
    median yearly ratio of its WHO region (``ratio``), or by its WHO country profile where one is loaded; either
    way the window keeps its total. The rows share the trial-activity schema, so the dashboard adds them to
    registry counts. Countries in ``exclude_countries`` already have their other registries imported.
    """
    from .global_health_sources import DISEASE_PATTERNS

    columns = ["country_iso3", "year", "cause_code", "cause_name", "phase", "study_type", "trial_sites",
               "study_country_placements", "registry", "withdrawn_excluded"]
    if not path.exists() or registry.empty:
        return pd.DataFrame(columns=columns)
    frame = pd.read_parquet(path, columns=["cause_code", "country_iso3", "missing_mid"])
    frame = frame[(frame["cause_code"] != ALL) & (frame["missing_mid"] > 0)
                  & ~frame["country_iso3"].isin(list(exclude_countries))]
    pieces = []
    for cause, rows in frame.groupby("cause_code"):
        missing = rows.set_index("country_iso3")["missing_mid"]
        if registry.loc[registry["cause_code"] == cause].empty:
            continue
        shares = base_shares(registry, cause, missing.index)
        weighted = apply_ratio(shares, ratio_for(missing.index, shares.columns, ratio, median=True))[:, :, 0]
        shares = apply_profiles(pd.DataFrame(weighted, index=shares.index, columns=shares.columns), profiles)
        values = shares.reindex(missing.index).mul(missing, axis=0)
        long = values.stack().rename("trial_sites").reset_index()
        long.columns = ["country_iso3", "year", "trial_sites"]
        pieces.append(long[long["trial_sites"] > 0].assign(cause_code=cause))
    if not pieces:
        return pd.DataFrame(columns=columns)
    rows = pd.concat(pieces, ignore_index=True)
    rows["year"] = rows["year"].astype(int)
    rows["study_country_placements"] = rows["trial_sites"]
    rows["cause_name"] = rows["cause_code"].map(lambda code: DISEASE_PATTERNS.get(code, (code,))[0])
    return rows.assign(phase="Not recorded", study_type="INTERVENTIONAL", registry=ESTIMATED_REGISTRY,
                       withdrawn_excluded=True)[columns]


def range_uncertainty(observed: pd.Series, burden_share: pd.Series, shares: pd.Series, weights: pd.Series,
                      draws: pd.DataFrame, secure: float = SECURE) -> dict:
    """Uncertainty for any year range, from the saved draws of each country's missing window trials.

    ``observed`` and ``burden_share`` are the dashboard's registry placements and burden shares for the selected
    countries; ``shares`` is :func:`range_shares` (countries x ratio draws, or one share per country);
    ``weights`` the country's share of its missing trials in the disease; ``draws`` countries x draws of missing
    window trials. Ratio draws are paired with missing-trial draws in turn, so both uncertainties carry through.
    """
    countries = observed.index
    have = observed.to_numpy(float)
    burden = burden_share.reindex(countries).fillna(0).to_numpy(float)
    window_missing = draws.reindex(countries).fillna(0).to_numpy(float)
    share = shares.reindex(countries).fillna(0).to_numpy(float)
    share = share[:, None] if share.ndim == 1 else share
    share = share[:, np.arange(window_missing.shape[1]) % share.shape[1]]
    weight = weights.reindex(countries).fillna(0).to_numpy(float)[:, None]
    missing = window_missing * weight * share
    total = have[:, None] + missing
    sums = total.sum(0)
    trial_shares = total / np.where(sums > 0, sums, 1)
    now = have / have.sum() if have.sum() else np.zeros_like(have)
    under = (trial_shares < burden[:, None]).mean(1)
    aligned = 100 * (1 - .5 * np.abs(trial_shares - burden[:, None]).sum(0))
    now_under = (now < burden) & (burden > 0)
    is_secure = under >= secure
    return {
        "prob_under_represented": pd.Series(np.where(burden > 0, under, np.nan), index=countries),
        "alignment": np.percentile(aligned, [5, 50, 95]).round(2).tolist(),
        "missing": np.percentile(missing.sum(0), [5, 50, 95]).round(1).tolist(),
        "countries_under_now": int(now_under.sum()),
        "countries_securely_under": int((now_under & is_secure).sum()),
        "no_longer_secure": list(countries[now_under & ~is_secure]),
        "newly_under": list(countries[~now_under & is_secure & (burden > 0)]),
    }


def yearly_ratio(frame: pd.DataFrame, summary_path: Path = SUMMARY_PATH) -> tuple[pd.DataFrame, dict | None]:
    """Fit, or reuse, the MCMC posterior of each WHO region's yearly ratio (see ``py.registry_ratio``).

    The fit takes minutes, so a saved posterior is reused while its inputs (WHO counts, registry counts by year
    and the window estimate) are unchanged.
    """
    import hashlib

    from . import registry_ratio

    who = registry_ratio.region_counts()
    if who.empty:
        return pd.DataFrame(), None
    facilities = pd.read_parquet(FACILITY_PATH, columns=["nct_id", "country_iso3", "year"]).astype(
        {"country_iso3": str})
    ct = (facilities.dropna(subset=["year"]).drop_duplicates(["nct_id", "country_iso3"])
          .groupby(["country_iso3", "year"]).size().unstack(fill_value=0))
    ct.columns = [int(year) for year in ct.columns]
    missing = frame[frame["cause_code"] == ALL].set_index("country_iso3")["missing_mid"]
    ct_region, missing_region = registry_ratio.region_inputs(ct, missing, WINDOW)
    in_window = [year for year in ct.columns if WINDOW[0] <= year <= WINDOW[1]]
    india_have = float(ct.loc["IND", in_window].sum()) if "IND" in ct.index else 0.0
    india_ratio = float(missing.get("IND", 0.0)) / india_have if india_have else None
    india_ct = ct.loc["IND"] if india_ratio else None
    digest = hashlib.sha256()
    for part in (who, ct_region.round(3), missing_region.round(3)):
        digest.update(pd.util.hash_pandas_object(part, index=True).to_numpy().tobytes())
    digest.update(repr((WINDOW, registry_ratio.YEARS, registry_ratio.DRAWS, registry_ratio.SEED,
                        registry_ratio.INDIA_PERIODS, india_ratio and round(india_ratio, 6))).encode())
    fingerprint = digest.hexdigest()[:16]
    previous = json.loads(summary_path.read_text(encoding="utf-8")).get("year_ratio") if summary_path.exists() else None
    if previous and previous.get("fingerprint") == fingerprint and registry_ratio.RATIO_PATH.exists():
        return pd.read_parquet(registry_ratio.RATIO_PATH), previous
    ratio, diagnostics = registry_ratio.fit(ct_region, missing_region, who, WINDOW, india_ct, india_ratio)
    temporary = registry_ratio.RATIO_PATH.with_suffix(".parquet.tmp")
    ratio.to_parquet(temporary)
    temporary.replace(registry_ratio.RATIO_PATH)
    median = registry_ratio.median_ratio(ratio)
    low = ratio.quantile(0.05, axis=1).unstack("year")
    high = ratio.quantile(0.95, axis=1).unstack("year")
    info = {
        "method": "MCMC (NUTS, PyMC): Gaussian random walk on each WHO region's log yearly ratio, fitted to WHO "
                  "Global Observatory trials by region and year and India's CTRI totals by period",
        "source": registry_ratio.REGION_SOURCE,
        "file": str(registry_ratio.REGION_COUNTS_PATH.relative_to(ROOT)),
        "years_observed": [int(max(min(who.columns), registry_ratio.YEARS[0])), int(max(who.columns))],
        "years": [registry_ratio.YEARS[0], registry_ratio.YEARS[-1]],
        "fingerprint": fingerprint,
        "diagnostics": diagnostics,
        "median": {region: {str(year): round(float(value), 3) for year, value in row.items()}
                   for region, row in median.iterrows()},
        "low": {region: {str(year): round(float(value), 3) for year, value in row.items()}
                for region, row in low.iterrows()},
        "high": {region: {str(year): round(float(value), 3) for year, value in row.items()}
                 for region, row in high.iterrows()},
    }
    return ratio, info


def run(out_path: Path = OUT_PATH, summary_path: Path = SUMMARY_PATH) -> dict:
    have, by_cause, burden = inputs()
    frame, summaries, missing, weights = estimate(have, by_cause, burden, return_draws=True)
    timestamps = (pd.read_parquet(FACILITY_PATH, columns=["registry_data_timestamp"])["registry_data_timestamp"]
                  .dropna().astype(str))
    summary = {
        "window": list(WINDOW), "draws": DRAWS, "seed": SEED, "prior_trials": PRIOR_TRIALS,
        "secure_probability": SECURE, "disease_share": DISEASE_SHARE,
        "registry_data_timestamp": timestamps.max() if len(timestamps) else None,
        "computed_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "evidence": EVIDENCE, "by_cause": summaries,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = out_path.with_suffix(".parquet.tmp")
    frame.to_parquet(temporary, index=False)
    temporary.replace(out_path)
    saved = pd.DataFrame(missing[:SAVED_DRAWS].T.astype("float32"), index=have.index,
                         columns=[f"draw_{k}" for k in range(min(SAVED_DRAWS, len(missing)))])
    _, summary["year_ratio"] = yearly_ratio(frame, summary_path)
    profiles = who_profiles()
    summary["year_profile"] = ({"source": WHO_SOURCE, "file": str(WHO_COUNTS_PATH.relative_to(ROOT)),
                                "countries": sorted(profiles.index),
                                "years": [int(profiles.columns.min()), int(profiles.columns.max())]}
                               if not profiles.empty else None)
    profile_frame = profiles.copy()
    profile_frame.columns = [str(year) for year in profile_frame.columns]
    for data, destination in ((saved, DRAWS_PATH), (weights.astype("float32"), WEIGHTS_PATH),
                              (profile_frame, PROFILES_PATH)):
        temporary = destination.with_suffix(".parquet.tmp")
        data.rename_axis("country_iso3").to_parquet(temporary)
        temporary.replace(destination)
    temporary = summary_path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    temporary.replace(summary_path)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.parse_args()
    overall = run()["by_cause"][ALL]
    print(f"Trials in the dashboard: {overall['trials_have']:,}; estimated missing "
          f"{overall['missing'][1]:,.0f} (90% range {overall['missing'][0]:,.0f} to {overall['missing'][2]:,.0f})")
    print(f"Alignment {overall['alignment_now']:.1f} now, {overall['alignment_adjusted'][1]:.1f} adjusted "
          f"({overall['alignment_adjusted'][0]:.1f} to {overall['alignment_adjusted'][2]:.1f})")
    print(f"Under-represented now: {overall['countries_under_now']}; still so with {SECURE:.0%} probability: "
          f"{overall['countries_securely_under']}; no longer secure: {', '.join(overall['no_longer_secure'])}")
    ratio = json.loads(SUMMARY_PATH.read_text(encoding="utf-8")).get("year_ratio")
    if ratio:
        print(f"Yearly ratio by WHO region: {ratio['diagnostics']}")


if __name__ == "__main__":
    main()
