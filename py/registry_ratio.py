"""Year-by-year ratio of trials registered only elsewhere to ClinicalTrials.gov trials, estimated with MCMC.

``py.registry_gap`` estimates each country's missing trials for one window (2021-2025). The share of trials
registered outside ClinicalTrials.gov changes over time: South-East Asia's registrations rose about tenfold after
2014, while Europe's and the Americas' flattened. This module estimates, for each WHO region and year, how the
ratio differs from its window level, so that every year gets its own estimate.

Model, for region R and year t:

    WHO trials[R, t] ~ a[R] x (ClinicalTrials.gov trials[R, t] + missing[R, t] x g[R, t])

* ``missing[R, t]`` is the window's estimate carried to year t at a constant ratio: each country's
  ClinicalTrials.gov trials that year times its window ratio of missing to registry trials (a country with none
  contributes its window yearly average).
* ``g[R, t]`` is the year's ratio relative to the window, normalised so the window's estimate is unchanged.
  ``log g`` follows a Gaussian random walk, so the ratio may drift but not jump without evidence.
* ``a[R]`` absorbs the difference in scope: WHO counts all diseases and observational studies, and counts a
  multi-country trial once per region; the dashboard counts interventional trials in 33 diseases per country.
* Observations are on the log scale, with the chart-reading error and an extra scope error.

India's registry totals by period (CTRI: 21,739 registrations by 2020, 59,532 by 2023 and 123,503 at the latest
count) add a second likelihood on South-East Asia's ratio, through India's estimate for those periods.

Years with no WHO data, such as an incomplete current year, follow the random walk, so their ranges widen.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
REGION_COUNTS_PATH = ROOT / "data" / "reference" / "who_observatory_trials_by_region_year.csv"
RATIO_PATH = ROOT / "data" / "clean" / "registry_gap_year_ratio.parquet"
REGION_SOURCE = ("WHO Global Observatory on Health R&D, Number of clinical trials by year, country, WHO region and "
                 "income group (1999-2026), chart A, read from the published chart (approximate)")
YEARS = list(range(2000, 2027))
DRAWS = 1000
SEED = 20261224
READING_ERROR = 0.10      # relative error of reading a value off the chart
READING_FLOOR = 300       # absolute reading error, trials

# CTRI registrations: cumulative 21,739 by 2020 (Frontiers in Pharmacology), 59,532 by 2023 (Indian J Med
# Ethics), 123,503 at the latest count (CTRI), taken here as the end of 2026. CTRI opened in 2007.
INDIA_PERIODS = (((2007, 2020), 21739, 0.10), ((2021, 2023), 59532 - 21739, 0.10),
                 ((2024, 2026), 123503 - 59532, 0.25))

# WHO regions of member states and the territories that appear in the registry data. Indonesia is kept in
# South-East Asia, where the Observatory's series place it for these years; the French Southern Territories go
# with Réunion.
_REGION_MEMBERS = {
    "AFR": "DZA AGO BEN BWA BFA BDI CPV CMR CAF TCD COM COG CIV COD GNQ ERI SWZ ETH GAB GMB GHA GIN GNB KEN LSO "
           "LBR MDG MWI MLI MRT MUS MOZ NAM NER NGA RWA STP SEN SYC SLE ZAF SSD TGO UGA TZA ZMB ZWE REU MYT ATF",
    "AMR": "ATG ARG BHS BRB BLZ BOL BRA CAN CHL COL CRI CUB DMA DOM ECU SLV GRD GTM GUY HTI HND JAM MEX NIC PAN "
           "PRY PER KNA LCA VCT SUR TTO USA URY VEN PRI GLP MTQ GUF BMU CYM ABW CUW VIR VGB",
    "EMR": "AFG BHR DJI EGY IRN IRQ JOR KWT LBN LBY MAR OMN PAK QAT SAU SOM SDN SYR TUN ARE YEM PSE",
    "EUR": "ALB AND ARM AUT AZE BLR BEL BIH BGR HRV CYP CZE DNK EST FIN FRA GEO DEU GRC HUN ISL IRL ISR ITA KAZ "
           "KGZ LVA LTU LUX MLT MCO MNE NLD MKD NOR POL PRT MDA ROU RUS SMR SRB SVK SVN ESP SWE CHE TJK TUR TKM "
           "UKR GBR UZB FRO GRL GIB JEY GGY IMN VAT ALA",
    "SEAR": "BGD BTN PRK IND IDN MDV MMR NPL LKA THA TLS",
    "WPR": "AUS BRN KHM CHN COK FJI JPN KIR LAO MYS MHL FSM MNG NRU NZL NIU PLW PNG PHL KOR WSM SGP SLB TON TUV "
           "VUT VNM HKG MAC TWN NCL PYF GUM ASM MNP",
}
WHO_REGION = {iso3: region for region, members in _REGION_MEMBERS.items() for iso3 in members.split()}
REGIONS = list(_REGION_MEMBERS)


def region_counts(path: Path = REGION_COUNTS_PATH) -> pd.DataFrame:
    """WHO trials by region and year (regions x years); incomplete years are left out."""
    if not path.exists():
        return pd.DataFrame()
    frame = pd.read_csv(path)
    frame = frame[frame["complete_year"].astype(int) == 1] if "complete_year" in frame else frame
    return frame.pivot_table(index="region", columns="year", values="trials", aggfunc="sum")


def region_inputs(ct: pd.DataFrame, missing: pd.Series, window: tuple[int, int],
                  years: list[int] = YEARS) -> tuple[pd.DataFrame, pd.DataFrame]:
    """ClinicalTrials.gov trials and constant-ratio missing trials by region and year (regions x years).

    ``ct`` is ClinicalTrials.gov trials by country and year (countries x years, all tracked diseases);
    ``missing`` each country's estimated missing trials for the window.
    """
    ct = ct.reindex(columns=years).fillna(0.0)
    in_window = [year for year in years if window[0] <= year <= window[1]]
    have = ct[in_window].sum(1)
    missing = missing.reindex(ct.index.union(missing.index)).fillna(0.0)
    ct = ct.reindex(missing.index).fillna(0.0)
    have = have.reindex(missing.index).fillna(0.0)
    ratio = (missing / have).where(have > 0, 0.0)
    carried = ct.mul(ratio, axis=0)
    # A country with no registry trials in the window carries its window yearly average to every year.
    absent = (have <= 0) & (missing > 0)
    carried.loc[absent] = np.outer(missing[absent] / len(in_window), np.ones(len(years)))
    region = pd.Series(ct.index.map(WHO_REGION), index=ct.index)
    known = region.notna()
    return (ct[known].groupby(region[known]).sum().reindex(REGIONS).fillna(0.0),
            carried[known].groupby(region[known]).sum().reindex(REGIONS).fillna(0.0))


def fit(ct_region: pd.DataFrame, missing_region: pd.DataFrame, who: pd.DataFrame, window: tuple[int, int],
        india_ct: pd.Series | None = None, india_ratio: float | None = None, draws: int = DRAWS,
        seed: int = SEED) -> tuple[pd.DataFrame, dict]:
    """Posterior draws of each region's yearly ratio relative to the window, and fit diagnostics.

    Returns a frame indexed by (region, year) with ``draw_0`` ... columns; each draw's window, weighted by the
    constant-ratio missing trials, averages 1, so the window's estimate is unchanged.
    """
    import arviz as az
    import pymc as pm
    import pytensor.tensor as pt

    years = list(ct_region.columns)
    in_window = np.array([window[0] <= year <= window[1] for year in years])
    C = ct_region.to_numpy(float)
    B = np.maximum(missing_region.to_numpy(float), 1e-6)
    W = who.reindex(index=REGIONS, columns=years).to_numpy(float)
    observed = np.isfinite(W) & (W > 0)
    reading = np.log1p(np.maximum(READING_ERROR, READING_FLOOR / np.where(observed, W, 1.0)))
    n_regions, n_years = C.shape
    sear = REGIONS.index("SEAR")

    with pm.Model():
        tau = pm.HalfNormal("tau", 0.25, shape=n_regions)
        start = pm.Normal("start", 0.0, 1.0, shape=n_regions)
        steps = pm.Normal("steps", 0.0, 1.0, shape=(n_regions, n_years - 1))
        walk = pt.concatenate([start[:, None], start[:, None] + pt.cumsum(steps * tau[:, None], axis=1)], axis=1)
        g = pt.exp(walk)
        level = (B[:, in_window] * g[:, in_window]).sum(1) / B[:, in_window].sum(1)
        ratio = pm.Deterministic("ratio", g / level[:, None])
        log_scale = pm.Normal("log_scale", 0.0, 3.0, shape=n_regions)
        scope = pm.HalfNormal("scope", 0.15, shape=n_regions)
        predicted = pt.log(C + B * ratio) + log_scale[:, None]
        sd = pt.sqrt(reading ** 2 + scope[:, None] ** 2)
        rows, cols = np.nonzero(observed)
        pm.Normal("who", mu=predicted[rows, cols], sigma=sd[rows, cols], observed=np.log(W[rows, cols]))
        if india_ct is not None and india_ratio:
            india = india_ct.reindex(years).fillna(0.0).to_numpy(float) * india_ratio
            log_registry = pm.Normal("log_registry_scale", 0.0, 5.0)
            means, totals, errors = [], [], []
            for (first, last), total, error in INDIA_PERIODS:
                mask = np.array([first <= year <= last for year in years])
                means.append(pt.log((india[mask] * ratio[sear, mask]).sum()))
                totals.append(np.log(total))
                errors.append(error)
            pm.Normal("india", mu=pt.stack(means) + log_registry, sigma=np.array(errors), observed=np.array(totals))
        options = dict(draws=draws, tune=1500, chains=2, cores=1, target_accept=0.95, random_seed=seed,
                       progressbar=False, compute_convergence_checks=False)
        try:
            trace = pm.sample(**options)
        except (ImportError, OSError):
            # Some Windows policies block the freshly compiled C module; Numba compiles in memory instead.
            trace = pm.sample(**options, compile_kwargs={"mode": "NUMBA"})

    posterior = trace.posterior["ratio"].stack(sample=("chain", "draw")).transpose("sample", ...).to_numpy()
    picked = np.linspace(0, posterior.shape[0] - 1, draws).round().astype(int)
    posterior = posterior[picked]                                  # draws x regions x years
    index = pd.MultiIndex.from_product([REGIONS, years], names=["region", "year"])
    frame = pd.DataFrame(posterior.reshape(draws, -1).T.astype("float32"), index=index,
                         columns=[f"draw_{k}" for k in range(draws)])
    summary = az.summary(trace, var_names=["tau", "log_scale", "scope"], kind="diagnostics")
    diagnostics = {
        "max_rhat": round(float(summary["r_hat"].max()), 3),
        "min_ess_bulk": int(summary["ess_bulk"].min()),
        "divergences": int(trace.sample_stats["diverging"].sum()),
        "draws": draws,
    }
    return frame, diagnostics


def country_ratio(frame: pd.DataFrame, countries: pd.Index, years: list[int]) -> np.ndarray:
    """Draws of each country's yearly ratio (countries x years x draws); countries without a region get 1."""
    draws = frame.shape[1]
    out = np.ones((len(countries), len(years), draws), dtype="float32")
    for i, country in enumerate(countries):
        region = WHO_REGION.get(country)
        if region is None:
            continue
        block = frame.loc[region].reindex(years)
        out[i] = np.nan_to_num(block.to_numpy(), nan=1.0)
    return out


def median_ratio(frame: pd.DataFrame) -> pd.DataFrame:
    """Posterior median ratio by region and year (regions x years)."""
    return frame.median(axis=1).unstack("year")
