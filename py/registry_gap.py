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
             draws: int = DRAWS) -> tuple[pd.DataFrame, dict]:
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
    return frame[["cause_code", *frame.columns.drop("cause_code")]], summaries


def estimated_activity(path: Path = OUT_PATH, exclude_countries=()) -> pd.DataFrame:
    """Middle estimate of missing placements as activity rows, spread evenly over the window's years.

    The rows share the trial-activity schema, so the dashboard adds them to registry counts. Countries in
    ``exclude_countries`` already have their other registries imported and get no estimate.
    """
    from .global_health_sources import DISEASE_PATTERNS

    columns = ["country_iso3", "year", "cause_code", "cause_name", "phase", "study_type", "trial_sites",
               "study_country_placements", "registry", "withdrawn_excluded"]
    if not path.exists():
        return pd.DataFrame(columns=columns)
    frame = pd.read_parquet(path, columns=["cause_code", "country_iso3", "missing_mid"])
    frame = frame[(frame["cause_code"] != ALL) & (frame["missing_mid"] > 0)
                  & ~frame["country_iso3"].isin(list(exclude_countries))]
    years = list(range(WINDOW[0], WINDOW[1] + 1))
    rows = frame.loc[frame.index.repeat(len(years))].reset_index(drop=True)
    rows["year"] = years * len(frame)
    rows["trial_sites"] = rows["missing_mid"] / len(years)
    rows["study_country_placements"] = rows["trial_sites"]
    rows["cause_name"] = rows["cause_code"].map(lambda code: DISEASE_PATTERNS.get(code, (code,))[0])
    return rows.assign(phase="Not recorded", study_type="INTERVENTIONAL", registry=ESTIMATED_REGISTRY,
                       withdrawn_excluded=True)[columns]


def run(out_path: Path = OUT_PATH, summary_path: Path = SUMMARY_PATH) -> dict:
    have, by_cause, burden = inputs()
    frame, summaries = estimate(have, by_cause, burden)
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


if __name__ == "__main__":
    main()
