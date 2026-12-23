"""Combined registry activity and the large-country coverage contract.

ClinicalTrials.gov is the primary source. A WHO ICTRP import, when present,
adds records from other primary registries (by default the Clinical Trials
Registry - India and the Chinese Clinical Trial Registry) that are not also on
ClinicalTrials.gov. Both snapshots share one schema, so every consumer reads
them through :func:`load_trial_activity`.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import yaml


ROOT = Path(__file__).resolve().parents[1]
CLEAN_DIR = ROOT / "data" / "clean"
CTGOV_PATH = CLEAN_DIR / "ctgov_sites.parquet"
ICTRP_PATH = CLEAN_DIR / "ictrp_sites.parquet"
CFG_PATH = ROOT / "config" / "sources.yaml"

ACTIVITY_COLUMNS = ["country_iso3", "year", "cause_code", "cause_name", "phase", "study_type", "trial_sites"]
DEFAULT_LARGE_COUNTRY_POPULATION = 20_000_000


def load_trial_activity(ctgov_path: Path = CTGOV_PATH, ictrp_path: Path = ICTRP_PATH) -> pd.DataFrame:
    """ClinicalTrials.gov activity plus any de-duplicated ICTRP activity.

    Each row carries a ``registry`` column. The ICTRP import has already
    removed records cross-registered on ClinicalTrials.gov, so counts add.
    """
    frames = []
    ctgov = pd.read_parquet(ctgov_path)
    frames.append(ctgov.assign(registry="ClinicalTrials.gov"))
    if ictrp_path.exists():
        ictrp = pd.read_parquet(ictrp_path)
        if "registry" not in ictrp:
            ictrp["registry"] = "WHO ICTRP"
        frames.append(ictrp)
    combined = pd.concat(frames, ignore_index=True)
    if "study_country_placements" in combined:
        combined["study_country_placements"] = combined["study_country_placements"].fillna(combined["trial_sites"])
    return combined


def large_country_min_population() -> int:
    try:
        cfg = yaml.safe_load(CFG_PATH.read_text(encoding="utf-8")) or {}
    except OSError:
        return DEFAULT_LARGE_COUNTRY_POPULATION
    value = (cfg.get("coverage") or {}).get("large_country_min_population", DEFAULT_LARGE_COUNTRY_POPULATION)
    return int(value)


def country_population(who: pd.DataFrame) -> pd.Series:
    """Latest WHO population per country (population repeats across causes)."""
    frame = who.dropna(subset=["population"])
    latest = frame[frame["year"] == frame.groupby("country_iso3")["year"].transform("max")]
    return latest.groupby("country_iso3")["population"].max()


def large_countries_without_trials(trials: pd.DataFrame, who: pd.DataFrame,
                                   min_population: int | None = None) -> pd.Series:
    """Populous countries with no trial activity across all diseases and years.

    Across 33 diseases and more than two decades, no country of this size has
    genuinely hosted zero interventional studies. A zero almost always means a
    country label failed to map, or a registry covering that country is
    missing, so it is treated as a defect rather than a finding. Returns the
    populations of the offending countries, largest first.
    """
    threshold = large_country_min_population() if min_population is None else int(min_population)
    population = country_population(who)
    large = population[population >= threshold]
    activity = pd.to_numeric(trials["trial_sites"], errors="coerce").groupby(trials["country_iso3"].astype(str)).sum()
    missing = [code for code in large.index if activity.get(code, 0) <= 0]
    return large.loc[missing].sort_values(ascending=False)


def describe_missing(missing: pd.Series) -> str:
    return ", ".join(f"{code} ({population / 1e6:.0f}M people)" for code, population in missing.items())
