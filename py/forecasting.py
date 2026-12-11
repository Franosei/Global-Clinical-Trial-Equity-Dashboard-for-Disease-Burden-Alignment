"""Horizon-specific forecasts and retrospective validation for registry activity."""

from __future__ import annotations

from dataclasses import dataclass
from math import ceil

import numpy as np
import pandas as pd

LAST = "Last complete year"
TREND = "Log-linear trend"
CONTEXT = "Registry-context model"
MODELS = (LAST, TREND, CONTEXT)
BACKTEST_WINDOW = 8
MIN_CONTEXT_TESTS = 5
MIN_CONTEXT_PAIRS = 8
MIN_CONTEXT_GAIN = 0.05
INTERVAL_TARGET = 0.8
LATE_PHASES = {"II/III", "III", "III/IV", "IV"}


@dataclass(frozen=True)
class Forecast:
    history: pd.Series
    future: pd.DataFrame
    comparison: pd.DataFrame


def registry_predictors(registry: pd.DataFrame, cause: str) -> pd.DataFrame:
    """Build disjoint comparison activity and disease phase mix, by start year."""
    focus = registry[registry["cause_code"].eq(cause)]
    peers = registry[~registry["nct_id"].isin(focus["nct_id"])]
    other_placements = peers.drop_duplicates(["nct_id", "year", "country_iso3"]).groupby("year").size()
    study_phases = focus[["nct_id", "year", "phase"]].drop_duplicates()
    # Exclude studies with conflicting phase labels instead of allocating them twice.
    study_phases = study_phases[~study_phases.duplicated(["nct_id", "year"], keep=False)]
    known = study_phases[study_phases["phase"].notna() & ~study_phases["phase"].isin(["NA", ""])]
    total = study_phases.groupby("year").size()
    denominator = known.groupby("year").size().reindex(total.index, fill_value=0)
    late = known[known["phase"].isin(LATE_PHASES)].groupby("year").size().reindex(total.index, fill_value=0)
    phase_share = (late / denominator.where(denominator >= 10)).where(denominator >= 0.5 * total)
    context = pd.DataFrame({"Other-disease placements": other_placements, "Later-phase share": phase_share}).sort_index()
    if not context.empty:
        context = context.reindex(range(int(context.index.min()), int(context.index.max()) + 1))
    context["Other-disease growth"] = np.log1p(context["Other-disease placements"]).diff()
    return context


def _context_point(
    log_counts: np.ndarray, features: np.ndarray, origin: int, lead: int, window: int,
) -> tuple[float, int]:
    eligible = np.arange(max(0, origin - window - lead + 1), origin - lead + 1, dtype=int)
    if len(eligible) < MIN_CONTEXT_PAIRS or not np.isfinite(features[origin, 0]):
        return np.nan, 0
    # When phase reporting is sparse, use the independently observed reference
    # series only. Future covariates never enter the direct-horizon regression.
    dimensions = 1
    phase_valid = np.isfinite(features[eligible]).all(axis=1)
    if np.isfinite(features[origin]).all() and phase_valid.sum() >= MIN_CONTEXT_PAIRS:
        eligible, dimensions = eligible[phase_valid], 2
    else:
        eligible = eligible[np.isfinite(features[eligible, 0])]
    if len(eligible) < MIN_CONTEXT_PAIRS:
        return np.nan, 0
    x = features[eligible, :dimensions]
    average = x.mean(axis=0)
    scale = x.std(axis=0)
    informative = scale > 1e-8
    if not informative[0]:
        return np.nan, 0
    standardized = (x[:, informative] - average[informative]) / scale[informative]
    query = features[origin, :dimensions][informative]
    # Clamp the query to training support so an unprecedented activity shock
    # does not produce an unchecked regression extrapolation.
    query = np.clip(query, x[:, informative].min(axis=0), x[:, informative].max(axis=0))
    query = (query - average[informative]) / scale[informative]
    change = log_counts[eligible + lead] - log_counts[eligible]
    ridge = standardized.T @ standardized + 4 * np.eye(standardized.shape[1])
    weights = np.linalg.solve(ridge, standardized.T @ (change - change.mean()))
    prediction = np.expm1(log_counts[origin] + change.mean() + query @ weights)
    return max(float(prediction), 0), int(informative.sum())


def _candidates(
    log_counts: np.ndarray, features: np.ndarray, origin: int, lead: int, lookback: int,
) -> dict:
    recent = log_counts[max(0, origin - lookback + 1):origin + 1]
    x = np.arange(len(recent))
    slope, base = np.polyfit(x, recent, 1)
    trend = max(float(np.expm1(base + slope * (x[-1] + lead))), 0)
    adjusted, factors = _context_point(log_counts, features, origin, lead, max(lookback, 12))
    return {LAST: float(np.expm1(recent[-1])), TREND: trend, CONTEXT: adjusted, "factors": factors}


def _choose(rows: list[dict], current: dict) -> tuple[str, list[dict], dict[str, float]]:
    recent = rows[-BACKTEST_WINDOW:]
    common = [row for row in recent if np.isfinite(row[CONTEXT])]
    can_compare = len(common) >= MIN_CONTEXT_TESTS and np.isfinite(current[CONTEXT])
    window = common if can_compare else recent
    models = MODELS if can_compare else MODELS[:2]

    errors = {
        model: sum(abs(row["actual"] - row[model]) for row in window)
        for model in models
    }
    chosen = TREND if len(window) >= 3 and errors[TREND] + 1e-10 < errors[LAST] else LAST
    if (can_compare and errors[chosen] > 0
            and errors[CONTEXT] <= (1 - MIN_CONTEXT_GAIN) * errors[chosen]):
        recent_half = window[len(window) // 2:]
        if sum(abs(row["actual"] - row[CONTEXT]) for row in recent_half) <= sum(
            abs(row["actual"] - row[chosen]) for row in recent_half
        ):
            chosen = CONTEXT
    actual_total = sum(row["actual"] for row in window)
    wape = {model: err / actual_total if actual_total > 0 else np.nan for model, err in errors.items()}
    return chosen, window, wape


def project_activity(
    annual: pd.DataFrame, cause: str, context: pd.DataFrame, *, last_complete: int, horizon: int = 3, lookback: int = 8,
) -> Forecast:
    """Compare models on matching forecast horizons and calibrate the selection policy."""
    available = annual[annual["year"].le(last_complete)]
    target = available[available["cause_code"].eq(cause)].groupby("year")["trial_sites"].sum()
    if target.empty:
        return Forecast(pd.Series(dtype=float), pd.DataFrame(), pd.DataFrame())
    latest = int(available["year"].max())
    years = np.arange(int(target.index.min()), latest + 1)
    # An empty target is zero only where the snapshot has other records for
    # that year. An entirely absent year indicates a coverage gap.
    history = target.reindex(years).where(np.isin(years, available["year"]), np.nan)
    observed_years = np.isin(years, available["year"])
    history.loc[observed_years] = history.loc[observed_years].fillna(0)
    missing = np.flatnonzero(~observed_years)
    if len(missing):
        history = history.iloc[missing[-1] + 1:]
    history = history.astype(float)
    if len(history) < 4 or not np.isfinite(history).all() or (history < 0).any():
        return Forecast(history, pd.DataFrame(), pd.DataFrame())
    log_counts = np.log1p(history.to_numpy())
    predictors = context.reindex(index=history.index, columns=["Other-disease growth", "Later-phase share"]).to_numpy(float)
    lookback = max(4, lookback)
    forecasts, comparison = [], []
    for lead in range(1, horizon + 1):
        records = []
        honest_errors = []
        for origin in range(3, len(history) - lead):
            values = _candidates(log_counts, predictors, origin, lead, lookback)
            resolved = [row for row in records if row["target_position"] <= origin]
            chosen, _, _ = _choose(resolved, values)
            target_position = origin + lead
            actual = float(history.iloc[target_position])
            honest_errors.append(abs(log_counts[target_position] - np.log1p(values[chosen])))
            records.append(dict(values, target_position=target_position, actual=actual))

        values = _candidates(log_counts, predictors, len(history) - 1, lead, lookback)
        model, window, errors = _choose(records, values)
        point = values[model]
        samples = sorted(honest_errors[-12:])
        lower, upper = np.nan, np.nan
        if len(samples) >= 5:
            radius = samples[ceil((len(samples) + 1) * INTERVAL_TARGET) - 1]
            lower = max(float(np.expm1(np.log1p(point) - radius)), 0)
            upper = float(np.expm1(np.log1p(point) + radius))
        forecasts.append({
            "year": latest + lead, "estimate": point, "lower": lower, "upper": upper, "model": model,
            "benchmark": values[LAST], "context": values[CONTEXT], "factors": values["factors"],
            "calibration_count": len(samples),
        })
        comparison.extend({"horizon": lead, "model": name, "wape": error, "targets": len(window),
                           "selected": name == model} for name, error in errors.items())
    return Forecast(history, pd.DataFrame(forecasts), pd.DataFrame(comparison))
