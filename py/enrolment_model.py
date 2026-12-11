"""Retrospective allocation of actual study totals across listed countries."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from math import ceil

import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp, softmax

REPORTED = "Reported and reconciled"
MISSING = "No country results"
MIN_TRAIN = 24
MIN_CALIBRATION = 12
MIN_TEST = 12
MIN_COUNTRY_TRIALS = 2
MIN_PHASE_TRAIN = 4
MIN_PHASE_TEST = 5
COVERAGE_TARGET = 0.90
MIN_TEST_COVERAGE = 0.80
MIN_SINGLE_TEST = 25
MIN_SINGLE_ACCURACY_BOUND = 0.90


def complete_geography(row: dict) -> bool:
    return bool(
        row["interventional"] and row["status"] == "COMPLETED" and row["completion"]
        and row["actual"] and row["sites"] and not row["unmapped_locations"]
        and "removed_countries" in row and set(row["removed_countries"]) <= row["sites"].keys()
    )


def eligible(row: dict) -> bool:
    return complete_geography(row) and len(row["sites"]) >= 2 and row["phase"] != "NA"


def training_example(row: dict) -> bool:
    return bool(
        eligible(row) and row["audit"] == REPORTED and row["results_posted"]
        and all(iso in row["sites"] or value == 0 for iso, value in row["observed"].items())
    )


def feature_arrays(row: dict) -> tuple[list[str], np.ndarray, np.ndarray]:
    countries = sorted(row["sites"])
    sites = np.asarray([row["sites"][iso] for iso in countries], dtype=float)
    actual_share = np.asarray([row["observed"].get(iso, 0) for iso in countries]) / row["actual"]
    return countries, sites, actual_share


@dataclass
class AllocationModel:
    country_effects: dict[str, float]
    site_coefficient: float
    phase_effects: dict[str, float]
    support: Counter
    phase_support: Counter
    total_range: tuple[int, int]
    geography_range: tuple[int, int]
    earliest_completion: int

    def supports(self, row: dict) -> bool:
        return (
            self.total_range[0] <= row["actual"] <= self.total_range[1]
            and self.geography_range[0] <= len(row["sites"]) <= self.geography_range[1]
            and int(row["completion"][:4]) >= self.earliest_completion
            and self.phase_support[row["phase"]] >= MIN_PHASE_TRAIN
            and all(self.support[iso] >= MIN_COUNTRY_TRIALS for iso in row["sites"])
        )

    def shares(self, countries: list[str], sites: np.ndarray, phase: str) -> np.ndarray:
        effects = [self.country_effects[iso] for iso in countries]
        slope = self.site_coefficient + self.phase_effects[phase]
        return softmax(slope * np.log(sites) + effects)


def fit(training: list[dict]) -> AllocationModel | None:
    support = Counter(iso for row in training for iso in row["sites"])
    country_index = {iso: index for index, iso in enumerate(sorted(support), start=1)}
    phase_support = Counter(row["phase"] for row in training)
    phase_start = len(country_index) + 1
    phase_index = {phase: index for index, phase in enumerate(sorted(phase_support), start=phase_start)}
    arrays = [feature_arrays(row) for row in training]
    trials = [
        (np.asarray([country_index[iso] for iso in countries]), np.log(sites), actual, phase_index[row["phase"]])
        for row, (countries, sites, actual) in zip(training, arrays)
    ]

    def objective(coefs: np.ndarray) -> tuple[float, np.ndarray]:
        # A unit site coefficient and zero country effects recover the site-share
        # benchmark. Shrink sparse effects towards this reference.
        prior = coefs.copy()
        prior[0] -= 1
        gradient = prior.copy()
        gradient[phase_start:] *= 4
        loss = 0.5 * np.dot(prior, gradient)
        for indices, log_sites, actual, phase in trials:
            logits = (coefs[0] + coefs[phase]) * log_sites + coefs[indices]
            log_normalizer = logsumexp(logits)
            residual = np.exp(logits - log_normalizer) - actual
            loss += log_normalizer - np.dot(logits, actual)
            site_gradient = np.dot(residual, log_sites)
            gradient[0] += site_gradient
            gradient[phase] += site_gradient
            gradient[indices] += residual
        return float(loss), gradient

    initial = np.zeros(phase_start + len(phase_index))
    initial[0] = 1
    result = minimize(
        objective, initial, method="L-BFGS-B", jac=True,
        bounds=[(0, None)] + [(None, None)] * (len(initial) - 1),
    )
    if not result.success or not np.isfinite(result.x).all():
        return None
    totals = [row["actual"] for row in training]
    sizes = [len(row["sites"]) for row in training]
    return AllocationModel(
        {iso: float(result.x[index]) for iso, index in country_index.items()}, float(result.x[0]),
        {phase: float(result.x[index]) for phase, index in phase_index.items()},
        support, phase_support, (min(totals), max(totals)), (min(sizes), max(sizes)),
        min(int(row["completion"][:4]) for row in training),
    )


def time_split(rows: list[dict]) -> tuple[list[dict], list[dict], list[dict]]:
    """Assign complete posting dates to strictly ordered partitions."""
    rows = sorted(rows, key=lambda row: (row["results_posted"], row["nct_id"]))
    if len(rows) < MIN_TRAIN + MIN_CALIBRATION + MIN_TEST:
        return rows, [], []
    n = len(rows)
    train_end = max(MIN_TRAIN, min(round(0.55 * n), n - MIN_CALIBRATION - MIN_TEST))
    calibration_end = max(train_end + MIN_CALIBRATION, min(round(0.77 * n), n - MIN_TEST))
    first_calibration = rows[train_end]["results_posted"]
    first_test = rows[calibration_end]["results_posted"]
    return (
        [row for row in rows if row["results_posted"] < first_calibration],
        [row for row in rows if first_calibration <= row["results_posted"] < first_test],
        [row for row in rows if row["results_posted"] >= first_test],
    )


def errors(model: AllocationModel, rows: list[dict]) -> np.ndarray:
    result = []
    for row in rows:
        countries, sites, actual = feature_arrays(row)
        delta = np.abs(model.shares(countries, sites, row["phase"]) - actual)
        result.append((
            delta.max(), delta.sum() / 2, np.abs(sites / sites.sum() - actual).sum() / 2,
            np.abs(1 / len(sites) - actual).sum() / 2,
        ))
    return np.asarray(result)


def validate(rows: list[dict]) -> tuple[AllocationModel | None, dict]:
    training, calibration, test = time_split(rows)
    report = {
        "eligible_reported": len(rows), "training": len(training), "calibration": 0,
        "test": 0, "calibration_available": len(calibration), "test_available": len(test),
        "model_error": None, "site_error": None, "equal_error": None,
        "coverage": None, "radius": None, "gain_lower": None, "state": "Insufficient comparable studies",
        "phase_test": {},
    }
    if len(training) < MIN_TRAIN or len(calibration) < MIN_CALIBRATION or len(test) < MIN_TEST:
        return None, report
    model = fit(training)
    if model is None:
        report["state"] = "Model fit failed"
        return None, report
    calibration = [row for row in calibration if model.supports(row)]
    test = [row for row in test if model.supports(row)]
    report.update(calibration=len(calibration), test=len(test))
    if len(calibration) < MIN_CALIBRATION or len(test) < MIN_TEST:
        report["state"] = "Insufficient geographic or size overlap"
        return None, report

    scores = errors(model, calibration)[:, 0]
    rank = ceil((len(scores) + 1) * COVERAGE_TARGET)
    radius = float(np.sort(scores)[rank - 1])
    evaluation = errors(model, test)
    largest, model_loss, site_loss, equal_loss = evaluation.T
    coverage = float(np.mean(largest <= radius))
    # Resample complete trials. Use the stronger benchmark in each bootstrap
    # replicate so the gain must be supported against both simple allocations.
    rng = np.random.default_rng(17)
    sample = rng.integers(0, len(test), size=(2000, len(test)))
    gain = np.minimum(site_loss[sample].mean(axis=1), equal_loss[sample].mean(axis=1)) - model_loss[sample].mean(axis=1)
    gain_lower = float(np.quantile(gain, 0.10))
    for phase in sorted({row["phase"] for row in test}):
        mask = np.array([row["phase"] == phase for row in test])
        phase_coverage = float(np.mean(largest[mask] <= radius))
        phase_error = float(model_loss[mask].mean())
        phase_site = float(site_loss[mask].mean())
        phase_equal = float(equal_loss[mask].mean())
        n = int(mask.sum())
        report["phase_test"][phase] = {
            "trials": n, "coverage": phase_coverage, "model_error": phase_error,
            "site_error": phase_site, "equal_error": phase_equal,
            "passes": (
                n >= MIN_PHASE_TEST and phase_coverage >= MIN_TEST_COVERAGE
                and phase_error < min(phase_site, phase_equal)
            ),
        }
    report.update(
        model_error=float(model_loss.mean()), site_error=float(site_loss.mean()), equal_error=float(equal_loss.mean()),
        coverage=coverage, radius=radius, gain_lower=gain_lower,
    )
    if coverage < MIN_TEST_COVERAGE:
        report["state"] = "Held-out interval coverage too low"
        return None, report
    if gain_lower <= 0:
        report["state"] = "Improvement over simple allocations uncertain"
        return None, report
    report["state"] = "Estimation enabled"
    return model, report


def allocate(row: dict, model: AllocationModel, radius: float) -> dict[str, tuple[int, int, int]]:
    countries, sites, _ = feature_arrays(row)
    p = model.shares(countries, sites, row["phase"])
    exact = p * row["actual"]
    rounded = np.floor(exact).astype(int)
    remainder = row["actual"] - int(rounded.sum())
    ranked = np.argsort(-(exact - rounded), kind="stable")
    rounded[ranked[:remainder]] += 1
    low = np.floor(np.maximum(0, p - radius) * row["actual"]).astype(int)
    high = np.ceil(np.minimum(1, p + radius) * row["actual"]).astype(int)
    return {iso: (int(point), int(lo), int(hi)) for iso, point, lo, hi in zip(countries, rounded, low, high)}


def single_country_validation(rows: list[dict]) -> dict:
    """Check the single-country inference against later reported trials in each country."""
    by_country = {}
    for row in rows:
        if complete_geography(row) and len(row["sites"]) == 1 and row["audit"] == REPORTED and row["results_posted"]:
            iso = next(iter(row["sites"]))
            by_country.setdefault(iso, []).append(row)
    reports = {}
    for iso, trials in by_country.items():
        trials.sort(key=lambda row: row["results_posted"])
        midpoint = trials[len(trials) // 2]["results_posted"]
        recent = [row for row in trials if row["results_posted"] >= midpoint]
        n = len(recent)
        matches = sum(row["observed"].get(iso) == row["actual"] for row in recent)
        rate = matches / n
        # One-sided 95% Wilson score bound for agreement with reported totals.
        z = 1.6448536269514722
        lower = float((rate + z**2 / (2 * n) - z * np.sqrt(rate * (1 - rate) / n + z**2 / (4 * n**2))) / (1 + z**2 / n))
        phase_trials = Counter(row["phase"] for row in recent)
        phase_errors = {row["phase"] for row in recent if row["observed"].get(iso) != row["actual"]}
        reports[iso] = {
            "tested": n, "matched": matches, "lower": lower,
            "phases": sorted(phase for phase, n in phase_trials.items() if n >= 3 and phase not in phase_errors),
            "passes": n >= MIN_SINGLE_TEST and lower >= MIN_SINGLE_ACCURACY_BOUND,
        }
    return reports


def analyse(snapshot: dict) -> tuple[list[dict], dict]:
    rows = snapshot["records"]
    model, report = validate([row for row in rows if training_example(row)])
    single = single_country_validation(rows)
    report["single_country"] = single
    annotated = []
    for row in rows:
        row = dict(row, estimates={}, estimate_basis=None, decision=row["audit"])
        if not row["interventional"]:
            row["observed"] = {}
            row["decision"] = "Registry study type changed"
        elif row["audit"] == MISSING:
            row["decision"] = "Outside model cohort"
            if complete_geography(row) and len(row["sites"]) == 1:
                iso = next(iter(row["sites"]))
                check = single.get(iso)
                row["decision"] = "Insufficient single-country validation"
                if check and check["passes"] and row["phase"] in check["phases"]:
                    row["estimates"] = {iso: (row["actual"], None, None)}
                    row["estimate_basis"] = "Single listed country"
                    row["decision"] = "Estimated"
            elif eligible(row):
                row["decision"] = report["state"]
                if model and not report["phase_test"].get(row["phase"], {}).get("passes"):
                    row["decision"] = "Insufficient validation for this phase"
                elif model and model.supports(row):
                    row["estimates"] = allocate(row, model, report["radius"])
                    row["estimate_basis"] = "Multi-country model"
                    row["decision"] = "Estimated"
                elif model:
                    row["decision"] = "Outside training support"
        annotated.append(row)
    return annotated, report
