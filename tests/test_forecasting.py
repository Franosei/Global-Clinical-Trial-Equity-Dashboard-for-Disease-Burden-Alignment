import numpy as np
import pandas as pd

from py.forecasting import CONTEXT, LAST, project_activity, registry_predictors


def test_registry_predictors_exclude_shared_trials_and_respect_phase_coverage():
    target = [
        (f"target-{number}", "target", 2019, "USA", "III" if number < 4 else "I")
        for number in range(12)
    ]
    records = [
        *target, *target, ("target-0", "other", 2019, "CAN", "III"),
        ("peer-1", "other", 2019, "CAN", "I"), ("peer-1", "third", 2019, "CAN", "I"),
        ("peer-2", "other", 2020, "CAN", "I"), ("peer-2", "other", 2020, "USA", "I"),
        ("target-20", "target", 2020, "USA", "III"),
    ]
    registry = pd.DataFrame(records, columns=["nct_id", "cause_code", "year", "country_iso3", "phase"])

    factors = registry_predictors(registry, "target")

    assert factors["Other-disease placements"].tolist() == [1, 2]
    np.testing.assert_allclose(factors.loc[2020, "Other-disease growth"], np.log(3 / 2))
    assert factors.loc[2019, "Later-phase share"] == 4 / 12
    assert np.isnan(factors.loc[2020, "Later-phase share"])


def test_a_supported_context_signal_can_win_and_uses_only_cutoff_data():
    years = np.arange(1985, 2026)
    signal = np.random.default_rng(38).choice([-0.15, 0.15], len(years))
    counts = np.expm1(8 + np.r_[0.0, np.cumsum(1.3 * signal[:-1])])
    annual = pd.DataFrame({"year": years, "cause_code": "target", "trial_sites": counts})
    context = pd.DataFrame({"Other-disease growth": signal}, index=years)
    cutoff = 2021

    forecast = project_activity(annual, "target", context, last_complete=cutoff)
    annual.loc[annual["year"] > cutoff, "trial_sites"] = 100000
    context.loc[context.index > cutoff, "Other-disease growth"] = 100
    changed = project_activity(annual, "target", context, last_complete=cutoff)

    assert forecast.history.index[-1] == cutoff
    assert forecast.future["year"].tolist() == [2022, 2023, 2024]
    assert forecast.future.iloc[0]["model"] == CONTEXT
    assert (forecast.future["lower"] <= forecast.future["estimate"]).all()
    assert (forecast.future["estimate"] <= forecast.future["upper"]).all()
    pd.testing.assert_frame_equal(forecast.future, changed.future)
    pd.testing.assert_frame_equal(forecast.comparison, changed.comparison)


def test_stable_disease_keeps_benchmark_and_sparse_data_has_no_interval():
    annual = pd.DataFrame({"year": np.arange(2011, 2026), "cause_code": "target", "trial_sites": 30})

    forecast = project_activity(annual, "target", pd.DataFrame(), last_complete=2024)
    assert forecast.future["model"].eq(LAST).all()
    np.testing.assert_allclose(forecast.future["estimate"], 30)

    sparse = project_activity(annual.tail(5), "target", pd.DataFrame(), last_complete=2024)
    assert sparse.future["model"].eq(LAST).all()
    assert sparse.future[["lower", "upper"]].isna().all().all()


def test_an_uncovered_year_breaks_the_series_but_a_covered_zero_is_retained():
    annual = pd.DataFrame({
        "year": [2015, 2017, 2018, 2019, 2020, 2021],
        "cause_code": ["target", "target", "other", "target", "target", "other"],
        "trial_sites": [2, 5, 10, 7, 8, 12],
    })
    forecast = project_activity(annual, "target", pd.DataFrame(), last_complete=2021)

    assert forecast.history.to_dict() == {2017: 5, 2018: 0, 2019: 7, 2020: 8, 2021: 0}
