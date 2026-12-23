import numpy as np
import pandas as pd

from py import registry_gap


def _inputs():
    countries = pd.Index(["CHN", "IND", "USA", "FRA", "NGA", "KEN", "BRA"], name="country_iso3")
    have = pd.Series([600.0, 40, 900, 200, 5, 0, 60], index=countries)
    by_cause = pd.DataFrame({"STROKE": [400.0, 20, 500, 120, 3, 0, 30], "TB": [200.0, 20, 400, 80, 2, 0, 30]},
                            index=countries)
    burden = pd.DataFrame({"STROKE": [30.0, 25, 5, 1, 6, 1, 3], "TB": [10.0, 30, 0.1, 0.05, 20, 8, 2]},
                          index=countries)
    return have, by_cause, burden


def test_same_seed_reproduces_the_estimate():
    have, by_cause, burden = _inputs()
    first, _ = registry_gap.estimate(have, by_cause, burden, seed=7, draws=500)
    second, _ = registry_gap.estimate(have, by_cause, burden, seed=7, draws=500)
    pd.testing.assert_frame_equal(first, second)


def test_ranges_are_ordered_and_missing_trials_are_never_negative():
    have, by_cause, burden = _inputs()
    frame, _ = registry_gap.estimate(have, by_cause, burden, seed=1, draws=2000)
    assert (frame["missing_low"] >= 0).all()
    assert (frame["missing_low"] <= frame["missing_mid"]).all() and (frame["missing_mid"] <= frame["missing_high"]).all()
    valid = frame["equity_adj_mid"].notna()
    assert (frame.loc[valid, "equity_adj_low"] <= frame.loc[valid, "equity_adj_high"]).all()
    assert frame["prob_under_represented"].dropna().between(0, 1).all()


def test_disease_split_keeps_each_countrys_total():
    have, by_cause, burden = _inputs()
    weights = registry_gap.disease_weights(by_cause)
    np.testing.assert_allclose(weights.sum(1), 1)
    # A country with no trials still receives the global disease mix.
    world = by_cause.sum() / by_cause.to_numpy().sum()
    np.testing.assert_allclose(weights[list(by_cause.index).index("KEN")], world.to_numpy())


def test_india_and_africa_gain_trials_and_the_us_barely_moves():
    have, by_cause, burden = _inputs()
    frame, summary = registry_gap.estimate(have, by_cause, burden, seed=3, draws=4000)
    pooled = frame[frame["cause_code"] == registry_gap.ALL].set_index("country_iso3")
    assert pooled.loc["IND", "missing_mid"] > pooled.loc["IND", "trials_have"]
    assert pooled.loc["KEN", "missing_mid"] > 0
    assert pooled.loc["USA", "pct_missing_high"] <= 6
    for result in summary.values():
        assert result["countries_securely_under"] <= result["countries_under_now"]


def test_disease_tables_cover_only_countries_with_burden():
    have, by_cause, burden = _inputs()
    frame, _ = registry_gap.estimate(have, by_cause, burden, seed=5, draws=500)
    stroke = frame[frame["cause_code"] == "STROKE"]
    assert (stroke["burden_share"] > 0).all()
    assert stroke["trials_have"].sum() == by_cause["STROKE"].sum()
    np.testing.assert_allclose(stroke["equity_now"], (stroke["trials_have"] / stroke["trials_have"].sum())
                               / stroke["burden_share"])


def test_estimate_becomes_activity_rows_spread_over_the_window(tmp_path):
    path = tmp_path / "gap.parquet"
    pd.DataFrame({"cause_code": ["ALL", "STROKE", "STROKE", "TB"], "country_iso3": ["IND", "IND", "CHN", "NGA"],
                  "missing_mid": [999.0, 50.0, 25.0, 0.0]}).to_parquet(path)
    rows = registry_gap.estimated_activity(path)
    years = range(registry_gap.WINDOW[0], registry_gap.WINDOW[1] + 1)
    assert set(rows["year"]) == set(years)
    assert rows.groupby("country_iso3")["trial_sites"].sum().to_dict() == {"CHN": 25.0, "IND": 50.0}
    assert (rows["registry"] == registry_gap.ESTIMATED_REGISTRY).all()
    assert (rows["study_type"] == "INTERVENTIONAL").all()
    # Countries whose registries are already imported get no estimate.
    assert set(registry_gap.estimated_activity(path, exclude_countries=("IND",))["country_iso3"]) == {"CHN"}


def test_dashboard_counts_include_the_estimate_but_the_forecast_does_not():
    import app

    token = app._snapshot_token()
    combined = app._annual_cached.__wrapped__(token)
    registry_only = app._registry_annual_cached.__wrapped__(token)
    assert registry_gap.ESTIMATED_REGISTRY not in set(registry_only["registry"])
    if app.REGISTRY_GAP_PATH.exists():
        estimated = combined[combined["registry"] == registry_gap.ESTIMATED_REGISTRY]
        assert len(estimated) and estimated["year"].between(*registry_gap.WINDOW).all()
        assert len(combined) == len(registry_only) + len(estimated)


def test_observed_view_is_the_default_and_counts_registry_records_only():
    import app

    token = app._snapshot_token()
    assert app.DEFAULT_VIEW == app.OBSERVED
    _, observed = app._scope(token, "STROKE", 2021, 2025)
    _, explicit = app._scope(token, "STROKE", 2021, 2025, app.OBSERVED)
    pd.testing.assert_frame_equal(observed, explicit)
    registry_total = app._registry_annual_cached.__wrapped__(token).query(
        "cause_code == 'STROKE' and 2021 <= year <= 2025")
    assert observed["trial_sites"].sum() <= registry_total["trial_sites"].sum()
    if app.REGISTRY_GAP_PATH.exists():
        _, adjusted = app._scope(token, "STROKE", 2021, 2025, app.ADJUSTED)
        _, uncertain = app._scope(token, "STROKE", 2021, 2025, app.UNCERTAINTY)
        assert adjusted["trial_sites"].sum() > observed["trial_sites"].sum()
        pd.testing.assert_frame_equal(adjusted, uncertain)
