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
