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


def _registry():
    rows = []
    for year, ind, usa in [(2010, 1, 50), (2015, 2, 60), (2021, 2, 80), (2022, 4, 80), (2023, 4, 100),
                           (2024, 6, 100), (2025, 4, 140)]:
        rows += [("IND", year, "STROKE", ind), ("USA", year, "STROKE", usa)]
    return pd.DataFrame(rows, columns=["country_iso3", "year", "cause_code", "trial_sites"])


def test_estimate_keeps_the_window_total_and_assumes_the_same_ratio_without_who_counts(tmp_path):
    path = tmp_path / "gap.parquet"
    pd.DataFrame({"cause_code": ["ALL", "STROKE", "STROKE", "STROKE"], "country_iso3": ["IND", "IND", "USA", "NGA"],
                  "missing_mid": [999.0, 200.0, 25.0, 10.0]}).to_parquet(path)
    rows = registry_gap.estimated_activity(_registry(), path)
    assert (rows["registry"] == registry_gap.ESTIMATED_REGISTRY).all()
    by = rows.groupby(["country_iso3", "year"])["trial_sites"].sum()
    window = rows[rows["year"].between(*registry_gap.WINDOW)].groupby("country_iso3")["trial_sites"].sum()
    np.testing.assert_allclose(window.reindex(["IND", "USA", "NGA"]).to_numpy(), [200, 25, 10])
    # Without WHO counts, India's 200 follow its registry placements in every year: ten per placement.
    assert np.isclose(by[("IND", 2024)], 200 * 6 / 20) and np.isclose(by[("IND", 2010)], 10)
    # Nigeria has no registry placements, so it follows the disease's yearly total (106 of 520 in 2024).
    assert np.isclose(by[("NGA", 2024)], 10 * 106 / 520)
    # Countries whose registries are imported get no estimate.
    excluded = registry_gap.estimated_activity(_registry(), path, exclude_countries=("IND",))
    assert "IND" not in set(excluded["country_iso3"])


def test_range_shares_match_year_shares():
    countries = pd.Index(["IND", "USA", "NGA"])
    shares = registry_gap.range_shares(_registry(), "STROKE", 2021, 2025, countries)["draw_0"]
    np.testing.assert_allclose(shares.to_numpy(), [1, 1, 1])
    earlier = registry_gap.range_shares(_registry(), "STROKE", 2010, 2015, countries)["draw_0"]
    np.testing.assert_allclose(earlier[["IND", "USA"]].to_numpy(), [3 / 20, 110 / 500])


def test_range_uncertainty_is_certain_without_missing_trials():
    countries = pd.Index(["IND", "USA"])
    observed = pd.Series([10.0, 90.0], index=countries)
    burden = pd.Series([0.6, 0.4], index=countries)
    ones = pd.Series(1.0, index=countries)
    zero = pd.DataFrame(np.zeros((2, 50)), index=countries)
    result = registry_gap.range_uncertainty(observed, burden, ones, ones, zero)
    assert result["prob_under_represented"].tolist() == [1.0, 0.0]
    assert result["countries_securely_under"] == result["countries_under_now"] == 1
    large = pd.DataFrame([[1000.0] * 50, [0.0] * 50], index=countries)
    assert registry_gap.range_uncertainty(observed, burden, ones, ones, large)["no_longer_secure"] == ["IND"]


def test_dashboard_estimates_every_year_and_the_forecast_follows_the_view():
    import app

    token = app._snapshot_token()
    registry_only = app._registry_annual_cached.__wrapped__(token)
    assert registry_gap.ESTIMATED_REGISTRY not in set(registry_only["registry"])
    if not app.REGISTRY_GAP_PATH.exists():
        return
    combined = app._annual_cached.__wrapped__(token)
    estimated = combined[combined["registry"] == registry_gap.ESTIMATED_REGISTRY]
    assert estimated["year"].min() < registry_gap.WINDOW[0]
    start, end = registry_gap.WINDOW
    outside = app.render_dashboard("STROKE", [start - 15, start - 6], 0, "Equity gap", token, app.UNCERTAINTY)
    assert "90% range" in outside[5]
    assert "The estimate is measured for" in outside[-1]
    observed = app._activity_forecast.__wrapped__(token, "STROKE", app.OBSERVED)
    adjusted = app._activity_forecast.__wrapped__(token, "STROKE", app.ADJUSTED)
    if not observed.future.empty:
        assert adjusted.future["estimate"].iloc[0] > observed.future["estimate"].iloc[0]


def _who_counts(tmp_path, rows):
    path = tmp_path / "who.csv"
    pd.DataFrame(rows, columns=["country", "year", "trials"]).to_csv(path, index=False)
    return path


def test_who_profiles_read_names_and_codes_and_need_the_whole_window(tmp_path):
    rows = [("India", year, n) for year, n in [(2010, 100), (2021, 600), (2022, 700), (2023, 800), (2024, 900),
                                               (2025, 1000)]]
    rows += [("CHN", 2021, 5), ("CHN", 2022, 5)]  # incomplete window: no profile
    profiles = registry_gap.who_profiles(_who_counts(tmp_path, rows))
    assert list(profiles.index) == ["IND"]
    assert np.isclose(profiles.loc["IND", 2010], 100 / 4000)
    assert np.isclose(profiles.loc["IND", list(range(2021, 2026))].sum(), 1)


def test_who_profiles_reject_unknown_countries(tmp_path):
    import pytest

    with pytest.raises(ValueError, match="Unrecognised"):
        registry_gap.who_profiles(_who_counts(tmp_path, [("Atlantis", 2021, 3)]))


def test_who_profile_replaces_the_assumed_ratio_and_keeps_the_window_total(tmp_path):
    gap = tmp_path / "gap.parquet"
    pd.DataFrame({"cause_code": ["STROKE"], "country_iso3": ["IND"], "missing_mid": [200.0]}).to_parquet(gap)
    rows = [("IND", year, n) for year, n in [(2010, 100), (2015, 200), (2021, 600), (2022, 700), (2023, 800),
                                             (2024, 900), (2025, 1000)]]
    profiles = registry_gap.who_profiles(_who_counts(tmp_path, rows))
    estimate = registry_gap.estimated_activity(_registry(), gap, profiles=profiles)
    by = estimate.set_index("year")["trial_sites"]
    assert np.isclose(by[list(range(2021, 2026))].sum(), 200)
    # WHO shows a tenth of the window's yearly level in 2010, not the assumed ratio's half.
    assert np.isclose(by[2010], 200 * 100 / 4000)
    shares = registry_gap.range_shares(_registry(), "STROKE", 2010, 2015, pd.Index(["IND", "USA"]), profiles=profiles)
    assert np.isclose(shares.loc["IND", "draw_0"], 300 / 4000) and np.isclose(shares.loc["USA", "draw_0"], 110 / 500)



def test_an_empty_who_file_gives_no_profiles(tmp_path):
    path = tmp_path / "who.csv"
    path.write_text("country,year,trials\n", encoding="utf-8")
    assert registry_gap.who_profiles(path).empty
    assert registry_gap.who_profiles(_who_counts(tmp_path, [("CHN", 2021, 5)])).empty


def _ratio(values_by_region):
    """A posterior with one row per (region, year) and the given draws."""
    from py import registry_ratio

    years = list(range(2010, 2027))
    index = pd.MultiIndex.from_product([registry_ratio.REGIONS, years], names=["region", "year"])
    frame = pd.DataFrame(1.0, index=index, columns=["draw_0", "draw_1"])
    for (region, year), draws in values_by_region.items():
        frame.loc[(region, year)] = draws
    return frame


def test_yearly_ratio_moves_other_years_and_keeps_the_window():
    # South-East Asia's ratio in 2010 is a tenth (draw 0) or a fifth (draw 1) of the window's.
    ratio = _ratio({("SEAR", 2010): [0.1, 0.2]})
    countries = pd.Index(["IND", "USA"])
    shares = registry_gap.range_shares(_registry(), "STROKE", 2010, 2010, countries, ratio=ratio)
    np.testing.assert_allclose(shares.loc["IND"].to_numpy(), [0.1 / 20, 0.2 / 20])
    np.testing.assert_allclose(shares.loc["USA"].to_numpy(), [50 / 500, 50 / 500])
    window = registry_gap.range_shares(_registry(), "STROKE", 2021, 2025, countries, ratio=ratio)
    np.testing.assert_allclose(window.to_numpy(), 1.0)


def test_estimated_activity_uses_the_median_yearly_ratio(tmp_path):
    path = tmp_path / "gap.parquet"
    pd.DataFrame({"cause_code": ["STROKE"], "country_iso3": ["IND"], "missing_mid": [200.0]}).to_parquet(path)
    ratio = _ratio({("SEAR", 2010): [0.1, 0.3], ("SEAR", 2025): [2.0, 2.0]})
    by = registry_gap.estimated_activity(_registry(), path, ratio=ratio).set_index("year")["trial_sites"]
    assert np.isclose(by[list(range(2021, 2026))].sum(), 200)
    window = 2 + 4 + 4 + 6 + 4 * 2.0
    assert np.isclose(by[2010], 200 * 1 * 0.2 / window) and np.isclose(by[2025], 200 * 4 * 2.0 / window)


def test_ratio_draws_are_paired_with_missing_trial_draws():
    countries = pd.Index(["IND", "USA"])
    observed = pd.Series([10.0, 90.0], index=countries)
    burden = pd.Series([0.5, 0.5], index=countries)
    ones = pd.Series(1.0, index=countries)
    missing = pd.DataFrame([[100.0] * 4, [0.0] * 4], index=countries)
    shares = pd.DataFrame([[0.0, 1.0], [1.0, 1.0]], index=countries)
    result = registry_gap.range_uncertainty(observed, burden, shares, ones, missing)
    # Half the draws add nothing to India, half add 100 placements and lift it above its burden share.
    assert result["missing"][0] == 0 and result["missing"][2] == 100
    assert np.isclose(result["prob_under_represented"]["IND"], 0.5)


def test_region_inputs_carry_the_window_ratio_and_every_burden_country_has_a_region():
    from py import registry_ratio

    ct = pd.DataFrame({2010: [5.0, 100], 2021: [10.0, 200], 2022: [10.0, 200]}, index=["IND", "USA"])
    missing = pd.Series({"IND": 40.0, "USA": 0.0, "NGA": 6.0})
    ct_region, missing_region = registry_ratio.region_inputs(ct, missing, (2021, 2022), years=[2010, 2021, 2022])
    assert ct_region.loc["SEAR", 2010] == 5 and ct_region.loc["AMR", 2021] == 200
    # India: two missing trials per registry trial; Nigeria: none in the registry, so its yearly window average.
    assert missing_region.loc["SEAR", 2010] == 10 and missing_region.loc["AFR", 2010] == 3
    burden = pd.read_parquet(registry_gap.GOLD_PATH, columns=["country_iso3"])["country_iso3"].astype(str).unique()
    assert not [c for c in burden if c not in registry_ratio.WHO_REGION]


def test_region_counts_leave_out_incomplete_years(tmp_path):
    from py import registry_ratio

    path = tmp_path / "regions.csv"
    pd.DataFrame({"region": ["SEAR", "SEAR"], "year": [2025, 2026], "trials": [100, 50],
                  "complete_year": [1, 0]}).to_csv(path, index=False)
    counts = registry_ratio.region_counts(path)
    assert list(counts.columns) == [2025] and counts.loc["SEAR", 2025] == 100

