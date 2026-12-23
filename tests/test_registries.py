import pandas as pd

from py.registries import large_countries_without_trials, load_trial_activity


def _who(rows):
    return pd.DataFrame(rows, columns=["country_iso3", "year", "population"])


def test_large_country_with_zero_trials_is_flagged():
    who = _who([("TUR", 2019, 83e6), ("TUR", 2023, 85e6), ("COD", 2023, 100e6),
                ("GBR", 2023, 68e6), ("ISL", 2023, 0.4e6)])
    trials = pd.DataFrame({"country_iso3": ["GBR", "COD"], "trial_sites": [12, 0]})
    missing = large_countries_without_trials(trials, who, min_population=20e6)
    # Largest first; small countries are never flagged.
    assert list(missing.index) == ["COD", "TUR"]
    assert missing["TUR"] == 85e6


def test_no_flag_when_every_large_country_has_activity():
    who = _who([("IND", 2023, 1.4e9), ("CHN", 2023, 1.4e9)])
    trials = pd.DataFrame({"country_iso3": ["IND", "CHN"], "trial_sites": [3, 1]})
    assert large_countries_without_trials(trials, who, min_population=20e6).empty


def test_ictrp_activity_is_added_with_its_registry(tmp_path):
    columns = ["country_iso3", "year", "cause_code", "cause_name", "phase", "study_type", "trial_sites"]
    ctgov = pd.DataFrame([["IND", 2020, "TB", "Tuberculosis", "III", "INTERVENTIONAL", 2]], columns=columns)
    ictrp = pd.DataFrame([["IND", 2020, "TB", "Tuberculosis", "III", "INTERVENTIONAL", 5]], columns=columns)
    ictrp["registry"] = "CTRI"
    ctgov.to_parquet(tmp_path / "ctgov.parquet")
    ictrp.to_parquet(tmp_path / "ictrp.parquet")

    combined = load_trial_activity(tmp_path / "ctgov.parquet", tmp_path / "ictrp.parquet")
    assert combined.groupby("registry")["trial_sites"].sum().to_dict() == {"CTRI": 5, "ClinicalTrials.gov": 2}
    only_ctgov = load_trial_activity(tmp_path / "ctgov.parquet", tmp_path / "absent.parquet")
    assert list(only_ctgov["registry"]) == ["ClinicalTrials.gov"]


def test_dashboard_warns_that_other_registries_are_not_counted(tmp_path, monkeypatch):
    import app

    monkeypatch.setattr(app, "ICTRP_PATH", tmp_path / "absent.parquet")
    notice = str(app._missing_registry_notice())
    assert "Trials registered only in registries are not counted" in notice

    present = tmp_path / "ictrp.parquet"
    present.touch()
    monkeypatch.setattr(app, "ICTRP_PATH", present)
    assert "other than the imported WHO ICTRP registries" in str(app._missing_registry_notice())
