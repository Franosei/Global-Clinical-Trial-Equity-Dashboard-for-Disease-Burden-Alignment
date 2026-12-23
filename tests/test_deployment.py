import pandas as pd
import pytest

import app
from app import render_site_mix_benchmarks, server


def test_health_endpoint_is_ready() -> None:
    response = server.test_client().get("/health")

    assert response.status_code == 200
    assert response.get_json() == {"status": "ok"}


def test_planner_reads_selected_disease_and_protocol_across_diseases(tmp_path, monkeypatch):
    path = tmp_path / "facilities.parquet"
    rows = pd.DataFrame({"nct_id": ["NCT00000001", "NCT00000002", "NCT00000003"],
                         "cause_code": ["HIV", "STROKE", "STROKE"]})
    rows = rows.assign(year=2025, country_iso3="GBR", facility_key="GBR|london|clinic",
                       anonymised=False, location_status="RECRUITING", overall_status="RECRUITING",
                       facility="Clinic", city="London", study_type="INTERVENTIONAL")
    rows.to_parquet(path)
    monkeypatch.setattr(app, "FACILITIES_PATH", path)

    requested = app._facilities("test-good-facility-snapshot", "HIV", "NCT00000002")
    assert set(requested["nct_id"]) == {"NCT00000001", "NCT00000002"}

    rows.loc[2, "study_type"] = "OBSERVATIONAL"
    rows.to_parquet(path)
    with pytest.raises(RuntimeError, match="INTERVENTIONAL-only"):
        app._facilities("test-invalid-facility-snapshot", "HIV")


def test_tufts_benchmarks_are_weighted_by_each_proposed_site_mix():
    mix_a = {"academic_medical_centre": 3, "network_affiliated": 1, "independent_or_part_time": None}
    mix_b = {"academic_medical_centre": 0, "network_affiliated": 0, "independent_or_part_time": 4}
    table, = render_site_mix_benchmarks(mix_a, mix_b)

    assert [row["Mix A (4 sites)"] for row in table.data] == [23.4, 37.8, 25.6]
    assert [row["Mix B (4 sites)"] for row in table.data] == [14.6, 23.9, 15.2]
    note, table = render_site_mix_benchmarks({**mix_a, "network_affiliated": -1}, mix_b)
    assert "whole, non-negative" in note.children
    assert not any(column["id"].startswith("Mix A") for column in table.columns)
