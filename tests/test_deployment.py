from app import render_site_mix_benchmarks, server


def test_health_endpoint_is_ready() -> None:
    response = server.test_client().get("/health")

    assert response.status_code == 200
    assert response.get_json() == {"status": "ok"}


def test_tufts_benchmarks_are_weighted_by_each_proposed_site_mix():
    mix_a = {"academic_medical_centre": 3, "network_affiliated": 1, "independent_or_part_time": None}
    mix_b = {"academic_medical_centre": 0, "network_affiliated": 0, "independent_or_part_time": 4}
    table, = render_site_mix_benchmarks(mix_a, mix_b)

    assert [row["Mix A (4 sites)"] for row in table.data] == [23.4, 37.8, 25.6]
    assert [row["Mix B (4 sites)"] for row in table.data] == [14.6, 23.9, 15.2]
    note, table = render_site_mix_benchmarks({**mix_a, "network_affiliated": -1}, mix_b)
    assert "whole, non-negative" in note.children
    assert not any(column["id"].startswith("Mix A") for column in table.columns)
