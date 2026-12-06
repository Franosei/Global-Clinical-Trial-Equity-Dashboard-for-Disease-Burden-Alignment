from app import server


def test_health_endpoint_is_ready() -> None:
    response = server.test_client().get("/health")

    assert response.status_code == 200
    assert response.get_json() == {"status": "ok"}
