from datetime import date, timedelta

from py.enrolment import observed_countries
from py.enrolment_model import analyse, time_split


def test_reported_country_counts_reconcile_arms_and_keep_explicit_zero():
    def groups(*values):
        return [{"groupId": str(index), "value": str(value)} for index, value in enumerate(values)]

    counts = [
        {"title": "United Kingdom", "categories": [{"measurements": groups(3, 7, 10)}]},
        {"title": "Turkey (Türkiye)", "categories": [{"measurements": groups(2, 1, 3)}]},
        {"title": "France", "categories": [{"measurements": groups(0, 0, 0)}]},
    ]
    baseline = {
        "denoms": [{"units": "Participants", "counts": groups(5, 8, 13)}],
        "measures": [{"title": "Region of Enrollment", "paramType": "NUMBER",
                      "unitOfMeasure": "participants", "classes": counts}],
    }
    assert observed_countries(baseline, 13) == ("Reported and reconciled", {"GBR": 10, "TUR": 3, "FRA": 0})
    assert observed_countries(baseline, 15) == ("Invalid or unreconciled country counts", {})
    counts[-1]["title"] = "Europe"
    assert observed_countries(baseline, 13) == ("Ambiguous or non-country geography", {})


def _study(index, sites, observed):
    return {
        "nct_id": f"NCT{index:08d}", "phase": "III", "status": "COMPLETED",
        "completion": "2018-01-01", "results_posted": str(date(2019, 1, 1) + timedelta(days=index)),
        "actual": 100, "sites": sites, "unmapped_locations": 0, "removed_countries": [],
        "interventional": True, "observed": observed,
        "audit": "Reported and reconciled" if observed else "No country results",
    }


def test_time_split_keeps_trials_on_the_same_posting_date_together():
    rows = [_study(index, {"GBR": 1}, {"GBR": 100}) for index in range(80)]
    for index in (43, 44, 45):
        rows[index]["results_posted"] = rows[44]["results_posted"]
    train, calibration, test = time_split(rows)
    assert len(train) + len(calibration) + len(test) == len(rows)
    assert train[-1]["results_posted"] < calibration[0]["results_posted"]
    assert calibration[-1]["results_posted"] < test[0]["results_posted"]


def test_multicountry_estimates_conserve_total_and_withhold_unsupported_studies():
    sites = {"USA": 2, "GBR": 2}
    reported = [_study(index, sites, {"USA": 81, "GBR": 19}) for index in range(80)]
    target = _study(100, sites, {})
    unknown = _study(101, {"USA": 2, "JPN": 2}, {})
    invalid = dict(_study(102, sites, {}), audit="Invalid or unreconciled country counts")
    rows, report = analyse({"records": [*reported, target, unknown, invalid]})
    assert report["state"] == "Estimation enabled"
    assert report["coverage"] == 1
    assert rows[-3]["estimate_basis"] == "Multi-country model"
    assert sum(values[0] for values in rows[-3]["estimates"].values()) == 100
    assert all(lo <= point <= hi for point, lo, hi in rows[-3]["estimates"].values())
    assert rows[-2]["decision"] == "Outside training support"
    assert rows[-1]["estimates"] == {}
    assert rows[0]["observed"] == {"USA": 81, "GBR": 19}


def test_single_country_inference_needs_later_agreement_and_complete_registry_geography():
    reported = [_study(index, {"GBR": 3}, {"GBR": 100}) for index in range(60)]
    target = _study(100, {"GBR": 3}, {})
    removed = dict(_study(101, {"GBR": 3}, {}), removed_countries=["IRL"])
    rows, report = analyse({"records": [*reported, target, removed]})
    assert report["single_country"]["GBR"]["matched"] == 30
    assert report["single_country"]["GBR"]["passes"]
    assert rows[-2]["estimates"] == {"GBR": (100, None, None)}
    assert rows[-1]["estimates"] == {}
    reported[-1]["observed"] = {"GBR": 98, "IRL": 2}
    rows, _ = analyse({"records": [*reported, target]})
    assert rows[-1]["estimates"] == {}
