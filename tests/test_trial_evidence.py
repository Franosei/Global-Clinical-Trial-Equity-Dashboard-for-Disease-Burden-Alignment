from py.trial_evidence import baseline_demographics, comparable_demographics, reconciled_review_sites, site_attainment


def test_demographics_reconcile_group_totals_without_counting_aggregate_twice():
    baseline = {
        "groups": [{"id": "arm1", "title": "Arm 1"}, {"id": "arm2", "title": "Arm 2"},
                   {"id": "total", "title": "Total"}],
        "denoms": [{"units": "Participants", "counts": [
            {"groupId": "arm1", "value": "5"}, {"groupId": "arm2", "value": "5"},
            {"groupId": "total", "value": "10"},
        ]}],
        "measures": [{
            "title": "Sex: Female, Male", "unitOfMeasure": "Participants", "paramType": "COUNT_OF_PARTICIPANTS",
            "classes": [{"categories": [
                {"title": "Female", "measurements": [
                    {"groupId": "arm1", "value": "3"}, {"groupId": "arm2", "value": "1"},
                    {"groupId": "total", "value": "4"},
                ]},
                {"title": "Male", "measurements": [
                    {"groupId": "arm1", "value": "2"}, {"groupId": "arm2", "value": "4"},
                    {"groupId": "total", "value": "6"},
                ]},
            ]}],
        }],
    }
    assert baseline_demographics(baseline, 10) == ({"sex": {"female": 4, "male": 6}}, False)
    assert baseline_demographics(baseline, 8) == ({}, False)
    baseline["measures"][0]["classes"][0]["categories"][1]["measurements"][2]["value"] = "5"
    assert baseline_demographics(baseline, 10) == ({}, False)


def test_between_trial_age_bands_are_pooled_only_when_identical():
    evidence = [{"demographics": {"age": counts}} for counts in [
        {"under 65": 30, "65 and older": 10}, {"under 65": 9, "65 and older": 3},
        {"under 70": 20, "70 and older": 10},
    ]]
    assert comparable_demographics(evidence, "age") == ({"under 65": 39, "65 and older": 13}, 2, 3)


def test_site_review_requires_counts_that_still_match_the_registry_total():
    review = {"sites": {"trial": {"Hospital A": 0, "Hospital B": 8}}}
    assert reconciled_review_sites(review, "trial", 8) == {"Hospital A": {"count": 0}, "Hospital B": {"count": 8}}
    assert reconciled_review_sites(review, "trial", 9) == {}


def test_deadline_outcome_uses_a_dated_site_record():
    planned = {"target": 20, "deadline": "2024-08-01"}
    assert site_attainment({"count": 20}) == "Site target or deadline unavailable"
    assert site_attainment(dict(planned, count=20)) == "Dated site enrolment unavailable"
    assert site_attainment(dict(planned, count=20, observed_on="2024-07-01")) == "Target met by deadline"
    assert site_attainment(dict(planned, count=20, observed_on="2024-08-02")) == "Attainment by deadline unknown"
    assert site_attainment(dict(planned, count=10, observed_on="2024-08-02")) == "Target below plan at deadline"
    assert site_attainment(dict(planned, count=10, observed_on="2024-07-01")) == "Attainment by deadline unknown"
    assert site_attainment(dict(planned, count=10, observed_on="2024-07-01", final_count=True)) == "Closed early below target"
