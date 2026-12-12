import csv
import gzip

from py.stop_adjudication import adjudicate_reason, build_review_queue


def test_explicit_recruitment_failure_is_separated_from_other_stops():
    low = adjudicate_reason("Study terminated because of slow accrual")
    assert low.outcome == "recruitment_failure"
    assert low.primary_category == "insufficient_recruitment"
    assert not low.needs_review

    safety = adjudicate_reason("Stopped after an unacceptable safety signal")
    assert safety.outcome == "not_recruitment_failure"
    assert safety.primary_category == "safety"


def test_negation_and_generic_sponsor_decisions_are_not_forced_into_outcomes():
    unrelated = adjudicate_reason("Sponsor decision; not related to recruitment")
    assert unrelated.outcome == "indeterminate"
    assert unrelated.needs_review

    generic = adjudicate_reason("See termination reason in detailed description.")
    assert generic.outcome == "indeterminate"
    assert generic.needs_review

    assert adjudicate_reason("No accrual").outcome == "recruitment_failure"
    assert adjudicate_reason("Did not meet the enrollment target").outcome == "recruitment_failure"


def test_multiple_causes_and_manual_review_remain_visible():
    mixed = adjudicate_reason("Slow enrollment after funding was withdrawn")
    assert mixed.outcome == "mixed"
    assert mixed.categories == "insufficient_recruitment|funding_or_resources"
    assert mixed.needs_review

    manual = adjudicate_reason("Sponsor decision", "Recruitment difficulty")
    assert manual.outcome == "recruitment_failure"
    assert manual.adjudication == "manual_source_review"
    assert not manual.needs_review


def test_review_queue_has_one_exact_source_reason_per_nct_id(tmp_path):
    source = tmp_path / "adjudications.csv.gz"
    with gzip.open(source, "wt", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=[
            "nct_id", "overall_status", "stop_reason", "outcome", "primary_category", "needs_review",
        ])
        writer.writeheader()
        writer.writerows([
            {"nct_id": "NCT2", "overall_status": "TERMINATED", "stop_reason": "Sponsor's exact reason.",
             "outcome": "indeterminate", "primary_category": "other_unresolved", "needs_review": "True"},
            {"nct_id": "NCT1", "overall_status": "WITHDRAWN", "stop_reason": "No enrolment — site closed",
             "outcome": "recruitment_failure", "primary_category": "insufficient_recruitment", "needs_review": "True"},
            {"nct_id": "NCT3", "overall_status": "SUSPENDED", "stop_reason": "Already resolved",
             "outcome": "not_recruitment_failure", "primary_category": "safety", "needs_review": "False"},
        ])
    output = build_review_queue(source, tmp_path / "review.csv")
    with output.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert [row["nct_id"] for row in rows] == ["NCT1", "NCT2"]
    assert rows[0]["stop_reason"] == "No enrolment — site closed"
    assert "reviewer_2" not in rows[0]
