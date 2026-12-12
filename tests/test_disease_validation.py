import json
import math

import pandas as pd
import pytest

from py import validation
from py.disease_validation import (
    MIN_PRECISION_LOWER,
    PREDICTION_COLUMNS,
    REVIEW_COLUMNS,
    _metric_bounds,
    _review_agreement,
    load_review_queries,
    rules_frame,
    rules_sha256,
    score_reviews,
)
from py.global_health_sources import DISEASE_PATTERNS


def test_release_reads_follow_up_review_when_its_rules_match(tmp_path, monkeypatch):
    archived = tmp_path / "metrics_summary.json"
    archived.write_text(json.dumps({"rules_sha256": "archived"}), encoding="utf-8")
    follow_up = tmp_path / "next_review" / archived.name
    follow_up.parent.mkdir()
    monkeypatch.setattr(validation, "DISEASE_REVIEW_SUMMARY_PATH", archived)

    follow_up.write_text(json.dumps({"rules_sha256": "stale"}), encoding="utf-8")
    assert validation._review_summary()["rules_sha256"] == "archived"

    follow_up.write_text(json.dumps({"rules_sha256": rules_sha256()}), encoding="utf-8")
    assert validation._review_summary()["rules_sha256"] == rules_sha256()


def test_review_queries_and_published_rules_cover_every_disease():
    assert set(load_review_queries()) == set(DISEASE_PATTERNS)
    rules = rules_frame()
    assert set(rules["cause_code"]) == set(DISEASE_PATTERNS)
    assert {"include_term", "excluded_phrase", "exclude_study_if"}.issuperset(
        set(rules["rule_type"])
    )
    assert not rules[["cause_code", "rule_type", "term"]].duplicated().any()


def test_scoring_uses_sealed_predictions_and_sampling_weights(tmp_path):
    labels = ["include", "exclude", "include", "exclude"]
    review = pd.DataFrame([
        {
            **{column: "" for column in REVIEW_COLUMNS},
            "review_id": f"r{index}",
            "cause_code": "HIV",
            "cause_name": "HIV/AIDS",
            "review_label": label,
            "reviewer": "Independent reviewer",
        }
        for index, label in enumerate(labels)
    ])
    predictions = pd.DataFrame([
        {
            "review_id": f"r{index}",
            "classifier_prediction": prediction,
            "sampling_stratum": "classifier_positive" if prediction else "classifier_negative",
            "stratum_population": 4 if prediction else 16,
            "stratum_sample_size": 2,
            "sample_weight": 2 if prediction else 8,
        }
        for index, prediction in enumerate([True, True, False, False])
    ], columns=PREDICTION_COLUMNS)
    review_path = tmp_path / "review.csv"
    predictions_path = tmp_path / "predictions.csv"
    review.to_csv(review_path, index=False)
    predictions.to_csv(predictions_path, index=False)

    metrics, summary = score_reviews(
        review_path=review_path,
        predictions_path=predictions_path,
        metrics_path=tmp_path / "metrics.csv",
        summary_path=tmp_path / "summary.json",
        report_path=tmp_path / "report.md",
        min_reviewed_per_disease=2,
    )

    hiv = metrics.set_index("cause_code").loc["HIV"]
    assert math.isclose(hiv["precision"], 0.5)
    assert math.isclose(hiv["recall"], 0.2)
    assert hiv["near_matches_reviewed"] == 2
    assert not summary["review_complete"]  # The other 32 diseases have no labels.
    assert not summary["validation_complete"]


def test_scoring_rejects_non_protocol_labels(tmp_path):
    review = pd.DataFrame([{**{column: "" for column in REVIEW_COLUMNS},
                            "review_id": "r1", "cause_code": "HIV",
                            "review_label": "probably"}])
    predictions = pd.DataFrame([{
        "review_id": "r1", "classifier_prediction": True,
        "sampling_stratum": "classifier_positive", "stratum_population": 1,
        "stratum_sample_size": 1, "sample_weight": 1,
    }], columns=PREDICTION_COLUMNS)
    review_path = tmp_path / "review.csv"
    predictions_path = tmp_path / "predictions.csv"
    review.to_csv(review_path, index=False)
    predictions.to_csv(predictions_path, index=False)

    with pytest.raises(ValueError, match="Invalid review_label"):
        score_reviews(
            review_path=review_path,
            predictions_path=predictions_path,
            metrics_path=tmp_path / "metrics.csv",
            summary_path=tmp_path / "summary.json",
            report_path=tmp_path / "report.md",
        )


def test_small_perfect_sample_does_not_pass_precision_gate():
    labeled = pd.DataFrame({
        "classifier_prediction": [True, True, True, False, False],
        "actual_positive": [True, True, True, False, False],
        "sample_weight": [1, 1, 1, 1, 1],
        "sampling_stratum": ["positive", "positive", "positive", "negative", "negative"],
    })
    low, high, _, _ = _metric_bounds(labeled, "HIV")
    assert low < MIN_PRECISION_LOWER
    assert high == 1


def test_agreement_excludes_the_same_reviewer_and_undated_rows():
    reviewed = pd.DataFrame({
        "is_labeled": [True] * 4,
        "review_label": ["include", "exclude", "include", "exclude"],
        "reviewer": ["Reviewer A"] * 4,
        "second_label": ["include", "exclude", "exclude", "include"],
        "second_reviewer": ["Reviewer B", "Reviewer B", "reviewer a", "Reviewer B"],
        "second_review_date": ["2026-12-12", "2026-12-12", "2026-12-12", ""],
    })
    assert _review_agreement(reviewed) == (2, 1.0)
