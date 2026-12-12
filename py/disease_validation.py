"""Blinded manual validation of the ClinicalTrials.gov disease classifier.

The production matcher is deterministic, but contract tests are not estimates
of classification performance. This module creates a reproducible review set
from a separately published ClinicalTrials.gov search frame, keeps classifier
predictions out of the reviewer file, and reports weighted precision and recall
by disease after human labels are entered.

Commands::

    python -m py.disease_validation rules
    python -m py.disease_validation sample --per-stratum 20
    python -m py.disease_validation score

The sample command requires network access. The score command never infers or
fills a human label. ``include`` means the registered condition falls within
the dashboard disease construct; ``exclude`` means it does not; ``uncertain``
is omitted from the performance estimates and reported separately.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import random
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable

import pandas as pd
import numpy as np
import yaml

from .ctgov import (
    BASE_CT_V2,
    INCLUDED_STUDY_TYPES,
    MATCHER_VERSION,
    extract_condition_texts,
    http_get_json,
    match_disease,
)
from .global_health_sources import (
    DISEASE_PATTERNS,
    EXCLUDED_PHRASES,
    EXCLUDE_STUDY_IF,
    GHE_CAUSES,
)


ROOT = Path(__file__).resolve().parents[1]
QUERY_PATH = ROOT / "config" / "disease_review_queries.yaml"
OUT_DIR = ROOT / "data" / "validation" / "disease_matching"
REVIEW_PATH = OUT_DIR / "review_sample.csv"
PREDICTIONS_PATH = OUT_DIR / "review_predictions.csv"
METADATA_PATH = OUT_DIR / "sample_metadata.json"
RULES_PATH = OUT_DIR / "matching_rules.csv"
METRICS_PATH = OUT_DIR / "metrics.csv"
SUMMARY_PATH = OUT_DIR / "metrics_summary.json"
REPORT_PATH = ROOT / "docs" / "disease-matching-validation.md"

REVIEW_COLUMNS = [
    "review_id", "cause_code", "cause_name", "target_definition", "nct_id",
    "brief_title", "conditions", "source_queries", "review_label", "reviewer",
    "review_date", "review_notes",
]
PREDICTION_COLUMNS = [
    "review_id", "classifier_prediction", "sampling_stratum",
    "stratum_population", "stratum_sample_size", "sample_weight",
]
VALID_LABELS = {"include": True, "exclude": False}
MIN_PRECISION_LOWER = 0.70
MIN_RECALL_LOWER = 0.60
SECOND_REVIEW_COLUMNS = ["second_label", "second_reviewer", "second_review_date"]


def _now() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def rules_sha256() -> str:
    rows = rules_frame().to_csv(index=False, lineterminator="\n")
    return hashlib.sha256(f"{MATCHER_VERSION}\n{rows}".encode("utf-8")).hexdigest()


def rules_frame() -> pd.DataFrame:
    """Return every production inclusion term and exclusion as tidy data."""
    rows: list[dict[str, str]] = []
    for cause_code, (cause_name, terms) in DISEASE_PATTERNS.items():
        for term in terms:
            rows.append({"cause_code": cause_code, "cause_name": cause_name,
                         "rule_type": "include_term", "term": term})
        for term in EXCLUDED_PHRASES.get(cause_code, []):
            rows.append({"cause_code": cause_code, "cause_name": cause_name,
                         "rule_type": "excluded_phrase", "term": term})
        for term in EXCLUDE_STUDY_IF.get(cause_code, []):
            rows.append({"cause_code": cause_code, "cause_name": cause_name,
                         "rule_type": "exclude_study_if", "term": term})
    return pd.DataFrame(rows)


def publish_rules(path: Path = RULES_PATH) -> pd.DataFrame:
    frame = rules_frame()
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False)
    return frame


def load_review_queries(path: Path = QUERY_PATH) -> dict[str, list[str]]:
    raw = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    queries = {str(code): [str(value) for value in values]
               for code, values in raw.items()}
    missing = set(DISEASE_PATTERNS).difference(queries)
    extra = set(queries).difference(DISEASE_PATTERNS)
    empty = {code for code, values in queries.items() if not values}
    if missing or extra or empty:
        raise ValueError(
            f"Review-query coverage mismatch; missing={sorted(missing)}, "
            f"extra={sorted(extra)}, empty={sorted(empty)}"
        )
    return queries


def predict(cause_code: str, conditions: Iterable[str], supplemental: Iterable[str] = ()) -> bool:
    return match_disease(cause_code, conditions, supplemental)


def _study_record(study: dict, query: str) -> dict | None:
    protocol = study.get("protocolSection", {}) or {}
    identity = protocol.get("identificationModule", {}) or {}
    design = protocol.get("designModule", {}) or {}
    nct_id = identity.get("nctId")
    study_type = str(design.get("studyType") or "").upper()
    if not nct_id or study_type not in INCLUDED_STUDY_TYPES:
        return None
    conditions = list(dict.fromkeys((protocol.get("conditionsModule") or {}).get("conditions") or []))
    return {
        "nct_id": str(nct_id),
        "brief_title": str(identity.get("briefTitle") or ""),
        "conditions_list": conditions,
        "supplemental_conditions": list(dict.fromkeys(extract_condition_texts(study))),
        "source_queries_list": [query],
    }


def _query_studies(query: str, max_records: int, page_size: int = 100) -> Iterable[dict]:
    """Yield at most ``max_records`` API records in the API's relevance order."""
    token = ""
    yielded = 0
    fields = ",".join([
        "protocolSection.identificationModule",
        "protocolSection.conditionsModule",
        "protocolSection.designModule.studyType",
        "derivedSection.conditionBrowseModule",
    ])
    use_fields = True
    while yielded < max_records:
        params = {
            "query.cond": query,
            "pageSize": str(min(page_size, max_records - yielded)),
            "format": "json",
        }
        if use_fields:
            params["fields"] = fields
        if token:
            params["pageToken"] = token
        try:
            page = http_get_json(BASE_CT_V2 + "studies", params)
        except Exception as exc:
            status = getattr(getattr(exc, "response", None), "status_code", None)
            if status == 400 and use_fields:
                use_fields = False
                continue
            raise
        studies = page.get("studies", []) or []
        for study in studies:
            yield study
            yielded += 1
            if yielded >= max_records:
                return
        token = str(page.get("nextPageToken") or "")
        if not token:
            return


def _merge_candidate(pool: dict[str, dict], candidate: dict) -> None:
    existing = pool.get(candidate["nct_id"])
    if existing is None:
        pool[candidate["nct_id"]] = candidate
        return
    existing["source_queries_list"] = list(dict.fromkeys(
        existing["source_queries_list"] + candidate["source_queries_list"]
    ))
    existing["conditions_list"] = list(dict.fromkeys(
        existing["conditions_list"] + candidate["conditions_list"]
    ))
    existing["supplemental_conditions"] = list(dict.fromkeys(
        existing["supplemental_conditions"] + candidate["supplemental_conditions"]
    ))


def generate_sample(
    per_stratum: int = 20,
    max_records_per_query: int = 250,
    seed: int = 20261122,
    force: bool = False,
    review_path: Path = REVIEW_PATH,
    predictions_path: Path = PREDICTIONS_PATH,
    metadata_path: Path = METADATA_PATH,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Create reviewer and prediction files; predictions never enter the former."""
    if per_stratum < 1 or max_records_per_query < 1:
        raise ValueError("per_stratum and max_records_per_query must be positive")
    if (review_path.exists() or predictions_path.exists()) and not force:
        raise FileExistsError(
            "A review sample already exists. Use --force only to discard that review."
        )

    queries_by_cause = load_review_queries()
    previous_ids = set()
    if REVIEW_PATH.exists():
        previous_ids = set(pd.read_csv(REVIEW_PATH, usecols=["nct_id"])["nct_id"])
    review_rows: list[dict] = []
    prediction_rows: list[dict] = []
    populations: dict[str, dict[str, int]] = {}

    for cause_code, (cause_name, _) in DISEASE_PATTERNS.items():
        pool: dict[str, dict] = {}
        queries = queries_by_cause[cause_code]
        for query in queries:
            for study in _query_studies(query, max_records=max_records_per_query):
                candidate = _study_record(study, query)
                if candidate and candidate["nct_id"] not in previous_ids:
                    _merge_candidate(pool, candidate)

        for candidate in pool.values():
            candidate["classifier_prediction"] = predict(
                cause_code, candidate["conditions_list"], candidate["supplemental_conditions"]
            )

        strata = {
            True: [row for row in pool.values() if row["classifier_prediction"]],
            False: [row for row in pool.values() if not row["classifier_prediction"]],
        }
        populations[cause_code] = {
            "classifier_positive": len(strata[True]),
            "classifier_negative": len(strata[False]),
        }
        for prediction, candidates in strata.items():
            stratum_name = "classifier_positive" if prediction else "classifier_negative"
            sample_size = min(per_stratum, len(candidates))
            rng = random.Random(f"{seed}:{cause_code}:{stratum_name}")
            sampled = rng.sample(candidates, sample_size) if sample_size else []
            weight = len(candidates) / sample_size if sample_size else math.nan
            for candidate in sampled:
                review_id = hashlib.sha256(
                    f"{cause_code}|{candidate['nct_id']}".encode("utf-8")
                ).hexdigest()[:16]
                review_rows.append({
                    "review_id": review_id,
                    "cause_code": cause_code,
                    "cause_name": cause_name,
                    "target_definition": GHE_CAUSES[cause_code][1],
                    "nct_id": candidate["nct_id"],
                    "brief_title": candidate["brief_title"],
                    "conditions": " | ".join(candidate["conditions_list"]),
                    "source_queries": " | ".join(candidate["source_queries_list"]),
                    "review_label": "",
                    "reviewer": "",
                    "review_date": "",
                    "review_notes": "",
                    **dict.fromkeys(SECOND_REVIEW_COLUMNS, ""),
                })
                prediction_rows.append({
                    "review_id": review_id,
                    "classifier_prediction": prediction,
                    "sampling_stratum": stratum_name,
                    "stratum_population": len(candidates),
                    "stratum_sample_size": sample_size,
                    "sample_weight": weight,
                })

    review = pd.DataFrame(review_rows, columns=[*REVIEW_COLUMNS, *SECOND_REVIEW_COLUMNS]).sort_values(
        ["cause_code", "review_id"]
    )
    predictions = pd.DataFrame(prediction_rows, columns=PREDICTION_COLUMNS).sort_values(
        "review_id"
    )
    review_path.parent.mkdir(parents=True, exist_ok=True)
    review.to_csv(review_path, index=False)
    predictions.to_csv(predictions_path, index=False)
    publish_rules(review_path.parent / RULES_PATH.name)
    metadata = {
        "generated_at_utc": _now(),
        "seed": seed,
        "per_stratum": per_stratum,
        "max_records_per_query": max_records_per_query,
        "study_types": sorted(INCLUDED_STUDY_TYPES),
        "search_frame": str(QUERY_PATH.relative_to(ROOT)).replace("\\", "/"),
        "rules_sha256": rules_sha256(),
        "populations": populations,
        "review_rows": len(review),
        "blinded": "Classifier predictions are stored only in review_predictions.csv.",
    }
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    return review, predictions


def _normalise_labels(series: pd.Series) -> pd.Series:
    values = series.fillna("").astype(str).str.strip().str.lower()
    allowed = set(VALID_LABELS).union({"", "uncertain"})
    invalid = sorted(set(values).difference(allowed))
    if invalid:
        raise ValueError(
            f"Invalid review_label values {invalid}; use include, exclude, uncertain, or blank"
        )
    return values


def _safe_ratio(numerator: float, denominator: float) -> float:
    return numerator / denominator if denominator else math.nan


def _metric_bounds(labeled: pd.DataFrame, cause: str) -> tuple[float, float, float, float]:
    if labeled.empty:
        return (math.nan,) * 4
    rng = np.random.default_rng(sum(map(ord, cause)))
    totals = np.zeros((2000, 3))
    for _, group in labeled.groupby("sampling_stratum"):
        pred = group["classifier_prediction"].to_numpy(bool)
        actual = group["actual_positive"].to_numpy(bool)
        values = np.column_stack((pred & actual, pred, actual)) * group["sample_weight"].to_numpy()[:, None]
        totals += values[rng.integers(len(group), size=(len(totals), len(group)))].sum(axis=1)
    result = []
    for index, domain in enumerate(("classifier_prediction", "actual_positive"), start=1):
        valid = totals[:, index] > 0
        if not valid.any():
            result.extend([math.nan, math.nan])
            continue
        lo, hi = np.quantile(totals[valid, 0] / totals[valid, index], [0.025, 0.975])
        weights = labeled.loc[labeled[domain].astype(bool), "sample_weight"].to_numpy()
        n = weights.sum() ** 2 / np.square(weights).sum()
        correct = labeled["classifier_prediction"] & labeled["actual_positive"].astype(bool)
        p = labeled.loc[correct, "sample_weight"].sum() / weights.sum()
        z = 1.959964
        midpoint = (p + z * z / (2 * n)) / (1 + z * z / n)
        margin = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
        # Protect the zero-error strata where the bootstrap can be degenerate.
        result.extend([max(0.0, min(lo, midpoint - margin)), min(1.0, max(hi, midpoint + margin))])
    return tuple(result)


def _review_agreement(disease: pd.DataFrame) -> tuple[int, float]:
    if not set(SECOND_REVIEW_COLUMNS) <= set(disease):
        return 0, math.nan
    valid = (disease["is_labeled"] & disease["second_label"].isin(VALID_LABELS)
             & disease["reviewer"].str.strip().ne("")
             & disease["second_reviewer"].str.strip().ne("")
             & disease["second_reviewer"].str.strip().str.casefold().ne(disease["reviewer"].str.strip().str.casefold())
             & pd.to_datetime(disease["second_review_date"], format="%Y-%m-%d", errors="coerce").notna())
    pairs = disease.loc[valid]
    if pairs.empty:
        return 0, math.nan
    a = pairs["review_label"].eq("include")
    b = pairs["second_label"].eq("include")
    chance = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean())
    return len(pairs), _safe_ratio((a == b).mean() - chance, 1 - chance)


def score_reviews(
    review_path: Path = REVIEW_PATH,
    predictions_path: Path = PREDICTIONS_PATH,
    metrics_path: Path = METRICS_PATH,
    summary_path: Path = SUMMARY_PATH,
    report_path: Path = REPORT_PATH,
    min_reviewed_per_disease: int = 10,
    independently_verified: bool = False,
) -> tuple[pd.DataFrame, dict]:
    """Score human labels and publish a per-disease report.

    Weighted counts expand each reviewed record to its classifier-stratum
    population. This corrects the deliberate over-sampling of near-matches.
    Estimates apply to the published query frame, not to every registry record.
    """
    review = pd.read_csv(review_path, dtype=str, keep_default_na=False)
    predictions = pd.read_csv(predictions_path)
    missing_review = set(REVIEW_COLUMNS).difference(review.columns)
    missing_predictions = set(PREDICTION_COLUMNS).difference(predictions.columns)
    if missing_review or missing_predictions:
        raise ValueError(
            f"Missing review columns={sorted(missing_review)}; "
            f"prediction columns={sorted(missing_predictions)}"
        )
    if review["review_id"].duplicated().any() or predictions["review_id"].duplicated().any():
        raise ValueError("review_id must be unique in both files")
    if set(review["review_id"]) != set(predictions["review_id"]):
        raise ValueError("Reviewer and prediction files contain different review IDs")

    review["review_label"] = _normalise_labels(review["review_label"])
    merged = review.merge(predictions, on="review_id", validate="one_to_one")
    merged["classifier_prediction"] = merged["classifier_prediction"].map(
        lambda value: str(value).strip().lower() in {"true", "1"}
    )
    merged["sample_weight"] = pd.to_numeric(merged["sample_weight"], errors="raise")
    if not np.isfinite(merged["sample_weight"]).all() or merged["sample_weight"].le(0).any():
        raise ValueError("Sampling weights must be positive finite numbers")
    merged["is_labeled"] = merged["review_label"].isin(VALID_LABELS)
    merged["actual_positive"] = merged["review_label"].map(VALID_LABELS)
    manifest = review_path.with_name(METADATA_PATH.name)
    sealed_hash = json.loads(manifest.read_text(encoding="utf-8")).get("rules_sha256") if manifest.exists() else None
    current = sealed_hash == rules_sha256()

    rows: list[dict] = []
    for cause_code, (cause_name, _) in DISEASE_PATTERNS.items():
        disease = merged[merged["cause_code"] == cause_code]
        labeled = disease[disease["is_labeled"]].copy()
        pred = labeled["classifier_prediction"]
        actual = labeled["actual_positive"].astype(bool) if len(labeled) else pd.Series(dtype=bool)
        weight = labeled["sample_weight"]
        tp = float(weight[pred & actual].sum())
        fp = float(weight[pred & ~actual].sum())
        fn = float(weight[~pred & actual].sum())
        tn = float(weight[~pred & ~actual].sum())
        p_low, p_high, r_low, r_high = _metric_bounds(labeled, cause_code)
        paired, kappa = _review_agreement(disease)
        signed = (len(labeled) == len(disease) and len(labeled) >= min_reviewed_per_disease
                  and labeled["reviewer"].str.strip().ne("").all()
                  and pd.to_datetime(labeled["review_date"], format="%Y-%m-%d", errors="coerce").notna().all())
        agreement_ok = paired >= math.ceil(0.20 * len(disease)) and kappa >= 0.8
        if not current or not independently_verified or not signed or not agreement_ok:
            state = "unverified"
        elif p_low >= MIN_PRECISION_LOWER and r_low >= MIN_RECALL_LOWER:
            state = "passed"
        else:
            state = "not interpretable"
        rows.append({
            "cause_code": cause_code,
            "cause_name": cause_name,
            "sampled": len(disease),
            "reviewed": len(labeled),
            "uncertain": int((disease["review_label"] == "uncertain").sum()),
            "unreviewed": int((disease["review_label"] == "").sum()),
            "weighted_tp": tp,
            "weighted_fp": fp,
            "weighted_fn": fn,
            "weighted_tn": tn,
            "precision": _safe_ratio(tp, tp + fp),
            "recall": _safe_ratio(tp, tp + fn),
            "precision_lower": p_low, "precision_upper": p_high,
            "recall_lower": r_low, "recall_upper": r_high,
            "signed": signed, "second_reviewed": paired, "cohen_kappa": kappa,
            "interpretability": state,
            "near_matches_reviewed": int((~pred).sum()) if len(labeled) else 0,
        })
    metrics = pd.DataFrame(rows)

    has_metrics = metrics["precision"].notna() & metrics["recall"].notna()
    enough = metrics["reviewed"] >= min_reviewed_per_disease
    named_reviewers = review.loc[review["review_label"].isin(VALID_LABELS), "reviewer"].str.strip()
    review_complete = bool((has_metrics & enough & metrics["signed"]).all())
    validation_complete = bool(metrics["interpretability"].eq("passed").all())
    summary = {
        "generated_at_utc": _now(),
        "diseases_expected": len(DISEASE_PATTERNS),
        "diseases_with_precision_and_recall": int(has_metrics.sum()),
        "sampled_records": int(metrics["sampled"].sum()),
        "scored_labels": int(metrics["reviewed"].sum()),
        "uncertain_labels": int(metrics["uncertain"].sum()),
        "signed_diseases": int(metrics["signed"].sum()),
        "min_reviewed_per_disease": min_reviewed_per_disease,
        "review_complete": review_complete,
        "independently_verified": independently_verified,
        "validation_complete": validation_complete,
        "reviewers": sorted(set(named_reviewers[named_reviewers.ne("")])),
        "rules_sha256": sealed_hash,
        "current_rules_sha256": rules_sha256(),
        "disease_states": dict(zip(metrics["cause_code"], metrics["interpretability"])),
    }
    metrics_path.parent.mkdir(parents=True, exist_ok=True)
    metrics.to_csv(metrics_path, index=False)
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    publish_rules(metrics_path.parent / RULES_PATH.name)
    _write_report(metrics, summary, report_path)
    return metrics, summary


def _metric(value: float) -> str:
    return "—" if pd.isna(value) else f"{value:.1%}"


def _write_report(metrics: pd.DataFrame, summary: dict, path: Path) -> None:
    status = "COMPLETE" if summary["validation_complete"] else "INCOMPLETE"
    lines = [
        "# Disease matching validation",
        "",
        f"**Status: {status}.** Generated {summary['generated_at_utc']}.",
        f"Scored labels: {summary['scored_labels']:,} of {summary['sampled_records']:,}; "
        f"uncertain labels: {summary['uncertain_labels']:,}.",
        f"Independent verification recorded: {'yes' if summary['independently_verified'] else 'no'}.",
        "Named reviewers: " + (", ".join(summary["reviewers"]) or "none"),
        f"Rules at sampling: `{summary['rules_sha256'] or 'unsealed'}`. Current rules: `{summary['current_rules_sha256']}`.",
        "The release check requires dated labels, a second blinded review on at least 20% of each cohort, "
        "Cohen’s κ of at least 0.8 and lower precision and recall bounds of 70% and 60%, respectively.",
        "",
        "## Method",
        "",
        "ClinicalTrials.gov interventional records are retrieved through the broad, "
        "versioned queries in `config/disease_review_queries.yaml`. Records are stratified "
        "by the production classifier prediction, and a seeded random sample is taken from "
        "each stratum. Reviewers see the NCT ID, title, registered conditions and target "
        "definition, but not the prediction. `include` and `exclude` labels are scored; "
        "blank and `uncertain` labels are not.",
        "",
        "Precision and recall use inverse-sampling weights because classifier-negative "
        "near-matches are deliberately over-sampled. The estimates describe the published "
        "relevance-truncated ClinicalTrials.gov search frame. Bounds use stratified bootstrap "
        "with a weighted Wilson envelope to protect zero-error strata. Contract "
        "tests and records used to tune the rules must not be added to the blinded sample.",
        "",
        "## Results by disease",
        "",
        "| Disease | Labelled | Precision (95% bounds) | Recall (95% bounds) | Second review | κ | State |",
        "| --- | ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    for row in metrics.itertuples(index=False):
        lines.append(
            f"| {row.cause_name} | {row.reviewed} | {_metric(row.precision)} "
            f"({_metric(row.precision_lower)}–{_metric(row.precision_upper)}) | {_metric(row.recall)} "
            f"({_metric(row.recall_lower)}–{_metric(row.recall_upper)}) | {row.second_reviewed} | "
            f"{row.cohen_kappa:.2f} | {row.interpretability} |"
        )
    lines.extend([
        "",
        "## Published matching rules",
        "",
        "The machine-readable source is `data/validation/disease_matching/matching_rules.csv`. "
        "`exclude phrase` removes only that phrase before matching; `exclude study if` "
        "rejects the whole study for that disease.",
        "",
        "| Disease | Include terms | Excluded phrases | Exclude whole study if |",
        "| --- | --- | --- | --- |",
    ])
    for cause_code, (cause_name, terms) in DISEASE_PATTERNS.items():
        include = "; ".join(terms)
        phrases = "; ".join(EXCLUDED_PHRASES.get(cause_code, ())) or "—"
        whole = "; ".join(EXCLUDE_STUDY_IF.get(cause_code, ())) or "—"
        lines.append(f"| {cause_name} | {include} | {phrases} | {whole} |")
    lines.extend([
        "",
        "## Reproduction",
        "",
        "```powershell",
        "# Complete the follow-up review_sample.csv without opening review_predictions.csv.",
        "py -m py.disease_validation score --input-dir data/validation/disease_matching/next_review --min-reviewed-per-disease 10",
        "```",
        "",
    ])
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")


def _verified_from_config() -> bool:
    config = yaml.safe_load((ROOT / "config" / "sources.yaml").read_text(encoding="utf-8"))
    return bool(config.get("disease_matching_review", {}).get("independently_verified", False))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("rules", help="Publish the exact production term and exclusion lists")
    sample = sub.add_parser("sample", help="Fetch and create a blinded review sample")
    sample.add_argument("--per-stratum", type=int, default=20)
    sample.add_argument("--max-records-per-query", type=int, default=250)
    sample.add_argument("--seed", type=int, default=20261122)
    sample.add_argument("--force", action="store_true")
    sample.add_argument("--output-dir", type=Path, default=OUT_DIR)
    score = sub.add_parser("score", help="Score completed human labels and write the report")
    score.add_argument("--min-reviewed-per-disease", type=int, default=10)
    score.add_argument("--input-dir", type=Path, default=OUT_DIR)
    args = parser.parse_args()

    if args.command == "rules":
        frame = publish_rules()
        print(f"Wrote {RULES_PATH} ({len(frame)} rules)")
    elif args.command == "sample":
        directory = args.output_dir
        review, predictions = generate_sample(
            per_stratum=args.per_stratum,
            max_records_per_query=args.max_records_per_query,
            seed=args.seed,
            force=args.force,
            review_path=directory / REVIEW_PATH.name,
            predictions_path=directory / PREDICTIONS_PATH.name,
            metadata_path=directory / METADATA_PATH.name,
        )
        print(f"Wrote blinded review: {directory / REVIEW_PATH.name} ({len(review)} records)")
        print(f"Wrote sealed predictions: {directory / PREDICTIONS_PATH.name} ({len(predictions)} records)")
    else:
        metrics, summary = score_reviews(
            min_reviewed_per_disease=args.min_reviewed_per_disease,
            independently_verified=_verified_from_config(),
            review_path=args.input_dir / REVIEW_PATH.name,
            predictions_path=args.input_dir / PREDICTIONS_PATH.name,
            metrics_path=args.input_dir / METRICS_PATH.name,
            summary_path=args.input_dir / SUMMARY_PATH.name,
            report_path=REPORT_PATH if args.input_dir == OUT_DIR else args.input_dir / REPORT_PATH.name,
        )
        print(metrics[["cause_code", "reviewed", "precision", "recall"]].to_string(index=False))
        print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
