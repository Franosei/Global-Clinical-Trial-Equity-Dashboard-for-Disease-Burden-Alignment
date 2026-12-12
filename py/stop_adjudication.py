"""Auditable adjudication of sponsor-provided trial stop statements.

The rules deliberately favour an indeterminate label over treating every stopped
trial as a recruitment failure.  A labelled export retains the verbatim reason,
the matched categories, the rule version and whether human review is still
needed.  Manually reviewed Atlas evidence takes precedence over these rules.
"""

from __future__ import annotations

from collections import Counter
import argparse
import csv
from dataclasses import asdict, dataclass
from datetime import date
import gzip
import json
from pathlib import Path
import re
import unicodedata

from .trial_evidence import evidence_snapshot, reviewed_evidence


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "data" / "validation" / "trial_stop_adjudications.csv.gz"
SUMMARY = ROOT / "data" / "validation" / "trial_stop_adjudications_summary.json"
RULE_VERSION = "stop-adjudication-v1"


def _normalise(value: str) -> str:
    value = unicodedata.normalize("NFKD", value).encode("ascii", "ignore").decode()
    return " ".join(re.sub(r"[^a-z0-9]+", " ", value.casefold()).split())


def _rx(*patterns: str) -> re.Pattern:
    return re.compile("|".join(f"(?:{pattern})" for pattern in patterns), re.I)


RECRUITMENT_NOUN = r"(?:recruit\w*|accru\w*|enrol\w*|participan\w*|patient\w*|subject\w*)"
RECRUITMENT_FAILURE = _rx(
    rf"(?:slow|poor|low|lack(?: of)?|insufficient|inadequate|unsuccessful|failed|failure|difficult\w*|problem\w*|limited)\s+(?:\w+\s+){{0,3}}{RECRUITMENT_NOUN}",
    rf"{RECRUITMENT_NOUN}\s+(?:\w+\s+){{0,3}}(?:slow|poor|low|insufficient|inadequate|failed|failure|difficult\w*|problem\w*|shortfall)",
    r"(?:unable|not able|could not|fail\w*)\s+to\s+(?:\w+\s+){0,2}(?:recruit|accrue|enrol)",
    r"(?:no|zero|too few|not enough)\s+(?:eligible\s+)?(?:participan\w*|patient\w*|subject\w*|enrol\w*)",
    r"(?:no|zero|lack of)\s+(?:recruitment|accrual|enrollment|enrolment)",
    r"(?:did|could|would)\s+not\s+(?:meet|reach|achieve)\s+(?:the\s+)?(?:recruitment|accrual|enrollment|enrolment|sample size)\s+(?:target|goal)?",
    r"(?:recruitment|accrual|enrollment|enrolment)\s+(?:target|goal)\s+(?:was\s+)?not\s+(?:met|reached)",
    r"(?:recruitment|accrual|enrollment|enrolment)\s+(?:issues?|challenges?|difficulties)",
)
RECRUITMENT_NEGATION = _rx(
    rf"(?:not|never)\s+(?:due|related|attributable)\s+to\s+(?:\w+\s+){{0,2}}{RECRUITMENT_NOUN}",
    rf"(?:unrelated|not related)\s+to\s+(?:\w+\s+){{0,2}}{RECRUITMENT_NOUN}",
    rf"{RECRUITMENT_NOUN}\s+(?:was|were|is|are)\s+not\s+(?:an?\s+)?(?:issue|problem|reason|factor)",
)
RECRUITMENT_SUCCESS = _rx(
    r"(?:recruitment|accrual|enrollment|enrolment)\s+(?:target|goal)\s+(?:was\s+)?(?:met|reached|achieved)",
    r"(?:target|desired|planned)\s+(?:sample size|enrollment|enrolment|accrual)\s+(?:was\s+)?(?:met|reached|achieved)",
)

CATEGORY_RULES: tuple[tuple[str, re.Pattern], ...] = (
    ("safety", _rx(r"safety", r"adverse event", r"toxicit", r"unacceptable risk", r"death")),
    ("early_efficacy", _rx(r"overwhelming efficacy", r"early efficacy", r"efficacy boundary", r"clear benefit")),
    ("futility_or_lack_of_efficacy", _rx(r"futil", r"lack of efficacy", r"inefficac", r"no efficacy", r"not effective", r"failed to show")),
    ("funding_or_resources", _rx(r"fund(?:ing|ed|s)\b", r"financial", r"budget", r"resource constraint", r"grant")),
    ("business_or_sponsor_decision", _rx(r"business decision", r"commercial", r"strategic", r"sponsor decision", r"company decision", r"portfolio")),
    ("operations_or_staffing", _rx(r"principal investigator", r"\bpi\b.*(?:left|leav|depart|relocat)", r"staff", r"personnel", r"site clos", r"institution clos", r"operational")),
    ("protocol_or_design", _rx(r"protocol", r"study design", r"eligibility", r"inclusion criteria", r"design flaw", r"feasibility")),
    ("regulatory_or_approval", _rx(r"regulator", r"\bfda\b", r"irb", r"ethics", r"approval", r"authorit", r"compliance")),
    ("intervention_or_supply", _rx(r"drug supply", r"product supply", r"device unavailable", r"manufactur", r"investigational product", r"intervention unavailable")),
    ("external_event", _rx(r"covid", r"coronavirus", r"pandemic", r"hurricane", r"earthquake", r"war\b", r"natural disaster")),
    ("objective_met", _rx(r"objective.*(?:met|achieved)", r"goal.*(?:met|achieved)", r"completed as planned", r"enough data")),
)

GENERIC_OR_REFERENTIAL = _rx(
    r"^(?:sponsor|investigator|pi|business|administrative) decision$",
    r"see (?:termination reason|detailed description|above|below)",
    r"no reason", r"unknown", r"other$", r"not specified", r"n a$",
)

MANUAL_CATEGORY_MAP = {
    "Recruitment difficulty": "insufficient_recruitment",
    "Early efficacy": "early_efficacy",
    "Futility": "futility_or_lack_of_efficacy",
    "Funding cut": "funding_or_resources",
}


@dataclass(frozen=True)
class Adjudication:
    outcome: str
    primary_category: str
    categories: str
    adjudication: str
    confidence: str
    needs_review: bool
    rule_version: str = RULE_VERSION


def adjudicate_reason(reason: str, manual_category: str | None = None) -> Adjudication:
    """Classify one reason without inferring an unmentioned recruitment failure."""
    text = _normalise(reason)
    if not text:
        return Adjudication("unavailable", "unavailable", "", "no_statement", "none", True)
    if manual_category:
        category = MANUAL_CATEGORY_MAP.get(manual_category, _normalise(manual_category).replace(" ", "_"))
        outcome = "recruitment_failure" if category == "insufficient_recruitment" else "not_recruitment_failure"
        return Adjudication(outcome, category, category, "manual_source_review", "high", False)

    recruitment = bool(RECRUITMENT_FAILURE.search(text)) and not RECRUITMENT_NEGATION.search(text)
    success = bool(RECRUITMENT_SUCCESS.search(text))
    categories = [name for name, pattern in CATEGORY_RULES if pattern.search(text)]
    if recruitment:
        categories.insert(0, "insufficient_recruitment")
    elif success:
        categories.insert(0, "recruitment_target_met")
    categories = list(dict.fromkeys(categories))

    substantive_other = [value for value in categories if value not in {"insufficient_recruitment", "recruitment_target_met", "business_or_sponsor_decision"}]
    if recruitment:
        outcome = "mixed" if substantive_other else "recruitment_failure"
        primary = "insufficient_recruitment"
        confidence, review = "high", bool(substantive_other)
    elif success:
        outcome, primary, confidence, review = "not_recruitment_failure", "recruitment_target_met", "high", False
    elif substantive_other:
        outcome, primary = "not_recruitment_failure", substantive_other[0]
        confidence, review = ("medium", len(substantive_other) > 1)
    elif categories or GENERIC_OR_REFERENTIAL.search(text):
        outcome = "indeterminate"
        primary = categories[0] if categories else "unclear_statement"
        confidence, review = "low", True
    else:
        outcome, primary, confidence, review = "indeterminate", "other_unresolved", "low", True
    return Adjudication(outcome, primary, "|".join(categories), "automated_rule", confidence, review)


def _status_by_id() -> dict[str, str]:
    """Recover status from the aligned enrolment files without duplicating it in evidence."""
    from .enrolment import read_snapshot
    from .global_health_sources import DISEASE_PATTERNS

    statuses: dict[str, str] = {}
    for cause in DISEASE_PATTERNS:
        for row in read_snapshot(cause)["records"]:
            prior = statuses.setdefault(row["nct_id"], row["status"])
            if prior != row["status"]:
                raise RuntimeError(f"Inconsistent status for {row['nct_id']}")
    return statuses


def build_adjudications(output: Path = OUTPUT, summary_path: Path = SUMMARY) -> dict:
    snapshot = evidence_snapshot()
    review = reviewed_evidence().get("trials", {})
    statuses = _status_by_id()
    rows = []
    for nct_id, record in sorted(snapshot.get("records", {}).items()):
        reason = str(record.get("reason") or "").strip()
        if not reason:
            continue
        manual = review.get(nct_id, {}).get("stop_category")
        result = adjudicate_reason(reason, manual)
        rows.append({
            "nct_id": nct_id,
            "overall_status": statuses.get(nct_id, ""),
            "stop_reason": reason,
            **asdict(result),
        })

    output.parent.mkdir(parents=True, exist_ok=True)
    columns = list(rows[0]) if rows else ["nct_id", "overall_status", "stop_reason"]
    with gzip.open(output, "wt", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)

    counts = Counter(row["outcome"] for row in rows)
    categories = Counter(row["primary_category"] for row in rows)
    summary = {
        "created_on": date.today().isoformat(),
        "source_timestamp": snapshot.get("source_timestamp"),
        "rule_version": RULE_VERSION,
        "available_stop_statements": len(rows),
        "outcome_counts": dict(sorted(counts.items())),
        "primary_category_counts": dict(sorted(categories.items())),
        "manual_source_reviews": sum(row["adjudication"] == "manual_source_review" for row in rows),
        "needs_review": sum(row["needs_review"] for row in rows),
        "output": output.relative_to(ROOT).as_posix(),
        "interpretation": "Automated labels are provisional; needs_review rows are not adjudicated outcomes for modelling.",
    }
    summary["review_queue"] = build_review_queue(output).relative_to(ROOT).as_posix()
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def build_review_queue(adjudications: Path = OUTPUT, output: Path | None = None) -> Path:
    """Write one unresolved source statement per NCT ID for one reviewer."""
    output = output or adjudications.with_name("trial_stop_review_queue.csv")
    with gzip.open(adjudications, "rt", encoding="utf-8", newline="") as stream:
        rows = [row for row in csv.DictReader(stream) if row["needs_review"] == "True"]
    columns = [
        "nct_id", "overall_status", "stop_reason", "automated_outcome", "automated_category",
        "reviewer", "review_date", "adjudicated_outcome", "adjudicated_category", "review_notes",
    ]
    with output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        for row in sorted(rows, key=lambda item: item["nct_id"]):
            writer.writerow({
                "nct_id": row["nct_id"],
                "overall_status": row["overall_status"],
                "stop_reason": row["stop_reason"],
                "automated_outcome": row["outcome"],
                "automated_category": row["primary_category"],
            })
    return output


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--summary", type=Path, default=SUMMARY)
    args = parser.parse_args()
    summary = build_adjudications(args.output, args.summary)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
