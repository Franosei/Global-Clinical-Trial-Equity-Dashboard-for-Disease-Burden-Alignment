"""Match public U.S. research-payment records to Atlas trial IDs."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
from decimal import Decimal, InvalidOperation
import gzip
import json
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
from urllib.parse import urlsplit

import pandas as pd
import requests

from .ctgov import OUT_FACILITIES

PATH = OUT_FACILITIES.parents[1] / "costs" / "cms_research_payments.json.gz"
CATALOG_URL = "https://openpaymentsdata.cms.gov/api/1/metastore/schemas/dataset/items"
AMOUNT = "Total_Amount_of_Payment_USDollars"
NCT = "ClinicalTrials_Gov_Identifier"
FIELDS = {
    NCT, AMOUNT, "Record_ID", "Program_Year", "Recipient_Country",
    "Preclinical_Research_Indicator", "Dispute_Status_for_Publication", "Form_of_Payment_or_Transfer_of_Value",
}


def read_snapshot() -> dict:
    with gzip.open(PATH, "rt", encoding="utf-8") as stream:
        return json.load(stream)


def collect_payments(source, known_trials: set[str], year: int) -> tuple[dict, dict]:
    """Return one aggregate per exact Atlas study and an auditable set of exclusions."""
    records = csv.DictReader(source)
    if not FIELDS.issubset(records.fieldnames or []):
        raise ValueError(f"{year}: incomplete CMS research payment schema")
    totals = defaultdict(lambda: [0, 0])
    audit = Counter()
    seen = {}
    for row in records:
        nct_id = (row[NCT] or "").strip().upper()
        if not re.fullmatch(r"NCT[0-9]{8}", nct_id):
            audit["No exact NCT ID"] += 1
        elif nct_id not in known_trials:
            audit["Outside the Atlas U.S.-listed cohort"] += 1
        elif (row["Recipient_Country"] != "United States" or row["Program_Year"] != str(year)
              or row["Preclinical_Research_Indicator"] != "No" or row["Dispute_Status_for_Publication"] != "No"
              or row["Form_of_Payment_or_Transfer_of_Value"] != "Cash or cash equivalent"):
            audit["Excluded by payment scope or status"] += 1
        else:
            record_id = (row["Record_ID"] or "").strip()
            try:
                cents = Decimal(row[AMOUNT] or "") * 100
            except InvalidOperation:
                cents = Decimal(0)
            if not record_id.isdigit() or not cents.is_finite() or cents <= 0 or cents != cents.to_integral_value():
                audit["Invalid payment amount or record ID"] += 1
                continue
            payment = (nct_id, int(cents))
            if record_id in seen:
                if seen[record_id] != payment:
                    raise ValueError(f"{year}: conflicting revisions for research payment record {record_id}")
                audit["Duplicate payment record"] += 1
                continue
            seen[record_id] = payment
            totals[nct_id][0] += int(cents)
            totals[nct_id][1] += 1
            audit["Included payments"] += 1
    return dict(totals), dict(audit)


def fetch(years: list[int]) -> dict:
    frame = pd.read_parquet(
        OUT_FACILITIES, columns=["nct_id", "cause_code"],
        filters=[("country_iso3", "==", "USA"), ("study_type", "==", "INTERVENTIONAL")],
    ).drop_duplicates()
    trials = set(frame["nct_id"])
    memberships = frame.groupby("nct_id")["cause_code"].agg(list).to_dict()
    payments = {}
    sources = {}
    with requests.Session() as session:
        catalog = session.get(CATALOG_URL, timeout=45)
        catalog.raise_for_status()
        datasets = {dataset["title"]: dataset for dataset in catalog.json()}
        for year in sorted(set(years)):
            dataset = datasets[f"{year} Research Payment Data"]
            [url] = [item["downloadURL"] for item in dataset["distribution"] if item.get("downloadURL")]
            if urlsplit(url).hostname != "download.cms.gov":
                raise ValueError("Unexpected CMS download host")
            with session.get(url, stream=True, timeout=(15, 90)) as response:
                response.raise_for_status()
                stream = (line.decode("utf-8-sig") + "\n" for line in response.iter_lines(chunk_size=65536))
                totals, audit = collect_payments(stream, trials, year)
            if not totals:
                raise ValueError(f"{year}: CMS source returned no matching research payments")
            sources[str(year)] = {
                "url": url, "dataset": f"https://openpaymentsdata.cms.gov/dataset/{dataset['identifier']}",
                "published": dataset["modified"], "audit": audit,
            }
            for nct_id, amount in totals.items():
                payments.setdefault(nct_id, {})[str(year)] = amount
            print(f"{year}: {len(totals):,} matched studies and {audit.get('Included payments', 0):,} payments", flush=True)
    return {
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "sources": sources,
        "cohort_counts": frame.groupby("cause_code")["nct_id"].nunique().to_dict(),
        "studies": {
            nct_id: {"causes": sorted(memberships[nct_id]), "payments": years}
            for nct_id, years in payments.items()
        },
    }


def publish(snapshot: dict, path: Path = PATH) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as temporary:
        staging = Path(temporary.name)
    try:
        with gzip.open(staging, "wt", encoding="utf-8") as stream:
            json.dump(snapshot, stream, separators=(",", ":"), sort_keys=True)
        staging.replace(path)
    finally:
        staging.unlink(missing_ok=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--years", type=int, nargs="+", required=True, help="CMS payment program years")
    options = parser.parse_args()
    publish(fetch(options.years))


if __name__ == "__main__":
    main()
