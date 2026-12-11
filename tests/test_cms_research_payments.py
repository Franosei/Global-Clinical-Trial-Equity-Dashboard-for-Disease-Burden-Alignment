import csv
import io

from py.cms_research_payments import AMOUNT, FIELDS, NCT, collect_payments


def test_cms_matches_exact_atlas_ids_and_excludes_incompatible_payments():
    row = {
        NCT: "NCT01234567", AMOUNT: "10.25", "Record_ID": "123", "Program_Year": "2025",
        "Recipient_Country": "United States", "Preclinical_Research_Indicator": "No",
        "Dispute_Status_for_Publication": "No", "Form_of_Payment_or_Transfer_of_Value": "Cash or cash equivalent",
    }
    records = [
        row, row, {**row, "Record_ID": "124", AMOUNT: "22.15"},
        {**row, "Record_ID": "125", "Dispute_Status_for_Publication": "Yes"},
        {**row, "Record_ID": "126", NCT: "NCT55555555"},
        {**row, "Record_ID": "127", NCT: "NCT01234567; NCT55555555"},
    ]
    file = io.StringIO()
    writer = csv.DictWriter(file, fieldnames=sorted(FIELDS))
    writer.writeheader()
    writer.writerows(records)
    file.seek(0)
    totals, audit = collect_payments(file, {"NCT01234567"}, 2025)
    assert totals == {"NCT01234567": [3240, 2]}
    assert audit["Duplicate payment record"] == 1
    assert audit["Excluded by payment scope or status"] == 1
    assert audit["Outside the Atlas U.S.-listed cohort"] == 1
    assert audit["No exact NCT ID"] == 1
