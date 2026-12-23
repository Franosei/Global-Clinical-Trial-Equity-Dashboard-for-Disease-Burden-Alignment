import pandas as pd

from py import ictrp
from py.registry_overlap import assess, ctgov_citations, registry_keys

TRIAL_COLUMNS = ictrp.TRIAL_COLUMNS
TOPICS = ["metformin", "insulin glargine", "sitagliptin", "empagliflozin", "liraglutide", "dapagliflozin",
          "pioglitazone", "acarbose", "glimepiride", "semaglutide", "exenatide", "vildagliptin"]


def _title(topic):
    return f"Glycaemic control with {topic} in adults with type 2 diabetes mellitus and obesity"


def _ctgov(rows):
    """rows: (nct, title, sponsor, enrolment, start year)."""
    details = pd.DataFrame([{"nct_id": n, "brief_title": t, "official_title": "", "acronym": "", "sponsor": s,
                             "enrollment": e, "start_year": y, "registry_keys": ""} for n, t, s, e, y in rows])
    index = pd.DataFrame([{"nct_id": n, "country_iso3": "CHN", "cause_code": "DIAB", "year": y}
                          for n, _, _, _, y in rows])
    return details, index


def _trial(trial_id, title, sponsor, size, year, nct=None):
    row = {"trial_id": trial_id, "registry": "ChiCTR", "year": year, "causes": "DIAB", "countries": "CHN",
           "public_title": title, "scientific_title": "", "acronym": "", "sponsor": sponsor, "target_size": size}
    return {**row, "nct_id": nct, "link": "ICTRP record cites NCT"} if nct else row


def test_registry_numbers_normalise_across_formats():
    assert registry_keys("CTRI/2022/02/040074; Wellcome 222490") == {"CTRI202202040074"}
    assert registry_keys("ChiCTR-TRC-12002345 and ChiCTR2000029308") == {"CHICTRTRC12002345", "CHICTR2000029308"}
    assert ictrp.registry_key("CTRI/2022/02/040074") == "CTRI202202040074"


def test_record_cited_by_a_ctgov_record_is_dropped_as_linked(tmp_path):
    path = tmp_path / "export.csv"
    path.write_text(
        "TrialID,Source_Register,Countries,Condition,Study_type,Phase,Date_enrollement,Public_title\n"
        "CTRI/2022/02/040074,CTRI,India,Tuberculosis,Interventional,Phase 3,2022-03-01,TB regimen trial\n"
        "CTRI/2022/02/040075,CTRI,India,Tuberculosis,Interventional,Phase 3,2022-03-01,Another TB trial\n",
        encoding="utf-8")
    details = pd.DataFrame([{"nct_id": "NCT05458323", "registry_keys": "CTRI202202040074"}])
    events, stats, trials, linked = ictrp.extract(ictrp.read_export(path), {"CTRI": "IND"}, range(2000, 2027),
                                                  ctgov_citations(details))
    assert list(trials["trial_id"]) == ["CTRI/2022/02/040075"]
    assert linked[["trial_id", "nct_id", "link"]].values.tolist() == [
        ["CTRI/2022/02/040074", "NCT05458323", "ClinicalTrials.gov cites registry ID"]]
    assert stats["dropped"] == {"cited by a ClinicalTrials.gov record": 1}


def test_unlinked_duplicate_is_estimated_with_recall_from_linked_pairs():
    # Twelve linked pairs with matching titles give the matcher a measured recall.
    linked_rows = [(f"NCT0000{i:04d}", _title(t), "Peking University", 120, 2018) for i, t in enumerate(TOPICS)]
    hidden = ("NCT09990001", "Dapagliflozin versus glimepiride for renal outcomes in type 2 diabetes kidney disease",
              "Sun Yat-sen University", 240, 2020)
    unrelated = ("NCT09990002", "Exercise counselling and dietary education programme in prediabetes community",
                 "Fudan University", 80, 2020)
    decoy = ("NCT09990003", "Acupuncture for diabetic gastroparesis symptom relief sham controlled",
             "Beijing University of Chinese Medicine", 60, 2024)
    details, index = _ctgov(linked_rows + [hidden, unrelated, decoy])

    linked = pd.DataFrame([_trial(f"L{i}", r[1], r[2], "120", 2018, nct=r[0]) for i, r in enumerate(linked_rows)],
                          columns=TRIAL_COLUMNS + ["nct_id", "link"])
    trials = pd.DataFrame([
        _trial("ChiCTR2000000001", "Dapagliflozin vs glimepiride: renal outcomes in type 2 diabetes with kidney disease",
               "Sun Yat-sen University", "240", 2020),
        _trial("ChiCTR2000000002", "Traditional Chinese medicine decoction for diabetic foot ulcer healing",
               "Guangdong Provincial Hospital", "90", 2020),
        _trial("ChiCTR2000000003", "Acupuncture for diabetic gastroparesis symptom relief sham controlled",
               "Beijing University of Chinese Medicine", "60", 2020),
    ], columns=TRIAL_COLUMNS)

    summary, review = assess(trials, linked, details, index, draws=200)
    assert summary["calibrated"] and summary["recall"] == 1.0 and summary["calibration_pairs"] == 12
    # Only the 2020 lookalike is flagged; the identical acupuncture trial is four
    # years away, outside the window, and counts as a chance (decoy) match instead.
    assert list(review["trial_id"]) == ["ChiCTR2000000001"]
    assert list(review["nct_id"]) == ["NCT09990001"]
    assert summary["flagged"] == 1 and summary["expected_chance_flags"] == 0.5
    assert summary["estimated_duplicates"] == 0.5
    assert summary["low"] <= summary["estimated_duplicates"] <= summary["high"] <= 3
    assert summary["by_cause"]["DIAB"]["trials"] == 3


def test_without_enough_linked_pairs_the_estimate_is_an_uncalibrated_lower_bound():
    details, index = _ctgov([("NCT09990001", _title("metformin"), "Peking University", 120, 2020)])
    trials = pd.DataFrame([_trial("ChiCTR2000000001", _title("metformin"), "Peking University", "120", 2020)],
                          columns=TRIAL_COLUMNS)
    linked = pd.DataFrame(columns=TRIAL_COLUMNS + ["nct_id", "link"])
    summary, _ = assess(trials, linked, details, index, draws=50)
    assert not summary["calibrated"] and summary["recall"] is None
    assert summary["estimated_duplicates"] == 1.0 and summary["rate"] == 1.0
