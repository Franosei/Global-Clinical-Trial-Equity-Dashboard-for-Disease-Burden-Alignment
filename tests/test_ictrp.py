import pandas as pd
import pytest

from py import ictrp

HEADER = ("TrialID,Source_Register,Countries,Condition,Study_type,Phase,Date_enrollement,"
          "Date_registration,Recruitment_Status,Secondary_ID,Export_date\n")
REGISTERS = {"CTRI": "IND", "ChiCTR": "CHN"}


def _events(tmp_path, rows, suffix=".csv"):
    path = tmp_path / f"export{suffix}"
    path.write_text(HEADER + "\n".join(rows) + "\n", encoding="utf-8")
    events, stats, *_ = ictrp.extract(ictrp.read_export(path), REGISTERS, years=range(2000, 2027))
    return events, stats


def test_keeps_ctri_and_chictr_and_drops_what_ctgov_already_counts(tmp_path):
    events, stats = _events(tmp_path, [
        "CTRI/2020/01/012345,CTRI,India,Pulmonary Tuberculosis,Interventional,Phase 3,15/01/2020,10/01/2020,Recruiting,,2026-12-14",
        "ChiCTR2100041234,ChiCTR,China;Hong Kong,Type 2 diabetes,Interventional study,Phase 2/ Phase 3,2021-03-01,2021-02-01,Recruiting,,2026-12-14",
        "CTRI/2019/05/000001,CTRI,India,Breast cancer,Interventional,Phase 2,2019-05-01,,Recruiting,NCT01234567,2026-12-14",
        "NCT09999999,ClinicalTrials.gov,India,Malaria,Interventional,Phase 2,2019-05-01,,Recruiting,,2026-12-14",
        "ChiCTR1900000002,ChiCTR,China,Stroke,Observational study,N/A,2019-05-01,,Recruiting,,2026-12-14",
        "ChiCTR1900000003,ChiCTR,China,Stroke,Interventional study,N/A,2019-05-01,,Withdrawn,,2026-12-14",
        "ChiCTR1900000004,ChiCTR,China,Healthy volunteers,Interventional study,Phase 1,2019-05-01,,Recruiting,,2026-12-14",
        "ISRCTN12345678,ISRCTN,India,Malaria,Interventional,Phase 3,2019-05-01,,Recruiting,,2026-12-14",
    ])
    assert set(events["trial_id"]) == {"CTRI/2020/01/012345", "ChiCTR2100041234"}
    assert stats["dropped"] == {
        "also on ClinicalTrials.gov": 1, "other source register": 2, "not interventional": 1,
        "withdrawn": 1, "no configured disease": 1,
    }
    tb = events[events["trial_id"].eq("CTRI/2020/01/012345")].iloc[0]
    assert (tb["country_iso3"], tb["year"], tb["cause_code"], tb["phase"]) == ("IND", 2020, "TB", "III")
    diabetes = events[events["trial_id"].eq("ChiCTR2100041234")]
    assert set(diabetes["country_iso3"]) == {"CHN", "HKG"} and set(diabetes["phase"]) == {"II/III"}


def test_blank_country_falls_back_to_registry_home_country(tmp_path):
    events, stats = _events(tmp_path, [
        "ChiCTR2000000001,ChiCTR,,Hepatitis B,Interventional study,Phase 4,2020-06-01,,Completed,,2026-12-14",
    ])
    assert list(events["country_iso3"]) == ["CHN"]
    assert stats["home_country_fallback"] == 1


def test_aggregate_counts_each_trial_once_per_country_year_disease(tmp_path):
    events, _ = _events(tmp_path, [
        "CTRI/2020/01/000001,CTRI,India,Tuberculosis;Pulmonary tuberculosis,Interventional,Phase 3,2020-01-01,,,,2026-12-14",
        "CTRI/2020/01/000002,CTRI,India,Tuberculosis,Interventional,Phase 3,2020-02-01,,,,2026-12-14",
    ])
    agg = ictrp.aggregate(events, "2026-12-14")
    row = agg[agg["cause_code"].eq("TB")]
    assert row[["registry", "country_iso3", "trial_sites"]].values.tolist() == [["CTRI", "IND", 2]]
    assert (agg["study_type"] == "INTERVENTIONAL").all()


def test_xml_export_is_read_like_csv(tmp_path):
    path = tmp_path / "export.xml"
    path.write_text(
        "<Trials_downloaded_from_ICTRP><Trial><TrialID>CTRI/2021/01/000009</TrialID>"
        "<Source_Register>CTRI</Source_Register><Countries>India</Countries><Condition>Malaria</Condition>"
        "<Study_type>Interventional</Study_type><Phase>Phase IIb</Phase>"
        "<Date_enrollement>2021-01-05</Date_enrollement></Trial></Trials_downloaded_from_ICTRP>",
        encoding="utf-8")
    events, *_ = ictrp.extract(ictrp.read_export(path), REGISTERS, years=range(2000, 2027))
    assert events[["country_iso3", "cause_code", "phase"]].values.tolist() == [["IND", "MALARIA", "II"]]


def test_export_without_headers_is_rejected(tmp_path):
    path = tmp_path / "export.csv"
    path.write_text("a,b,c\n1,2,3\n", encoding="utf-8")
    with pytest.raises(ValueError, match="TrialID"):
        ictrp.read_export(path)


@pytest.mark.parametrize("text, expected", [
    ("Phase 1", "I"), ("Phase II", "II"), ("Phase 2/Phase 3", "II/III"), ("Phase I/II", "I/II"),
    ("Phase 3b", "III"), ("Post Marketing Surveillance", "IV"), ("N/A", "NA"), ("Not Applicable", "NA"), ("", "NA"),
])
def test_phase_normalisation(text, expected):
    assert ictrp.standardize_phase(text) == expected


def test_frame_is_empty_but_typed_when_nothing_matches():
    frame, stats, *_ = ictrp.extract(pd.DataFrame(columns=list(ictrp.FIELDS)), REGISTERS)
    assert frame.empty and stats["trials_kept"] == 0
