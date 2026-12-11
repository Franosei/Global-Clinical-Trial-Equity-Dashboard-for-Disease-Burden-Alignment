from py.enrolment_taxonomy import UNAVAILABLE, UNSPECIFIED, classifications, explicit_condition_tags


def test_registry_terms_are_scoped_to_the_disease(monkeypatch):
    monkeypatch.setattr("py.enrolment_taxonomy.taxonomy", lambda: {
        "DIAB": {"Diabetes Mellitus, Type 2"},
        "LUNG_CA": {"Carcinoma, Non-Small-Cell Lung"},
    })
    record = {
        "condition_mesh": {"D1": "Carcinoma, Non-Small-Cell Lung", "D2": "Diabetes Mellitus, Type 2"},
        "registered_conditions": ["Stage IV non-small cell lung cancer", "Type 2 diabetes"],
    }
    assert classifications("DIAB", record) == ("Diabetes Mellitus, Type 2",)
    assert classifications("LUNG_CA", record) == ("Carcinoma, Non-Small-Cell Lung", "Stage IV (registered)")
    assert classifications("ASTHMA", record) == (UNSPECIFIED,)
    assert classifications("LUNG_CA", {}) == (UNAVAILABLE,)


def test_cancer_stage_requires_an_explicit_in_scope_condition():
    assert explicit_condition_tags("BREAST_CA", ["Breast cancer with stage IV chronic kidney disease"]) == set()
    assert explicit_condition_tags("BREAST_CA", ["Stage IIIA breast cancer"]) == {"Stage III (registered)"}
    assert explicit_condition_tags("BREAST_CA", ["Stage 4 lung cancer"]) == set()
    assert explicit_condition_tags("BREAST_CA", ["Stage II/III breast cancer"]) == set()


def test_disease_specific_severity_keeps_ambiguous_labels_unclassified():
    assert explicit_condition_tags("ASTHMA", ["Severe eosinophilic asthma"]) == {"Severe asthma (registered)"}
    assert explicit_condition_tags("ASTHMA", ["Moderate to severe asthma"]) == set()
    assert explicit_condition_tags("KIDNEY", ["CKD stage 3b"]) == {"CKD stage 3b (registered)"}
    assert explicit_condition_tags("KIDNEY", ["Acute kidney injury stage 3"]) == set()
