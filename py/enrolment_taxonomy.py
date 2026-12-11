"""NLM MeSH hierarchy and explicit condition annotations for enrolment cohorts."""

from __future__ import annotations

from collections import defaultdict
from functools import lru_cache
import argparse
import json
from pathlib import Path
import re
from tempfile import NamedTemporaryFile

import requests

from .ctgov import match_condition_to_cause
from .global_health_sources import DISEASE_PATTERNS, EXCLUDED_PHRASES

CATALOG = Path(__file__).resolve().parents[1] / "data" / "enrolment" / "mesh-2026.json"
MESH_SOURCE = "https://nlmpubs.nlm.nih.gov/projects/mesh/MESH_FILES/newterms/mtrees2026.bin"
UNSPECIFIED = "No narrower classification recorded"
UNAVAILABLE = "Registry classification fields unavailable"

# MeSH headings used to scope the existing Atlas cohorts. Multiple headings
# denote components of a composite or complementary clinical branches.
ROOTS = {
    "HIV": ("HIV Infections",),
    "TB": ("Tuberculosis",),
    "MALARIA": ("Malaria",),
    "LRI": ("Pneumonia", "Bronchiolitis"),
    "DIARR": ("Diarrhea", "Gastroenteritis", "Cholera", "Dysentery, Bacillary", "Rotavirus Infections"),
    "HEPATITIS": ("Hepatitis, Viral, Human",),
    "MENING": ("Meningitis", "Meningococcal Infections"),
    "MEASLES": ("Measles",),
    "NTD": (
        "Dengue", "Leishmaniasis", "Schistosomiasis", "Chagas Disease", "Trypanosomiasis, African", "Filariasis",
        "Leprosy", "Rabies", "Trachoma", "Ascariasis", "Hookworm Infections", "Trichuriasis", "Fascioliasis",
        "Clonorchiasis", "Opisthorchiasis", "Cysticercosis", "Echinococcosis",
    ),
    "MATERNAL": ("Pregnancy Complications", "Puerperal Disorders"),
    "NEON": ("Infant, Newborn, Diseases",),
    "LUNG_CA": ("Lung Neoplasms",),
    "BREAST_CA": ("Breast Neoplasms",),
    "CERVIX_CA": ("Uterine Cervical Neoplasms",),
    "COLORECTAL_CA": ("Colorectal Neoplasms", "Colonic Neoplasms", "Rectal Neoplasms"),
    "LIVER_CA": ("Liver Neoplasms",),
    "STOMACH_CA": ("Stomach Neoplasms",),
    "PROSTATE_CA": ("Prostatic Neoplasms",),
    "IHD": ("Myocardial Ischemia",),
    "STROKE": ("Stroke", "Cerebral Infarction", "Intracranial Hemorrhages"),
    "HHD": (),  # General hypertension is broader than the Atlas heart-disease cohort.
    "DIAB": ("Diabetes Mellitus",),
    "KIDNEY": ("Renal Insufficiency, Chronic", "Kidney Failure, Chronic"),
    "COPD": ("Pulmonary Disease, Chronic Obstructive", "Pulmonary Emphysema", "Bronchitis, Chronic"),
    "ASTHMA": ("Asthma",),
    "DEPRESSION": ("Depressive Disorder",),
    "ANXIETY": ("Anxiety Disorders",),
    "ALZH": ("Dementia", "Alzheimer Disease"),
    "CIRRHOSIS": ("Liver Cirrhosis",),
    "RTI": ("Accidents, Traffic",),
    "SELF_HARM": ("Self-Injurious Behavior", "Suicide"),
    "SICKLE": ("Anemia, Sickle Cell",),
    "CONGENITAL": ("Congenital Abnormalities",),
}
CANCER_CAUSES = {cause for cause in ROOTS if cause.endswith("_CA")}
EXPLICIT_ANNOTATION_CAUSES = CANCER_CAUSES | {"HHD", "ASTHMA", "KIDNEY"}
ROMAN_STAGE = {"0": "0", "1": "I", "2": "II", "3": "III", "4": "IV"}
STAGE = re.compile(r"\bstage\s+(IV|III|II|I|[0-4])[ABC]?(?!\w)(?!\s*(?:/|or\b|to\b|–|-))", re.I)
CLAUSE_BREAK = re.compile(r";|\b(?:and|or|with)\b", re.I)
ASTHMA_SEVERITY = re.compile(r"severe (?:persistent |eosinophilic |allergic )?asthma", re.I)
CKD_STAGE = r"(?:stage\s*|g)(3[ab]?|[1245])"
CKD_NAME = r"(?:chronic kidney disease|ckd)"
CKD_SEVERITY = re.compile(rf"(?:{CKD_NAME}[ ,:()\-]+{CKD_STAGE}\)?|{CKD_STAGE}\s+{CKD_NAME})", re.I)


def build_catalog(tree_text: str) -> dict:
    paths = defaultdict(set)
    for line in tree_text.splitlines():
        label, separator, path = line.strip().rpartition(";")
        if separator and re.fullmatch(r"[A-Z][0-9]{2}(?:\.[0-9]+)*", path):
            paths[label.strip()].add(path)
    missing = sorted({root for roots in ROOTS.values() for root in roots if root not in paths})
    if missing:
        raise ValueError(f"MeSH headings unavailable: {', '.join(missing)}")
    terms = {}
    for cause, roots in ROOTS.items():
        branches = tuple(f"{path}." for root in roots for path in paths[root])
        # Keep explicit component headings, but omit the broad heading already
        # shown in the disease selector.
        components = set(roots[1:] if cause != "NTD" else roots)
        terms[cause] = sorted(
            label for label, tree_paths in paths.items()
            if label in components or label not in roots and any(path.startswith(branches) for path in tree_paths)
        )
    return {"release": "2026", "source": MESH_SOURCE, "terms": terms}


def taxonomy_stamp() -> int:
    try:
        return CATALOG.stat().st_mtime_ns
    except FileNotFoundError:
        return 0


@lru_cache(maxsize=1)
def _taxonomy(_mtime: int) -> dict[str, frozenset[str]]:
    with CATALOG.open(encoding="utf-8") as stream:
        catalog = json.load(stream)
    return {cause: frozenset(labels) for cause, labels in catalog["terms"].items()}


def taxonomy() -> dict[str, frozenset[str]]:
    stamp = taxonomy_stamp()
    return _taxonomy(stamp) if stamp else {}


def explicit_condition_tags(cause: str, conditions: list[str]) -> set[str]:
    if cause not in EXPLICIT_ANNOTATION_CAUSES:
        return set()
    tags = set()
    label, aliases = DISEASE_PATTERNS[cause]
    for original in conditions:
        text = original.strip()
        if cause in CANCER_CAUSES:
            for clause in CLAUSE_BREAK.split(text):
                stages = STAGE.findall(clause)
                if stages and match_condition_to_cause([clause], [label, *aliases], EXCLUDED_PHRASES.get(cause, [])):
                    tags.update(f"Stage {ROMAN_STAGE.get(stage.upper(), stage.upper())} (registered)" for stage in stages)
        elif cause == "HHD":
            lower = text.casefold()
            for label_text in ("hypertensive heart failure", "hypertensive cardiomyopathy"):
                if label_text in lower:
                    tags.add(f"{label_text.capitalize()} (registered)")
        elif cause == "ASTHMA" and ASTHMA_SEVERITY.fullmatch(text):
            tags.add("Severe asthma (registered)")
        elif cause == "KIDNEY" and (stage := CKD_SEVERITY.fullmatch(text)):
            value = next(group for group in stage.groups() if group is not None)
            tags.add(f"CKD stage {value.lower()} (registered)")
    return tags


def classifications(cause: str, row: dict, narrower: frozenset[str] | None = None) -> tuple[str, ...]:
    if "registered_conditions" not in row or "condition_mesh" not in row:
        return (UNAVAILABLE,)
    if narrower is None:
        narrower = taxonomy().get(cause, frozenset())
    terms = {term for term in row["condition_mesh"].values() if term in narrower}
    terms.update(explicit_condition_tags(cause, row["registered_conditions"]))
    return tuple(sorted(terms)) or (UNSPECIFIED,)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    response = requests.get(MESH_SOURCE, timeout=90)
    response.raise_for_status()
    catalog = build_catalog(response.content.decode("utf-8-sig"))
    CATALOG.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=CATALOG.parent, delete=False) as temporary:
        path = Path(temporary.name)
    try:
        path.write_text(json.dumps(catalog, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        path.replace(CATALOG)
    finally:
        path.unlink(missing_ok=True)
    print(f"Published {CATALOG} for {len(catalog['terms'])} Atlas cohorts.")


if __name__ == "__main__":
    main()
