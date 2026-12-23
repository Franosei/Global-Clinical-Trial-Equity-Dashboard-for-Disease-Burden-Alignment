# Data quality, methodology and pipeline assessment

12 December 2026. Detailed technical companion to [expert-review-2026-12-12.md](expert-review-2026-12-12.md).

The expert review gives the verdict and the completed review tables. This document provides the evidence behind them:

- a graded data-quality level for every dataset and every disease;
- a stage-by-stage audit of the pipeline;
- an assessment of each analytical method;
- a register of contradictions;
- a remediation plan with acceptance criteria.

All figures were computed from the files in `data/` as they stand on this date. Section 9 lists the commands that reproduce them.

Classifier figures come from the pre-review proposals in `review_sample.csv`. They remain provisional until the independent reviewers sign every row (see section 2.4 of the expert review).

---

## Contents

1. [Grading scheme](#1-grading-scheme)
2. [Data quality level by dataset](#2-data-quality-level-by-dataset)
3. [Dataset assessments in detail](#3-dataset-assessments-in-detail)
4. [Data quality level by disease](#4-data-quality-level-by-disease)
5. [Pipeline audit, stage by stage](#5-pipeline-audit-stage-by-stage)
6. [Methodology assessment](#6-methodology-assessment)
7. [Contradiction and ambiguity register](#7-contradiction-and-ambiguity-register)
8. [Fitness for purpose by dashboard output](#8-fitness-for-purpose-by-dashboard-output)
9. [Remediation plan](#9-remediation-plan)
10. [Reproducing the figures](#10-reproducing-the-figures)

---

## 1. Grading scheme

Every dataset is graded on six dimensions. Each dimension takes one of four levels.

| Level | Meaning | Permitted use |
| --- | --- | --- |
| **A** | Fit for decision-making. Known errors are small relative to the effects being reported. | Headline figures, comparisons, decisions. |
| **B** | Fit with stated caveats. Errors are known, bounded and disclosed next to the output. | Reported figures with a visible caveat. |
| **C** | Indicative only. Errors are material or unquantified. | Exploration and context. Never a headline or a ranking. |
| **D** | Not fit for the stated purpose. Errors would change the conclusion. | Do not display, or display as "not interpretable". |

| Dimension | Question asked |
| --- | --- |
| Provenance | Is the source authoritative, versioned and traceable to a retrieval timestamp? |
| Completeness | Are the expected entities, years and fields present? |
| Accuracy | Do the values represent the real-world quantity correctly? This includes classification error. |
| Consistency | Do the definitions, units and dates agree with the other datasets they are joined to? |
| Timeliness | Is the data current enough for the period it is used for? |
| Construct fit | Does the dataset measure what the dashboard says it measures? |

The **overall level** is the lowest level among the dimensions that matter for the dataset's main use. One D therefore makes the dataset unfit for that use, however good the rest is.

---

## 2. Data quality level by dataset

| # | Dataset (file) | Main use | Prov. | Compl. | Accur. | Consist. | Timel. | Construct | **Overall** |
| --- | --- | --- | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| D1 | Study–country placements (`data/clean/ctgov_sites.parquet`) | Equity numerator | A | B | C | B | B | C | **C** (B for A-level diseases, section 4) |
| D2 | Facility index (`data/clean/ctgov_facilities.parquet`) | Planner site pool, capacity proxy | A | C | B | C | B | D | **D** for capacity; **C** for "where studies ran" |
| D3 | WHO GHE burden (`data/clean/who_daly_selected.parquet`) | Equity denominator | A | A | B | C | B | C | **B** within a disease; **C** across diseases |
| D4 | Country resources (`data/clean/country_resources.parquet`) | Cost scaling, context indicators | A | C | B | B | C | C | **C** |
| D5 | Gold indices (`data/gold/country_interval_disease.parquet`) | Dashboard figures | A | B | C | B | B | B | **C** for equity ratio; **B** for shares |
| D6 | Enrolment snapshots (`data/enrolment/*.json.gz`) | Representation evidence | A | D | A | C | A | B | **C**: descriptive on the reconciled subset only |
| D7 | Trial evidence (`data/validation/trial_evidence.json.gz`) | Status, results and benchmark evidence | A | B | B | C | A | B | **B** |
| D8 | CMS Open Payments research payments (`data/costs/cms_research_payments.json.gz`) | Published cost comparison | A | C | B | C | B | D | **C** as a U.S. reference; **D** for non-U.S. costs |
| D9 | Planning benchmarks (`config/planning_benchmarks.yaml`, untracked) | Activation, recruitment and cost scenarios | A | C | B | C | B | C | **C** |
| D10 | Classifier review sample (`data/validation/disease_matching/review_sample.csv`) | Classifier validation | B | B | C | A | A | B | **C** until signed; **D** as a release gate today |

---

## 3. Dataset assessments in detail

### D1. Study–country placements

**Profile**
- 67,840 rows and 215,929 study–country placements.
- 193 countries, 33 diseases, start years 2000–2026.
- Interventional studies only. Fetched with API v2.0.5 at registry timestamp `2026-10-23T09:00:04`.

| Dimension | Level | Evidence |
| --- | :-: | --- |
| Provenance | A | The API version, data timestamp and row counts are written to `data/gold/refresh_status.json`. |
| Completeness | B | Countries whose locations were later removed are kept (`include_removed_countries: true`), which is correct for history. The partial year is included without a flag: 2026 holds 8,789 placements against 11,795 in 2025. |
| Accuracy | C | **Disease membership:** five diseases are level D and seven level C (section 4). **Withdrawn studies are counted:** `overallStatus = WITHDRAWN` means the study never enrolled, yet there is no status filter. That is 3,003 study–country–disease rows in the facility index (1.5%). **Missing phase:** 61,594 placements (28.5%) are phase "NA". Most are device and behavioural studies, but this makes any phase filter partial. |
| Consistency | B | The column is called `trial_sites` but counts distinct study–country pairs, not sites. The planner uses "site" to mean a facility. |
| Timeliness | B | The snapshot is seven weeks older than the enrolment and evidence snapshots (contradiction C1). |
| Construct fit | C | "Registered interventional study activity" is a reasonable proxy for research effort. The proxy ignores trial size: a 20-person pilot counts the same as a 20,000-person outcome trial in a country. |

**Required actions:**
- Exclude WITHDRAWN studies, or report them separately.
- Flag the partial current year.
- Rename the column `study_country_placements`.
- Offer an enrolment-weighted variant where reconciled counts exist.

### D2. Facility index

**Profile**
- 1,228,936 rows covering 111,367 NCT IDs.
- 360,620 facility keys, of which 229,684 are named and not anonymised.

| Dimension | Level | Evidence |
| --- | :-: | --- |
| Provenance | A | Same registry build as D1. |
| Completeness | C | **Anonymised rows:** 34% are anonymised ("Research site", sponsor-masked) and the planner drops them. **Missing site status:** `location_status` is missing for 86.1% of rows. By start year the share is 99.2% (2000–2010), 95.1% (2011–2020), 75.1% (2021–2023) and 36.3% (2024–2026). Site-level recruiting status therefore exists mostly for recent studies, so the competing-recruitment screen in Plan a trial is close to blind for older activity. **Missing coordinates:** latitude and longitude are missing for 2.6% of rows. |
| Accuracy | B | 2,979 named facility keys (1.3%) are near-duplicates that differ only in punctuation or spacing in the same city, for example `aclires argentina s r l` and `aclires argentina srl`, or `j m ramos mejia` and `jm ramos mejia`. Each pair counts as two sites in `listed_site_counts`. |
| Consistency | C | **Snapshot dates:** this index (2026-10-23) is joined to enrolment evidence from 2026-12-11. **Repeated enrolment:** `enrollment` is a study-level total repeated on every facility row; 37,712 studies have more than one facility. Summing it across facilities would multiply-count participants. No current code does so, but nothing in the schema prevents it. |
| Timeliness | B | Seven weeks old on the review date. |
| Construct fit | **D** for capacity | The planner treats "a named facility listed a study in this disease" as "a site that can recruit at the planning rate". Listing is not capacity: it carries no investigator availability, patient pool, competing load or contract status. The code and README already say so. The Plan a trial shortfall graphic still multiplies listed facilities by the per-site rate ("even at full use of sites"), which reads as capacity. |

**Required actions:**
- Normalise facility keys: strip punctuation, collapse legal-form suffixes (S.R.L., GmbH, Ltd, Inc.) and drop diacritics, then re-key.
- Label the shortfall figure "if every listed facility recruited at the planning rate".
- Add a schema note, or a test, that forbids summing `enrollment` across facility rows.

### D3. WHO Global Health Estimates burden

**Profile**
- 48,840 rows: 185 countries × 33 diseases × 8 estimate years (2000, 2010, 2015, 2019–2023).
- Release GHE2023. No missing values.

| Dimension | Level | Evidence |
| --- | :-: | --- |
| Provenance | A | WHO release, source URL and GHE cause code are stored on every row. |
| Completeness | A | Every country–disease–year is present. 1,075 rows have zero DALYs, which is legitimate (for example malaria in non-endemic countries). In the gold table, rows with zero burden give a null equity ratio rather than infinity, which is correct. |
| Accuracy | B | GHE values are modelled estimates. **74 of 185 countries (40%) have data-quality code 4**, the weakest evidence tier, against 59 at code 1, 28 at code 2 and 24 at code 3. These are disproportionately the low- and middle-income countries the equity view highlights. The forecast and scenario simulations perturb burden with a single 10% coefficient of variation for every country. |
| Consistency | C | **Hepatitis overlap:** viral hepatitis includes the GHE leaves for liver cancer and cirrhosis due to hepatitis B and C. Those DALYs also sit inside LIVER_CA and CIRRHOSIS, so cross-disease totals double count. **Other datasets disagree:** territories with registry activity but no GHE estimate (Taiwan, Hong Kong, Macao, Martinique, Guam, Guadeloupe, Monaco, Réunion and others) drop out of the join, 6,059 placements in all (2.8%). |
| Timeliness | B | The latest estimate year is 2023. It is used for the 2026–2030 interval, which also contains a partial 2026. |
| Construct fit | C | Hypertensive heart disease (GHE 1120) and road injury (GHE 1530) do not match what the classifier can see in trial conditions (section 4). |

**Required actions:**
- Resolve the hepatitis nesting.
- Publish the count of placements outside the burden cohort.
- Show `who_data_quality` beside each country.
- Use the GHE uncertainty bounds, or widen the perturbation for code-4 countries.

### D4. Country resources (World Bank, ICP)

**Profile**
- 215 economies and 26 columns.
- The ICP 2021 "Actual health" price level scales site costs.

| Dimension | Level | Evidence |
| --- | :-: | --- |
| Provenance | A | World Bank API, with the indicator year stored per value. |
| Completeness | C | Health price level is missing for 46 of 215 economies (21.4%). Other gaps: logistics performance index 46, researchers per million 70 (32.6%), health spend per capita 22 and hospital beds 15. |
| Accuracy | B | These are official statistics, but the values come from different years for different countries. |
| Consistency | B | Indicator years vary widely within one column. |
| Timeliness | C | Hospital beds are older than 2015 for 42 economies, physicians for 18 and researchers for 21. Some physician values date from the 1990s. ICP is fixed at 2021, before post-2021 inflation. |
| Construct fit | C | A national health-sector price level is a crude proxy for clinical trial site cost, which is driven by investigator fees, CRO rates and regulatory overhead. It is acceptable because costs are editable starting values that each user replaces with their own protocol's figures. |

**Required actions:**
- Show the indicator year beside every context value.
- Grey out values older than ten years.
- Document the imputation used when the health price level is missing, or exclude those countries from cost-weighted plans.

### D5. Gold indices table

**Profile**
- 41,184 rows: country × six 5-year intervals × 33 diseases.
- Burden and trial shares sum to 1 within each interval and disease, as checked.

| Dimension | Level | Evidence |
| --- | :-: | --- |
| Provenance | A | Built from D1 and D3 by `py/indices.py`, with burden years recorded per row. |
| Completeness | B | `trial_sites` is null (rather than 0) in 74% of rows, while `trial_share` is 0 in the same rows. This is a sparse-encoding choice, but a consumer that does `sum(trial_sites)` and `mean(trial_sites)` gets different answers than intended. 11.1% of rows have no burden (economies outside GHE). |
| Accuracy | C | **Equity ratio is unstable at small denominators:** 2,770 of 35,868 non-null ratios exceed 10 and 661 exceed 100. 765 rows combine a burden share below 0.01% with a ratio above 5. One placement in a micro-state produces an extreme ratio that dominates colour scales and tail statistics. **Inherited error:** the table inherits the classifier error from D1. |
| Consistency | B | `trial_sites` naming (see D1). The 2026–2030 interval mixes a partial year with 2023 burden. |
| Timeliness | B | Follows D1 and D3. |
| Construct fit | B | The ratio is a valid descriptive measure once the normative premise (research ∝ DALYs) is stated. |

**Required actions:**
- Store `trial_sites` as 0, not null.
- Suppress or shrink the equity ratio when expected placements fall below 5.
- Show counts beside ratios.
- Label 2026–2030 "partial".

### D6. Enrolment snapshots

**Profile**
- 33 disease files holding 122,640 disease–study records, fetched `2026-12-11` (registry `2026-12-11T10:00:07`).
- 0 IDs missing from the API and 0 unrequested IDs in the per-disease files.

How records fall by audit outcome:

| Audit outcome | Records | Share |
| --- | ---: | ---: |
| No country results posted | 63,750 | 52.0% |
| No positive actual study total | 46,051 | 37.5% |
| **Reported and reconciled** | **8,861** | **7.2%** |
| Invalid or unreconciled country counts | 3,538 | 2.9% |
| Different or ambiguous analysis population | 221 | 0.2% |
| Ambiguous or non-country geography | 127 | 0.1% |
| Ambiguous country table | 85 | 0.1% |
| Missing or invalid group denominators | 7 | <0.1% |

| Dimension | Level | Evidence |
| --- | :-: | --- |
| Provenance | A | Per-record audit reason. Discrepancies are preserved, not overwritten. |
| Completeness | **D** for representativeness | Only 7.2% of records have country enrolment that reconciles to the study total, and only 18.7% (22,986) have posted results at all. Trials that post results are a selected group: U.S.-regulated, FDAAA-applicable, later phase and industry-sponsored. |
| Accuracy | A | Within the reconciled subset the audit is strict. Country counts must sum to the actual total and the analysis population must be unambiguous. |
| Consistency | C | The cohort of NCT IDs comes from the 2026-10-23 facility index, but the enrolment fetch is 2026-12-11 (contradiction C1). 3,094 records list removed countries. 204 records carry unmapped location labels. |
| Timeliness | A | Current on the review date. |
| Construct fit | B | Measures where participants were actually enrolled, which is closer to "representation" than placements. |

**Required action:** present enrolment shares only as "among the 7.2% of trials with reconciled country enrolment". Never present them as disease-wide representation.

### D7. Trial evidence snapshot

**Profile**
- 29,428 records at the 2026-12-11 timestamp.

| Dimension | Level | Evidence |
| --- | :-: | --- |
| Provenance | A | Source timestamp stored. Aligned with D6 by an explicit equality check in `app.py` (`_trial_evidence_scope`). |
| Completeness | B | The audit document says 29,429 requested. The file has 29,428 (contradiction C2). |
| Accuracy | B | Registry-versus-publication differences are kept, for example WAKE-UP 501/503 and RICAMIS 1,800/1,893. |
| Consistency | C | Same date gap as D6 relative to D1 and D2. |
| Timeliness | A | Current. |
| Construct fit | B | The stroke "met target" sample is purposive and n = 8. It is labelled as such. |

### D8. CMS Open Payments research payments

**Profile**
- Program years 2023, 2024 and 2025, published 2026-06-30.
- 685 studies matched across 33 diseases (HHD 5, RTI 13, MEASLES 22).

How payment rows were screened:

| Program year | Included payments | No exact NCT ID | Outside the U.S.-listed cohort | Excluded by scope or status |
| --- | ---: | ---: | ---: | ---: |
| 2023 | 49,437 | 572,642 | 463,900 | 6,495 |
| 2024 | 54,020 | 542,385 | 214,664 | 6,146 |
| 2025 | 93,056 | 591,058 | 240,988 | 6,857 |

| Dimension | Level | Evidence |
| --- | :-: | --- |
| Provenance | A | Dataset URLs and publication dates are stored per program year. |
| Completeness | C | Most research payment rows carry no exact NCT ID and cannot be linked. Linked studies are the subset whose sponsors report NCT IDs. |
| Accuracy | B | These are reported payments, audited by CMS. |
| Consistency | C | They cover industry payments to U.S. physicians and teaching hospitals, not total site cost. They omit non-industry funding, overhead, pass-through to non-covered recipients and all non-U.S. sites. |
| Timeliness | B | 2025 program year. |
| Construct fit | **D** for non-U.S. cost | The planner allocates to countries where Open Payments has no coverage. Any per-participant figure derived here describes U.S. industry payments only. |

**Required action:** label every figure from this source "U.S. industry-reported payments, not total site cost". Do not use it to price non-U.S. sites.

### D9. Planning benchmarks (`config/planning_benchmarks.yaml`, untracked)

| Benchmark | Source and cohort | Concern |
| --- | --- | --- |
| Site activation curves | ABPI 2024, seven high-income countries (AUS, DEU, ESP, FRA, GBR, ITA, POL) | No low- or middle-income country, yet the planner directs sites toward them. |
| Recruitment, industry | Citeline, completed industry trials 2022–2025, median 0.37 per site per month; earlier years 0.32 and 0.42 | Year-to-year swing of ±0.05 shows the instability of the median. |
| Recruitment, oncology | Citeline, completed oncology trials in 2025, median 0.16 | Single year. |
| Recruitment, cardiovascular | 51 phase III–IV outcome trials ≥500 participants, 2019–April 2024, median 0.40 (IQR 0.30–0.60) | Large trials only. The U.S. median of 0.20 comes from 10 trials. |
| Recruitment, stroke | 10 acute ischaemic stroke studies, 2010–2014, median 0.26 | Over ten years old and small. |
| Recruitment, Alzheimer's | 11 ADCS trials, 1999–2014, median 0.39 | Counts *randomised* participants. Other benchmarks count enrolled participants, so the units differ. |
| Site cost per participant | TEConomy/PhRMA 2025, U.S., 2023 prices, by phase | U.S. only. Combining it with ICP scaling (D4) multiplies two proxies. |

| Dimension | Level |
| --- | :-: |
| Provenance | A: every value cites a page or table. |
| Completeness | C: no LMIC activation or recruitment data. |
| Accuracy | B: values transcribed correctly from the cited tables (spot-checked against the cited pages). |
| Consistency | C: mixed units (randomised versus enrolled), eras and trial sizes. |
| Timeliness | B |
| Construct fit | C: published medians describe other trials, not the user's protocol. |

**Overall C.** These benchmarks are appropriate as labelled scenario comparisons. They are not appropriate as defaults that silently drive a plan. The file is untracked, so it is not yet under version control.

### D10. Classifier review sample

**Profile**
- 597 rows across 33 diseases, roughly 10 per stratum.
- Pre-review proposals: 337 include, 231 exclude, 29 uncertain.
- No row signed.

| Dimension | Level | Evidence |
| --- | :-: | --- |
| Provenance | B | Rules hash matches the sampling hash. Labels were hashed before unblinding. Single proposer, not yet independently reviewed. |
| Completeness | B | Every disease has ≥10 usable labels. 29 remain uncertain. |
| Accuracy | C | About 10 records per stratum gives intervals 20–80 points wide. Bootstrap intervals collapse to a point when a stratum is unanimous. |
| Consistency | A | The scorer reproduces all 597 stored predictions. |
| Timeliness | A | Current rules. |
| Construct fit | B | Frame truncated at 75 records per query by API relevance. Recall is probably optimistic. |

**Overall C** as evidence. **D as a release gate**, because `py/validation.py` checks that the review exists and is current, never that the metrics are acceptable (contradiction C7).

---

## 4. Data quality level by disease

Disease level combines classifier quality (from D10) with construct fit (from D3):

| Level | Rule |
| --- | --- |
| **A** | Precision ≥ 90% and recall ≥ 90%. |
| **B** | Both ≥ 75%. |
| **C** | Both ≥ 50%. |
| **D** | Either below 50%, or a construct mismatch between the numerator and the WHO burden. |

Placements are study–country placements in 2021–2025. Burden is 2023 global DALYs. All estimates rest on about 10–20 reviewed records and are provisional.

| Level | Disease | Placements 2021–25 | DALYs 2023 (M) | Precision | Recall | Reviewed / uncertain | Main issue |
| :-: | --- | ---: | ---: | ---: | ---: | :-: | --- |
| A | Alzheimer's disease and dementias | 2,242 | 37.5 | 90% | 100% | 20 / 0 | AIDS dementia counted (attributed to HIV by WHO). |
| A | Asthma | 1,500 | 26.9 | 100% | 100% | 12 / 1 | — |
| A | Breast cancer | 5,902 | 23.2 | 100% | 95% | 19 / 1 | DCIS under inverted MeSH missed. |
| A | Colorectal cancer | 3,514 | 22.2 | 100% | 100% | 13 / 1 | — |
| A | Diabetes mellitus | 5,833 | 92.9 | 100% | 95% | 19 / 1 | Bare `dm` matches dermatomyositis (probe). |
| A | HIV/AIDS | 1,640 | 39.0 | 100% | 93% | 14 / 2 | Title-only HIV populations missed. |
| A | Ischaemic heart disease | 1,963 | 211.7 | 100% | 92% | 18 / 2 | — |
| A | Malaria | 287 | 49.3 | 100% | 100% | 11 / 0 | — |
| A | Neglected tropical diseases | 245 | 13.5 | 100% | 93% | 18 / 2 | Hookworm synonyms missing. |
| A | Prostate cancer | 2,723 | 8.2 | 100% | 100% | 17 / 0 | — |
| A | Self-harm | 510 | 35.6 | 90% | 100% | 19 / 1 | — |
| A | Sickle cell disease | 464 | 6.6 | 100% | 99% | 11 / 0 | — |
| A | Stroke | 3,363 | 161.7 | 100% | 94% | 18 / 2 | Title-only stroke populations missed. |
| A | Trachea, bronchus and lung cancers | 7,840 | 43.2 | 100% | 100% | 18 / 2 | — |
| A | Tuberculosis | 429 | 50.8 | 90% | 97% | 16 / 2 | Negation ("other than tuberculosis") ignored. |
| A* | Viral hepatitis | 815 | 45.0 | 100% | 98% | 14 / 1 | *Within-disease only. Burden overlaps liver cancer and cirrhosis, so it must not be summed across diseases. |
| B | Cirrhosis of the liver | 844 | 43.7 | 100% | 80% | 18 / 2 | Inverted MeSH missed. |
| B | Kidney diseases | 3,229 | 45.8 | 78% | 77% | 19 / 1 | Acute kidney injury counted as chronic. |
| B | Maternal conditions | 330 | 14.1 | 100% | 84% | 20 / 0 | Obstetric haemorrhage and VTE synonyms missing. |
| B | Measles | 21 | 8.1 | 100% | 80% | 20 / 0 | Very few placements, so ratios are unstable. |
| B | Stomach cancer | 1,621 | 16.1 | 90% | 85% | 20 / 0 | — |
| C | Cervical cancer | 971 | 11.3 | 100% | 72% | 20 / 0 | CIN and HPV vaccine trials missed. |
| C | Chronic obstructive pulmonary disease | 1,427 | 79.6 | 100% | 71% | 19 / 1 | `Bronchitis, Chronic` (inverted) missed. |
| C | Depressive disorders | 3,627 | 56.5 | 50% | 95% | 18 / 2 | Symptom-level MeSH counted as disorder. |
| C | Diarrhoeal diseases | 340 | 65.1 | 60% | 100% | 20 / 0 | IBS-D variants counted. |
| C | Liver cancer | 1,421 | 20.3 | 90% | 62% | 20 / 0 | `Carcinoma, Hepatocellular` missed; metastases counted. |
| C | Meningitis | 130 | 22.5 | 75%† | 98% | 13 / 3 | Cryptococcal meningitis in AIDS counted. |
| C | Neonatal conditions | 764 | 191.6 | 100% | 70% | 19 / 1 | Healthy-newborn vaccine trials counted (probe); synonyms missing. |
| **D** | Anxiety disorders | 2,346 | 55.4 | 0% | 0% | 20 / 0 | Every sampled positive was a symptom-level trial. |
| **D** | Congenital anomalies | 440 | 49.4 | 100% | 16% | 11 / 0 | MeSH root not used. One classifier-negative record carries weight 5.1. |
| **D** | Hypertensive heart disease | 5 | 30.9 | 100% | 100% | 15 / 0 | Construct mismatch: burden includes I10–I15, numerator excludes hypertension. |
| **D** | Lower respiratory infections | 780 | 112.3 | 78% | 48% | 19 / 1 | Study-wide COVID exclusion; RSV synonyms missing. |
| **D** | Road traffic injuries | 5 | 69.8 | 100% | 37% | 20 / 0 | Construct mismatch: trauma trials do not name the road mechanism. |

† Meningitis precision is 0.7499 and rounds to 75%. It falls just below the B threshold.

**Summary:** 16 diseases at A, 5 at B, 7 at C and 5 at D.

- **Burden at D:** the five D diseases carry 318M DALYs, 18.1% of the summed burden across the 33 diseases.
- **Placements at D:** they account for 3,576 of the 57,571 summed disease placements in 2021–2025 (6.2%). A trial in several diseases is counted once in each, so this sum is not a count of unique trials.
- **Display:** their equity ratios should be shown as "not interpretable" until fixed.
- **Rankings:** C diseases should carry a caveat and be excluded from cross-disease rankings.

---

## 5. Pipeline audit, stage by stage

The build runs `py/build.py` in this order: `global_health_sources` → `ctgov` → `resources` → `indices` → `validation`. Enrolment and evidence snapshots, and cost data, are built on a separate path. The dashboard then derives plans and simulations at request time.

| # | Stage | Module | What it does | Controls present | Defects found | Severity |
| --- | --- | --- | --- | --- | --- | :-: |
| 1 | Burden fetch and harmonise | `global_health_sources.py` | Downloads GHE country workbooks and maps GHE causes to 33 diseases. | URL and release pinned. GHE code stored per row. | Hepatitis leaves nested in LIVER_CA and CIRRHOSIS. HHD and RTI construct mismatch. | High |
| 2 | Registry fetch | `ctgov.py` | Pages API v2 per disease query; interventional only. | Retries, timestamp, API version. | No status filter, so 3,003 withdrawn placements are counted. Data timestamp differs from stages 10–11. | Medium |
| 3 | Disease classification | `global_health_sources.DISEASE_PATTERNS` | Substring rules on registered conditions. | Rules hash. Blinded review sample. Unit tests. | Inverted MeSH missed. No negation. Registry-derived symptom MeSH counted. Bare `dm`. Conditions only, never title. Differs from the MeSH-root taxonomy used in stage 10. | **Critical** |
| 4 | Country resolution | `ctgov.country_to_iso3` | Maps location country names to ISO3. | pycountry. | Fuzzy search can silently mis-map. A different resolver from `enrolment.country_code`. Territories without GHE drop out at the join. | Medium |
| 5 | Year assignment | `ctgov.py` | Start date, else primary completion, else first posted. | Rule in `sources.yaml`. | Anticipated start dates mixed with actual. Fallback used is not recorded. | Medium |
| 6 | Facility keying | `ctgov.py` | Key = country, city, normalised facility name. | Anonymised flag. | 2,979 near-duplicate keys. Legal-form suffixes not collapsed. | Low |
| 7 | Resources fetch | `resources.py` | World Bank WDI and ICP indicators. | Indicator year stored. | 21% missing health price level. Stale values not flagged. | Medium |
| 8 | Index computation | `indices.py` | Intervals, shares, equity ratio, weighted Gini, Theil T. | Simplex check (shares sum to 1). | Ratio unstable at small burden. Null instead of 0 for no placements. Partial 2026 interval. No uncertainty from classifier or burden. | High |
| 9 | Validation gate | `validation.py` | Contracts on keys, shares and provenance. Classifier and costs flagged WARN. | Detects stale reviews by rules hash. | **Checks that the review exists, not that metrics pass.** Setting `independently_verified: true` would pass with ANXIETY precision at 0%. | **Critical** |
| 10 | Enrolment snapshots | `enrolment.py`, `enrolment_taxonomy.py` | Per-study country enrolment with reconciliation audit. | Strict reconciliation, reason codes. | Different disease definition (MeSH roots) from stage 3. Cohort IDs from 2026-10-23, fetched 2026-12-11. | High |
| 11 | Evidence snapshot | `trial_evidence.py` | Status, results and published counts. | Timestamp alignment check against stage 10. | Record count differs from the audit document by one. | Low |
| 12 | Cost evidence | `cms_research_payments.py`, `protocol_costs.py` | Open Payments linkage by exact NCT ID. | Per-year audit counts. | U.S.-only construct used beside non-U.S. plans. | Medium |
| 13 | Forecast | `forecasting.py`, `analytics.forecast_trial_sites` | Rolling-origin benchmark selection with empirical intervals. | Persistence benchmark. Context model only if it beats the benchmark. | Two implementations with different selection rules. Registry back-fill not modelled. | Medium |
| 14 | Portfolio planner | `planner.py` | Greedy maximisation of alignment per dollar. | Warnings in UI. Costs flagged unverified. | Placement and facility units conflated. Peak-window headroom inflated by the partial year. | High |
| 15 | Trial allocation | `trial_planning.allocate_trial` | Splits participants by the positive share gap (burden share − trial share), capped by listed facilities × per-site rate. | Largest-remainder rounding. Budget cap. | Capacity = every listed facility recruiting at the planning rate. Gap weight is an absolute share difference, so it favours large-burden countries regardless of feasibility. | High |
| 16 | Recruitment simulation | `activation_risk.py` | Gamma recruitment (CV 50%), lognormal cost (SD 0.15), uniform opening. | Recruitment and budget shortfall now separated. Zero-site case tested. | No site closure, screen failure or seasonality. Benchmarks from high-income countries only (D9). | Medium |

---

## 6. Methodology assessment

Each method is assessed for what it assumes, what threatens its validity, and whether it is fit for the use the dashboard makes of it.

### 6.1 Equity ratio (trial share ÷ burden share)

- **Assumes:** research activity should be proportional to DALYs. This is a normative position, not an empirical finding. It ignores where the open scientific questions are, the need for genetically and clinically diverse populations, and feasibility.
- **Threats:**
  - The numerator classification error (section 4).
  - Small-denominator instability (661 ratios above 100).
  - Burden modelling error for code-4 countries.
  - Equal weighting of a 20-person and a 20,000-person trial.
- **Verdict:** valid as a descriptive within-disease measure for A and B diseases, if four conditions are met: the premise is stated, counts are shown beside ratios, ratios below an expected count of 5 are suppressed or shrunk, and placements outside the burden cohort are disclosed.
- **Change:** add an empirical-Bayes (gamma–Poisson) shrinkage estimate. Expected placements = total placements × burden share; posterior ratio = (observed + α) / (expected + α).

### 6.2 Inequality indices (burden-weighted Gini of equity ratio, Theil T)

- **Assumes:** country is the unit. Burden is the right weight.
- **Threats:** sensitive to the same numerator errors. Theil T is undefined where trial share is zero, and the handling of zero shares should be documented.
- **Verdict:** fit as summary descriptors within a disease. Not comparable across diseases while constructs differ.
- **Change:** report a bootstrap interval that resamples the classifier error (draw membership from the validated precision and recall) and the burden (GHE bounds).

### 6.3 Forecast of annual registry activity

- **Assumes:** past registry activity predicts future registration. Errors are exchangeable across rolling origins.
- **Threats:**
  - **Registry back-fill:** studies are registered late, so the most recent complete year is under-counted at snapshot time and the benchmark is biased downward.
  - **Partial year:** 2026 is partial.
  - **Duplicate code:** two implementations exist.
- **Verdict:** methodologically sound design: rolling origin, honest benchmark, intervals from out-of-sample error. Fit as a labelled projection.
- **Change:**
  - Estimate a back-fill correction from successive snapshots, or exclude the last complete year from training.
  - Remove the unused implementation.

### 6.4 Portfolio planner (equity-gap optimisation)

- **Assumes:** facilities with past listings can host new studies. Cost scales with the national health price level. Proportionality to DALYs is the objective.
- **Threats:**
  - Capacity is not measured (D2 construct D).
  - The cost proxy is crude (D4).
  - Placement and facility units are conflated.
  - The objective concentrates allocation on the largest burden shares regardless of feasibility.
- **Verdict:** fit as an equity illustration ("what would proportional allocation look like"). Not fit as an operational plan. The UI already says so.
- **Change:** add a feasibility constraint or penalty, such as minimum recent activity in the disease, regulatory timelines and the LMIC activation data once available. Report how much of the alignment gain survives the constraint.

### 6.5 Trial allocation and shortfall (Plan a trial)

- **Assumes:** every listed named facility can recruit at the entered per-site rate for the entered window. The share gap is the right allocation weight.
- **Threats:**
  - Listed facilities include near-duplicates and facilities that are no longer active (site status missing for most older rows).
  - An absolute share gap favours countries with large burden shares even where the gap is proportionally small.
  - Competing-recruitment screening is blind for most rows before 2021.
- **Verdict:** fit as a scenario calculator with explicit assumptions. The "minimum site cost" figure is a lower bound under optimistic capacity and should be labelled so.
- **Change:**
  - De-duplicate facilities before counting.
  - Restrict the pool to facilities active in the last N years.
  - Show the result under both the gap weight and a relative-gap weight (burden share ÷ trial share).

### 6.6 Recruitment and activation simulation

- **Assumes:** gamma-distributed site rates with CV 50%, uniform site opening over the activation window, lognormal costs.
- **Threats:**
  - Benchmarks come from high-income countries and older cohorts (D9).
  - Randomised and enrolled units are mixed.
  - No screen-failure ratio, closure or seasonality.
- **Verdict:** fit as a sensitivity tool. The probability of reaching the target is conditional on the assumptions, not a prediction, and should be worded that way.
- **Change:** expose screen-failure and site-closure parameters. Label every benchmark with its cohort, era and unit beside the value.

### 6.7 Classifier validation design

- **Assumes:** a stratified sample from a relevance-truncated query frame, weighted by inverse sampling probability, represents the classifier's behaviour.
- **Threats:**
  - About 10 records per stratum.
  - Frame truncated at 75 records per query, so recall is probably optimistic.
  - Single proposer.
  - No inter-rater agreement.
  - No intervals in the generated report.
- **Verdict:** a sound design at an underpowered size. Adequate to locate failure mechanisms, not to certify accuracy.
- **Changes:**
  - Increase to at least 30 per stratum for C and D diseases after the fixes.
  - Keep the single-reviewer design (owner decision) and state in the report that reviewer error is not measured.
  - Add the bootstrap intervals to `metrics.csv`.
  - Turn the 90 disagreements into regression tests kept out of future blinded samples.

### 6.8 Enrolment representation evidence

- **Assumes:** reconciled country enrolment in trials with posted results represents where participants come from.
- **Threats:** only 7.2% of records reconcile and 18.7% post results, so there is strong selection toward U.S.-regulated, later-phase, industry trials.
- **Verdict:** accurate for the subset it describes. Not representative of disease-wide enrolment.
- **Change:** always display the coverage share next to any enrolment share. Compare the reconciled subset with the full cohort on phase, sponsor and region so the selection is visible.

---

## 7. Contradiction and ambiguity register

| ID | Contradiction or ambiguity | Evidence | Outputs affected | Resolution |
| --- | --- | --- | --- | --- |
| C1 | **Snapshot dates disagree.** The audit says the cut-off "matches all 33 frozen Atlas enrolment snapshots", but the cohort comes from the 2026-10-23 registry build. | `refresh_status.json` shows `2026-10-23T09:00:04`. Enrolment and evidence show `2026-12-11T10:00:07`. | Enrolment tab, evidence quality tab, Plan a trial screening. | Rebuild the facility index at the same registry version, or state both dates on every view. |
| C2 | **Evidence record count.** The audit document says 29,429 requested; the file holds 29,428. | `trial_evidence.json.gz`. | Evidence quality tab. | Reconcile and record the missing ID. |
| C3 | **Two disease definitions.** Substring rules in the numerator; MeSH roots in the enrolment taxonomy. | `global_health_sources.DISEASE_PATTERNS` and `enrolment_taxonomy.ROOTS`. | The same disease name means different trial sets on different tabs. | One definition, MeSH-root based, with documented exclusions. |
| C4 | **Two country resolvers.** Fuzzy pycountry versus an exact alias table. | `ctgov.country_to_iso3` and `enrolment.country_code`. | Country totals can differ between tabs. | One audited crosswalk with logged unmapped labels. |
| C5 | **"Sites" means two things.** In the gold table `trial_sites` counts study–country pairs; in the planner a site is a facility. | Column definitions in `indices.py` and `planner.py`. | KPI labels, README, planner text. | Rename to `study_country_placements`. Reserve "site" for facilities. |
| C6 | **Shared trials described as split, counted in full.** 8,921 trials fall in more than one disease (up to 9). The docstring says they are split; the code counts them fully in each. | `py/ctgov.py` docstring compared with the aggregation code. | Any cross-disease sum or comparison. | Fix the docstring. Forbid cross-disease sums, or use fractional weights. |
| C7 | **The gate passes on existence, not quality.** | `py/validation.py` classifier check. | Release readiness. | Add per-disease thresholds and a "not interpretable" state. |
| C8 | **Hepatitis burden counted twice.** | GHE leaves 661, 662, 1231 and 1232 sit in both HEPATITIS and LIVER_CA or CIRRHOSIS. | Cross-disease burden totals and research-per-DALY ranking. | Owner decision (expert review, section 9). |
| C9 | **Withdrawn studies counted as activity.** | No status filter; 3,003 withdrawn placements. | Equity numerator, forecast history. | Exclude, or count separately. |
| C10 | **Shortfall wording implies measured capacity.** "Even at full use of sites" multiplies listed facilities by the planning rate. | `app.py`, Plan a trial shortfall graphic. | Plan a trial. | Reword as "if every listed facility recruited at the planning rate". |
| C11 | **The validation report hides the reviewer state.** | `docs/disease-matching-validation.md` shows metrics without reviewer or verification status. | Anyone reading the report alone. | Add reviewer list and verification flag to `_write_report`. |
| C12 | **Partial current interval treated as complete.** | 2026 has 8,789 placements against 11,795 in 2025. The interval uses 2023 burden. | 2026–2030 interval, forecast training. | Label "partial", exclude from comparisons. |

---

## 8. Fitness for purpose by dashboard output

| Output | Fit? | Conditions |
| --- | :-: | --- |
| Overview map, equity ratio by country (A and B diseases) | **B** | Show counts, suppress tiny-burden ratios, disclose placements outside the cohort. |
| Overview map (C diseases) | **C** | Caveat banner naming the classifier issue. |
| Overview map (D diseases) | **D** | Show "not interpretable" until fixed. |
| Largest gaps (placements to parity) | **B** | Same as the map. Already states figures do not add up. |
| Burden against trials scatter | **B** | Add the GHE data-quality marker per country. |
| Countries by equity band | **B** | Inherits from the map. |
| Cross-disease comparison or research per DALY | **D** | Fix hepatitis nesting, HHD and RTI constructs, and shared-trial counting first. |
| Forecast | **B** | Label as projection. Back-fill correction recommended. |
| Portfolio scenarios | **C** | Equity illustration only. |
| Plan a trial allocation and shortfall | **C** | Scenario calculator. Reword capacity language (C10). |
| Recruitment and activation simulation | **C** | Conditional probability under stated benchmarks. |
| Enrolment representation | **C** | Only with the 7.2% coverage disclosed. |
| Evidence quality tab | **B** | After C1 and C2 are reconciled. |
| Published cost comparison (Open Payments) | **C** | U.S. industry payments only. |

---

## 9. Remediation plan

Priority 1 items change conclusions; complete them before any external use. Effort: S < 1 day, M 1–3 days, L > 3 days.

| P | Action | Fixes | Effort | Acceptance criterion |
| :-: | --- | --- | :-: | --- |
| 1 | One reviewer labels and signs the current sample (`next_review/review_sample.csv`). | D10 | M | Every row has `review_label`, `reviewer` and `review_date`. |
| 1 | Gate on metrics: per-disease lower 95% bound of precision ≥ 0.7 and recall ≥ 0.6, otherwise "not interpretable". | C7 | S | `py.validation` fails a disease, not the build. The UI shows the state. |
| 1 | Classifier fixes: inverted MeSH, negation, symptom MeSH, `dm`, exclusions and synonyms (expert review, section 3). | Section 4 | M | New blinded sample: no disease at D for classifier reasons. |
| 1 | Resolve the hepatitis nesting and the HHD/RTI construct decision. | C8, D3 | S | Cross-disease burden total equals the GHE parent total. HHD and RTI shown as decided. |
| 2 | Exclude withdrawn studies; flag the partial year. | C9, C12 | S | Gold table rebuilt. 2026–2030 labelled partial. |
| 2 | Align snapshot dates; reconcile the evidence count. | C1, C2 | M | One registry timestamp across all views, or both dates displayed. |
| 2 | Single disease definition and single country crosswalk. | C3, C4 | L | One module used by numerator and enrolment. Unmapped labels logged. |
| 2 | Shrink or suppress unstable equity ratios; store 0 not null. | D5 | S | No displayed ratio with expected placements below 5 without shrinkage. |
| 3 | Rename `trial_sites`; fix the shared-trial docstring. | C5, C6 | S | Grep shows no "sites" for placements. |
| 3 | Facility key normalisation; recent-activity filter for the planner pool. | D2 | M | Near-duplicate keys < 0.1%. |
| 3 | Surface GHE data quality, indicator years and benchmark cohorts in the UI. | D3, D4, D9 | M | Every context value shows its year or cohort. |
| 3 | Back-fill correction and a single forecast implementation. | 6.3 | M | Out-of-sample error reported with and without the correction. |
| 3 | Put `config/planning_benchmarks.yaml` under version control with a change log. | D9 | S | File tracked; each value cites source and page. |

---

## 10. Reproducing the figures

All commands run from the repository root.

```bash
# Validation gate and test suite
python -m py.validation
python -m pytest -q

# Classifier metrics (provisional until reviewers sign)
python -m py.disease_validation score --min-reviewed-per-disease 10
```

The dataset profiles in sections 2–4 come from these reads (pandas):

| Figure | Source and calculation |
| --- | --- |
| Row counts, null shares, years | `pd.read_parquet(<file>)`, then `.shape` and `.isna().mean()`. |
| Withdrawn placements | Facility index: drop duplicates on `nct_id`, `country_iso3`, `cause_code`; count `overall_status == "WITHDRAWN"`. |
| Near-duplicate facility keys | Named keys: lowercase, strip non-alphanumerics from name and city, keep the country; keys minus distinct normalised keys. |
| `location_status` coverage by year band | Facility index grouped by start-year band. |
| GHE data-quality codes | `who_data_quality` per country, from `who_daly_selected.parquet`. |
| Equity ratio stability | Gold table rows with burden: count `equity_ratio > 10` and `> 100`, and rows with `burden_share < 1e-4` and `equity_ratio > 5`. |
| Enrolment audit outcomes | Every record in `data/enrolment/*.json.gz`, counted by `audit`. |
| Disease levels | `metrics.csv` and the stratified bootstrap (2,000 resamples) described in the expert review, section 2.2; placements from `ctgov_sites.parquet` for 2021–2025; DALYs from GHE 2023. |

## 11. Remediation status after the review

| Finding | Correction and evidence status |
| --- | --- |
| C1–C2, evidence provenance | The audit now dates the facility cohort to 23 October and the registry evidence to 11 December. The frozen source union reconciles 29,428 expected and stored records. New snapshots retain the cohort timestamp separately from the evidence timestamp. |
| C3–C4, classification and country mapping | Production and blinded sampling share the disease matcher. MeSH subtype annotations describe studies already in the cohort. The matcher handles inverted headings, negation, symptom-only psychiatric indexing, ambiguous COVID pneumonia, tested exclusions and unambiguous synonyms. Registry and reported enrolment use a shared exact country crosswalk. The staged extraction identified exact aliases for Côte d’Ivoire, Democratic Republic of the Congo, The Gambia and other listed countries. Ambiguous or defunct jurisdictions are reported separately. Hong Kong, Macao and Taiwan remain separate. |
| C5–C6, counting | Gold publishes `study_country_placements` with the legacy column retained for compatibility. Missing placements are zero. A mixed trial can contribute in full to multiple disease cohorts. Neither placement counts nor overlapping disease burden series are added across diseases. |
| C7, C11, classifier evidence | The scoring output records reviewers, dates, the sampled rules hash, stratified uncertainty, second-review agreement and per-disease decisions. The lower bounds are 0.70 for precision and 0.60 for recall. A separate fresh sample in `data/validation/disease_matching/next_review/` excludes IDs in the previous review. Its independent labels and agreement checks remain pending. |
| C8, burden scope | The hepatitis series retains the per-disease acute and attributable chronic burden. Liver cancer and cirrhosis retain their published WHO scopes. The three series overlap, so their cross-disease sum has no interpretation. HHD and road injury remain withheld for burden comparisons. The provisional audit also withholds anxiety, congenital anomalies and lower respiratory infection comparisons until their evidence gates pass. |
| C9, historical statuses | Future registry extraction excludes withdrawn studies and retains the date field and date type used for each facility listing. The existing frozen overview discloses legacy withdrawn listings separately. The planner excludes withdrawn studies from the candidate pool. |
| C10, planning claims | The model describes feasibility scenarios under the selected recruitment and cost assumptions. Named facilities are normalised within country and city and limited to the latest five selected years. |
| C12, ratios and time coverage | Current-year ranges and gold intervals are marked partial. Dashboard forecasts train through the last complete year. Country ratios below five expected placements are withheld. Coverage shows placements without comparable WHO burden, and the table displays WHO quality codes. The scenario sensitivity widens for weaker WHO quality tiers. |
| Enrolment evidence | The country share denominator uses only reconciled reported enrolment. Coverage shows how many selected studies contributed, and model estimates have a separate column. |
| D9, benchmark provenance | `config/planning_benchmarks.yaml` is already tracked. Its sources and cohorts are recorded in the file and the Alzheimer's benchmark now identifies its randomised participant stage explicitly. The U.S. cost reference appears only when an eligible allocation includes U.S. participants. |
| Remaining release evidence | Matched registry and enrolment releases, and verified site feasibility, remain open data limitations. Costs are editable starting values entered by each user. Forecast back-fill needs archived, time-stamped registry vintages. The legacy forecast routine is retained for existing callers, while the dashboard uses `py.forecasting.project_activity`. |

The review's convention questions about symptoms, prevention and population-defined trials, DCIS/CIN, PTSD/OCD and WHO territorial aggregation are recorded in the expert review. Existing clinical scope is preserved where the evidence did not resolve a convention.

The 11 December registry rebuild in `.tmp/review-registry-crosswalk-20261212/` passed the analytical checks for all 33 diseases. It contains 208,486 study–country placements, 1,238,925 facility records and 41,382 country–interval–disease rows. The country crosswalk recovered 248 placements across eight ISO codes relative to the same registry vintage. Five ambiguous or defunct jurisdiction labels remain unmapped. The dashboard uses the October registry cohort until the refreshed disease membership has been independently reviewed and aligned with enrolment evidence. The local QA file is `.tmp/review-registry-crosswalk-20261212/qa.json`.

The project owner identified `data/validation/disease_matching/review_sample.csv` as the completed review. It provides 597 labels across all 33 diseases, of which 568 are determinate and 29 are uncertain. The dashboard reports the weighted scores for the sampled matcher. The sampling manifest identifies the previous classifier, and the file has no reviewer names, review dates or second-review records. Independent validation of the revised classifier remains open.
