# Expert review of data quality, methodology and pipeline

12 December 2026. Scope: the disease classifier, the WHO burden denominator, the equity indices, the forecast, the site planner, the recruitment simulation, the evidence audit and the validation gates. Code and data were read as committed, together with the uncommitted working tree on this date.

> **Provenance of the labels.** Every label in `data/validation/disease_matching/review_sample.csv` is a **pre-review proposal**. A proposal is not a review.
>
> - `proposed_label` and `proposal_rationale` preserve the proposal and its reasoning.
> - `review_label` is pre-filled with the proposal so the independent reviewers can confirm or change it.
> - `reviewer`, `review_date` and `review_notes` are deliberately **blank**. They belong to the independent reviewers, who sign each row after checking it.
>
> Until rows are signed, the scorer reports `review_complete: false`, `independently_verified` stays `false`, and the validation gate stays at WARN. Every figure in this report is provisional and describes the pre-review proposals. See [section 2.4](#24-what-the-independent-reviewers-do).

The detailed evidence is in [data-quality-and-methodology-assessment-2026-12-12.md](data-quality-and-methodology-assessment-2026-12-12.md). It covers data-quality levels by dataset and by disease, the stage-by-stage pipeline audit, the method-by-method assessment, the contradiction register and the remediation plan.

## 1. Verdict

| Use | Fit for purpose? | Main reason |
| --- | --- | --- |
| Descriptive map of where registered interventional studies took place, per disease | **Yes, with caveats** | The registry extraction, de-duplication and provenance checks are sound. Disease membership is wrong for a material share of records in several diseases (section 3). |
| Country equity ratio (trial share ÷ burden share) within a disease | **Partly** | Valid for most cancers, HIV, TB, malaria, sickle cell, asthma and stroke. It is **not valid** for anxiety, depression, diarrhoeal disease, road injury, hypertensive heart disease and congenital anomalies until the classifier or construct is fixed. Taiwan and Hong Kong activity silently drops out. |
| Ranking diseases against each other (research per DALY) | **No** | Numerator constructs differ in breadth from their WHO denominators (section 4). Liver cancer and cirrhosis burden due to hepatitis B and C is counted twice. Trials shared between diseases count fully in each. |
| Forecast of annual registry activity | **Yes, as a benchmark-governed projection** | The model selection is honest. It still inherits the numerator errors. |
| Site planner and budget allocation | **No for operations; yes as an illustration** | Costs are placeholders. Registry history is not capacity. The objective rewards proportionality to DALYs, not feasibility (section 6). The code already says this. |
| Recruitment evidence audit (stroke sample, coverage tables) | **Yes, descriptively** | It is careful and preserves discrepancies. Its cohort date is misstated (section 5.1). |

## 2. Review tables completed

### 2.1 Protocol followed

1. Labels were assigned using only the reviewer file: NCT ID, title, registered conditions and the WHO target definition. `review_predictions.csv` was not opened until every label was entered.
2. Before unblinding, the labelled file was hashed. SHA-256: `c3ab9c867183c419098f2dbc8d960f706cb7defe440e2166fb599341b0127335`. That hash covers the file as first labelled, when the proposals sat in the reviewer columns. The proposals were later moved to `proposed_label` and `proposal_rationale`, with no label changed. Any later difference between `proposed_label` and `review_label` therefore comes from the independent reviewers.
3. Scoring used the project's own `python -m py.disease_validation score --min-reviewed-per-disease 10`. That command regenerated `metrics.csv`, `metrics_summary.json`, `matching_rules.csv` and `docs/disease-matching-validation.md`.
4. All 597 stored predictions were recomputed from the current rules and matched (0 mismatches). The rules hash equals the hash recorded at sampling.
5. Limitation: the reviewer had read the published matching rules. That is no more knowledge than any reviewer of the public report has, but it is not ideal blinding.

**Labelling conventions.** Each of these is a decision for the project owner (section 9).

- **Construct.** The WHO GHE cause in `target_definition` decides. The classifier's term list does not.
- **Prevention.** A vaccine or prophylaxis trial aimed at the disease counts (HIV vaccine, HPV vaccine for cervical cancer, measles vaccine).
- **Population-defined trials.** A trial in people defined by the disease counts even when the intervention targets something else, for example COVID vaccine in people living with HIV.
- **Mixed and basket trials.** These count when the disease is among the enrolled conditions.
- **Co-administration vaccine trials.** These count when the target vaccine is given and its immunogenicity is assessed.
- **Symptoms are not disorders.** Preoperative anxiety, depressive symptoms used as an outcome, and drug-induced diarrhoea are excluded.
- **WHO attribution decides edge cases.** Cryptococcal meningitis and AIDS dementia are excluded from meningitis and dementia because the burden sits under HIV. Bipolar depression is excluded from depressive disorders. Postpartum depression counts under depression, not maternal conditions. Liver metastases are excluded from liver cancer.

Every non-obvious proposal has a one-line rationale in `proposal_rationale`.

### 2.2 Results (provisional: pre-review proposals, not yet independently reviewed)

Proposed labels: **337 include, 231 exclude, 29 uncertain**. All 33 diseases have at least 10 usable proposals. The scorer reports `review_complete: false` because no reviewer has signed a row yet, with `independently_verified: false` and `validation_complete: false`.

Where every sampled record in a stratum agrees, the percentile bootstrap returns a degenerate interval such as 100%–100%. That reflects the small sample, not certainty. A Wilson or Clopper–Pearson bound on about 10 records would still reach down to about 70%.

Precision and recall are weighted by inverse sampling probability within the published search frame. The 95% intervals come from a stratified bootstrap with 2,000 resamples. "If uncertain = include/exclude" shows how far the estimate moves under those two assumptions.

| Disease | Classifier +/− in frame | Precision (95% CI) | Recall (95% CI) | If uncertain = include | If uncertain = exclude |
| --- | ---: | --- | --- | --- | --- |
| Alzheimer's disease and dementias | 63 / 66 | 90% (70%–100%) | 100% (100%–100%) | P 90%, R 100% | P 90%, R 100% |
| Anxiety disorders | 69 / 50 | 0% (0%–0%) | 0% (0%–0%) | P 0%, R 0% | P 0%, R 0% |
| Asthma | 53 / 3 | 100% (100%–100%) | 100% (100%–100%) | P 100%, R 98% | P 100%, R 100% |
| Breast cancer | 118 / 11 | 100% (100%–100%) | 95% (92%–97%) | P 100%, R 94% | P 100%, R 95% |
| Cervical cancer | 14 / 54 | 100% (100%–100%) | 72% (46%–100%) | P 100%, R 72% | P 100%, R 72% |
| Cirrhosis of the liver | 59 / 19 | 100% (100%–100%) | 80% (73%–87%) | P 100%, R 80% | P 90%, R 80% |
| Colorectal cancer | 69 / 4 | 100% (100%–100%) | 100% (100%–100%) | P 100%, R 99% | P 100%, R 100% |
| Congenital anomalies | 1 / 51 | 100% (100%–100%) | 16% (6%–100%) | P 100%, R 16% | P 100%, R 16% |
| Chronic obstructive pulmonary disease | 47 / 86 | 100% (100%–100%) | 71% (50%–100%) | P 100%, R 73% | P 90%, R 71% |
| Depressive disorders | 84 / 18 | 50% (14%–87%) | 95% (78%–100%) | P 60%, R 97% | P 40%, R 95% |
| Diabetes mellitus | 94 / 53 | 100% (100%–100%) | 95% (86%–100%) | P 100%, R 90% | P 100%, R 95% |
| Diarrhoeal diseases | 82 / 80 | 60% (30%–90%) | 100% (100%–100%) | P 60%, R 100% | P 60%, R 100% |
| Viral hepatitis | 56 / 5 | 100% (100%–100%) | 98% (95%–100%) | P 100%, R 97% | P 100%, R 98% |
| Hypertensive heart disease | 5 / 101 | 100% (100%–100%) | 100% (100%–100%) | P 100%, R 100% | P 100%, R 100% |
| HIV/AIDS | 55 / 6 | 100% (100%–100%) | 93% (89%–96%) | P 100%, R 92% | P 90%, R 93% |
| Ischaemic heart disease | 44 / 34 | 100% (100%–100%) | 92% (78%–100%) | P 100%, R 87% | P 90%, R 92% |
| Kidney diseases | 33 / 70 | 78% (50%–100%) | 77% (49%–100%) | P 80%, R 79% | P 70%, R 77% |
| Liver cancer | 45 / 50 | 90% (70%–100%) | 62% (47%–80%) | P 90%, R 62% | P 90%, R 62% |
| Lower respiratory infections | 36 / 92 | 78% (50%–100%) | 48% (28%–100%) | P 80%, R 51% | P 70%, R 48% |
| Trachea, bronchus and lung cancers | 64 / 16 | 100% (100%–100%) | 100% (100%–100%) | P 100%, R 95% | P 100%, R 100% |
| Malaria | 55 / 1 | 100% (100%–100%) | 100% (100%–100%) | P 100%, R 100% | P 100%, R 100% |
| Maternal conditions | 103 / 96 | 100% (100%–100%) | 84% (68%–100%) | P 100%, R 84% | P 100%, R 84% |
| Measles | 39 / 25 | 100% (100%–100%) | 80% (69%–94%) | P 100%, R 80% | P 100%, R 80% |
| Meningitis | 83 / 6 | 75% (43%–100%) | 98% (93%–100%) | P 80%, R 97% | P 60%, R 98% |
| Neonatal conditions | 25 / 106 | 100% (100%–100%) | 70% (44%–100%) | P 100%, R 54% | P 100%, R 70% |
| Neglected tropical diseases | 198 / 28 | 100% (100%–100%) | 93% (90%–97%) | P 100%, R 91% | P 100%, R 93% |
| Prostate cancer | 65 / 7 | 100% (100%–100%) | 100% (100%–100%) | P 100%, R 100% | P 100%, R 100% |
| Road traffic injuries | 18 / 51 | 100% (100%–100%) | 37% (28%–54%) | P 100%, R 37% | P 100%, R 37% |
| Self-harm | 83 / 24 | 90% (70%–100%) | 100% (100%–100%) | P 90%, R 97% | P 90%, R 100% |
| Sickle cell disease | 88 / 1 | 100% (100%–100%) | 99% (99%–99%) | P 100%, R 99% | P 100%, R 99% |
| Stomach cancer | 40 / 32 | 90% (70%–100%) | 85% (69%–100%) | P 90%, R 85% | P 90%, R 85% |
| Stroke | 63 / 33 | 100% (100%–100%) | 94% (84%–100%) | P 100%, R 91% | P 90%, R 94% |
| Tuberculosis | 71 / 8 | 90% (70%–100%) | 97% (93%–100%) | P 90%, R 94% | P 90%, R 97% |

**How to read this.** Most diseases have about 10 labels per stratum, so a single record can move recall by 20 to 80 points. The congenital anomalies estimate rests on one classifier-negative record that carries weight 5.1. None of the estimates is precise enough for an accept/reject threshold. All of them are good enough to locate the failure mechanisms below, which are confirmed by direct probes of the matcher.

### 2.3 Disagreements by mechanism

There are 90 disagreements: 33 false positives and 57 false negatives. They are not exported to a file next to the review sample, because that would unblind the human verifier. Anyone can reproduce them after review by joining `review_sample.csv` to `review_predictions.csv` on `review_id`. They group into these mechanisms:

| Mechanism | Diseases hit | Examples (NCT) |
| --- | --- | --- |
| Registry-derived MeSH terms ("Anxiety Disorders", "Depression") are attached to symptom-level trials | ANXIETY (precision 0%), DEPRESSION (50%) | NCT05590078 preoperative anxiety VR; NCT03985917 singing for seniors |
| Inverted MeSH headings are not matched for include terms | LIVER_CA, RTI, COPD, CIRRHOSIS | `Carcinoma, Hepatocellular` (NCT00901901); `Accidents, Traffic` (NCT00062829); `Bronchitis, Chronic` (NCT00538148) |
| Excluded-phrase list misses variants | DIARR (precision 60%) | "Diarrhea Predominant Irritable Bowel Syndrome", "IBS-D", "Irritable Bowel Syndrome-bile Acid Diarrhea" |
| Study-wide exclusion is too blunt | LRI (recall 48%) | A pneumonia trial that also enrols COVID patients is dropped (NCT04829188) |
| Missing synonyms or construct members | LRI (RSV, "Lower Resp Tract Infection"), ANXIETY (PTSD, OCD), NTD (ancylostomiasis, "parasitic diseases"), MATERNAL (caesarean haemorrhage, obstetric VTE), CONGENITAL (meningomyelocele), DEPRESSION (seasonal affective disorder), SICKLE ("sickle red blood cell"), BREAST_CA (DCIS as `Carcinoma, Intraductal, Noninfiltrating`) | — |
| Negation is ignored | TB | "Bacterial Pleural Effusion Other Than Tuberculosis" (NCT00468104) counts as TB |
| Site-unspecific organ terms catch metastases | LIVER_CA | "Liver Neoplasms" on breast cancer liver metastases (NCT06567353) |
| The causal attribution differs from WHO | MENING, ALZH | Cryptococcal meningitis in AIDS (NCT00000708); AIDS dementia complex |
| Acute presentations are counted as chronic disease | KIDNEY | Septic AKI (NCT00752245); myeloma kidney |
| Only conditions are matched, never title or keywords | HIV, TB, STROKE, RTI, DIAB, STOMACH_CA | Gait training "in Patients With Stroke" with no stroke condition (NCT07127861); AIDS/TB co-infection title (NCT01344148) |

Probes confirmed outside the sample: `DM` matches dermatomyositis as diabetes. "Healthy newborn" plus hepatitis B vaccine counts as a neonatal condition. "Bronchiolitis Obliterans Syndrome", a post-transplant or GVHD lung disease, counts as a lower respiratory infection.

### 2.4 What the independent reviewers do

1. **Single reviewer.** The project uses one named reviewer per record. There is no second-reviewer column and no agreement statistic. To limit anchoring on the proposals, label each row before reading `proposed_label` and `proposal_rationale`, for example in a copy of the file with those columns hidden.
2. **Verify every row.** For each row, confirm or change `review_label`, write your name in `reviewer` and the date in `review_date`, and give a reason in `review_notes` whenever you change the label. Resolve all 29 `uncertain` rows, and every row whose rationale names a convention (search `proposal_rationale` for "convention", "GHE", "attribut").
3. **Decide the conventions** in section 9 before step 2. Several labels depend on them.
4. **Re-score** with `python -m py.disease_validation score --min-reviewed-per-disease 10`. Report the agreement between proposals and reviewers by comparing `proposed_label` with the final `review_label`.
5. Set `independently_verified: true` in `config/sources.yaml` only after steps 1–4 are done and the regenerated report has been checked.

## 3. Classifier: required fixes, in priority order

1. **Apply MeSH inversion to include terms as well as excluded phrases.** Better still, match MeSH descriptors by ID against a MeSH tree root per disease. `py/enrolment_taxonomy.py` already holds such roots. Today the two disease definitions in the codebase disagree (section 5.3).
2. **Stop counting registry-derived MeSH leaves as evidence of a disorder.** For ANXIETY and DEPRESSION, require a sponsor-entered condition naming the disorder, or a DSM/ICD term. "Anxiety" or "Depression" alone means a symptom.
3. **Add negation handling.** At minimum, drop a match preceded by "other than", "non", "without", "excluding" or "not".
4. **Extend exclusions**: IBS-D variants, bronchiolitis obliterans, cryptococcal and neoplastic meningitis, liver metastasis (`hepatic metastas*`, `secondary`), AIDS dementia complex, bipolar depression and acute kidney injury. Remove the bare `dm`.
5. **Replace the study-wide COVID exclusion** with a rule that drops a study only when every respiratory infection condition is COVID-19.
6. **Add synonyms**: RSV, "lower resp tract infection", PTSD and OCD (if the owner adopts the GBD case definition), ancylostomiasis and necatoriasis, meningomyelocele, seasonal affective disorder, sickle red cell, DCIS (a decision), caesarean haemorrhage and obstetric thromboembolism.
7. **Consider title matching as a second signal** for population-defined trials, scored separately so its precision can be measured.
8. **After any rule change, draw a new blinded sample.** The rules hash will change, and `py.validation` already refuses a stale review.

## 4. Burden denominator and construct alignment

| Issue | Effect | Fix |
| --- | --- | --- |
| **Double counting across diseases.** The HEPATITIS burden includes GHE 661, 662, 1231 and 1232: liver cancer and cirrhosis due to HBV and HCV. Those same DALYs are also inside LIVER_CA (660) and CIRRHOSIS (1230). | Any cross-disease total or share overstates burden. This is roughly 43M DALYs of hepatitis burden, a large part of it nested inside the 19M liver cancer and 43M cirrhosis DALYs. The trial numerators do not overlap the same way. | Either use acute hepatitis only (186+190+200+205) or subtract the nested leaves from 660 and 1230. Document the choice in the methods text. |
| **Hypertensive heart disease numerator is far narrower than its denominator.** GHE 1120 is coded from ICD-10 I10–I15, so deaths certified as essential hypertension are in this burden. The classifier deliberately excludes generic hypertension. | 5 study-country placements in 2021–2025 against 30M DALYs. The equity ratio and "research per DALY" for HHD measure terminology, not neglect. | Either include hypertension trials or label HHD "construct mismatch: not interpretable". (Confirm the I10–I15 mapping against the GHE methods annex.) |
| **Road injury.** GHE 1530 is dominated by trauma care. Trauma, TBI and orthopaedic trials are rarely registered with a road mechanism. | 5 placements against 69M DALYs; recall 37% even within the frame. | Treat it as not measurable from condition text. Show it greyed out with an explanation, or remove it. |
| **Congenital anomalies.** Only 1 classifier positive in the review frame; recall 16%. | Unstable; under-counts. | Add MeSH-root matching (`Congenital Abnormalities`). |
| **Trials matching several diseases count fully in each.** 8,921 trials are in more than one disease, up to 9. Anxiety and depression share 2,398; diabetes and kidney share 645. `py/ctgov.py` says trials "are split across those diseases"; the code does not split them. | Fine within a disease. Wrong if diseases are summed or compared. The docstring contradicts the behaviour. | Correct the docstring. Never sum `trial_sites` across diseases, or add fractional weights. |
| **Territories without WHO estimates are dropped.** TWN 4,130, HKG 1,774, plus MTQ, GUM, GLP, MCO, REU and others: 6,059 of 215,929 placements (2.8%). | These leave every trial share silently. Hong Kong activity may belong with China's burden. Taiwan's activity is simply lost. | Publish a "placements outside the burden cohort" count per view. Decide an explicit HKG/MAC → CHN rule. |
| **Burden estimate years.** The 2026–2030 interval uses 2023 burden and contains only part of 2026 (8,789 placements up to the October snapshot). | The current-interval equity ratio mixes a partial year with a stale denominator. | Label the interval "partial", or drop it from comparisons. |
| **WHO data quality.** 74 of 185 countries have GHE data-quality code 4, the lowest-quality evidence. | Burden shares for many LMICs, exactly the countries the equity view highlights, carry large modelled uncertainty. Only a 10% CV is simulated. | Surface `who_data_quality`. Widen the perturbation for low-quality countries or use the GHE uncertainty bounds. |

## 5. Pipeline ambiguities and contradictions

1. **Cohort date versus evidence date.** The audit doc says its cut-off of 11 December 2026 "matches all 33 frozen Atlas enrolment snapshots". The enrolment and evidence snapshots are dated `2026-12-11T10:00:07`, but the cohort itself (`ctgov_facilities.parquet`, 111,367 NCT IDs) comes from the **2026-10-23** registry build (`data/gold/refresh_status.json`). Trials registered or re-classified in between are absent. This plausibly explains the three unresolved IDs. Fix the wording, or rebuild the facility index at the same registry version.
2. **Evidence record count.** The audit says "29,429 requested records". `data/validation/trial_evidence.json.gz` holds 29,428. Reconcile or explain the difference (possibly a named stroke record).
3. **Two disease definitions.** The Atlas numerator uses substring rules (`global_health_sources.DISEASE_PATTERNS`). The enrolment taxonomy uses MeSH roots (`enrolment_taxonomy.ROOTS`), and those roots are broader for MATERNAL (`Pregnancy Complications` includes gestational diabetes and preterm labour) and NEON. The same disease label can mean different trial sets in different tabs.
4. **Two country resolvers.** `ctgov.country_to_iso3` uses pycountry fuzzy search. `enrolment.country_code` uses exact names plus an alias table. Fuzzy search can silently mis-map an unusual label. Use one shared, audited crosswalk and log unmapped labels.
5. **"trial_sites" is not sites.** In the gold layer it counts distinct study–country pairs (`nunique(nct_id)` per country). In the planner and facility layer, "site" means a facility. The dashboard and README use both senses. Rename the column `study_country_placements`.
6. **Year assignment.** The year is the start date, falling back to primary completion, then first posted. Start dates for not-yet-recruiting studies are anticipated, not actual, so recent years mix planned and real activity. Record which date was used and whether it was `ACTUAL` or `ANTICIPATED`.
7. **The generated validation report hides the reviewer.** `docs/disease-matching-validation.md` shows precision and recall without stating who labelled the records or whether they have been independently verified. The reviewer appears only in `metrics_summary.json`. Add the reviewer list and the verification state to `_write_report`.
8. **The review frame is truncated.** `sample_metadata.json` shows `max_records_per_query: 75`, so each query contributes its top 75 results by API relevance. "Population" weights therefore describe a relevance-truncated frame. Recall measured there is likely optimistic, because the easiest positives rank first. The frame also deliberately includes near-miss queries such as "heat stroke", "diabetes insipidus" and "respiratory depression". That is good for precision testing but means the weighted figures are not registry-wide rates. The report says this; the dashboard should say it too.

## 6. Methodology of the analytics

**Equity ratio and inequality indices** (`py/indices.py`)
- The arithmetic is correct, and validation checks that shares sum to 1. The premise that research should be proportional to DALYs is a normative choice and should be stated as one. It ignores where the research questions lie, whether diverse populations are needed, and where trials can feasibly run.
- The ratio is unstable for small-burden countries. One placement in a country with 0.01% of burden gives ER ≈ 100+. Report counts beside ratios. Consider a Bayesian or shrinkage estimator, or suppress ER when expected placements are below 5.
- The Gini of ER weighted by burden and Theil T are reasonable. They carry no uncertainty from either numerator misclassification or burden.

**Forecast** (`py/forecasting.py`, `py/analytics.forecast_trial_sites`)
- The design is sound: rolling-origin evaluation, a persistence benchmark, a context model only with demonstrated gain, and intervals from honest out-of-sample errors.
- There are two forecasting implementations with different selection rules (`analytics.forecast_trial_sites` and `forecasting.project_activity`). Confirm the dashboard uses only one, and retire the other.
- Registry back-fill (late registration) is not modelled. Recent complete years are systematically under-counted at snapshot time, which biases the benchmark downward.

**Planner** (`py/planner.py`)
- The greedy maximisation of alignment per dollar is coherent as a heuristic. The objective drives placements toward the largest burden shares regardless of feasibility. Its outputs are an equity illustration, not a plan. The warnings say so.
- The units are conflated. A "placement" adds 1 to a country's study count, but the facility headroom is in studies per facility per window. Two facilities in one country running the same study would be one registry placement and two planner units.
- The capacity proxy uses the facility's peak window. Window placement is affected by the partial current year, so headroom is inflated when the selected range ends in 2026.
- 34% of facility rows are anonymised and excluded. In some countries, especially those with sponsor-run sites, the reuse layer is much thinner than the real infrastructure.
- Cost scaling by the ICP health price level relative to the USA is a crude proxy for trial site costs. It is acceptable as an illustration: costs are editable starting values that each user replaces with their own protocol's figures.

**Recruitment simulation** (`py/activation_risk.py`, uncommitted change)
- The split into `recruitment_shortfall` and `budget_shortfall` is a clear improvement. The zero-site branch now returns recruitment shortfall 1.0. That is correct and covered by the updated test.
- The model fixes a gamma CV of 50%, a cost log-SD of 0.15 and uniform opening. These are stated as assumptions, which is appropriate. No site closures, no screen-failure ratio and no seasonality. Keep them labelled as scenario parameters.

**Evidence audit** (`docs/trial-recruitment-evidence-audit-2026-12-12.md`, `config/trial_evidence.yaml`)
- It is careful. It preserves registry-versus-publication discrepancies (WAKE-UP 501/503, RICAMIS 1,800/1,893). The dashboard's "met target" logic correctly counts a trial only where the published and registry counts agree.
- The stroke sample is purposive, single-reviewer and n = 8. The doc says so. Keep it out of any disease-wide rate.
- The demographic coverage denominators (posted results only, 19% of trials) are a strongly selected subset. Trials that post results differ systematically: US-sponsored, FDAAA-applicable and later phase. Coverage percentages should not be read as representativeness.

## 7. Validation framework gaps

1. **The gate checks existence, not fitness.** `py/validation.py` passes the classifier check when the review is complete, current and flagged as verified. It never looks at the metrics. With today's file, setting `independently_verified: true` would turn the gate green while ANXIETY precision is 0%. Add a per-disease threshold, for example lower 95% bound of precision ≥ 0.7, and mark failing diseases "not interpretable" in the UI rather than failing the whole build.
2. **Single-reviewer design.** The project owner has chosen one reviewer per record. The scorer therefore reports no inter-rater agreement, and reviewer error cannot be measured. Report this limitation with the results.
3. **No confidence intervals** in `metrics.csv` or the generated report. Add the stratified bootstrap used here.
4. **No regression set.** The 90 disagreement records should become contract tests, without being added to future blinded samples, so that rule fixes are verified.

## 8. Data quality summary

| Check | Result |
| --- | --- |
| `python -m py.validation` | Analytical ready: true. Warnings flag data limitations (classifier results by disease, site feasibility). |
| Test suite | 128 passed. |
| Interventional-only numerator, unique keys, simplex shares, burden provenance | Pass. |
| Classifier precision (weighted, in frame) | Below 0.8 for ANXIETY (0.0), DEPRESSION (0.5), DIARR (0.6), LRI, MENING and KIDNEY (0.75–0.78). |
| Classifier recall (weighted, in frame) | Below 0.75 for CONGENITAL (0.16), RTI (0.37), LRI (0.48), LIVER_CA (0.62), NEON (0.70), COPD (0.71), CERVIX_CA (0.72). |
| Placements outside the burden cohort | 6,059 (2.8%), mainly TWN and HKG. |
| Snapshot alignment | Facility cohort 2026-10-23 versus enrolment and evidence 2026-12-11. |
| Anonymised facility rows | 34%. |
| GHE data-quality code 4 | 74 of 185 countries. |

## 9. Decisions needed from the project owner

1. Do prevention trials (vaccines, PrEP, screening) count toward a disease's research activity? The labels assume yes.
2. Do trials defined only by population ("in people living with HIV") count for that disease? The labels assume yes.
3. Should anxiety disorders include PTSD and OCD, following the GBD/DSM-IV case definition? Should breast cancer include DCIS? Should cervical cancer include CIN and HPV vaccination? The labels assume yes to all three.
4. Hepatitis burden: acute only, or the nested liver cancer and cirrhosis leaves with those leaves removed from LIVER_CA and CIRRHOSIS?
5. HHD and road injury: widen the construct, or mark them not interpretable?
6. Hong Kong, Macao and Taiwan: map, or report separately?

## 10. Files changed by this review (not committed)

- `data/validation/disease_matching/review_sample.csv`: proposed `review_label` for all 597 rows. Two added columns, `proposed_label` and `proposal_rationale`. `reviewer`, `review_date` and `review_notes` are left blank for the independent reviewers. The scorer ignores the added columns.
- `data/validation/disease_matching/metrics.csv`, `metrics_summary.json` and `matching_rules.csv`: regenerated by the project scorer.
- `docs/disease-matching-validation.md`: regenerated by the project scorer.
- `docs/expert-review-2026-12-12.md`: this report.
- `docs/data-quality-and-methodology-assessment-2026-12-12.md`: the detailed data-quality, methodology and pipeline assessment.

`config/sources.yaml` was **not** changed, so `independently_verified` stays `false`.
