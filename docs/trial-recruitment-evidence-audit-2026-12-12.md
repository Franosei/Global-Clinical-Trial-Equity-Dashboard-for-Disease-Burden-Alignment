# Trial recruitment evidence audit

12 December 2026. The analysis is descriptive. The study IDs for all 33 frozen Atlas enrolment snapshots came from the facility release dated 23 October 2026 at 09:00 UTC. Enrolment and result fields were fetched from the 11 December 2026 registry release at 10:00 UTC. The later date does not extend the cohort to studies first registered or newly classified after the October extraction.

## What the data support

The Atlas facility index yielded **111,367 distinct NCT IDs and 122,643 trial–disease pairs** across 33 disease cohorts, with registry study start years from 2000 to 2026. **111,364 distinct records and 122,640 pairs** were available. Three assigned IDs did not resolve in the snapshot: NCT05705063, NCT07416500 and NCT07432399. This cohort comes from the Atlas facility index. Trials without usable location records, including some withdrawn studies, may be underrepresented. The coverage fractions describe this snapshot, including recent and ongoing studies.

| Evidence | Distinct trials | What the check establishes |
| --- | ---: | --- |
| Actual enrolment in the registry | 72,163 / 111,364 (64.8%) | A recorded ACTUAL enrolment count, including zero where explicitly reported. The pilot found two conflicts with other sources. |
| Sponsor-provided stop text | 10,403 / 11,579 (89.8%) | Non-blank text for 7,928 of 8,763 terminated, 2,123 of 2,434 withdrawn and 352 of 382 suspended trials. The full cohort has not been adjudicated for cause. |
| Posted registry results | 21,179 / 111,364 (19.0%) | A recorded first results posting date. |
| Reconciled country counts | 8,147 / 111,364 (7.3%) | Reported counts reconcile across arms and to actual total. 1,112 trials reported counts for multiple countries. |
| Reconciled site counts | 7 trials in the registry results screen | Five provided recognisable institutional labels and two used site codes. Screening found 18 potential records. Supplementary articles and other registries were checked only in the stroke sample. |
| At least one usable baseline demographic measure | 20,965 / 21,179 (99.0%) | Numeric age summary or counts by age, sex or gender, race or ethnicity with valid study baseline or measure group denominators. This is 18.8% of all available trials. |
| Age and sex or gender | 20,351 / 21,179 (96.1%) | Both dimensions are available in the same trial. 8,160 had age-band counts. |
| Original target paired with a comparable actual outcome | Coverage unmeasured across all 33 cohorts | The current API exposes a current estimate or actual count. The pilot recovered documented design targets for eight trials and audited the original-target date where a dated source was available. |

## Coverage by disease

Each row counts distinct trials within that disease. Trials can appear in more than one row. **Stop text** is shown over the number registered as terminated, withdrawn or suspended. **Country** denotes reported and reconciled country counts. **Multi-country** is the subset with more than one country represented. **Sites** shows reconciled counts under the narrow structured registry screen, including site codes where an institution could not be identified. The age and sex column requires both in the same trial. Use posted results as the denominator for assessing demographic reporting.

| Disease | Trials | Actual count | Posted results | Stop text | Country | Multi-country | Sites | Age & sex | Age bands | Race | Ethnicity |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Alzheimer's disease and dementias | 4,096 | 2,722 | 885 | 348 / 392 | 313 | 45 | 0 | 830 | 293 | 629 | 412 |
| Anxiety disorders | 5,205 | 3,480 | 681 | 330 / 348 | 278 | 8 | 1 | 641 | 312 | 451 | 277 |
| Asthma | 3,195 | 2,439 | 854 | 258 / 285 | 205 | 11 | 0 | 829 | 285 | 537 | 204 |
| Breast cancer | 11,054 | 6,901 | 2,183 | 1,341 / 1,478 | 910 | 105 | 2 | 2,131 | 889 | 1,407 | 879 |
| Cervical cancer | 1,634 | 873 | 255 | 149 / 169 | 90 | 10 | 0 | 246 | 127 | 172 | 119 |
| Chronic obstructive pulmonary disease | 2,917 | 2,046 | 543 | 238 / 273 | 160 | 25 | 0 | 517 | 151 | 247 | 124 |
| Cirrhosis of the liver | 1,393 | 796 | 183 | 136 / 151 | 77 | 16 | 0 | 174 | 73 | 123 | 75 |
| Colorectal cancer | 6,743 | 3,693 | 955 | 786 / 866 | 361 | 54 | 1 | 925 | 397 | 605 | 371 |
| Congenital anomalies | 1,066 | 648 | 140 | 85 / 89 | 59 | 3 | 0 | 131 | 66 | 75 | 53 |
| Depressive disorders | 9,076 | 6,070 | 1,706 | 669 / 722 | 724 | 58 | 1 | 1,632 | 700 | 1,117 | 659 |
| Diabetes mellitus | 16,728 | 12,203 | 3,404 | 1,245 / 1,392 | 1,243 | 179 | 1 | 3,304 | 1,176 | 1,923 | 1,102 |
| Diarrhoeal diseases | 1,054 | 785 | 222 | 92 / 107 | 80 | 7 | 0 | 194 | 85 | 132 | 79 |
| HIV/AIDS | 6,762 | 4,465 | 1,610 | 372 / 471 | 721 | 111 | 0 | 1,549 | 639 | 1,128 | 531 |
| Hypertensive heart disease | 13 | 11 | 2 | 1 / 1 | 1 | 0 | 0 | 2 | 1 | 1 | 1 |
| Ischaemic heart disease | 5,800 | 3,657 | 797 | 492 / 567 | 338 | 85 | 0 | 770 | 303 | 382 | 153 |
| Kidney diseases | 5,496 | 3,765 | 1,077 | 550 / 623 | 389 | 54 | 1 | 1,050 | 408 | 684 | 381 |
| Liver cancer | 2,782 | 1,370 | 377 | 359 / 380 | 165 | 21 | 0 | 369 | 178 | 256 | 168 |
| Lower respiratory infections | 2,090 | 1,407 | 395 | 233 / 265 | 138 | 26 | 0 | 380 | 170 | 214 | 131 |
| Malaria | 1,101 | 828 | 197 | 63 / 73 | 75 | 9 | 0 | 182 | 71 | 123 | 32 |
| Maternal conditions | 979 | 615 | 123 | 86 / 94 | 39 | 2 | 0 | 115 | 47 | 71 | 32 |
| Measles | 82 | 53 | 24 | 0 / 1 | 4 | 0 | 0 | 23 | 6 | 10 | 0 |
| Meningitis | 485 | 395 | 247 | 19 / 23 | 44 | 5 | 0 | 223 | 49 | 105 | 21 |
| Neglected tropical diseases | 769 | 571 | 159 | 53 / 58 | 70 | 11 | 0 | 149 | 61 | 79 | 37 |
| Neonatal conditions | 2,077 | 1,324 | 309 | 201 / 209 | 124 | 9 | 0 | 222 | 142 | 184 | 93 |
| Prostate cancer | 5,426 | 3,443 | 1,217 | 714 / 774 | 589 | 55 | 0 | 1,195 | 560 | 820 | 493 |
| Road traffic injuries | 22 | 16 | 3 | 3 / 3 | 3 | 0 | 0 | 3 | 3 | 2 | 2 |
| Self-harm | 1,047 | 637 | 189 | 89 / 89 | 84 | 3 | 0 | 166 | 81 | 140 | 99 |
| Sickle cell disease | 769 | 560 | 234 | 135 / 139 | 91 | 8 | 0 | 216 | 121 | 162 | 108 |
| Stomach cancer | 2,560 | 1,210 | 308 | 252 / 279 | 128 | 25 | 0 | 299 | 104 | 211 | 131 |
| Stroke | 7,227 | 4,175 | 800 | 586 / 646 | 347 | 45 | 1 | 776 | 324 | 472 | 243 |
| Trachea, bronchus and lung cancers | 9,184 | 5,314 | 1,931 | 1,351 / 1,487 | 701 | 139 | 0 | 1,874 | 748 | 1,311 | 759 |
| Tuberculosis | 1,012 | 685 | 184 | 59 / 66 | 75 | 21 | 1 | 175 | 64 | 116 | 36 |
| Viral hepatitis | 2,796 | 2,046 | 792 | 234 / 292 | 235 | 78 | 0 | 767 | 231 | 439 | 200 |

### How the coverage was checked

1. Compared the 33 local snapshots with the interventional facility index using NCT ID and disease code. Checked that trials assigned to multiple diseases had consistent status, actual count, results posting date and reconciled country counts.
2. Used the [ClinicalTrials.gov v2 API](https://clinicaltrials.gov/data-api/api) to retrieve the current stop reason and baseline tables for the union of trials with a stopped status or a results posting date. Reconciliation of the frozen enrolment union with `trial_evidence.json.gz` found 29,428 expected and 29,428 stored IDs, with no extras or missing IDs. Named stroke publications were reviewed separately. The NLM [registration definitions](https://clinicaltrials.gov/policy/protocol-definitions) distinguish termination, withdrawal and suspension.
3. Used the existing Atlas country reconciliation, which needs participant counts by arm and requires the countries to sum to the registered actual total. No inferred country allocations entered the audit. Geographic tables can appear in other sources even when the ClinicalTrials.gov country count is blank.
4. Screened demographic records from the baseline characteristics module for explicit age, sex or gender, race and ethnicity titles. Categorical counts had to sum to participant denominators by group. Continuous age summaries required finite values in recognised time units for the non-empty groups. The denominators describe the reported baseline or measure population and may differ from all enrolled participants. Categories can include participants whose demographic category was unknown. Age summaries do not establish how many people fall in an age band. Separate demographic and country tables cannot establish counts for the intersection. [ClinicalTrials.gov results guide](https://clinicaltrials.gov/study-basics/how-to-read-study-results)
5. Reviewed all 18 records whose baseline measure titles suggested a site breakdown. Seven named or coded site tables reconciled by arm and to actual enrolment. The other records described regions, site characteristics, a location label that did not uniquely identify the site, or a different or unreconciled population. The seven are [NCT00609115](https://clinicaltrials.gov/study/NCT00609115?tab=results), [NCT01340300](https://clinicaltrials.gov/study/NCT01340300?tab=results), [NCT01462097](https://clinicaltrials.gov/study/NCT01462097?tab=results), [NCT01928329](https://clinicaltrials.gov/study/NCT01928329?tab=results), [NCT02326363](https://clinicaltrials.gov/study/NCT02326363?tab=results), [NCT03314688](https://clinicaltrials.gov/study/NCT03314688?tab=results) and [NCT03512249](https://clinicaltrials.gov/study/NCT03512249?tab=results). Site counts describe where participants were enrolled in those studies. Recruitment rates also need activation and closure dates and must retain opened sites that enrolled zero participants.
6. Kept target history coverage unmeasured in the overall cohort. The public bulk endpoint provided the latest field. Public [record history](https://clinicaltrials.gov/study-basics/how-to-read-study-record) enables individual review, but the attempted history download returned HTTP 403. No access-controlled or non-commercial history mirror was used. The audit did not infer original targets from final counts.

## Manual validation in acute ischaemic stroke

Eight multicentre randomised studies were reviewed. The scope was adult acute ischaemic stroke treatment, with studies deliberately chosen to include accrual, funding, efficacy, futility and completed recruitment. This is a single-reviewer, purposive sample. Its fractions describe the review and cannot be used as disease-wide failure rates.

The planned number below is a documented design target or design maximum. The earliest public registry version was not verified for all eight. The contemporaneous WAKE-UP funding project documents the 800-participant plan, and the final report explicitly identifies it as the original sample size.

| Trial | Documented target or maximum | Registry actual / published comparable count | Recruitment finding and sources |
| --- | ---: | --- | --- |
| PRISMS (NCT02072226) | 948 maximum | 313 / 313 | Registry and primary paper agree that slow enrolment led to stopping. The paper reports participants enrolled at 53 stroke networks. [Design](https://pubmed.ncbi.nlm.nih.gov/29570044/) · [Main results](https://pubmed.ncbi.nlm.nih.gov/29998337/) |
| DEFUSE 3 (NCT02586415) | 476 maximum | 182 / 182 randomised | Registry and paper agree on early stopping for efficacy. The 476 figure comes from the documented adaptive design. [Registry](https://clinicaltrials.gov/study/NCT02586415) · [Protocol](https://cdn.clinicaltrials.gov/large-docs/15/NCT02586415/Prot_001.pdf) · [Main results](https://www.nejm.org/doi/full/10.1056/NEJMoa1713973) |
| IMS III (NCT00359424) | 900 maximum | 656 / 656 randomised | Registry and paper agree on futility. The paper gives 58 centres across the United States, Canada, Australia and Europe. [Main results and design](https://www.nejm.org/doi/full/10.1056/NEJMoa1214300) |
| ESCAPE (NCT01778335) | 500 maximum | 316 / 316 randomised | Registry and paper agree on early stopping for efficacy. The paper reports 22 centres across five countries and describes the exclusion of one randomised participant. [Design](https://onlinelibrary.wiley.com/doi/full/10.1111/ijs.12424) · [Main results](https://www.nejm.org/doi/full/10.1056/NEJMoa1414905) |
| WAKE-UP (NCT01525290) | 800 original | **501 / 503 randomised** | Registry status is Completed and has no stop text. The paper identifies funding cessation, while the project report adds slow accrual and changing standard of care as context. The EU results establish the 503-person randomised cohort. The audit preserves the discrepancy. [Project report](https://cordis.europa.eu/project/id/278276/reporting) · [Main results](https://www.nejm.org/doi/full/10.1056/NEJMoa1804355) · [EU results](https://www.clinicaltrialsregister.eu/ctr-search/trial/2011-005906-32/results) |
| SHINE (NCT01369069) | 1,400 maximum | 1,151 / 1,151 randomised | Registry status is Completed and has no stop text. The paper records early recruitment closure for interim futility. It reports 70 participating US sites, 63 that enrolled patients and seven that enrolled zero. [Design](https://pubmed.ncbi.nlm.nih.gov/23506245/) · [Main results and site supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC6652154/) |
| SELECT2 (NCT03876457) | 560 maximum | 352 / 352 randomised | Registry status is Completed and has no stop text. The paper records early stopping after the efficacy boundary was crossed. [Design](https://pubmed.ncbi.nlm.nih.gov/34282987/) · [Main results](https://www.nejm.org/doi/full/10.1056/NEJMoa2214403) |
| RICAMIS (NCT03740971) | 1,800 design target | **1,800 / 1,893 randomised** | Recruitment reached the documented target in the paper. Registry ACTUAL equals the documented target and differs from the reported randomised cohort. The publication's analysis population was smaller again. The audit preserves each count with its definition. [Design](https://pubmed.ncbi.nlm.nih.gov/31581929/) · [Main results](https://pubmed.ncbi.nlm.nih.gov/35972485/) |

**Stop reasons.** All four registry records labelled Terminated had a reason corroborated in the primary publication. Three more studies had an early recruitment stop documented in the paper while the registry recorded Completed. Early recruitment closure and the overall status after follow-up are distinct events. Six registry actual counts matched publication totals for the same population. The two discrepancies above remain unresolved between registry and publication.

**Geography and demographics.** WAKE-UP's EU results give Netherlands 7, Spain 45, United Kingdom 35, Austria 1, Belgium 47, Denmark 144, France 62 and Germany 162. These sum to 503. The same report gives 308 aged 18–64 and 195 aged 65–84. The country and age tables are separate. RICAMIS's appendix gives 55 site counts. They sum to **1,999 assessed for eligibility**, while **1,893 were randomised**. Those site totals therefore cannot be used as a breakdown of the randomised cohort. [WAKE-UP EU results](https://www.clinicaltrialsregister.eu/ctr-search/trial/2011-005906-32/results) · [RICAMIS appendix, pages 45–46](https://archive.lstmed.ac.uk/21065/1/JAMA-Effect%20of%20Remote%20Ischemic%20Conditioning%20vs%20Usual%20Care%20in%20Patients%20with%20Acute%20Moderate%20Ischemic%20Stroke.pdf#page=45)

**Timing for causal questions.** WAKE-UP expanded to Austria and the Netherlands after falling behind on recruitment. Those added locations are a subsequent response to enrolment difficulty. An analysis of the effect of initial site count needs a dated pre-recruitment site plan, its contemporaneous target and eligibility criteria, and separate dates for additions. Without that ordering, the data support descriptive comparisons and early-stop reconciliation. [WAKE-UP project report, pages 16–17](https://cordis.europa.eu/docs/results/278/278276/final1-wake-up-project-final-report-29012018.pdf#page=16)
