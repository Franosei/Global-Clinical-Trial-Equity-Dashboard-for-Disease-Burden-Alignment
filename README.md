# Global Clinical Trial Equity Intelligence

![The Trial Equity Atlas dashboard: the disease and year controls, the headline finding, the key measures and the Resource plan inputs](docs/images/resource-plan.png)

## Overview

Clinical research is most useful when the populations represented in trials reflect the populations affected by disease. In practice, research activity is often concentrated in a relatively small number of countries, while substantial disease burden remains under-represented.

This project examines that imbalance. It brings together registered clinical trial activity from ClinicalTrials.gov and disease burden estimates from the World Health Organization, then presents the results through an interactive analytical dashboard. The aim is to support better questions about geographic representation, not to produce a league table of countries or an automated site-selection decision.

The dashboard is intended for trial planners, epidemiologists, public health researchers, research funders and policy teams who need a clear view of where research activity appears disproportionate to health need.

## Questions the dashboard can help answer

The application is designed around practical research planning questions:

- Which countries carry a material share of the selected disease burden but host little or no registered trial activity?
- How closely does the geographic distribution of trial activity follow the distribution of measured burden?
- Which countries have the largest estimated shortfall relative to proportional representation?
- Has global trial activity for the selected disease been increasing or declining?
- How might an additional portfolio of trial sites change the overall distribution?
- How sensitive are scenario results to uncertainty in burden and site placement?
- For a given budget, how much alignment can be bought, and how much of it can come from sites that already run trials rather than new ones?

The dashboard provides an executive overview, a country-level analytical table, a short-term forecast, a scenario planning workspace and a resource planner. All calculations are performed from versioned Parquet snapshots so that results can be reproduced outside the user interface.

## Data sources

![Data and sources chapter for stroke: coverage counts, the provenance of each data source with its timestamp, and the country-level analytical table](docs/images/data-and-sources.png)

### Clinical trial activity

Trial records are retrieved from the [ClinicalTrials.gov API version 2](https://clinicaltrials.gov/data-api/api). Only records registered as **Interventional** are included; observational studies and expanded-access records are excluded. The source is normally refreshed on weekdays. The application records both the upstream data timestamp and the time at which the local analytical snapshot was published.

The historical extraction uses a unique NCT study and country combination as its activity unit. A study listed in three countries contributes one activity unit to each country. Multiple facilities belonging to the same study within one country are counted once. Countries recorded by ClinicalTrials.gov as removed from an earlier study version are retained for country-level history, but not for facility capacity. The measure is registered interventional study-country activity, not a literal count of facilities or participants.

Conditions are assigned to diseases using a curated list of terms for each disease. Three rules keep the matching precise:

- A term must start at a word boundary.
- A term whose last word is three characters or fewer must also end at one.
- Each disease can list phrases removed before matching, such as *respiratory depression* for depression or *pulmonary hypertension* for hypertensive heart disease.

A study can count towards more than one disease when its registered conditions genuinely match more than one. The matching rules are tested against real condition labels in `tests/test_matching.py`.

### Registry coverage limitation

All trial activity comes from ClinicalTrials.gov. Many trials are registered only in another national or regional registry, such as:

- the Clinical Trials Registry - India (CTRI);
- the Chinese Clinical Trial Registry (ChiCTR);
- the Japan Registry of Clinical Trials (jRCT);
- the Pan African Clinical Trials Registry (PACTR);
- the EU Clinical Trials Register and CTIS.

Those trials are missing from the registry data. Counted alone, trial activity would be underestimated for countries in Africa, Asia, Europe and elsewhere outside the United States, so the dashboard would overestimate how far those countries fall short of their share of disease burden. The undercount is likely largest in countries with a strong national registry, such as India and China. The dashboard can add an estimate of the missing trials for every year, described below. Treat a low Equity Ratio as a prompt to check local registries, not as proof that few trials take place there.

#### Estimated trials in other registries

`py/registry_gap.py` estimates how many trials starting between 2021 and 2025 are missing, country by country, and how the comparison changes when they are added. `py/registry_ratio.py` then estimates, by MCMC, how the share of trials registered only elsewhere differs in every other year, so the estimate covers 2000 to 2026.

The **Data view** control in the top bar offers three views:

| View | Counts | Purpose |
|---|---|---|
| **Observed** (default) | Registry records only | Reproducible baseline |
| **Coverage-adjusted** | Registry records plus the middle estimate of trials registered elsewhere | Exploratory prioritisation |
| **Uncertainty** | As coverage-adjusted, with the estimate's 90% ranges | Whether conclusions remain robust |

In the coverage-adjusted and uncertainty views, each country's estimate is added to its counts for every year and labelled *Other registries (estimated)*.

#### A different ratio for every year

The share of trials registered only elsewhere has changed over time, so the 2021–2025 ratio cannot simply be carried to other years. India shows why:

| India | ClinicalTrials.gov placements a year | CTRI registrations a year |
|---|---|---|
| 2007–2020 | 53–123 | about 1,550 (21,739 by 2020) |
| 2021–2023 | 85–97 | about 12,600 (59,532 by 2023) |
| After 2023 | 95–96 | about 21,000 (123,503 latest) |

A constant ratio would overstate India's missing trials before 2021 roughly eightfold. `py/registry_ratio.py` therefore estimates each WHO region's ratio for every year from 2000 to 2026, relative to its 2021–2025 level. For region *R* and year *t*:

```text
WHO trials[R, t] ~ a[R] × (ClinicalTrials.gov trials[R, t] + window-ratio missing trials[R, t] × g[R, t])
```

- **WHO trials:** the [WHO Global Observatory](https://www.who.int/observatories/global-observatory-on-health-research-and-development/monitoring/number-of-clinical-trials-by-year-country-who-region-and-income-group) counts of trials by region and year, from all registries in WHO ICTRP. The Observatory publishes no download, so the values in `data/reference/who_observatory_trials_by_region_year.csv` were read from its chart and are approximate (about ±10%). 2026 is incomplete and left out of the fit.
- **Window-ratio missing trials:** each country's ClinicalTrials.gov trials that year, times its 2021–2025 ratio of missing to registry trials. A country with no registry trials contributes its window yearly average.
- **g[R, t]:** the year's ratio relative to the window. Its logarithm follows a Gaussian random walk, so it may drift from year to year but not jump without evidence. It is scaled so that each region's 2021–2025 estimate is unchanged.
- **a[R]:** a free scale factor. WHO counts all diseases and observational studies, while the dashboard counts interventional trials in 33 diseases.
- **Error:** a log-normal error combines the chart-reading error with an extra scope error that the model estimates.
- **India:** CTRI's totals by period (2007–2020, 2021–2023 and 2024 to date) add a second likelihood on South-East Asia's ratio, through India's estimate.

The model is fitted in PyMC with the No-U-Turn sampler: 2 chains, 1,500 tuning steps and 1,000 draws each. Validation reports the largest R-hat, the smallest effective sample size and the number of divergences. The current fit has R-hat 1.00, a minimum bulk ESS of 816 and no divergences. The fit takes about five minutes, so it is saved (`data/clean/registry_gap_year_ratio.parquet`, 1,000 draws) and reused while its inputs are unchanged.

Posterior median ratio, relative to 2021–2025:

| Region | 2005 | 2010 | 2015 | 2020 | 2025 | 2026 |
|---|---|---|---|---|---|---|
| South-East Asia | 0.01 | 0.01 | 0.13 | 0.60 | 1.27 | 1.52 |
| Western Pacific | 0.08 | 0.29 | 0.72 | 1.33 | 0.95 | 0.93 |
| Europe | 0.09 | 0.18 | 0.50 | 1.17 | 0.89 | 0.89 |
| Eastern Mediterranean | 0.09 | 0.15 | 0.44 | 0.68 | 1.01 | 1.00 |
| Americas | 0.43 | 0.65 | 0.97 | 1.05 | 0.96 | 0.96 |
| Africa | 0.63 | 0.68 | 0.78 | 0.97 | 1.01 | 1.01 |

A country's estimate in a year is its registry placements that year, times its region's ratio that year, scaled so its 2021–2025 total is unchanged. A country with no placements follows its disease's yearly registry total. The coverage-adjusted view uses the posterior median ratio. The uncertainty view pairs each ratio draw with a draw of missing trials, so both uncertainties carry into the ranges. 2026 has no WHO data, so its ratio follows the random walk and its range is wide (South-East Asia: 0.74 to 3.01).

Limits:

- The ratio is estimated for regions, not countries. Within a region, Japan's registrations fell while China's rose, and the regional ratio cannot separate them.
- Each country's disease mix is assumed constant over time.
- If WHO counts by country and year are added to `data/reference/who_observatory_trials_by_country_year.csv`, they set those countries' profiles directly.

The chosen view flows through to:

- the headline figures;
- the map, the largest gaps, the scatter and the equity bands;
- the country table, which shows the estimated part of each count;
- the portfolio scenarios;
- the methods example;
- the trial planner's country priorities and the approved-protocol allocation.

In the uncertainty view, the map no longer shows equity ratios. Instead it groups countries as under-represented in at least 95% of simulations, uncertain, or at or above parity in at least 95%. The alignment figure shows its 90% range, and the headline says how many under-represented countries remain so. It works for any selected years. The pipeline saves 1,000 of the 20,000 simulation draws of each country's missing trials (`data/clean/registry_gap_draws.parquet`), with each country's disease split (`registry_gap_weights.parquet`). The dashboard spreads them over the selected years with the yearly ratio draws.

Facility shortlists and site screening use registry records in every view, because other registries do not list facilities in a comparable form. The activity forecast follows the selected view; every year carries an estimate, so the window's edges create no artificial jump.

If a WHO ICTRP export is imported, India and China receive no estimate, so their CTRI and ChiCTR trials are not counted twice.

For each country, the estimated number of missing trials is:

```text
registry trials added in the window × interventional share × share in the 33 diseases × (1 − overlap with ClinicalTrials.gov)
```

The model draws each input 20,000 times from a range, with a fixed seed so that results are reproducible, and reports 5th, 50th and 95th percentiles as a 90% range. Every country carries an evidence tier:

| Tier | Countries | Basis |
|---|---|---|
| A | India, China, United States | Direct published evidence |
| B | Japan, Iran, Brazil, Thailand, South Korea, Germany, Australia, New Zealand | National registry totals, with some assumed ranges |
| C | Africa | The Pan African registry's total, split across countries by their ClinicalTrials.gov activity (Egypt 30–70%) |
| C | EU and EEA countries, United Kingdom | One regional range: 10–60% more trials than ClinicalTrials.gov holds |
| D | All other countries | No registry evidence: 0–50% more trials, assumed |

Tier C and D ranges are judgement, not measurement. Trial counts by country and the WHO burden figures come from this repository. The published figures are:

| Used for | Figure | Source |
|---|---|---|
| Share of all trials in the 33 diseases (26%) | 245,999 interventional trials started 2000–2019, of which the dashboard holds 64,401 | ClinicalTrials.gov analysis |
| India, 2020 | 21,739 trials | Frontiers in Pharmacology |
| India, 2023 | 59,532 trials | Indian J Med Ethics |
| India, latest | 123,503 trials | Clinical Trials Registry - India |
| China, 2023 | 5,841 domestic randomised trials on its own registry, 1,817 on ClinicalTrials.gov | medRxiv preprint |
| China and Japan totals | 80,333 and 57,754, against 157,618 for the USA | WHO Global Observatory on Health R&D |
| Africa, Brazil, Australia, Thailand, Germany | Size of each registry | Saberwal, J Biosci 2024 |
| Trials on two registries | 14% for India, 29.1% for Germany, 0.5% for Iran | Zarin et al., [Update on Trial Registration 11 Years after the ICMJE Policy Was Established](https://doi.org/10.1056/NEJMsr1601330), NEJM |

The ranges drawn around these figures, such as the share of a registry's records that start in the window, are judgement. `EVIDENCE` in `py/registry_gap.py` lists, for each registry, its sources, its assumed ranges and any figure still without a citation.

Validation warns while any figure lacks a source. These still lack one:

- Iran's 15,000–25,000 trials;
- South Korea's 10,000 records;
- India's interventional share;
- the European and United States ranges, which are wholly assumed.

The dashboard works one disease at a time. Each country's missing trials are therefore split across diseases in proportion to that country's own disease mix on ClinicalTrials.gov. The mix is shrunk towards the global mix by 10 pseudo-trials, so a country with few or no trials receives a plausible mix. Burden comes from the same WHO estimates. Per-disease placements and the countries compared match the dashboard's own 2021–2025 figures, so "today" values equal the dashboard's.

Whatever the view, the Overview chapter's **Trials registered elsewhere** panel compares observed and adjusted figures for the selected disease:

- the equity ratio today and with other registries, for the fifteen highest-burden countries;
- the estimated number of missing placements and the adjusted alignment score;
- how many under-represented countries remain under-represented in at least 95% of simulations.

A table lists every country with its ranges, its chance of being under-represented and its evidence tier. The headline text gives the number of estimated placements included and the widest-gap country's chance of being under-represented.

Across all diseases, the estimate adds about 39,000 trials (90% range 30,000 to 48,000) to the 48,596 counted. Alignment rises from 39 to 43 (range 40 to 47). Of 127 countries under-represented today, 123 remain so with at least 95% probability. Brazil, China, Iran and Thailand are no longer certain to be under-represented.

### Disease-matching validation

Matcher unit tests protect known edge cases, but they do not measure performance. The repository therefore includes a separate blinded-review workflow. It draws both classifier-positive records and classifier-negative near-matches from the broad search frame in `config/disease_review_queries.yaml`, hides the classifier output from reviewers, and reports inverse-sampling-weighted precision and recall for each disease. The estimates apply to that published search frame; they are not claims about terminology that the frame itself could not retrieve.

```powershell
py -m py.disease_validation rules
# Fill in review_label, reviewer, review_date and review_notes in
# data/validation/disease_matching/next_review/review_sample.csv without opening the
# separate review_predictions.csv file.
py -m py.disease_validation score --input-dir data/validation/disease_matching/next_review --min-reviewed-per-disease 10
```

Use `include`, `exclude` or `uncertain` as the review label. One named reviewer labels and dates every sampled record. Scoring writes per-disease estimates and intervals alongside the new sample. The release gate reads that result when its rules hash matches the current matcher. The previous validation report records the historical review and published matching rules. A disease passes when every sampled record is labelled and dated, its precision and recall bounds clear the thresholds, and the review is approved in `config/sources.yaml`. [Historical validation report](docs/disease-matching-validation.md)

### Diseases covered

Thirty-three diseases are covered, in nine groups. They were chosen to include the leading causes of disease burden, conditions where research is concentrated in high-income countries, and conditions WHO identifies as needing attention.

| Group | Diseases |
| --- | --- |
| Infectious and parasitic | HIV/AIDS, tuberculosis, malaria, lower respiratory infections, diarrhoeal diseases, viral hepatitis, meningitis, measles, neglected tropical diseases |
| Maternal and neonatal | Maternal conditions, neonatal conditions |
| Cancers | Lung, breast, cervical, colorectal, liver, stomach and prostate cancer |
| Cardiovascular and metabolic | Ischaemic heart disease, stroke, hypertensive heart disease, diabetes, kidney diseases |
| Respiratory | COPD, asthma |
| Mental and neurological | Depressive disorders, anxiety disorders, Alzheimer's disease and dementias |
| Digestive | Cirrhosis of the liver |
| Injuries | Road traffic injuries, self-harm |
| Inherited and congenital | Sickle cell disease, congenital anomalies |

Two diseases combine several WHO causes:

- **Viral hepatitis** sums acute hepatitis with liver cancer and cirrhosis caused by hepatitis B and C, where most of its burden falls.
- **Neglected tropical diseases** sums the WHO neglected tropical diseases that are estimated separately, including dengue, leishmaniasis, schistosomiasis, Chagas disease, rabies, trachoma, leprosy and intestinal worms.

Trials for hypertensive heart disease are matched only on hypertensive heart disease, hypertensive heart failure, hypertensive cardiomyopathy and hypertensive cardiac disease, so that they match WHO cause 1120. General hypertension and high blood pressure trials are not counted, because WHO estimates hypertension's wider burden under other causes. Few trials register the narrow condition, so validation marks this disease as not interpretable.

The extraction also keeps facility-level detail (facility name, city, coordinates) in `data/clean/ctgov_facilities.parquet`. About a third of listings are anonymised by sponsors ("Research Site", "GSK Investigational Site", a call-centre notice). They are detected by name pattern, or because one name is listed in several cities within the same study, and are excluded from facility-level capacity measures.

### Disease burden

Burden data are the [WHO Global Health Estimates 2023](https://www.who.int/data/gho/data/themes/mortality-and-global-health-estimates/global-health-estimates-leading-causes-of-dalys) country tables: absolute DALYs by cause for both sexes and all ages, for the estimate years 2000, 2010, 2015 and 2019 to 2023. Each disease maps to exactly one WHO GHE cause code (for example tuberculosis is code 30 and HIV/AIDS code 100). The GHO OData API is not used because it publishes cause-specific DALYs only for regions.

You choose any range of years in the dashboard (for example 2019 to 2024, or a single year). Trial activity is the sum of study starts across those years. Burden is the mean of the WHO estimate years inside the range; a range with none (such as 2024 to 2026) uses the latest earlier estimate year. The line under the year selector shows which estimate years were used. When the range ends in the current year, that year counts only studies registered so far. The default view is the five most recent complete years.

The pipeline still publishes `data/gold/country_interval_disease.parquet` for fixed five-year blocks, for export and the R implementation. It uses the same burden rule.

Shares are calculated from absolute DALYs, so a country's share reflects how many people are affected, not only how intensely. The DALY rate per 100,000 is kept alongside for reference.

Burden estimates are published less frequently than trial registrations. They are therefore treated as a reference distribution rather than a live epidemiological signal.

> **Correction (October 2026).** Earlier snapshots matched WHO indicators by keyword and took any code beginning `SA_` to be a DALY series. In the WHO catalogue `SA_` denotes substance-abuse indicators, so several diseases were measured with unrelated series (tuberculosis used drowning DALYs and HIV/AIDS used alcohol-policy indicators). Results produced before this correction should not be used.

### Evidence roadmap

The dashboard separates the reproducible public-data screening layer from evidence that is more decision-relevant but is not consistently available in public registries. It does not upgrade a proxy merely by renaming it. An enhanced measure is introduced only when its source, cohort, geography, observation period, completeness, transformation logic and independent domain review have been recorded.

| Domain | Current methodology | Recommended enhancement | Validated evidence needed | Readiness |
| --- | --- | --- | --- | --- |
| Trial participation | Registered study-country activity | Actual participant enrolment by country | Posted ClinicalTrials.gov results with a reconcilable breakdown. Where comparable reported trials support inference, the Enrolment chapter labels estimates separately. | Available across the 33 tracked diseases |
| Site capability | Historical facility listings | Verified recruitment and operational capacity | Site qualification plus activation, screening, enrolment, retention and quality metrics. Registry history remains a discovery signal, not spare capacity. | External validation required |
| Clinical specificity | Broad disease classification | Disease subtype, stage and severity | The Enrolment chapter uses narrower registry MeSH terms and explicit cancer stages. Unspecified classifications remain visible. Independent clinical review is pending. | Registry classification available |
| Patient need | WHO DALYs | Incidence, prevalence and protocol-eligible population | WHO and disease-specific surveillance, licensed burden estimates where appropriate, and a protocol-specific eligibility funnel. Eligible population is not prevalence. | Public data partly available |
| Representation | Country-level equity | Within-country and demographic representation | Geocoded participant aggregates linked to comparable population benchmarks, with privacy controls and small-cell suppression. | External participant data required |
| Economics | Budget-constrained simulation using entered costs | Protocol- and country-specific actual costs | The approved allocation uses reviewed costs and feasibility when available. Reconciled invoices or finance records are needed for actual spend. | Public contract evidence pilot |

Until a validation gate is met, a new field is labelled **contextual** or **experimental** and cannot influence prioritisation. This prevents missing participant, capacity or cost data from being back-filled using weaker country or registry proxies.

### Test a decision

The **Test a decision** tab uses the selected disease and evidence years. Compare recruitment strategies, view the causal pathway and inspect the estimate and confidence interval where randomised evidence applies. The Cochrane review informs telephone follow-up after unanswered postal invitations and multimedia access alongside printed information. The COPD view adds the practice-randomised estimate for the multimedia comparison. Activation timing, launching with more sites and travel support require comparable groups with outcomes measured at the same follow-up. **What past trials reported** shows aggregate evidence coverage, source-checked stop categories, reconciled country shares and comparable demographics for all 33 disease cohorts. [Cochrane recruitment review](https://www.cochrane.org/evidence/MR000013_what-improves-trial-recruitment) · [COPD study](https://pubmed.ncbi.nlm.nih.gov/31340853/)

Source-reviewed trial targets and site counts come from the [recruitment evidence audit](docs/trial-recruitment-evidence-audit-2026-12-12.md). The study inspector preserves discrepancies between the registry and published results. A site can be assessed against a deadline when a local target and a dated count are available. Whole-trial totals do not supply missing site counts or milestones.

Sponsor-provided stop statements are exported with `py -m py.stop_adjudication`. Explicit recruitment failures, other stated causes, mixed causes and indeterminate text remain separate; automated labels that require review are never treated as adjudicated modelling outcomes. The export retains the verbatim statement and rule version. Its review queue has one NCT ID and exact source statement per row for a single reviewer.

Original enrolment targets, initial facility counts and protocol changes require versioned registry records; the current-record API cannot reconstruct them. Given authorised versioned `core` and `locations` Parquet tables, run `py -m py.trial_history --core <core.parquet> --locations <locations.parquet> --source-name <pinned-release>`. The recovery uses the earliest publicly posted version, accepts an original target only when that version labels enrolment as estimated, counts all initial location entries, and emits dated field-level changes plus an audit report.

The causal diagrams specify questions about initial site commitments, activation, and travel assistance. They distinguish pre-decision confounders from subsequent recruitment and operational changes. Available records lack verified strategy assignments and comparable outcomes at aligned cut-offs, so the dashboard presents the causal design and evidence gaps. [Target trial emulation](https://www.bmj.com/content/378/bmj-2022-071108)

The enforceable specifications are in `config/causal_design.yaml`. `py.causal_design.comparable_cohort` requires both exposure strategies inside the same prespecified exact-match strata, complete pre-exposure confounders and outcomes measured at the declared cutoff. It reports exclusions and balance and withholds causal estimation when either group is too small or residual imbalance exceeds 0.10. Variables that occur after the decision are explicitly barred from confounder adjustment.

For the activation comparison, record the verified site affiliation as of authorisation using `academic_medical_centre`, `network_affiliated`, or `independent_or_part_time`. Both activation schedules must be represented within the same protocol, country, site type and initial quota band. Missing or unresolved affiliations stay outside the comparison. The planner also uses the study findings to guide local checks on staffing, travel burden, transit and referral reach. [Tufts CSDD site landscape study](https://www.clinicalleader.com/doc/the-site-landscape-is-evolving-but-how-tufts-csdd-shares-new-findings-0001)

The repository includes `data/validation/trial_evidence.json.gz` and the matching enrolment snapshots. To refresh the evidence, bring all existing enrolment cohorts to the same ClinicalTrials.gov version, then run `py -m py.trial_evidence`. The dashboard uses stop reasons and demographics only when their registry version matches the enrolment cohort.

### Country enrolment and clinical classification

The **Enrolment** chapter uses the dashboard's disease and study-year selection. It shows public country counts, estimates where validation supports them, and the number of listed trials with unresolved country counts. Its country sums cover the available study records. A blank means we have no count of that type for the selection. The study lookup shows the source record and whether the country count was reported or estimated.

The 22 December 2026 snapshot covers all 33 Atlas disease cohorts and every trial in the current registry build. The disease-level views include 8,312 reconciled trial–disease records and 7,727 estimates across 16 diseases. The total includes 239 multi-country estimates in the broad diabetes cohort. The same trial can appear in several disease cohorts.

Use **Clinical classification** to select a narrower term, such as type 2 diabetes, ischaemic stroke or non-small-cell lung cancer. ClinicalTrials.gov assigns the MeSH descriptors, and the [NLM MeSH 2026 hierarchy](https://www.nlm.nih.gov/databases/download/mesh.html) scopes them to the Atlas disease of interest. The application also surfaces a cancer stage, chronic kidney disease stage or severe asthma when it is explicit in the registered condition. Other cases retain the classification available in the registry, including an explicit unknown option. These are study-level tags, and independent clinical review is pending. A trial can carry several tags, so a filtered view counts participants in the selected trials, and these counts can overlap across filters.

The selected classification defines a fresh validation cohort. For example, the broad diabetes multi-country model passed its checks, while type 2 diabetes supported only the single-country inference in this snapshot.

- **Source and reconciliation.** The importer fetches ClinicalTrials.gov results and registry locations by NCT ID for the existing interventional disease cohort. Country counts must be integer participant counts and reconcile both by arm and in total to the actual study enrolment. Aggregate columns are checked against the arm counts. Unresolved countries, ambiguous or restricted analysis populations, inconsistent totals and ambiguous tables are excluded. The same trial can belong to more than one disease cohort, so counts should be interpreted within a disease. The inherited disease matching rules still await independent review.
- **Single listed country.** A completed trial with a positive actual total is eligible when the registry lists one mapped country and records no different removed country. For the same disease and country, the evidence must include at least 25 newer trials with reconciled data. The one-sided 95% Wilson lower bound for exact agreement must be at least 90%, and the target phase needs at least three newer reported trials with no disagreements in that phase. An available but conflicting country table always takes precedence over inference and leaves the gap unresolved.
- **Multiple listed countries.** A regularised multinomial allocation model learns country effects and phase-specific adjustments to the relationship between listed sites and enrolment share within one disease. Each trial carries equal weight. Its allocations are whole counts that sum to the actual trial total. Older reported trials fit the model, an intermediate period provides split-conformal country ranges, and newer reported trials test it. The ranges target 90% simultaneous coverage across the countries in a comparable trial.
- **Release checks.** The multi-country test uses at least 24 training, 12 calibration and 12 held-out trials, plus a phase-level check on at least five held-out trials. Estimates require matching geography and study-size support, held-out interval coverage of at least 80%, and a positive one-sided 90% paired bootstrap lower bound for improvement over the stronger of equal-country and listed-site allocations. Those cutoffs are pilot rules. The dashboard shows when a cohort falls short.
- **Selection effects.** Trial results are sponsor-reported. Publication of a country table can depend on phase, study age, sponsor and location. The tests use published results from the same registry, so agreement there may differ for unpublished trials. Registered site counts and removed countries reflect the available registry snapshot. The planner continues to use its existing measures.

Refresh all bundled cohorts from the existing facility snapshot, or pass one or more supported disease codes:

```powershell
py -m py.enrolment --cause all --workers 4
py -m py.enrolment_taxonomy
```

The importer writes a dated aggregate snapshot for each disease to `data/enrolment/` and records unavailable registry IDs. The classification command rebuilds the bundled MeSH 2026 catalog. The live registry-placement refresh and the country enrolment refresh run independently.

## Core measures

The dashboard's Methods chapter sets out every measure and model in full, with formulas and a worked example on the selected disease and years.

![Methods chapter: a contents list beside the first section, notation and analytical frame, with the symbols used throughout](docs/images/methods.png)

### Equity Ratio

For country `c`, the Equity Ratio is:

```text
Equity Ratio(c) = trial activity share(c) / burden indicator share(c)
```

An Equity Ratio of 1 indicates proportional alignment within the selected analytical cohort. A value below 1 indicates less registered activity than expected from the burden reference. A value above 1 indicates greater registered activity than expected.

![Overview chapter for stroke, 2021 to 2025: the key measures, a world map of the Equity Ratio with under-represented countries in vermilion and over-represented countries in blue, and the countries with the largest gaps, led by India, China and Indonesia](docs/images/overview-map.png)

*Stroke, 2021 to 2025. Most of Africa, South Asia and South-East Asia host fewer trials than their share of stroke burden implies, while North America, Western Europe and Australia host more.*

The ratio is descriptive. It does not measure trial quality, recruitment performance, regulatory readiness, health-system capacity or the appropriateness of a particular site.

### Alignment score

The alignment score converts the total variation distance between the trial activity distribution and the burden distribution to a scale from 0 to 100:

```text
Alignment score = 100 x (1 - total variation distance)
```

A score of 100 represents proportional alignment. Lower values indicate greater geographic divergence. The score is useful for communication, while the underlying country-level shares should be retained for substantive interpretation.

### Theil divergence

The Theil measure summarises the divergence between trial activity share and burden share. A value of zero indicates proportional alignment. Larger values indicate greater concentration away from the burden reference. Unlike the headline alignment score, the Theil measure is not bounded at 100.

### Sites required for individual parity

The country diagnostic solves the following equation:

```text
(current activity + additional sites) / (global activity + additional sites) = burden share
```

This accounts for the fact that adding activity changes both the country numerator and the global denominator. The results for individual countries must not be added together and treated as a global plan.

## Forecasting approach

The Forecast tab projects annual global interventional study-country activity and shows the selected model, projected range and historical error for each horizon. It compares a last-year benchmark, a log-linear trend and a ridge regression using activity in other Atlas diseases and the share of later-phase studies. Trials that also match the target disease are excluded from the comparison series. Phase mix is used only when enough studies report a phase.

On the same recent held-out years, the registry-context model needs at least 5% lower weighted absolute error than the better baseline, with no deterioration in the more recent half. Past forecast errors set the 80% target range when enough history is available. Backtests use the current registry extract and can reflect historical revisions. Regulatory or funding shifts, competitive recruitment and sponsor pipelines lack consistently measured histories in Atlas. These projections inform discussions about future registry activity. Resource decisions require protocol-specific evidence.

## Scenario planning

![Scenarios chapter for stroke: 250 placements added under the equity gap rule, the projected alignment and Theil divergence with assumption-sensitivity ranges, where the placements go, and each country's equity ratio before and after](docs/images/scenarios.png)

The scenario laboratory allocates a user-defined number of additional sites using one of three rules:

- **Equity gap:** prioritises countries with the largest shortfall against their burden-aligned target.
- **Disease burden:** allocates in proportion to the burden reference.
- **Hybrid:** combines equity gap and disease burden, with greater weight placed on the equity gap.

Allocations are whole numbers. The dashboard recalculates country shares, Equity Ratios, the alignment score and Theil divergence after allocation. Simulation varies burden and placement under stated assumptions. Its ranges are sensitivity analyses, not confidence or prediction intervals.

These scenarios are planning aids. A real site strategy would also need evidence on eligible population, standard of care, competing trials, investigator capability, laboratory and pharmacy infrastructure, regulatory timelines, contracting, cost, travel burden and community acceptability.

## Plan a trial

Select a disease and historical years, then review the enrolment target, recruitment window, site budget, start-up cost per site and cost per participant. Atlas automatically selects the closest published recruitment benchmark for the disease and shows the rate and its cohort beside the inputs. A local open-site rate is optional. The dashboard remembers edited assumptions separately for each disease in the browser session.

The plan shows participants and sites supported under the budget and recruitment assumptions, country allocations, unfilled enrolment slots and estimated direct site spend. WHO disease burden and historical study placements inform geographic priorities. Candidate facilities come from at most the last five years in the selected window. Facility listings are historical discovery evidence. Reconciled enrolment supplies context about prior representation, with coverage reported against the selected cohort.

Disease burden helps prioritise where to investigate. The site screen checks the same disease across all available snapshot years. An optional registry ID excludes facilities already listed for the same ongoing protocol. The planner shows up to three facilities per country for outreach, ordered by completed same-disease trial listings in the planner’s evidence window. Facilities with ongoing same-disease trials or unresolved registry status stay outside the shortlist. The export includes facility names, locations and summary counts of completed trials. Confirm current availability and enrolment performance directly with each facility.

The recruitment fan chart compares 4,000 simulations per scenario using the proposed site count. The default uses a published effective rate, which already reflects the sites and recruitment time in the source studies. With a local open-site rate, Atlas compares a three-month opening ramp to opening all sites in month 1. The stress scenario adds two months of delay, reduces the recruitment rate by 25% and raises site costs by 25%. Monthly enrolment is Poisson conditional on the rate. Explicit opening scenarios assume gamma-distributed site rates. A shared lognormal cost shock and budget cap account for affordability. Outputs include the median, middle 80% and chance of meeting the target by the deadline. Outputs are conditional on the chosen rate and cost assumptions. [Poisson–Gamma recruitment modelling](https://academic.oup.com/biostatistics/article/23/2/485/5911853)

The rate lookup prioritises published disease evidence for acute ischaemic stroke and Alzheimer’s disease, then therapeutic evidence for oncology and cardiovascular trials. Other diseases use Citeline’s pooled 2022–2025 industry median of 0.37 participants per site per month. The broad median is a fallback scenario for those diseases. Atlas fits a split lognormal when between-trial quartiles are available. The fallback keeps the median fixed and shows the 2024 and 2023 annual medians as separate scenarios. [Citeline recruitment benchmarks](https://citeline.com/resources/smes-parse-the-2026-patient-recruitment-roundup-report/) · [Acute stroke recruitment review](https://pubmed.ncbi.nlm.nih.gov/28104835/) · [Alzheimer’s Disease Cooperative Study](https://link.springer.com/article/10.1186/s13195-023-01177-x/tables/1) · [Cardiovascular enrolment analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC11822591/)

The U.S. cardiovascular sensitivity applies the published median for U.S. sites to the U.S. share of a cardiovascular plan. Other locations retain the pooled cardiovascular rate. The country opening scenario interpolates the published median days to 25%, 50%, 75% and 100% site opening for seven countries with completed commercial phase II–III trials in the 2024 ABPI cohort. Each matched country has at least two proposed sites and starts its first site in month 1. Other sites retain the reference schedule. When Atlas uses a published effective rate, it first calculates the open-site rate that reproduces it under the reference schedule, then applies the country opening milestones to that comparison. [ABPI activation benchmarks, appendix 3](https://www.abpi.org.uk/media/bh4jrrs1/abpi-annual-clinical-trials-report-2026.pdf#page=60)

When the plan allocates participants to U.S. sites in a covered therapeutic area, **Evidence behind this allocation** shows a U.S. cost comparison. It multiplies the planned U.S. enrolment by each published 2023 phase-specific all-in site cost per participant, including fixed costs. The rates support a budget comparison for that part of the plan. Geographic priorities use disease burden and trial activity, and budget calculations use the plan’s cost inputs. [TEConomy and PhRMA, table 3](https://cdn.aglty.io/phrma/fact-sheets/clinical-trials/TEConomy_PhRMA-_Biopharma-Industry-Sponsored-Clinical-Trials.2025-Report.Final_.pdf#page=13)

### Administrative planning evidence

### Allocation using approved protocol inputs

An authorised deployment operator can set `ATLAS_APPROVED_PLAN_INPUTS` to the path of a local YAML summary with a top-level `plans` list. **Plan a trial** shows a computed allocation if there is a single approved plan for the selected disease or an exact protocol match. Use an access-controlled deployment for non-public planning summaries. Cost and feasibility references belong in the summary. Store underlying contracts and invoices in the systems that control access to them.

| Field | Required information |
| --- | --- |
| `protocol`, `cause` | Approved protocol identifier and Atlas disease code |
| `window_from`, `window_through` | Start and end of the protocol allocation window, as ISO dates |
| `budget_usd` | Common USD budget available for incremental country packages, with central study costs reserved separately |
| `remaining_participants` | Number of protocol enrolment slots available for the proposed countries |
| `already_registered_countries` | ISO-3 countries where the same protocol already has a study placement. For an exact NCT ID, Atlas also checks the available registry snapshot. |
| `candidates` | One reviewed site package per country, with `country`, `site`, `planned_participants`, and `confirmed_capacity` measured in participants for the same protocol and window |
| Candidate costs and evidence | `central_usd`, `upper_usd`, `finance_reference`, `feasibility_reference`, `valid_from`, and `valid_through`. Include the applicable local fees, conversions and dated source material in the reviewed references. |

A candidate needs cost and feasibility evidence valid through the allocation window, capacity for its planned patients, and burden coverage in the selected Atlas baseline. One selected country adds one placement for the protocol. The planner maximises alignment to the current registry-based baseline using the **sum of upper costs** and the protocol's remaining enrolment slots as constraints. The output summarises the allocation by country with central costs, upper costs and planned participants. The application checks structure, scope, dates, capacity and budget. The operator remains responsible for checking the source references and approving the input summaries.

The repository ships without approved planning inputs. Public payment disclosures, original site contracts and country price indices cannot serve as approved cost or capacity inputs automatically.

### Protocol cost evidence

The Alzheimer's disease cost pilot uses source-checked records for the CELIA protocol. The processing layer keeps published rates, declared agreement values, reported payments, published benchmarks and redactions distinct. Original currency, pricing unit, publication date and source are recorded in `config/protocol_cost_evidence.yaml`. Publication dates identify the evidence. They do not rebase historical prices.

- The Motol contract publishes **CZK 124,481 per participant** for scheduled main-study visits, including 20% overhead. At this original rate, 10 participants would cost **CZK 1,244,810 for those visits**. Start-up is redacted and the rate under the amendment is unverified. The displayed scenario is limited to this budget line. [Motol budget schedule](https://smlouvy.gov.cz/smlouva/soubor/31895831/KHL-076-2022.pdf#page=40)
- The register lists agreement values for Motol and Hradec Králové. A register value can cover a different number of participants and a different scope. An amendment and the original agreement may report the same value. Agreement values are never added to a participant-rate scenario or used to estimate a participant rate. [Motol amendment](https://smlouvy.gov.cz/smlouva/30251848?backlink=wzhc2) · [Hradec Králové amendment](https://smlouvy.gov.cz/smlouva/30740084?backlink=9jpdf)
- A new site's rate can be estimated only from comparable contracts for the same protocol and country. Comparable rates use the same schedule, cost item, unit, currency, tax and overhead treatment, and price year. The model fits a median on the log scale using older sites, calibrates an 80% prediction range on intermediate sites, and checks it against newer sites. The pilot requires at least five distinct sites in each date group, at least 80% coverage on the held-out sites, and median absolute percentage error of at most 20%. CELIA currently has too little comparable evidence for this estimate. Adding evidence for a new country would let that country be evaluated using its own rates.

The public cost pilot does not provide admissible cost inputs for the allocator. A complete operational budget requires a current protocol activity schedule, prices for each required item, and verified coverage of both site costs and central costs.

The payment layer checks the U.S.-listed interventional cohort for every Atlas disease. It links reported cash or equivalent research payments in CMS Open Payments by exact NCT identifier. It excludes disputed records, preclinical research, non-U.S. recipients and unusable IDs or amounts. Each payment ID is counted once per annual source. The published snapshot keeps only trial-level counts and sums by **payment program year**. U.S. recipient location does not establish where the work was done, and these disclosures cover only the reported payments. A study can be linked to several diseases, so disease counts should not be added to make a portfolio total. [CMS research payments](https://openpaymentsdata.cms.gov/datasets)

```powershell
py -m py.cms_research_payments --years 2023 2024 2025
```

## Live data behaviour

The application uses near-real-time refresh rather than continuous streaming. A user can refresh the selected disease directly from ClinicalTrials.gov. Once extraction and validation complete, the clean and gold data layers are published atomically. A running dashboard will therefore see either the previous complete snapshot or the new complete snapshot, never a partly written file.

The interface checks for a newer local snapshot every five minutes. A freshness badge distinguishes a recently published live snapshot from the repository snapshot supplied with the project.

To refresh one disease from the command line:

```powershell
py -m py.live --cause DIAB
```

To inspect the current refresh status:

```powershell
py -m py.live --status
```

## Installation and local use

Clone the repository and use Python 3.11 or later. The checked-in snapshots are ready to use, including the Trial evidence data for all 33 diseases.

```powershell
git clone https://github.com/Franosei/Global-Clinical-Trial-Equity-Dashboard-for-Disease-Burden-Alignment.git
cd Global-Clinical-Trial-Equity-Dashboard-for-Disease-Burden-Alignment
py -m pip install -r requirements.txt
py app.py
```

On macOS or Linux, use `python3` in place of `py`. Open `http://127.0.0.1:8050` and select a disease. Use **Plan a trial** for a country allocation, **Test a decision** for causal questions, and **Explore data** for forecasts, country analyses and methods.

After changing application code, stop the local dashboard, start it again with
`py app.py`, and reload the browser tab. The data refresh updates the snapshots
used by the running dashboard. A hosted deployment loads code from its deployed
build.

For a local production-style process, use Waitress:

```powershell
py -m waitress --listen=0.0.0.0:8050 app:server
```

### Docker

Build and run the same image used in production:

```powershell
docker build -t trial-equity-atlas .
docker run --rm -p 8080:8080 -e PORT=8080 trial-equity-atlas
```

Open `http://127.0.0.1:8080`. The container runs Waitress as a non-root user
and listens on the `PORT` environment variable.

### Deploying to Railway

1. Push this repository to GitHub and create a Railway service from that
   repository. Keep the service root directory set to the repository root.
2. Railway will automatically detect the root `Dockerfile`; no build command or
   start command is needed. Remove any old custom commands that try to run
   `main.py` or otherwise override the Dockerfile command.
3. In **Settings > Deploy > Healthcheck Path**, set `/health`.
4. In **Settings > Networking**, generate a public domain after the deployment
   becomes healthy.

Railway injects `PORT` automatically. Do not set a fixed port. The optional
`WAITRESS_THREADS` variable defaults to `4`. The image includes the committed
clean and gold Parquet snapshots, so the dashboard can start without rebuilding
or downloading its source data during deployment.

Snapshot refreshes performed by a running container are ephemeral and will be
replaced by the committed snapshots on the next deployment. Commit refreshed
snapshots before deploying when they need to survive redeployment.

## Rebuilding the analytical data

The complete pipeline can be run with:

```powershell
py -m py.build
```

The build performs these stages:

1. Retrieve WHO Global Health Estimates burden data.
2. Retrieve and classify ClinicalTrials.gov records, including facility detail.
3. Import the WHO ICTRP export for CTRI and ChiCTR, when one is present in `data/raw/ictrp/`.
4. Retrieve World Bank price levels and infrastructure indicators.
5. Construct the country, period and disease equity measures used by the dashboard.
6. Estimate trials registered outside ClinicalTrials.gov.
7. Validate the snapshots.

Every country with at least 20 million people (`coverage.large_country_min_population` in `config/sources.yaml`) must have some trial activity across all diseases and years. No country that size has genuinely hosted zero interventional studies, so a zero means a country label failed to map or a registry is missing. When this happens, the ClinicalTrials.gov extraction refuses to publish its snapshot, and validation fails with the affected countries listed.

A full ClinicalTrials.gov rebuild can take some time because records returned by several disease synonyms must be retrieved and deduplicated.

## Project structure

| Component | Purpose |
| --- | --- |
| `app.py` | Dash application and user-facing analytical views |
| `assets/style.css` | Responsive visual design |
| `config/sources.yaml` | Source, refresh and modelling settings |
| `py/ctgov.py` | ClinicalTrials.gov extraction and condition classification |
| `py/global_health_sources.py` | WHO Global Health Estimates burden extraction |
| `py/resources.py` | World Bank price levels, infrastructure indicators and country metadata |
| `py/planner.py` | Facility capacity, cost scaling and budget-constrained site planning |
| `py/methods.py` | Statistical methods reference shown in the dashboard's Methods tab |
| `py/indices.py` | Country-level equity calculations |
| `py/analytics.py` | Equity measures and allocation simulation |
| `py/forecasting.py` | Horizon-specific registry forecasts and rolling validation |
| `py/live.py` | Atomic selected-disease refresh and provenance metadata |
| `py/ictrp.py` | WHO ICTRP import for CTRI and ChiCTR, de-duplicated against ClinicalTrials.gov |
| `py/registry_overlap.py` | Estimated ICTRP trials that duplicate ClinicalTrials.gov records without a registry link |
| `py/registries.py` | Combined registry activity and the large-country coverage check |
| `py/registry_gap.py` | Estimated trials registered outside ClinicalTrials.gov, by country and disease, with 90% ranges |
| `py/registry_ratio.py` | MCMC estimate of each WHO region's yearly ratio of trials in other registries, 2000 to 2026 |
| `py/validation.py` | Fail-closed analytical contracts and data-limitation warnings |
| `py/disease_validation.py` | Blinded disease-matcher sampling, scoring and reporting |
| `tests/` | Analytical unit tests |
| `data/clean/` | Harmonised source snapshots |
| `data/gold/` | Dashboard-ready analytical snapshots |
| `r/shiny_app.R` | Earlier Shiny implementation retained for reference |

Underscores appear only in literal code identifiers and filenames, where changing them would break imports or data contracts. User-facing headings and metric names use normal written English.

## Quality checks

Run the automated checks before publishing a new version:

```powershell
py -m pytest -q
py -m ruff check app.py py tests
py -m compileall -q app.py py
py -m py.validation
```

The tests cover the parity calculation, integer allocation, alignment score, forecast intervals, current-year interval handling, disease matching and exclusion of WHO regional aggregates. Planner tests cover the historical-activity proxy (excluding anonymised listings and later activity), the fallback for assumed new-site throughput, cost scaling without imputation, reuse against the baseline, exclusion of uncosted countries, the lookahead for small portfolios, and how placements are assigned to facilities. The validation command checks rebuilt snapshots and reports analytical readiness. Warnings flag data limitations: diseases whose classifier results fall below the thresholds, and candidate-site feasibility, which the registry cannot verify.

## Appropriate use

This application is a research planning and policy analysis tool. It can prioritise countries and candidate facilities for the next feasibility stage. It is not a clinical decision tool, a causal model, a substitute for country feasibility assessment, a recruitment forecast or a basis for automated funding decisions.
