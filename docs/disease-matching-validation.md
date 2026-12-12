# Disease matching validation

**Status: INCOMPLETE.** Generated 2026-12-12T16:18:49+00:00.
Scored labels: 568 of 597; uncertain labels: 29.
Independent verification recorded: no.
Named reviewers: none
Rules at sampling: `1c36cdc14afbd1108c21d9e41d1d95a70381b5b1bc030370027421a4b9dd79e2`. Current rules: `05f8c545d93d47136dde07160034673f915fcd1cba09d0601066757b1ed15ff3`.
The release check requires dated labels, a second blinded review on at least 20% of each cohort, Cohen’s κ of at least 0.8 and lower precision and recall bounds of 70% and 60%, respectively.

## Method

ClinicalTrials.gov interventional records are retrieved through the broad, versioned queries in `config/disease_review_queries.yaml`. Records are stratified by the production classifier prediction, and a seeded random sample is taken from each stratum. Reviewers see the NCT ID, title, registered conditions and target definition, but not the prediction. `include` and `exclude` labels are scored; blank and `uncertain` labels are not.

Precision and recall use inverse-sampling weights because classifier-negative near-matches are deliberately over-sampled. The estimates describe the published relevance-truncated ClinicalTrials.gov search frame. Bounds use stratified bootstrap with a weighted Wilson envelope to protect zero-error strata. Contract tests and records used to tune the rules must not be added to the blinded sample.

## Results by disease

| Disease | Labelled | Precision (95% bounds) | Recall (95% bounds) | Second review | κ | State |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| HIV/AIDS | 14 | 100.0% (70.1%–100.0%) | 92.5% (63.2%–98.9%) | 0 | nan | unverified |
| Tuberculosis | 16 | 90.0% (59.6%–100.0%) | 97.0% (67.1%–100.0%) | 0 | nan | unverified |
| Malaria | 11 | 100.0% (72.2%–100.0%) | 100.0% (72.2%–100.0%) | 0 | nan | unverified |
| Lower respiratory infections | 19 | 77.8% (44.4%–100.0%) | 47.7% (20.1%–100.0%) | 0 | nan | unverified |
| Diarrhoeal diseases | 20 | 60.0% (30.0%–90.0%) | 100.0% (61.0%–100.0%) | 0 | nan | unverified |
| Viral hepatitis | 14 | 100.0% (72.2%–100.0%) | 98.2% (70.4%–100.0%) | 0 | nan | unverified |
| Meningitis | 13 | 75.0% (37.5%–100.0%) | 98.0% (59.5%–100.0%) | 0 | nan | unverified |
| Measles | 20 | 100.0% (72.2%–100.0%) | 79.6% (53.0%–94.0%) | 0 | nan | unverified |
| Neglected tropical diseases | 18 | 100.0% (72.2%–100.0%) | 93.4% (65.8%–99.0%) | 0 | nan | unverified |
| Maternal conditions | 20 | 100.0% (72.2%–100.0%) | 84.3% (56.2%–100.0%) | 0 | nan | unverified |
| Neonatal conditions | 19 | 100.0% (72.2%–100.0%) | 70.2% (35.4%–100.0%) | 0 | nan | unverified |
| Trachea, bronchus and lung cancers | 18 | 100.0% (72.2%–100.0%) | 100.0% (72.2%–100.0%) | 0 | nan | unverified |
| Breast cancer | 19 | 100.0% (72.2%–100.0%) | 94.7% (67.0%–99.4%) | 0 | nan | unverified |
| Cervical cancer | 20 | 100.0% (72.2%–100.0%) | 72.2% (37.9%–100.0%) | 0 | nan | unverified |
| Colorectal cancer | 13 | 100.0% (72.2%–100.0%) | 100.0% (72.2%–100.0%) | 0 | nan | unverified |
| Liver cancer | 20 | 90.0% (59.6%–100.0%) | 61.8% (36.6%–82.0%) | 0 | nan | unverified |
| Stomach cancer | 20 | 90.0% (59.6%–100.0%) | 84.9% (55.4%–100.0%) | 0 | nan | unverified |
| Prostate cancer | 17 | 100.0% (72.2%–100.0%) | 100.0% (72.2%–100.0%) | 0 | nan | unverified |
| Ischaemic heart disease | 18 | 100.0% (70.1%–100.0%) | 92.1% (61.9%–100.0%) | 0 | nan | unverified |
| Stroke | 18 | 100.0% (70.1%–100.0%) | 94.5% (64.5%–100.0%) | 0 | nan | unverified |
| Hypertensive heart disease | 15 | 100.0% (56.6%–100.0%) | 100.0% (56.6%–100.0%) | 0 | nan | unverified |
| Diabetes mellitus | 19 | 100.0% (72.2%–100.0%) | 94.7% (66.5%–100.0%) | 0 | nan | unverified |
| Kidney diseases | 19 | 77.8% (44.4%–100.0%) | 76.7% (40.9%–100.0%) | 0 | nan | unverified |
| Chronic obstructive pulmonary disease | 19 | 100.0% (70.1%–100.0%) | 71.1% (40.9%–100.0%) | 0 | nan | unverified |
| Asthma | 12 | 100.0% (72.2%–100.0%) | 100.0% (72.2%–100.0%) | 0 | nan | unverified |
| Depressive disorders | 18 | 50.0% (12.5%–87.5%) | 94.9% (48.2%–100.0%) | 0 | nan | unverified |
| Anxiety disorders | 20 | 0.0% (0.0%–27.8%) | 0.0% (0.0%–65.8%) | 0 | nan | unverified |
| Alzheimer's disease and dementias | 20 | 90.0% (59.6%–100.0%) | 100.0% (70.1%–100.0%) | 0 | nan | unverified |
| Cirrhosis of the liver | 18 | 100.0% (70.1%–100.0%) | 80.0% (52.9%–93.4%) | 0 | nan | unverified |
| Road traffic injuries | 20 | 100.0% (72.2%–100.0%) | 37.0% (16.5%–63.7%) | 0 | nan | unverified |
| Self-harm | 19 | 90.0% (59.6%–100.0%) | 100.0% (70.1%–100.0%) | 0 | nan | unverified |
| Sickle cell disease | 11 | 100.0% (72.2%–100.0%) | 98.9% (71.1%–100.0%) | 0 | nan | unverified |
| Congenital anomalies | 11 | 100.0% (20.7%–100.0%) | 16.4% (0.9%–100.0%) | 0 | nan | unverified |

## Published matching rules

The machine-readable source is `data/validation/disease_matching/matching_rules.csv`. `exclude phrase` removes only that phrase before matching; `exclude study if` rejects the whole study for that disease.

| Disease | Include terms | Excluded phrases | Exclude whole study if |
| --- | --- | --- | --- |
| HIV/AIDS | hiv; acquired immunodeficiency; aids related; aids defining | — | — |
| Tuberculosis | tuberculosis; tb; mycobacterium tuberculosis | — | — |
| Malaria | malaria; plasmodium | — | — |
| Lower respiratory infections | pneumonia; lower respiratory tract infection; lower respiratory infection; bronchiolitis; acute lower respiratory; lower resp tract infection; respiratory syncytial virus; rsv; lri | bronchiolitis obliterans | covid; sars cov 2; coronavirus disease 2019; 2019 ncov |
| Diarrhoeal diseases | diarrhoea; diarrhea; diarrhoeal; diarrheal; gastroenteritis; rotavirus; cholera; shigella; shigellosis | chemotherapy induced diarrhea; chemotherapy induced diarrhoea; diarrhea predominant irritable bowel syndrome; diarrhoea predominant irritable bowel syndrome; irritable bowel syndrome with diarrhea; irritable bowel syndrome with diarrhoea; irritable bowel syndrome bile acid diarrhea; ibs d | — |
| Viral hepatitis | hepatitis b; hepatitis c; viral hepatitis; hepatitis a; hepatitis e; hepatitis d; hepatitis delta; hbv; hcv; hev | — | — |
| Meningitis | meningitis; meningococcal; meningococcus; neisseria meningitidis | cryptococcal meningitis; neoplastic meningitis; carcinomatous meningitis | — |
| Measles | measles; rubeola; morbillivirus | — | — |
| Neglected tropical diseases | dengue; leishmaniasis; schistosomiasis; chagas; trypanosomiasis; lymphatic filariasis; onchocerciasis; trachoma; rabies; leprosy; hookworm; soil transmitted helminth; cysticercosis; echinococcosis; ascariasis; trichuriasis; fascioliasis; clonorchiasis; opisthorchiasis; sleeping sickness; bilharzia; river blindness; hydatid; filariasis; hansen disease; helminth; ancylostomiasis; necatoriasis | — | — |
| Maternal conditions | preeclampsia; pre eclampsia; eclampsia; postpartum hemorrhage; postpartum haemorrhage; gestational hypertension; miscarriage; ectopic pregnancy; hyperemesis gravidarum; maternal sepsis; puerperal; post partum hemorrhage; pregnancy induced hypertension; obstructed labor; obstructed labour; maternal mortality; maternal death; caesarean haemorrhage; cesarean hemorrhage; obstetric thromboembolism | — | — |
| Neonatal conditions | preterm infant; premature newborn; preterm birth; prematurity; birth asphyxia; neonatal sepsis; bronchopulmonary dysplasia; neonatal encephalopathy; hypoxic ischemic encephalopathy; neonatal jaundice; infant respiratory distress syndrome | neonatal diabetes; healthy newborn | — |
| Trachea, bronchus and lung cancers | lung cancer; non small cell lung; small cell lung; nsclc; lung carcinoma; lung neoplasm; lung adenocarcinoma; sclc; bronchogenic carcinoma; lung tumor; lung tumour | — | — |
| Breast cancer | breast cancer; breast carcinoma; breast neoplasm; breast tumor; breast tumour; invasive lobular carcinoma | — | — |
| Cervical cancer | cervical cancer; cervix cancer; cervical carcinoma; cervical neoplasm; uterine cervical neoplasm; cervix carcinoma | — | — |
| Colorectal cancer | colorectal cancer; colon cancer; rectal cancer; colorectal carcinoma; colorectal neoplasm; colon carcinoma; rectal carcinoma; colonic neoplasm; rectal neoplasm; crc | — | — |
| Liver cancer | hepatocellular carcinoma; liver cancer; hcc; hepatocellular cancer; liver neoplasm; hepatoma; liver carcinoma | liver metastases; hepatic metastases; secondary liver cancer; secondary liver neoplasm | — |
| Stomach cancer | gastric cancer; stomach cancer; gastric carcinoma; gastric adenocarcinoma; stomach neoplasm; gastric neoplasm | — | — |
| Prostate cancer | prostate cancer; prostatic cancer; prostate carcinoma; prostatic neoplasm; prostate adenocarcinoma; prostatic adenocarcinoma; crpc; mcrpc | — | — |
| Ischaemic heart disease | coronary artery disease; myocardial infarction; acute coronary syndrome; ischemic heart; ischaemic heart; coronary heart disease; coronary disease; angina pectoris; myocardial ischemia; myocardial ischaemia; ihd | — | — |
| Stroke | stroke; cerebrovascular; cerebral infarction; intracerebral hemorrhage; intracerebral haemorrhage; subarachnoid hemorrhage; subarachnoid haemorrhage; cbvd | heat stroke; heatstroke | — |
| Hypertensive heart disease | hypertensive heart disease; hypertensive heart failure; hypertensive cardiomyopathy; hypertensive cardiac disease | pulmonary hypertension; pulmonary arterial hypertension; portal hypertension; intracranial hypertension; ocular hypertension; gestational hypertension; pregnancy induced hypertension; intra abdominal hypertension | — |
| Diabetes mellitus | diabetes; diabetic; t2dm; t1dm; t2d; t1d; type 1 dm; type 2 dm | diabetes insipidus | — |
| Kidney diseases | chronic kidney; kidney disease; kidney failure; renal failure; renal insufficiency; end stage renal; end stage kidney; diabetic nephropathy; glomerulonephritis; esrd; eskd; ckd; dialysis | acute kidney injury; acute renal failure; myeloma kidney | — |
| Chronic obstructive pulmonary disease | copd; chronic obstructive pulmonary; chronic obstructive lung; emphysema; chronic bronchitis | — | — |
| Asthma | asthma; asthmatic | — | — |
| Depressive disorders | major depressive; major depression; clinical depression; unipolar depression; depressive disorder; dysthymia; dysthymic; seasonal affective disorder; persistent depressive; postpartum depression | respiratory depression; bone marrow depression; marrow depression; myocardial depression; cortical spreading depression; immune depression; st segment depression; bipolar depression | — |
| Anxiety disorders | anxiety disorder; generalized anxiety; generalised anxiety; panic disorder; social anxiety; agoraphobia; phobia; phobic disorder; separation anxiety | — | — |
| Alzheimer's disease and dementias | alzheimer; dementia | aids dementia complex; hiv associated dementia | — |
| Cirrhosis of the liver | cirrhosis; liver fibrosis; hepatic fibrosis; chronic liver disease | — | — |
| Road traffic injuries | road traffic; traffic accident; traffic injury; motor vehicle; road injury; transport injury; car crash; vehicle collision | — | — |
| Self-harm | suicide; suicidal; self harm; self injury; self injurious; parasuicide | — | — |
| Sickle cell disease | sickle cell; sickle red cell; sickle red blood cell; drepanocytosis; hbss; hemoglobin ss; haemoglobin ss | — | — |
| Congenital anomalies | congenital heart; congenital anomal; congenital malformation; birth defect; neural tube defect; spina bifida; cleft lip; cleft palate; down syndrome; trisomy 21; tetralogy of fallot; hypoplastic left heart; gastroschisis; congenital diaphragmatic hernia; meningomyelocele; myelomeningocele; congenital abnormalit | — | — |

## Reproduction

```powershell
# Complete the follow-up review_sample.csv without opening review_predictions.csv.
py -m py.disease_validation score --input-dir data/validation/disease_matching/next_review --min-reviewed-per-disease 10
```
