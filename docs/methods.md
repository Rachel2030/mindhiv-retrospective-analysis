# Analysis methods

This document describes every analytical step, the script that implements it and the output it produces. All
settings are in `src/utils.py`.

## 1. Design and data

Retrospective cohort analysis of routine electronic medical record (EMR) data from 89 HIV care and treatment
facilities supported by CIHEB Kenya (extract dated July 2026). This is Phase A of the MindHIV study (protocol V02,
31 July 2026). The protocol planned an XGBoost adherence-risk model; because suboptimal adherence was recorded for only
about 1% of patients (see section 8), Phase A was re-scoped to statistical description and modelling, and the
machine-learning work is reported only as a feasibility check.

## 2. Cleaning and de-duplication (`01_clean.py`)

| Step | Rule | Records |
|---|---|---|
| Extract | – | 265,706 |
| Exact duplicates | identical across all 55 fields | 198,150 remain |
| Within-facility duplicates | same facility, unique patient number, date of birth and sex; most complete record kept | 198,132 |
| Cross-facility duplicates (transfers) | same unique patient number (≥10 digits), date of birth and sex; most recently seen record kept | 195,156 |
| Validity | sex recorded; age 0–100 years | **195,149 patients, 89 facilities** |
| Mental health cohort | ≥1 PHQ-9 or GAD-7 result | **88,077 patients, 88 facilities** |

Facility names are replaced with pseudonyms (F01–F89, ordered by size). No identifier is written to any output.

## 3. Variables

See [`data_dictionary.md`](data_dictionary.md). Key definitions:

* **Depressive symptoms**: most recent PHQ-9 category mild or worse (score ≥5); moderate-to-severe = score ≥10.
* **Anxiety symptoms**: most recent GAD-7 category mild or worse (score ≥5); moderate-to-severe = score ≥10.
* **Suboptimal adherence**: most recent adherence assessment “Inadequate” or “Poor” (vs “Good”).
* **Viral non-suppression**: viral load ≥1000 copies/mL (WHO); secondary threshold ≥200 copies/mL.
* **Prospective outcomes**: first viral load, and first adherence assessment, recorded within 12 months after the most
  recent screen.

Categorical covariates with missing values are kept with an explicit “Not recorded / Not screened” level so that no
patient is dropped from regression models.

## 4. Descriptive analysis and screening coverage (`02_descriptives.py`)

* Characteristics of screened vs not-screened patients, compared with standardised mean differences (SMD; >0.1
  indicates a meaningful imbalance). P-values are not used for this comparison because, with n ≈ 195,000, trivial
  differences would be “significant”.
* Screening coverage (% ever screened) by sex, age, marital status, education, time on ART, regimen and ART status, with
  Wilson 95% confidence intervals.
* Annual number of PHQ-9 and GAD-7 screens and the percentage positive, 2022–2026 (fewer than 100 screens per year were
  recorded before 2022).
* Completeness of key EMR fields.

## 5. Prevalence and correlates (`03_prevalence_correlates.py`)

* Prevalence (Wilson 95% CI) of each symptom outcome overall and by subgroup; chi-square tests across subgroups.
* Severity distribution; co-occurrence of depressive and anxiety symptoms (phi correlation); ever-positive status across
  all recorded screens; item-level endorsement.
* Multivariable logistic regression for each symptom outcome, with sex, age group, marital status, time on ART, regimen
  line, alcohol use, smoking, other drug use and recorded hypertension/diabetes. Standard errors are cluster-robust
  (sandwich estimator, clustered by facility, small-sample correction) to account for patients nested in facilities.

The logistic regression is implemented in `utils.logit_cluster` (Newton–Raphson with step-halving). Results were
checked against crude cross-tabulations.

## 6. Mental health symptoms and HIV outcomes (`04_hiv_outcomes.py`)

* Proportions with each outcome by screen status.
* Crude and adjusted odds ratios (adjusted for sex, age group, marital status, time on ART, regimen line, alcohol,
  smoking and drug use; facility-clustered SEs), for:
  * the latest recorded adherence and viral load (cross-sectional), and
  * adherence and viral load measured within 12 months **after** the screen (temporal ordering).
* Sensitivity analyses: patients active on ART only; adults ≥18 years only; excluding patients on ART <1 year.
* Viral suppression by adherence category (Good / Inadequate / Poor) in the whole cohort.

## 7. Facility variation (`05_facility_variation.py`)

Screening coverage by facility, and a funnel plot of the proportion screening positive on PHQ-9 against the number
screened, with 95% and 99.8% binomial control limits around the network mean. Facilities outside the 99.8% limits show
more variation than chance alone would produce.

## 8. Machine-learning feasibility check (`06_ml_baseline.py`)

Outcome: suboptimal adherence (1.2% of 110,801 patients with an adherence record). Predictors: demographics, time on
ART, regimen, ART status, substance use, NCDs, PHQ-9/GAD-7 levels, PHQ-2 score, number of screens and facility.

Models: class-weighted logistic regression; class-weighted gradient boosting (`HistGradientBoostingClassifier`, the
same family as XGBoost); and gradient boosting with random oversampling inside each training fold. Evaluation used
stratified 5-fold cross-validation with out-of-fold predictions. Reported metrics are ROC-AUC, PR-AUC, precision,
recall, specificity, F1 and Cohen’s kappa, at a threshold of 0.5 and at the F1-maximising threshold.

## 9. Reproducibility

`python run_all.py` reruns everything in about 4 minutes. The random seed is fixed (`SEED = 2026`). Software versions
used: Python 3.13, pandas 3.0, numpy 2.5, scipy 1.18, scikit-learn 1.9, matplotlib 3.11.
