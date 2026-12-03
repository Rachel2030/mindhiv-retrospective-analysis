# MindHIV: depression and anxiety screening and HIV treatment outcomes in routine care in Kenya

Analysis code, data dictionary and aggregated outputs for the retrospective component (Phase A) of the **MindHIV
study**. The study uses routine electronic medical record (EMR) data from **89 HIV care and treatment facilities**
supported by the Centre for International Health, Education and Biosecurity (**CIHEB**) Kenya, analysed by the African
Population and Health Research Center (**APHRC**).

> **Change from the protocol.** Protocol V02 planned an XGBoost model to predict poor ART adherence. Suboptimal
> adherence was recorded for only **1.2%** of patients, and a cross-validated feasibility check (`src/06_ml_baseline.py`)
> gave precision of about 0.03 and F1 of about 0.06–0.13. Phase A was therefore re-scoped to statistical description
> and modelling. The machine-learning results are reported only to document this decision.

## Questions addressed

1. How many patients are screened with PHQ-9 and GAD-7, and how does coverage vary by patient group and facility?
2. How common are depressive and anxiety symptoms, and how severe are they?
3. Which patient characteristics are associated with screening positive?
4. Are depressive and anxiety symptoms associated with suboptimal adherence and viral non-suppression, both at the
   same time and in the 12 months after screening?

## Headline results

| | |
|---|---|
| Unique patients after de-duplication | 195,149 (from 265,706 records) |
| Ever screened with PHQ-9 and/or GAD-7 | 88,077 (45.1% of all records; **95.0% of patients active on ART**) |
| Depressive symptoms, PHQ-9 ≥5 (latest screen) | 2.4% (95% CI 2.3–2.5); moderate–severe (≥10) 0.6% |
| Anxiety symptoms, GAD-7 ≥5 (latest screen) | 3.2% (3.1–3.3); moderate–severe (≥10) 0.7% |
| Ever screened positive for depressive symptoms (any screen) | 9.0% |
| Depressive symptoms and viral load ≥1000 copies/mL | aOR 3.58 (2.64–4.86) |
| Depressive symptoms and viral load ≥1000 in the 12 months **after** screening | aOR 1.82 (1.24–2.68) |
| Depressive symptoms and suboptimal adherence | aOR 3.52 (2.45–5.06) |
| Facility positivity for depressive symptoms | median 1.4% (IQR 0.5–2.6); 13 facilities recorded no positive screen |

Full tables are in `outputs/tables` and figures in `outputs/figures`.

## Repository structure

```
mindhiv-retrospective-analysis/
├── README.md                     <- this file
├── run_all.py                    <- runs the whole pipeline (about 4 minutes)
├── requirements.txt
├── src/
│   ├── utils.py                  <- paths, settings, plotting style, Wilson CIs, clustered logistic regression
│   ├── 01_clean.py               <- de-duplication, derived variables, analytic file
│   ├── 02_descriptives.py        <- cohort description, screening coverage, completeness, trends
│   ├── 03_prevalence_correlates.py  <- prevalence, severity, items, adjusted correlates
│   ├── 04_hiv_outcomes.py        <- adherence and viral load by screen status, sensitivity analyses
│   ├── 05_facility_variation.py  <- facility coverage and funnel plot
│   └── 06_ml_baseline.py         <- machine-learning feasibility check
├── docs/
│   ├── methods.md                <- step-by-step analysis methods
│   └── data_dictionary.md        <- source and derived variables, de-duplication rules
├── data/
│   └── README.md                 <- data access (data are not included)
└── outputs/
    ├── tables/                   <- aggregated CSV tables (T00–T11, T_S1–T_S3)
    └── figures/                  <- PNG figures (F01–F15, 300 dpi)
```

## How to run

```bash
pip install -r requirements.txt
# place the CIHEB extract at data/mindhiv_deidentified_1.csv
python run_all.py
```

## Outputs

| File | Content |
|---|---|
| `T00_flow.csv`, `F01_flow.png` | Record flow and de-duplication |
| `T01_characteristics_by_screening.csv` | Characteristics of screened vs not-screened patients (SMD) |
| `T02_screening_coverage_by_group.csv`, `F04_coverage_age_sex.png` | Screening coverage by subgroup |
| `T03_screening_by_year.csv`, `F03_screening_trend.png` | Screens and positivity per year, 2022–2026 |
| `T04_prevalence_by_group.csv`, `F06_prevalence_age_sex.png` | Prevalence by subgroup |
| `T05_severity.csv`, `T05b_cooccurrence.csv`, `F05_severity.png` | Severity and co-occurrence |
| `T06_correlates_aOR.csv`, `F07_forest_correlates.png` | Adjusted correlates of screening positive |
| `T07_outcomes_by_mh.csv`, `T08_outcomes_aOR.csv`, `F09`, `F10` | Symptoms and adherence / viral load |
| `T09_adherence_vs_vl.csv`, `F11_adherence_vl_gradient.png` | Viral suppression by adherence category |
| `T10_facility_summary.csv`, `T10b_…`, `F12`, `F13` | Facility variation (pseudonymised) |
| `T11_ml_baseline.csv`, `F14`, `F15` | Machine-learning feasibility check |
| `T_S1_completeness.csv`, `F02` | EMR field completeness |
| `T_S2_items.csv`, `F08_items.png` | PHQ-9 / GAD-7 item endorsement |
| `T_S3_sensitivity.csv` | Sensitivity analyses |

## Data and privacy

No patient-level data are in this repository. Outputs contain only aggregated counts, and facilities are pseudonymised
(F01–F89). See [`data/README.md`](data/README.md) for data access.

## Funding

This work was funded by the African Population and Health Research Center (APHRC) through its Pipeline Ideas initiative
(USD 10,000). Data were provided by the Centre for International Health, Education and Biosecurity (CIHEB) Kenya.

## Ethics

The MindHIV study protocol (V02, 31 July 2026) was reviewed under the APHRC–CIHEB memorandum of understanding.
*[Insert ethics committee name, approval number and NACOSTI permit.]*

## Citation

*[Manuscript in preparation.]* Odhiambo R, et al. Depression and anxiety symptoms and HIV treatment outcomes in
routine care: a retrospective analysis of electronic medical records from 89 HIV clinics in Kenya.

## License

Code: MIT License. The data are owned by CIHEB Kenya and are not covered by this licence.
