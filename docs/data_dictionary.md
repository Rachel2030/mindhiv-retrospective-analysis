# Data dictionary

## 1. Source variables (CIHEB EMR extract)

Missingness is calculated on all 265,706 records in the extract, before de-duplication.

| Variable | Domain | Description | Values / format | % missing |
|---|---|---|---|---|
| `facility_name` | Identifier | Name of HIV care facility (replaced by pseudonym F01–F89 in analysis) | Text | 0.0 |
| `patient_id` | Identifier | Facility-internal EMR patient ID; used only for de-duplication | Text | 0.0 |
| `unique_patient_no` | Identifier | National unique patient number (CCC); used only for de-duplication across facilities | Text | 0.1 |
| `dob` | Demographic | Date of birth; used only to compute age | Date | 0.0 |
| `education_level` | Demographic | Highest education level | Primary / Secondary / College-university-polytechnic / Pre-school / Other | 66.2 |
| `occupation` | Demographic | Occupation | Employee / Trader / Student / Farmer / Driver / Other | 75.2 |
| `marital_status` | Demographic | Marital status | Married / Never married / Divorced / Widowed / Polygamous / Separated / Living with partner / Unknown | 11.5 |
| `gender` | Demographic | Sex | F / M / U | 0.0 |
| `date_confirmed_hiv_positive` | HIV care | Date HIV diagnosis confirmed | Date (contains placeholder dates e.g. 1899-12-31) | 24.1 |
| `date_first_enrolled_in_care` | HIV care | Date first enrolled in HIV care | Date | 21.4 |
| `baseline_cd4` | Laboratory | First CD4 count (cells/µL) or category | Number or >200 / <200 | 56.9 |
| `baseline_cd4_date` | Laboratory | Date of first CD4 | Date | 56.9 |
| `latest_cd4` | Laboratory | Most recent CD4 count | Number or >200 / <200 | 56.9 |
| `latest_cd4_date` | Laboratory | Date of most recent CD4 | Date | 56.9 |
| `cd4_sequence` | Laboratory | All CD4 results | "YYYY-MM-DD : value | ..." | 56.9 |
| `baseline_vl` | Laboratory | First viral load (copies/mL) | Number or LDL (lower than detectable limit) | 38.2 |
| `baseline_vl_date` | Laboratory | Date of first viral load | Date | 38.1 |
| `latest_vl` | Laboratory | Most recent viral load (copies/mL) | Number or LDL | 38.2 |
| `latest_vl_date` | Laboratory | Date of most recent viral load | Date | 38.1 |
| `vl_sequence` | Laboratory | All viral load results | "YYYY-MM-DD : value | ..." | 38.2 |
| `date_started_art` | HIV care | ART initiation date | Date | 13.6 |
| `current_regimen` | HIV care | Current ART regimen | e.g. TDF/3TC/DTG, TDF/3TC/EFV, AZT/3TC/NVP (34 regimens) | 15.1 |
| `current_regimen_line` | HIV care | Current regimen line | First / Second / Third line | 37.5 |
| `visit_dates` | HIV care | All clinic visit dates | "YYYY-MM-DD | ..." | 7.2 |
| `last_adherence` | Adherence | Most recent adherence assessment | Good / Inadequate / Poor | 42.3 |
| `adherence_sequence` | Adherence | All adherence assessments | "YYYY-MM-DD : category | ..." (empty category = not assessed) | 7.2 |
| `art_status` | HIV care | Current ART / programme status | Active / Transfer out / Lost to follow-up / Died / Stopped / Treatment interrupted / Other / Unknown | 21.0 |
| `ncds` | Comorbidity | Non-communicable diseases recorded | "YYYY-MM-DD : condition|..." (Hypertension, Diabetes); mostly empty "|" strings | 88.7 |
| `alcohol_drinking_frequency` | Substance use | Alcohol use frequency (screening) | Never / Monthly or less / 2–4 times a month / 2–3 times a week / 4+ times a week | 60.8 |
| `smoking_frequency` | Substance use | Tobacco smoking status | Never / Former / Current some-day / light / heavy / Unknown | 61.1 |
| `drugs_use_frequency` | Substance use | Other drug use frequency | Never / Monthly or less / 2–4 times a month / 2–3 times a week / 4+ times a week | 61.1 |
| `drug_abuse_screening_date` | Substance use | Date of substance use screen | Date | 60.8 |
| `gad_7_rating` | Mental health | Most recent GAD-7 severity category | Minimal (0–4) / Mild (5–9) / Moderate (10–14) / Severe (15–21) anxiety | 61.5 |
| `gad_7_rating_date` | Mental health | Date of most recent GAD-7 | Date | 61.5 |
| `nervous` | Mental health | GAD-7 item: nervous | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 61.5 |
| `concerned_about_health_status_disclosure` | Mental health | GAD-7 item: concerned about health status disclosure | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 62.9 |
| `uncontrolled_worrying` | Mental health | GAD-7 item: uncontrolled worrying | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 61.6 |
| `trouble_relaxing` | Mental health | GAD-7 item: trouble relaxing | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 63.3 |
| `restless` | Mental health | GAD-7 item: restless | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 63.4 |
| `irritable` | Mental health | GAD-7 item: irritable | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 63.6 |
| `afraid` | Mental health | GAD-7 item: afraid | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 63.7 |
| `gad_7_sequence` | Mental health | All GAD-7 results | "YYYY-MM-DD : category | ..." | 61.5 |
| `phq_9_rating` | Mental health | Most recent PHQ-9 severity category | Depression unlikely (0–4) / Mild (5–9) / Moderate (10–14) / Moderately severe (15–19) / Severe (20–27) | 56.0 |
| `phq_9_rating_date` | Mental health | Date of most recent PHQ-9 | Date | 56.0 |
| `little_interest` | Mental health | PHQ-9 item 1: little interest | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 70.3 |
| `feeling_down` | Mental health | PHQ-9 item 2: feeling down | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 70.4 |
| `trouble_sleeping` | Mental health | PHQ-9 item 3: trouble sleeping | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 98.9 |
| `feeling_tired` | Mental health | PHQ-9 item 4: feeling tired | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 98.9 |
| `poor_appetite` | Mental health | PHQ-9 item 5: poor appetite | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 98.9 |
| `feeling_bad` | Mental health | PHQ-9 item 6: feeling bad | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 98.9 |
| `trouble_concentrating` | Mental health | PHQ-9 item 7: trouble concentrating | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 98.9 |
| `moving_or_speaking_slowly` | Mental health | PHQ-9 item 8: moving or speaking slowly | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 98.9 |
| `self_hurtful_thoughts` | Mental health | PHQ-9 item 9: self hurtful thoughts | Not at all (0) / Several days (1) / More than half the days (2) / Nearly every day (3) | 98.9 |
| `phq_9_sequence` | Mental health | All PHQ-9 results | "YYYY-MM-DD : category | ..." | 56.0 |
| `duplicate_site_patient` | Data quality | Flag from extract: facility + patient ID appears more than once | True / False | 0.0 |

Note on GAD-7 items: the EMR item `concerned_about_health_status_disclosure` replaces the standard GAD-7 item "worrying too much about different things". PHQ-9 items 3–9 are recorded mainly when items 1–2 (the PHQ-2) are positive.

## 2. Derived analysis variables (`src/01_clean.py`)

| Variable | Definition | Derived from |
|---|---|---|
| `facility_id` | Facility pseudonym, F01 (largest) to F89 | `facility_name` |
| `sex` | Female / Male (records with sex "U" excluded) | `gender` |
| `age` | Age in years at most recent PHQ-9/GAD-7 screen (or at extraction, 31 Jul 2026, if not screened) | `dob, screen dates` |
| `age_group` | 0–9, 10–19, 20–24, 25–34, 35–49, 50+ (based on `age`) | `age` |
| `age_extract, age_group_extract` | Age and age group at data extraction (used to compare screened vs not screened) | `dob` |
| `marital` | Married (incl. polygamous, living with partner) / Never married / Divorced or separated / Widowed / Child (<15) / Not recorded | `marital_status, age` |
| `education` | Primary or less / Secondary / Tertiary / Not recorded | `education_level` |
| `years_on_art, art_duration` | Years from ART start to screen; <1, 1–4, 5–9, 10+ years / Not recorded (start dates before 1995 or in the future set to missing) | `date_started_art` |
| `regimen_line` | First line / Second or third line / Not recorded | `current_regimen_line` |
| `dtg_regimen` | DTG-based / Non-DTG / Not recorded | `current_regimen` |
| `art_status_c` | Active / Transfer out / Lost to follow-up / Died / Stopped or interrupted / Not recorded | `art_status` |
| `hypertension, diabetes, any_ncd` | 1 if the condition appears anywhere in `ncds` | `ncds` |
| `alcohol` | Never / Monthly or less / 2+ times per month / Not screened | `alcohol_drinking_frequency` |
| `smoking` | Never / Former / Current / Not screened | `smoking_frequency` |
| `drug_use` | No / Yes (any frequency) / Not screened | `drugs_use_frequency` |
| `phq_screened, gad_screened, mh_screened` | 1 if a PHQ-9 / GAD-7 / either result is recorded | `phq_9_rating, gad_7_rating` |
| `dep_any` | Depressive symptoms: most recent PHQ-9 category mild or worse (score ≥5) | `phq_9_rating` |
| `dep_mod` | Moderate-to-severe depressive symptoms (score ≥10) | `phq_9_rating` |
| `anx_any` | Anxiety symptoms: most recent GAD-7 mild or worse (score ≥5) | `gad_7_rating` |
| `anx_mod` | Moderate-to-severe anxiety symptoms (score ≥10) | `gad_7_rating` |
| `cmd_any, comorbid_any` | Depressive OR anxiety symptoms / both (patients screened with both tools) | `dep_any, anx_any` |
| `dep_ever, anx_ever` | Any positive (mild+) result in the full screening history | `phq_9_sequence, gad_7_sequence` |
| `n_phq_screens, n_gad_screens` | Number of screens recorded | `sequences` |
| `<item>_s` | Item score 0–3 | `PHQ-9 / GAD-7 items` |
| `phq2_score` | Sum of PHQ-9 items 1–2 (0–6) | `little_interest, feeling_down` |
| `suicidal_ideation` | PHQ-9 item 9 ≥1 (thoughts of self-harm on at least several days), among those with the item recorded | `self_hurtful_thoughts` |
| `adh_subopt` | Suboptimal adherence: latest adherence Inadequate or Poor (vs Good) | `last_adherence` |
| `vl_latest` | Latest viral load, copies/mL (LDL = 0) | `latest_vl` |
| `vl_unsupp` | Latest viral load ≥1000 copies/mL (WHO definition of unsuppressed) | `latest_vl` |
| `vl_detect` | Latest viral load ≥200 copies/mL | `latest_vl` |
| `vl_after, vl_after_unsupp, vl_after_detect` | First viral load within 365 days after the most recent screen, and the same thresholds | `vl_sequence, screen dates` |
| `adh_after_subopt` | First adherence assessment within 1–365 days after the most recent screen: Inadequate/Poor | `adherence_sequence, screen dates` |

## 3. De-duplication rules

1. Remove rows that are exact duplicates across all 55 fields (67,556 rows).
2. Within a facility, keep one record per unique patient number + date of birth + sex (the most complete; ties broken by the most recent visit).
3. Across facilities (transfers), keep the most recently seen record for the same unique patient number (≥10 digits) + date of birth + sex.
4. Exclude records with sex not recorded or implausible age (<0 or >100 years, or birth year before 1910).
