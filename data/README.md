# Data

The patient-level data are **not** included in this repository and must never be committed.

* **Source:** routine electronic medical record (EMR) data from 89 HIV care and treatment facilities supported by the
  Centre for International Health, Education and Biosecurity (CIHEB) Kenya, shared with the African Population and
  Health Research Center (APHRC) under a signed memorandum of understanding for the MindHIV study.
* **File expected by the code:** `data/mindhiv_deidentified_1.csv` (one row per patient record; 55 fields, see
  [`docs/data_dictionary.md`](../docs/data_dictionary.md)).
* **Access:** requests should be directed to CIHEB Kenya and APHRC, subject to the data sharing agreement and ethical
  approval.

> **Note on identifiers.** The extract received still contains facility names, facility patient IDs, unique patient
> numbers and full dates of birth. The pipeline uses them only for de-duplication and to compute age, replaces facility
> names with pseudonyms (F01–F89), and writes no identifier to any output. Per the protocol (Appendix D), dates of
> birth should be converted to age before transfer in future extracts.

Files created by `src/01_clean.py` (also ignored by git):

| File | Content |
|---|---|
| `analytic_patient_level.pkl` | One row per unique patient with derived analysis variables |
| `screening_events.pkl` | One row per PHQ-9 / GAD-7 screen (facility pseudonym, tool, date, result) |
