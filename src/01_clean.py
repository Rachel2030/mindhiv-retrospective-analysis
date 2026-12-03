"""01 - Data cleaning: de-duplication, derived variables, analytic patient-level file.

Input : data/mindhiv_deidentified_1.csv (CIHEB EMR extract, not shared)
Output: data/analytic_patient_level.pkl (not shared)
        outputs/tables/T00_flow.csv (record flow), outputs/tables/T00_missingness.csv
"""
import numpy as np
import pandas as pd

from utils import (RAW, CLEAN, TAB, EXTRACT_DATE, VL_UNSUPPRESSED, VL_DETECTABLE, FOLLOWUP_DAYS,
                   to_date, parse_seq, vl_value)

flow = []
raw = pd.read_csv(RAW, low_memory=False, dtype={"patient_id": str, "unique_patient_no": str})
flow.append(("Records in CIHEB extract", len(raw), raw.facility_name.nunique()))

# ---------------------------------------------------------------- missingness of raw fields
miss = (raw.isna().mean() * 100).round(1).rename("pct_missing").to_frame()
miss.index.name = "variable"
miss.to_csv(TAB / "T00_missingness.csv")

# ---------------------------------------------------------------- de-duplication
df = raw.drop_duplicates().copy()
flow.append(("After removing exact duplicate rows", len(df), df.facility_name.nunique()))

df["n_nonmissing"] = df.notna().sum(axis=1)
df["last_visit"] = df["visit_dates"].astype(str).str.extract(r"(\d{4}-\d{2}-\d{2}|\d{1,2}/\d{1,2}/\d{4})\s*$")[0]
df["last_visit"] = to_date(df["last_visit"])
key_site = ["facility_name", "unique_patient_no", "dob", "gender"]
df = (df.sort_values(["n_nonmissing", "last_visit"], ascending=False)
        .drop_duplicates(subset=key_site, keep="first"))
flow.append(("After removing within-facility duplicate patients", len(df), df.facility_name.nunique()))

# Cross-facility duplicates (transfers): same national unique patient number, DOB and sex.
# Only long, well-formed numbers are matched to avoid false links on short local codes.
upn = df["unique_patient_no"].astype(str).str.replace(r"\D", "", regex=True)
df["upn_ok"] = upn.str.len() >= 10
xdup = df[df.upn_ok].sort_values("last_visit", ascending=False).duplicated(subset=["unique_patient_no", "dob", "gender"])
drop_idx = xdup[xdup].index
df = df.drop(index=drop_idx)
flow.append(("After removing cross-facility duplicates (latest record kept)", len(df), df.facility_name.nunique()))

# ---------------------------------------------------------------- facility pseudonyms
fac = df.facility_name.value_counts()
fac_map = {name: f"F{i + 1:02d}" for i, name in enumerate(fac.index)}
df["facility_id"] = df.facility_name.map(fac_map)

# ---------------------------------------------------------------- demographics
df["dob_d"] = to_date(df["dob"])
df["sex"] = df["gender"].map({"F": "Female", "M": "Male"})
df = df[df.sex.notna()]
df["phq_date"] = to_date(df["phq_9_rating_date"])
df["gad_date"] = to_date(df["gad_7_rating_date"])
df["screen_date"] = df[["phq_date", "gad_date"]].max(axis=1)
ref_date = df["screen_date"].fillna(EXTRACT_DATE)
df["age"] = (ref_date - df["dob_d"]).dt.days / 365.25
df.loc[(df.age < 0) | (df.age > 100) | (df.dob_d.dt.year < 1910), "age"] = np.nan
df = df[df.age.notna()]
df["age_extract"] = (EXTRACT_DATE - df["dob_d"]).dt.days / 365.25
df["age_group_extract"] = pd.cut(df.age_extract, [0, 10, 20, 25, 35, 50, 200], right=False,
                                 labels=["0-9", "10-19", "20-24", "25-34", "35-49", "50+"]).astype(str)
flow.append(("After excluding records with missing/implausible sex or age", len(df), df.facility_name.nunique()))

df["age_group"] = pd.cut(df.age, [0, 10, 20, 25, 35, 50, 200], right=False,
                         labels=["0-9", "10-19", "20-24", "25-34", "35-49", "50+"]).astype(str)
ms = df.marital_status.replace({"Polygamous": "Married", "Living with partner": "Married",
                                "Separated": "Divorced/separated", "Divorced": "Divorced/separated"})
df["marital"] = ms.where(ms.isin(["Married", "Never married", "Divorced/separated", "Widowed"]), "Not recorded")
df.loc[df.age < 15, "marital"] = "Child (<15)"
edu = df.education_level.replace({"Preschool education level": "Primary school education",
                                  "OTHER NON-CODED": np.nan})
df["education"] = edu.map({"Primary school education": "Primary or less", "Secondary school education": "Secondary",
                           "College/university/polytechnic": "Tertiary"}).fillna("Not recorded")
occ = df.occupation.replace({"OTHER NON-CODED": "Other", "Unknown": np.nan, "Driver": "Other", "Farmer": "Other"})
df["occupation_c"] = occ.fillna("Not recorded")

# ---------------------------------------------------------------- HIV care
df["art_start"] = to_date(df["date_started_art"])
df.loc[(df.art_start < pd.Timestamp("1995-01-01")) | (df.art_start > EXTRACT_DATE), "art_start"] = pd.NaT
df["years_on_art"] = (ref_date - df.art_start).dt.days / 365.25
df.loc[df.years_on_art < 0, "years_on_art"] = np.nan
df["art_duration"] = pd.cut(df.years_on_art, [-0.01, 1, 5, 10, 100], labels=["<1 y", "1-4 y", "5-9 y", "10+ y"])
df["art_duration"] = df.art_duration.astype(object).where(df.art_duration.notna(), "Not recorded")
df["regimen_line"] = df.current_regimen_line.fillna("Not recorded").replace({"Third line": "Second/third line",
                                                                              "Second line": "Second/third line"})
reg = df.current_regimen.fillna("")
df["dtg_regimen"] = np.where(reg == "", "Not recorded", np.where(reg.str.contains("DTG"), "DTG-based", "Non-DTG"))
st = df.art_status.replace({"Treatment interrupted/stopped": "Stopped/interrupted", "Stopped": "Stopped/interrupted",
                            "167332": np.nan, "Unknown": np.nan, "Other": np.nan})
df["art_status_c"] = st.fillna("Not recorded")

# ---------------------------------------------------------------- NCDs and substance use
ncd = df.ncds.fillna("")
df["hypertension"] = ncd.str.contains("Hypertension", case=False).astype(int)
df["diabetes"] = ncd.str.contains("Diabetes", case=False).astype(int)
df["any_ncd"] = ((df.hypertension + df.diabetes) > 0).astype(int)
alc = df.alcohol_drinking_frequency
df["alcohol"] = np.select([alc.isna(), alc == "Never", alc == "Monthly or less"],
                          ["Not screened", "Never", "Monthly or less"], "2+ times/month")
smk = df.smoking_frequency
df["smoking"] = np.select([smk.isna() | (smk == "Unknown if ever smoked"), smk == "Never smoked",
                           smk == "Former cigarette smoker"], ["Not screened", "Never", "Former"], "Current")
drg = df.drugs_use_frequency
df["drug_use"] = np.select([drg.isna(), drg == "Never"], ["Not screened", "No"], "Yes")
df["substance_screened"] = (df[["alcohol_drinking_frequency", "smoking_frequency",
                                "drugs_use_frequency"]].notna().any(axis=1)).astype(int)

# ---------------------------------------------------------------- mental health screening
PHQ_ORDER = ["Depression unlikely", "Mild depression", "Moderate depression",
             "Moderate severe depression", "Severe depression"]
GAD_ORDER = ["Minimal Anxiety", "Mild Anxiety", "Moderate Anxiety", "Severe Anxiety"]
df["phq_screened"] = df.phq_9_rating.notna().astype(int)
df["gad_screened"] = df.gad_7_rating.notna().astype(int)
df["mh_screened"] = ((df.phq_screened + df.gad_screened) > 0).astype(int)
df["phq_level"] = df.phq_9_rating.map({k: i for i, k in enumerate(PHQ_ORDER)})
df["gad_level"] = df.gad_7_rating.map({k: i for i, k in enumerate(GAD_ORDER)})
df["dep_any"] = np.where(df.phq_level.notna(), (df.phq_level >= 1).astype(float), np.nan)        # PHQ-9 >= 5
df["dep_mod"] = np.where(df.phq_level.notna(), (df.phq_level >= 2).astype(float), np.nan)        # PHQ-9 >= 10
df["anx_any"] = np.where(df.gad_level.notna(), (df.gad_level >= 1).astype(float), np.nan)        # GAD-7 >= 5
df["anx_mod"] = np.where(df.gad_level.notna(), (df.gad_level >= 2).astype(float), np.nan)        # GAD-7 >= 10
both = df.phq_level.notna() & df.gad_level.notna()
df["cmd_any"] = np.where(both, ((df.dep_any == 1) | (df.anx_any == 1)).astype(float), np.nan)
df["comorbid_any"] = np.where(both, ((df.dep_any == 1) & (df.anx_any == 1)).astype(float), np.nan)

# PHQ-9 item-level completion (first two items = PHQ-2; remaining items rarely completed)
phq_items = ["little_interest", "feeling_down", "trouble_sleeping", "feeling_tired", "poor_appetite",
             "feeling_bad", "trouble_concentrating", "moving_or_speaking_slowly", "self_hurtful_thoughts"]
gad_items = ["nervous", "uncontrolled_worrying", "concerned_about_health_status_disclosure", "trouble_relaxing",
             "restless", "irritable", "afraid"]
score = {"Not at all": 0, "Several days": 1, "More than half the days": 2, "Nearly every day": 3}
for c in phq_items + gad_items:
    df[c + "_s"] = df[c].map(score)
df["phq_full_items"] = df[[c + "_s" for c in phq_items]].notna().all(axis=1).astype(int)
df["phq2_items"] = df[["little_interest_s", "feeling_down_s"]].notna().all(axis=1).astype(int)
df["phq2_score"] = df.little_interest_s + df.feeling_down_s
df["gad_full_items"] = df[[c + "_s" for c in gad_items]].notna().all(axis=1).astype(int)
df["suicidal_ideation"] = np.where(df.self_hurtful_thoughts_s.notna(), (df.self_hurtful_thoughts_s >= 1).astype(float), np.nan)

# longitudinal screening history
phq_seq = df.phq_9_sequence.map(parse_seq)
gad_seq = df.gad_7_sequence.map(parse_seq)
df["n_phq_screens"] = phq_seq.map(len)
df["n_gad_screens"] = gad_seq.map(len)
df["dep_ever"] = np.where(df.n_phq_screens > 0,
                          phq_seq.map(lambda s: any(v != "Depression unlikely" for _, v in s)).astype(float), np.nan)
df["anx_ever"] = np.where(df.n_gad_screens > 0,
                          gad_seq.map(lambda s: any(v != "Minimal Anxiety" for _, v in s)).astype(float), np.nan)
df["first_phq_year"] = phq_seq.map(lambda s: s[0][0].year if s else np.nan)

# ---------------------------------------------------------------- adherence and viral load
adh = df.last_adherence
df["adherence_recorded"] = adh.notna().astype(int)
df["adh_subopt"] = np.where(adh.notna(), adh.isin(["Inadequate", "Poor"]).astype(float), np.nan)
df["vl_latest"] = df.latest_vl.map(vl_value)
df["vl_date"] = to_date(df.latest_vl_date)
df["vl_unsupp"] = np.where(df.vl_latest.notna(), (df.vl_latest >= VL_UNSUPPRESSED).astype(float), np.nan)
df["vl_detect"] = np.where(df.vl_latest.notna(), (df.vl_latest >= VL_DETECTABLE).astype(float), np.nan)

adh_seq = df.adherence_sequence.map(parse_seq)
vl_seq = df.vl_sequence.map(parse_seq)


def first_after(seq, start, days=FOLLOWUP_DAYS):
    if pd.isna(start):
        return None
    for d, v in seq:
        if start <= d <= start + pd.Timedelta(days=days):
            return v
    return None


# outcomes measured AFTER the most recent PHQ-9/GAD-7 screen (temporal ordering)
vl_after = [first_after(s, d) for s, d in zip(vl_seq, df.screen_date)]
df["vl_after"] = pd.Series(vl_after, index=df.index).map(vl_value)
df["vl_after_unsupp"] = np.where(df.vl_after.notna(), (df.vl_after >= VL_UNSUPPRESSED).astype(float), np.nan)
df["vl_after_detect"] = np.where(df.vl_after.notna(), (df.vl_after >= VL_DETECTABLE).astype(float), np.nan)
adh_after = [first_after(s, d + pd.Timedelta(days=1) if pd.notna(d) else d) for s, d in zip(adh_seq, df.screen_date)]
adh_after = pd.Series(adh_after, index=df.index)
df["adh_after_subopt"] = np.where(adh_after.notna(), adh_after.isin(["Inadequate", "Poor"]).astype(float), np.nan)

# adherence at the latest VL (for the adherence–suppression gradient)
df["adh_cat"] = adh.fillna("Not recorded")

# ---------------------------------------------------------------- save
keep = ["facility_id", "sex", "age", "age_group", "age_extract", "age_group_extract", "marital", "education", "occupation_c", "years_on_art",
        "art_duration", "regimen_line", "dtg_regimen", "art_status_c", "hypertension", "diabetes", "any_ncd",
        "alcohol", "smoking", "drug_use", "substance_screened", "phq_screened", "gad_screened", "mh_screened",
        "phq_9_rating", "gad_7_rating", "phq_level", "gad_level", "dep_any", "dep_mod", "anx_any", "anx_mod",
        "cmd_any", "comorbid_any", "phq_full_items", "phq2_items", "phq2_score", "gad_full_items",
        "suicidal_ideation", "n_phq_screens", "n_gad_screens", "dep_ever", "anx_ever", "first_phq_year",
        "screen_date", "phq_date", "gad_date", "adherence_recorded", "adh_subopt", "adh_cat", "vl_latest",
        "vl_date", "vl_unsupp", "vl_detect", "vl_after", "vl_after_unsupp", "vl_after_detect", "adh_after_subopt"]
keep += [c + "_s" for c in phq_items + gad_items]
out = df[keep].reset_index(drop=True)
out.to_pickle(CLEAN)

# screening event-level file (all PHQ-9 / GAD-7 screens, for trends)
ev = []
for fid, s in zip(df.facility_id, phq_seq):
    ev += [(fid, "PHQ-9", d, v) for d, v in s]
for fid, s in zip(df.facility_id, gad_seq):
    ev += [(fid, "GAD-7", d, v) for d, v in s]
pd.DataFrame(ev, columns=["facility_id", "tool", "date", "result"]).to_pickle(CLEAN.with_name("screening_events.pkl"))

flow.append(("Analytic cohort (unique patients)", len(out), out.facility_id.nunique()))
flow.append(("  of whom screened with PHQ-9 and/or GAD-7", int(out.mh_screened.sum()),
             out.loc[out.mh_screened == 1, "facility_id"].nunique()))
pd.DataFrame(flow, columns=["step", "records", "facilities"]).to_csv(TAB / "T00_flow.csv", index=False)
print(pd.DataFrame(flow, columns=["step", "records", "facilities"]).to_string(index=False))
