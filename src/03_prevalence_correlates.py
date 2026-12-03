"""03 - Prevalence, severity and correlates of depressive and anxiety symptoms among screened patients.

Population: patients with a recorded PHQ-9 and/or GAD-7 result (most recent screen).
Outputs: T04_prevalence_by_group.csv, T05_severity.csv, T06_correlates_aOR.csv, T_S2_items.csv
         F05_severity, F06_prevalence_age_sex, F07_forest_correlates, F08_items
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from utils import CLEAN, TAB, PAL, INK, MUTED, save, wilson, fmt_pct, chi2_p, fmt_p, logit_cluster

d = pd.read_pickle(CLEAN)
s = d[d.mh_screened == 1].copy()

GROUPS = [("sex", "Sex"), ("age_group", "Age group (years)"), ("marital", "Marital status"),
          ("education", "Education"), ("art_duration", "Time on ART"), ("regimen_line", "Regimen line"),
          ("art_status_c", "ART status"), ("alcohol", "Alcohol use"), ("smoking", "Smoking"),
          ("drug_use", "Other drug use"), ("any_ncd", "Hypertension/diabetes recorded")]
ORDER = {"age_group": ["0-9", "10-19", "20-24", "25-34", "35-49", "50+"],
         "art_duration": ["<1 y", "1-4 y", "5-9 y", "10+ y", "Not recorded"],
         "alcohol": ["Never", "Monthly or less", "2+ times/month", "Not screened"],
         "smoking": ["Never", "Former", "Current", "Not screened"], "drug_use": ["No", "Yes", "Not screened"],
         "any_ncd": [0, 1]}


def levels(v):
    return ORDER.get(v, list(s[v].value_counts().index))


# ---------------------------------------------------------------- prevalence table
OUTS = [("dep_any", "Depressive symptoms (PHQ-9 ≥5)"), ("dep_mod", "Moderate–severe depressive (PHQ-9 ≥10)"),
        ("anx_any", "Anxiety symptoms (GAD-7 ≥5)"), ("anx_mod", "Moderate–severe anxiety (GAD-7 ≥10)")]
rows = []
tot = {o: (int(s[o].sum()), int(s[o].notna().sum())) for o, _ in OUTS}
rows.append(["Overall", ""] + [f"{tot[o][0]:,}/{tot[o][1]:,}  {fmt_pct(*tot[o])}" for o, _ in OUTS])
for v, lab in GROUPS:
    pv = []
    for o, _ in OUTS:
        g = s[s[o].notna()]
        pv.append(fmt_p(chi2_p(pd.crosstab(g[v], g[o]))))
    rows.append([lab, "p-value"] + pv)
    for l in levels(v):
        g = s[s[v] == l]
        lab_l = {0: "No", 1: "Yes"}.get(l, l) if v == "any_ncd" else l
        rows.append(["", lab_l] + [f"{int(g[o].sum()):,}/{int(g[o].notna().sum()):,}  {fmt_pct(g[o].sum(), g[o].notna().sum())}"
                                    for o, _ in OUTS])
prev = pd.DataFrame(rows, columns=["Characteristic", "Level"] + [lab for _, lab in OUTS])
prev.to_csv(TAB / "T04_prevalence_by_group.csv", index=False)

# co-occurrence among those with both tools
b = s[s.cmd_any.notna()]
co = pd.DataFrame({
    "Group": ["Screened with both PHQ-9 and GAD-7", "Depressive or anxiety symptoms", "Both depressive and anxiety",
              "Depressive only", "Anxiety only", "Ever positive PHQ-9 (any screen)", "Ever positive GAD-7 (any screen)",
              "Repeat PHQ-9 screens, median (IQR)"],
    "Value": [f"{len(b):,}", fmt_pct(b.cmd_any.sum(), len(b)), fmt_pct(b.comorbid_any.sum(), len(b)),
              fmt_pct(((b.dep_any == 1) & (b.anx_any == 0)).sum(), len(b)),
              fmt_pct(((b.dep_any == 0) & (b.anx_any == 1)).sum(), len(b)),
              fmt_pct(s.dep_ever.sum(), s.dep_ever.notna().sum()), fmt_pct(s.anx_ever.sum(), s.anx_ever.notna().sum()),
              f"{s.loc[s.n_phq_screens > 0, 'n_phq_screens'].median():.0f} "
              f"({s.loc[s.n_phq_screens > 0, 'n_phq_screens'].quantile(.25):.0f}–"
              f"{s.loc[s.n_phq_screens > 0, 'n_phq_screens'].quantile(.75):.0f})"]})
p_both = b[["dep_any", "anx_any"]]
co.loc[len(co)] = ["Phi correlation, depressive vs anxiety symptoms", f"{np.corrcoef(p_both.dep_any, p_both.anx_any)[0, 1]:.2f}"]
co.to_csv(TAB / "T05b_cooccurrence.csv", index=False)

# ---------------------------------------------------------------- severity
PHQ = ["Depression unlikely", "Mild depression", "Moderate depression", "Moderate severe depression", "Severe depression"]
GAD = ["Minimal Anxiety", "Mild Anxiety", "Moderate Anxiety", "Severe Anxiety"]
sev = []
for tool, col, order in [("PHQ-9", "phq_9_rating", PHQ), ("GAD-7", "gad_7_rating", GAD)]:
    n = s[col].notna().sum()
    for c in order:
        k = (s[col] == c).sum()
        sev.append((tool, c, int(k), fmt_pct(k, n)))
sev = pd.DataFrame(sev, columns=["Tool", "Category", "n", "% (95% CI)"])
sev.to_csv(TAB / "T05_severity.csv", index=False)

fig, axes = plt.subplots(1, 2, figsize=(10, 3.6))
for ax, (tool, col, order, lab) in zip(axes, [("PHQ-9", "phq_9_rating", PHQ[1:], ["Mild", "Moderate", "Mod.-severe", "Severe"]),
                                             ("GAD-7", "gad_7_rating", GAD[1:], ["Mild", "Moderate", "Severe"])]):
    n = s[col].notna().sum()
    k = np.array([(s[col] == c).sum() for c in order])
    p, lo, hi = wilson(k, n)
    ax.bar(lab, p, color=PAL[0] if tool == "PHQ-9" else PAL[1], width=0.6)
    ax.errorbar(lab, p, yerr=[p - lo, hi - p], fmt="none", ecolor=INK, capsize=3, lw=1)
    for i, (pp, kk) in enumerate(zip(p, k)):
        ax.text(i, hi[i] + 0.05, f"{pp:.2f}%\n(n={kk:,})", ha="center", fontsize=8, color=INK)
    neg = (s[col] == (PHQ[0] if tool == "PHQ-9" else GAD[0])).sum()
    ax.set_title(f"{tool}: severity among {n:,} screened\n({100 * neg / n:.1f}% minimal / unlikely, not shown)", loc="left")
    ax.set_ylabel("% of screened patients"); ax.set_ylim(0, max(hi) * 1.35); ax.grid(axis="x", visible=False)
fig.tight_layout()
save(fig, "F05_severity")

# ---------------------------------------------------------------- prevalence by age and sex
fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
ages = ORDER["age_group"]
for ax, (o, lab) in zip(axes, [("dep_any", "Depressive symptoms (PHQ-9 ≥5)"), ("anx_any", "Anxiety symptoms (GAD-7 ≥5)")]):
    for i, sx in enumerate(["Female", "Male"]):
        g = s[(s.sex == sx) & s[o].notna()].groupby("age_group")[o].agg(["sum", "size"]).reindex(ages)
        p, lo, hi = wilson(g["sum"], g["size"])
        x = np.arange(len(ages)) + (i - 0.5) * 0.22
        ax.errorbar(x, p, yerr=[p - lo, hi - p], fmt="o", ms=6, capsize=2, color=PAL[i], label=sx)
    ax.set_xticks(range(len(ages))); ax.set_xticklabels(ages); ax.set_xlabel("Age group (years)")
    ax.set_title(lab, loc="left")
axes[0].set_ylabel("Prevalence, % (95% CI)"); axes[0].legend()
fig.tight_layout()
save(fig, "F06_prevalence_age_sex")

# ---------------------------------------------------------------- correlates: multivariable logistic regression
TERMS = ["sex", "age_group", "marital", "art_duration", "regimen_line", "alcohol", "smoking", "drug_use", "any_ncd"]
REF = {"sex": "Female", "age_group": "35-49", "marital": "Married", "art_duration": "10+ y",
       "regimen_line": "First line", "alcohol": "Never", "smoking": "Never", "drug_use": "No", "any_ncd": 0}
LABEL = {"sex=Male": "Male (vs female)", "age_group=0-9": "Age 0–9", "age_group=10-19": "Age 10–19",
         "age_group=20-24": "Age 20–24", "age_group=25-34": "Age 25–34", "age_group=50+": "Age 50+",
         "marital=Child (<15)": "Child <15 y", "marital=Divorced/separated": "Divorced/separated",
         "marital=Never married": "Never married", "marital=Widowed": "Widowed",
         "marital=Not recorded": "Marital status not recorded",
         "art_duration=<1 y": "On ART <1 y", "art_duration=1-4 y": "On ART 1–4 y", "art_duration=5-9 y": "On ART 5–9 y",
         "art_duration=Not recorded": "ART start not recorded", "regimen_line=Second/third line": "Second/third-line regimen",
         "regimen_line=Not recorded": "Regimen line not recorded", "alcohol=Monthly or less": "Alcohol ≤ monthly",
         "alcohol=2+ times/month": "Alcohol ≥2 times/month", "alcohol=Not screened": "Alcohol not screened",
         "smoking=Former": "Former smoker", "smoking=Current": "Current smoker", "smoking=Not screened": "Smoking not screened",
         "drug_use=Yes": "Other drug use", "drug_use=Not screened": "Drug use not screened",
         "any_ncd=1": "Hypertension/diabetes"}
res = []
for o, lab in [("dep_any", "Depressive symptoms (PHQ-9 ≥5)"), ("anx_any", "Anxiety symptoms (GAD-7 ≥5)"),
               ("dep_mod", "Moderate–severe depressive (PHQ-9 ≥10)"), ("anx_mod", "Moderate–severe anxiety (GAD-7 ≥10)")]:
    m = logit_cluster(s, o, TERMS, ref=REF)
    m["outcome"] = lab
    m["n"], m["events"], m["clusters"] = m.attrs["n"], m.attrs["events"], m.attrs["clusters"]
    res.append(m)
res = pd.concat(res)
res = res[res.term != "Intercept"]
res["label"] = res.term.map(LABEL).fillna(res.term)
res["aOR (95% CI)"] = [f"{a:.2f} ({b:.2f}–{c:.2f})" for a, b, c in zip(res.OR, res.lo, res.hi)]
res["p"] = res.p.map(fmt_p)
res[["outcome", "label", "aOR (95% CI)", "p", "OR", "lo", "hi", "n", "events", "clusters"]].to_csv(
    TAB / "T06_correlates_aOR.csv", index=False)

# forest plot (main outcomes), "not recorded/screened" indicator terms omitted for readability
show = [t for t in LABEL if "not" not in LABEL[t].lower()]
fig, axes = plt.subplots(1, 2, figsize=(10.5, 6.4), sharey=True)
for ax, (lab, col) in zip(axes, [("Depressive symptoms (PHQ-9 ≥5)", PAL[0]), ("Anxiety symptoms (GAD-7 ≥5)", PAL[1])]):
    r = res[(res.outcome == lab) & res.term.isin(show)].set_index("term").reindex(show[::-1])
    y = np.arange(len(r))
    ax.errorbar(r.OR, y, xerr=[r.OR - r.lo, r.hi - r.OR], fmt="s", ms=5, color=col, ecolor=col, capsize=0, lw=1.4)
    ax.axvline(1, color=MUTED, lw=1, ls="--")
    ax.set_xscale("log"); ax.set_xlim(0.15, 8); ax.set_xticks([0.25, 0.5, 1, 2, 4]); ax.set_xticklabels(["0.25", "0.5", "1", "2", "4"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    n_, e_ = int(res[res.outcome == lab].n.iloc[0]), int(res[res.outcome == lab].events.iloc[0])
    ax.set_title(f"{lab}\n(n = {n_:,}; {e_:,} with symptoms)", loc="left")
    ax.set_xlabel("Adjusted odds ratio (95% CI, log scale)"); ax.grid(axis="y", visible=False)
axes[0].set_yticks(y); axes[0].set_yticklabels([LABEL[t] for t in show[::-1]])
fig.text(0.01, -0.02, "References: female; age 35–49; married; on ART ≥10 y; first-line; no alcohol/smoking/drug use; no "
         "hypertension/diabetes. Facility-clustered robust SEs.", fontsize=8, color=MUTED)
fig.tight_layout()
save(fig, "F07_forest_correlates")

# ---------------------------------------------------------------- item level
items = {"little_interest": "Little interest or pleasure", "feeling_down": "Feeling down/hopeless",
         "trouble_sleeping": "Sleep problems", "feeling_tired": "Tired/little energy", "poor_appetite": "Poor appetite/overeating",
         "feeling_bad": "Feeling bad about self", "trouble_concentrating": "Trouble concentrating",
         "moving_or_speaking_slowly": "Slowed or restless", "self_hurtful_thoughts": "Thoughts of self-harm"}
gitems = {"nervous": "Nervous/anxious", "uncontrolled_worrying": "Cannot stop worrying",
          "concerned_about_health_status_disclosure": "Worry about HIV status disclosure",
          "trouble_relaxing": "Trouble relaxing", "restless": "Restless", "irritable": "Irritable", "afraid": "Afraid"}
it = []
for tool, dct in [("PHQ-9", items), ("GAD-7", gitems)]:
    for c, lab in dct.items():
        x = s[c + "_s"].dropna()
        it.append((tool, lab, len(x), fmt_pct((x >= 1).sum(), len(x)), fmt_pct((x >= 2).sum(), len(x))))
it = pd.DataFrame(it, columns=["Tool", "Item", "n answered", "≥ several days, % (95% CI)", "≥ more than half the days, %"])
it.to_csv(TAB / "T_S2_items.csv", index=False)

fig, ax = plt.subplots(figsize=(8, 5.2))
lab_all, vals, cols = [], [], []
for tool, dct, col in [("PHQ-9", items, PAL[0]), ("GAD-7", gitems, PAL[1])]:
    for c, lab in dct.items():
        x = s[c + "_s"].dropna()
        lab_all.append(f"{lab} (n={len(x):,})"); vals.append(100 * (x >= 1).mean()); cols.append(col)
y = np.arange(len(vals))[::-1]
ax.barh(y, vals, color=cols, height=0.65)
for yy, v in zip(y, vals):
    ax.text(v + 0.5, yy, f"{v:.1f}%", va="center", fontsize=8)
ax.set_yticks(y); ax.set_yticklabels(lab_all, fontsize=8.5); ax.set_xlabel("Endorsed on at least several days (%)")
ax.set_title("Item-level endorsement among patients with item responses recorded", loc="left")
ax.grid(axis="y", visible=False)
ax.text(0.99, 0.02, "PHQ-9 items 3–9 were recorded mainly for patients who screened positive on items 1–2",
        transform=ax.transAxes, ha="right", fontsize=7.5, color=MUTED)
save(fig, "F08_items")

print(prev.head(5).to_string()); print(sev.to_string()); print(co.to_string())
print(res[res.outcome.str.startswith("Depressive")][["label", "aOR (95% CI)", "p"]].to_string())
print(res[res.outcome.str.startswith("Anxiety")][["label", "aOR (95% CI)", "p"]].to_string())
