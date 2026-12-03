"""02 - Cohort description, screening coverage and data completeness.

Outputs: T01_characteristics_by_screening.csv, T02_screening_coverage_by_group.csv,
         T03_screening_by_year.csv, T_S1_completeness.csv
         F01_flow, F02_missingness, F03_screening_trend, F04_coverage_by_group
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

from utils import CLEAN, TAB, FIG, PAL, INK, MUTED, save, wilson, fmt_pct, chi2_p, fmt_p

d = pd.read_pickle(CLEAN)
# Table 1 / coverage compare everyone at the same reference date (data extraction)
d["age_group_t1"] = d["age_group_extract"]
d["age_t1"] = d["age_extract"]
ev = pd.read_pickle(CLEAN.with_name("screening_events.pkl"))
flow = pd.read_csv(TAB / "T00_flow.csv")

VARS = [("sex", "Sex"), ("age_group_t1", "Age group at extraction (years)"), ("marital", "Marital status"),
        ("education", "Education"), ("art_duration", "Time on ART"), ("regimen_line", "Regimen line"),
        ("dtg_regimen", "Regimen type"), ("art_status_c", "ART status"), ("alcohol", "Alcohol use"),
        ("smoking", "Smoking"), ("drug_use", "Other drug use")]
ORDER = {"age_group_t1": ["0-9", "10-19", "20-24", "25-34", "35-49", "50+"],
         "art_duration": ["<1 y", "1-4 y", "5-9 y", "10+ y", "Not recorded"]}


def levels(v):
    return ORDER.get(v, list(d[v].value_counts().index))


def smd_cat(a, b):
    """Standardised mean difference for a categorical variable (Yang & Dalton)."""
    la = sorted(set(a) | set(b))
    p1 = np.array([(a == l).mean() for l in la])[1:]
    p2 = np.array([(b == l).mean() for l in la])[1:]
    if len(p1) == 0:
        return 0.0
    S = (np.diag(p1) - np.outer(p1, p1) + np.diag(p2) - np.outer(p2, p2)) / 2
    diff = p1 - p2
    return float(np.sqrt(diff @ np.linalg.pinv(S) @ diff))


# ---------------------------------------------------------------- Table 1
s, u = d[d.mh_screened == 1], d[d.mh_screened == 0]
rows = [("Total", "", f"{len(d):,}", f"{len(s):,}", f"{len(u):,}", "")]
rows.append(("Age at extraction, median (IQR)", "", f"{d.age_t1.median():.0f} ({d.age_t1.quantile(.25):.0f}–{d.age_t1.quantile(.75):.0f})",
             f"{s.age_t1.median():.0f} ({s.age_t1.quantile(.25):.0f}–{s.age_t1.quantile(.75):.0f})",
             f"{u.age_t1.median():.0f} ({u.age_t1.quantile(.25):.0f}–{u.age_t1.quantile(.75):.0f})",
             f"{abs(s.age_t1.mean() - u.age_t1.mean()) / np.sqrt((s.age_t1.var() + u.age_t1.var()) / 2):.2f}"))
for v, lab in VARS:
    rows.append((lab, "", "", "", "", f"{smd_cat(s[v].fillna("NA").map(str), u[v].fillna("NA").map(str)):.2f}"))
    for l in levels(v):
        a, b, c = (d[v] == l).sum(), (s[v] == l).sum(), (u[v] == l).sum()
        rows.append(("", l, f"{a:,} ({100 * a / len(d):.1f})", f"{b:,} ({100 * b / len(s):.1f})",
                     f"{c:,} ({100 * c / len(u):.1f})", ""))
t1 = pd.DataFrame(rows, columns=["Characteristic", "Level", "All, n (%)", "Screened, n (%)",
                                 "Not screened, n (%)", "SMD"])
t1.to_csv(TAB / "T01_characteristics_by_screening.csv", index=False)

# ---------------------------------------------------------------- screening coverage by group
cov = []
for v, lab in VARS[:8]:
    for l in levels(v):
        g = d[d[v] == l]
        cov.append((lab, l, len(g), int(g.mh_screened.sum()), fmt_pct(g.mh_screened.sum(), len(g))))
cov = pd.DataFrame(cov, columns=["Characteristic", "Level", "N", "Screened", "% screened (95% CI)"])
cov.to_csv(TAB / "T02_screening_coverage_by_group.csv", index=False)

# ---------------------------------------------------------------- data completeness
comp_vars = {"Sex": "sex", "Age": "age", "Marital status": "marital", "Education": "education",
             "Regimen line": "regimen_line", "ART start date": "years_on_art", "ART status": "art_status_c",
             "PHQ-9 category": "phq_9_rating", "GAD-7 category": "gad_7_rating", "PHQ-2 items": "phq2_score",
             "All 9 PHQ-9 items": "phq_full_items", "Substance use screen": "substance_screened",
             "Adherence category": "adh_subopt", "Viral load": "vl_latest"}
comp = []
for lab, v in comp_vars.items():
    x = d[v]
    if v in ("phq_full_items", "substance_screened"):
        ok = (x == 1)
    elif x.dtype == object or pd.api.types.is_string_dtype(x):
        ok = x.notna() & (x != "Not recorded")
    else:
        ok = x.notna()
    comp.append((lab, 100 * ok.mean()))
comp = pd.DataFrame(comp, columns=["Variable", "% complete"]).sort_values("% complete")
comp.to_csv(TAB / "T_S1_completeness.csv", index=False)

fig, ax = plt.subplots(figsize=(7, 4.6))
ax.barh(comp.Variable, comp["% complete"], color=PAL[0], height=0.6)
for y, v in enumerate(comp["% complete"]):
    ax.text(v + 1, y, f"{v:.0f}%", va="center", fontsize=8.5, color=INK)
ax.set_xlim(0, 108); ax.set_xlabel("Patients with the field recorded (%)")
ax.set_title(f"Completeness of key EMR fields (N = {len(d):,} patients)", loc="left")
ax.grid(axis="y", visible=False)
save(fig, "F02_completeness")

# ---------------------------------------------------------------- screening trend (all screens)
ev["year"] = ev.date.dt.year
ev = ev[(ev.year >= 2022) & (ev.year <= 2026)]   # <100 screens/year before 2022
neg = {"PHQ-9": "Depression unlikely", "GAD-7": "Minimal Anxiety"}
ev["positive"] = [r != neg[t] for t, r in zip(ev.tool, ev.result)]
tr = ev.groupby(["tool", "year"]).agg(screens=("positive", "size"), positive=("positive", "sum")).reset_index()
p, lo, hi = wilson(tr.positive, tr.screens)
tr["pct_positive"], tr["lo"], tr["hi"] = p, lo, hi
tr.to_csv(TAB / "T03_screening_by_year.csv", index=False)

fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
for i, tool in enumerate(["PHQ-9", "GAD-7"]):
    g = tr[tr.tool == tool]
    axes[0].plot(g.year, g.screens / 1000, marker="o", lw=2, ms=5, color=PAL[i], label=tool)
    axes[1].errorbar(g.year, g.pct_positive, yerr=[g.pct_positive - g.lo, g.hi - g.pct_positive],
                     marker="o", lw=2, ms=5, capsize=2, color=PAL[i], label=tool)
axes[0].set_title("Screens recorded per year", loc="left"); axes[0].set_ylabel("Screens (thousands)")
axes[1].set_title("Screens with at least mild symptoms", loc="left"); axes[1].set_ylabel("% of screens (95% CI)")
for a in axes:
    a.set_xticks(range(2022, 2027)); a.legend(loc="upper left")
axes[0].text(2026, tr[(tr.tool == "PHQ-9") & (tr.year == 2026)].screens.iloc[0] / 1000, "  Jan–Jul",
             fontsize=8, color=MUTED, va="bottom")
fig.tight_layout()
save(fig, "F03_screening_trend")

# ---------------------------------------------------------------- coverage by age and sex
fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.9), sharey=True)
ages = ORDER["age_group_t1"]
for ax, (sub, ttl) in zip(axes, [(d, "All patient records"), (d[d.art_status_c == "Active"], "Patients active on ART")]):
    for i, sx in enumerate(["Female", "Male"]):
        g = sub[sub.sex == sx].groupby("age_group_t1").mh_screened.agg(["sum", "size"]).reindex(ages)
        p, lo, hi = wilson(g["sum"], g["size"])
        x = np.arange(len(ages)) + (i - 0.5) * 0.22
        ax.errorbar(x, p, yerr=[p - lo, hi - p], fmt="o", ms=6, capsize=2, color=PAL[i], label=sx)
    ax.set_xticks(range(len(ages))); ax.set_xticklabels(ages); ax.set_xlabel("Age group at extraction (years)")
    ax.set_title(f"{ttl} (n = {len(sub):,})", loc="left"); ax.set_ylim(0, 102)
axes[0].set_ylabel("Ever screened with PHQ-9/GAD-7 (%)"); axes[0].legend(loc="lower right")
fig.tight_layout()
save(fig, "F04_coverage_age_sex")

# ---------------------------------------------------------------- flow diagram
f = dict(zip(flow.step, flow.records))
boxes = [
    (f"Records in CIHEB EMR extract\n{flow.records[0]:,} records, 89 facilities", 0.86),
    (f"Unique patients after de-duplication and validity checks\n{flow.records.iloc[-2]:,} patients, 89 facilities", 0.55),
    (f"Screened with PHQ-9 and/or GAD-7 (mental health analysis cohort)\n{flow.records.iloc[-1]:,} patients, "
     f"{d.loc[d.mh_screened == 1, 'facility_id'].nunique()} facilities", 0.24),
]
excl = [
    (f"Excluded: {flow.records[0] - flow.records[1]:,} exact duplicate rows;\n"
     f"{flow.records[1] - flow.records[3]:,} duplicate patients (within/between facilities);\n"
     f"{flow.records[3] - flow.records[4]:,} missing/implausible sex or age", 0.705),
    (f"Not screened: {(d.mh_screened == 0).sum():,} patients\n(retained for coverage analysis)", 0.395),
]
fig, ax = plt.subplots(figsize=(9.5, 5.2)); ax.axis("off"); ax.set_xlim(-0.01, 1.0); ax.set_ylim(0.1, 1)
for txt, y in boxes:
    ax.add_patch(FancyBboxPatch((0.0, y - 0.075), 0.56, 0.15, boxstyle="round,pad=0.01", fc="#eaf2f8", ec=PAL[0]))
    ax.text(0.28, y, txt, ha="center", va="center", fontsize=8.6, color=INK)
for (t1_, y1), (t2_, y2) in zip(boxes[:-1], boxes[1:]):
    ax.annotate("", xy=(0.29, y2 + 0.08), xytext=(0.29, y1 - 0.08), arrowprops=dict(arrowstyle="->", color=MUTED))
for txt, y in excl:
    ax.add_patch(FancyBboxPatch((0.585, y - 0.075), 0.40, 0.15, boxstyle="round,pad=0.01", fc="#f7f7f7", ec="#999999"))
    ax.text(0.79, y, txt, ha="center", va="center", fontsize=7.8, color=INK)
    ax.annotate("", xy=(0.58, y), xytext=(0.29, y), arrowprops=dict(arrowstyle="->", color=MUTED))
save(fig, "F01_flow")
print(t1.head(12).to_string(index=False)); print(comp.to_string(index=False))
