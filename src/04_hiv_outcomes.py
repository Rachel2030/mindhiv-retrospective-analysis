"""04 - Depressive/anxiety symptoms and HIV treatment outcomes.

Outcomes
  (a) suboptimal adherence (latest recorded adherence 'Inadequate' or 'Poor')
  (b) viral non-suppression, latest viral load >= 1000 copies/mL (secondary: >= 200)
  (c) prospective: first viral load / adherence assessment within 12 months AFTER the most recent screen
Outputs: T07_outcomes_by_mh.csv, T08_outcomes_aOR.csv, T09_adherence_vs_vl.csv
         F09_outcomes_by_mh, F10_forest_outcomes, F11_adherence_vl_gradient
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from utils import CLEAN, TAB, PAL, INK, MUTED, save, wilson, fmt_pct, fmt_p, chi2_p, logit_cluster

d = pd.read_pickle(CLEAN)
s = d[d.mh_screened == 1].copy()

EXPOSURES = [("dep_any", "Depressive symptoms (PHQ-9 ≥5)"), ("dep_mod", "Moderate–severe depressive (PHQ-9 ≥10)"),
             ("anx_any", "Anxiety symptoms (GAD-7 ≥5)"), ("anx_mod", "Moderate–severe anxiety (GAD-7 ≥10)"),
             ("cmd_any", "Depressive or anxiety symptoms")]
OUTCOMES = [("adh_subopt", "Suboptimal adherence (latest)"), ("vl_unsupp", "Viral load ≥1000 (latest)"),
            ("vl_detect", "Viral load ≥200 (latest)"), ("adh_after_subopt", "Suboptimal adherence ≤12 mo after screen"),
            ("vl_after_unsupp", "Viral load ≥1000 ≤12 mo after screen"),
            ("vl_after_detect", "Viral load ≥200 ≤12 mo after screen")]
COVARS = ["sex", "age_group", "marital", "art_duration", "regimen_line", "alcohol", "smoking", "drug_use"]
REF = {"sex": "Female", "age_group": "35-49", "marital": "Married", "art_duration": "10+ y",
       "regimen_line": "First line", "alcohol": "Never", "smoking": "Never", "drug_use": "No"}

# ---------------------------------------------------------------- crude proportions
rows = []
for e, el in EXPOSURES:
    for o, ol in OUTCOMES:
        g = s[s[e].notna() & s[o].notna()]
        for lev, lab in [(1, "Yes"), (0, "No")]:
            h = g[g[e] == lev]
            rows.append((el, ol, lab, len(h), int(h[o].sum()), fmt_pct(h[o].sum(), len(h))))
        rows[-1] += (fmt_p(chi2_p(pd.crosstab(g[e], g[o]))),)
        rows[-2] += ("",)
crude = pd.DataFrame(rows, columns=["Exposure", "Outcome", "Exposed", "n", "events", "% (95% CI)", "p (chi-square)"])
crude.to_csv(TAB / "T07_outcomes_by_mh.csv", index=False)

# ---------------------------------------------------------------- crude and adjusted ORs
res = []
for e, el in EXPOSURES:
    for o, ol in OUTCOMES:
        g = s[s[e].notna() & s[o].notna()].copy()
        if g[o].sum() < 20:
            continue
        c = logit_cluster(g, o, [e], ref={e: 0.0})
        a = logit_cluster(g, o, [e] + COVARS, ref={e: 0.0, **REF})
        cr = c[c.term.str.startswith(e)].iloc[0]
        ad = a[a.term.str.startswith(e)].iloc[0]
        res.append(dict(exposure=el, outcome=ol, n=a.attrs["n"], events=a.attrs["events"], clusters=a.attrs["clusters"],
                        cOR=cr.OR, c_lo=cr.lo, c_hi=cr.hi, c_p=cr.p, aOR=ad.OR, a_lo=ad.lo, a_hi=ad.hi, a_p=ad.p))
res = pd.DataFrame(res)
res["Crude OR (95% CI)"] = [f"{a:.2f} ({b:.2f}–{c:.2f})" for a, b, c in zip(res.cOR, res.c_lo, res.c_hi)]
res["Adjusted OR (95% CI)"] = [f"{a:.2f} ({b:.2f}–{c:.2f})" for a, b, c in zip(res.aOR, res.a_lo, res.a_hi)]
res["p (adjusted)"] = res.a_p.map(fmt_p)
res.to_csv(TAB / "T08_outcomes_aOR.csv", index=False)

# ---------------------------------------------------------------- sensitivity: active patients only, and screened with both tools
sens = []
for label, sub in [("Active on ART only", s[s.art_status_c == "Active"]), ("Adults ≥18 y only", s[s.age >= 18]),
                   ("Excluding patients on ART <1 year", s[s.art_duration != "<1 y"])]:
    for e, el in EXPOSURES[:1] + EXPOSURES[2:3]:
        for o, ol in OUTCOMES[:2] + OUTCOMES[4:5]:
            g = sub[sub[e].notna() & sub[o].notna()]
            a = logit_cluster(g, o, [e] + COVARS, ref={e: 0.0, **REF})
            ad = a[a.term.str.startswith(e)].iloc[0]
            sens.append((label, el, ol, a.attrs["n"], a.attrs["events"], f"{ad.OR:.2f} ({ad.lo:.2f}–{ad.hi:.2f})", fmt_p(ad.p)))
pd.DataFrame(sens, columns=["Analysis", "Exposure", "Outcome", "n", "events", "Adjusted OR (95% CI)", "p"]).to_csv(
    TAB / "T_S3_sensitivity.csv", index=False)

# ---------------------------------------------------------------- figure: outcome prevalence by symptom status
fig, axes = plt.subplots(1, 3, figsize=(12, 3.9), sharey=False)
panels = [("adh_subopt", "Suboptimal adherence\n(latest record)"), ("vl_unsupp", "Viral load ≥1000 copies/mL\n(latest result)"),
          ("vl_after_unsupp", "Viral load ≥1000 copies/mL\n(first test ≤12 months after screen)")]
groups = [("dep_any", "Depressive\nsymptoms"), ("anx_any", "Anxiety\nsymptoms")]
for ax, (o, ttl) in zip(axes, panels):
    xs, labs = [], []
    for j, (e, el) in enumerate(groups):
        g = s[s[e].notna() & s[o].notna()]
        for k, (lev, col) in enumerate([(0, "#9fb8cf"), (1, PAL[5])]):
            h = g[g[e] == lev]
            p, lo, hi = wilson(h[o].sum(), len(h))
            x = j * 2.6 + k
            ax.bar(x, p, color=col, width=0.85, label=("Screen negative" if lev == 0 else "Screen positive") if j == 0 else None)
            ax.errorbar(x, p, yerr=[[p - lo], [hi - p]], fmt="none", ecolor=INK, capsize=3, lw=1)
            ax.text(x, hi + 0.25, f"{p:.1f}%", ha="center", fontsize=8.5)
        xs.append(j * 2.6 + 0.5); labs.append(el)
    ax.set_xticks(xs); ax.set_xticklabels(labs); ax.set_title(ttl, loc="left"); ax.grid(axis="x", visible=False)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
axes[0].set_ylabel("% of patients (95% CI)")
fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=2, fontsize=9, bbox_to_anchor=(0.5, 1.06))
fig.tight_layout()
save(fig, "F09_outcomes_by_mh")

# ---------------------------------------------------------------- forest plot of adjusted ORs
show = res[res.exposure.isin(["Depressive symptoms (PHQ-9 ≥5)", "Anxiety symptoms (GAD-7 ≥5)",
                              "Moderate–severe depressive (PHQ-9 ≥10)"])
           & res.outcome.isin([OUTCOMES[i][1] for i in (0, 1, 3, 4)])].copy()
show = show.iloc[::-1].reset_index(drop=True)
fig, ax = plt.subplots(figsize=(8.8, 5.6))
cmap = {"Depressive symptoms (PHQ-9 ≥5)": PAL[0], "Moderate–severe depressive (PHQ-9 ≥10)": PAL[4],
        "Anxiety symptoms (GAD-7 ≥5)": PAL[1]}
for i, r in show.iterrows():
    ax.errorbar(r.aOR, i, xerr=[[r.aOR - r.a_lo], [r.a_hi - r.aOR]], fmt="s", ms=5, color=cmap[r.exposure], lw=1.4)
    ax.text(30, i, f"{r.aOR:.2f} ({r.a_lo:.2f}–{r.a_hi:.2f})", va="center", fontsize=8)
ax.axvline(1, color=MUTED, ls="--", lw=1)
ax.set_xscale("log"); ax.xaxis.set_minor_formatter(plt.NullFormatter()); ax.set_xlim(0.5, 60); ax.set_xticks([0.5, 1, 2, 4, 8, 16]); ax.set_xticklabels(["0.5", "1", "2", "4", "8", "16"])
ax.set_yticks(range(len(show))); ax.set_yticklabels([f"{o}  ·  n={n:,}" for o, n in zip(show.outcome, show.n)], fontsize=8)
for k, c in cmap.items():
    ax.plot([], [], "s", color=c, label=k)
ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.1), ncol=3, fontsize=8)
ax.set_xlabel("Adjusted odds ratio (95% CI, log scale)")
ax.set_title("Screen-positive status and HIV treatment outcomes (adjusted, facility-clustered SEs)", loc="left")
ax.grid(axis="y", visible=False)
save(fig, "F10_forest_outcomes")

# ---------------------------------------------------------------- adherence vs viral suppression (whole cohort)
cats = ["Good", "Inadequate", "Poor"]
g = d[d.adh_cat.isin(cats) & d.vl_unsupp.notna()]
t = g.groupby("adh_cat").vl_unsupp.agg(["sum", "size"]).reindex(cats)
p, lo, hi = wilson(t["sum"], t["size"])
t9 = pd.DataFrame({"Adherence": cats, "n with VL": t["size"].values, "VL ≥1000, n": t["sum"].astype(int).values,
                   "VL ≥1000, % (95% CI)": [f"{a:.1f} ({b:.1f}–{c:.1f})" for a, b, c in zip(p, lo, hi)],
                   "Suppressed <1000, %": [f"{100 - a:.1f}" for a in p]})
t9["p (chi-square)"] = [fmt_p(chi2_p(pd.crosstab(g.adh_cat, g.vl_unsupp))), "", ""]
t9.to_csv(TAB / "T09_adherence_vs_vl.csv", index=False)
fig, ax = plt.subplots(figsize=(6, 3.6))
ax.bar(cats, 100 - p, color=[PAL[2], PAL[1], PAL[5]], width=0.6)
ax.errorbar(cats, 100 - p, yerr=[hi - p, p - lo], fmt="none", ecolor=INK, capsize=3, lw=1)
for i in range(3):
    ax.text(i, 8, f"{100 - p[i]:.1f}%\n(n={int(t['size'].iloc[i]):,})", ha="center", fontsize=9, color="white", fontweight="bold")
ax.set_ylim(0, 105); ax.set_ylabel("Virally suppressed (<1000 copies/mL), %")
ax.set_title("Viral suppression by latest recorded adherence", loc="left"); ax.grid(axis="x", visible=False)
save(fig, "F11_adherence_vl_gradient")

print(res[["exposure", "outcome", "n", "events", "Crude OR (95% CI)", "Adjusted OR (95% CI)", "p (adjusted)"]].to_string())
print(t9.to_string()); print(pd.read_csv(TAB / "T_S3_sensitivity.csv").to_string())
