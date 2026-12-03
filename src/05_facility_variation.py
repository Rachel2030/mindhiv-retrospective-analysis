"""05 - Between-facility variation in screening coverage and screen positivity.

Facilities are pseudonymised (F01 = largest).  Facilities with fewer than MIN_CELL screened patients
are excluded from facility-level displays.
Outputs: T10_facility_summary.csv, F12_facility_funnel, F13_facility_coverage
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats

from utils import CLEAN, TAB, PAL, INK, MUTED, MIN_CELL, save

d = pd.read_pickle(CLEAN)
f = d.groupby("facility_id").agg(patients=("mh_screened", "size"), screened=("mh_screened", "sum"),
                                 phq_n=("dep_any", lambda x: x.notna().sum()), dep=("dep_any", "sum"),
                                 gad_n=("anx_any", lambda x: x.notna().sum()), anx=("anx_any", "sum"))
f["coverage_pct"] = 100 * f.screened / f.patients
act = d[d.art_status_c == "Active"].groupby("facility_id").mh_screened.agg(active_patients="size", active_screened="sum")
f = f.join(act)
f["coverage_active_pct"] = 100 * f.active_screened / f.active_patients
f["dep_pct"] = 100 * f.dep / f.phq_n.replace(0, np.nan)
f["anx_pct"] = 100 * f.anx / f.gad_n.replace(0, np.nan)
f.round(2).to_csv(TAB / "T10_facility_summary.csv")

fv = f[f.phq_n >= MIN_CELL]
fa = f[f.active_patients >= 20]
summary = pd.DataFrame({
    "Measure": ["Facilities (any patients)", "Facilities with ≥1 screened patient", f"Facilities with ≥{MIN_CELL} PHQ-9 screens",
                "Screening coverage, median (IQR) %", "Screening coverage, range %",
                "Coverage among active patients, median (IQR) % (facilities with ≥20 active)",
                "Facilities with <80% of active patients screened",
                "Depressive-symptom positivity, median (IQR) %", "Facilities with 0 positive PHQ-9 screens",
                "Facilities above upper 99.8% funnel limit (PHQ-9)", "Facilities below lower 99.8% funnel limit (PHQ-9)"],
    "Value": [len(f), int((f.screened > 0).sum()), len(fv),
              f"{f.coverage_pct.median():.1f} ({f.coverage_pct.quantile(.25):.1f}–{f.coverage_pct.quantile(.75):.1f})",
              f"{f.coverage_pct.min():.1f}–{f.coverage_pct.max():.1f}",
              f"{fa.coverage_active_pct.median():.1f} ({fa.coverage_active_pct.quantile(.25):.1f}–{fa.coverage_active_pct.quantile(.75):.1f})",
              int((fa.coverage_active_pct < 80).sum()),
              f"{fv.dep_pct.median():.1f} ({fv.dep_pct.quantile(.25):.1f}–{fv.dep_pct.quantile(.75):.1f})",
              int((fv.dep == 0).sum()), "", ""]})

# funnel plot (binomial exact-ish limits, normal approximation on proportion)
p0 = fv.dep.sum() / fv.phq_n.sum()
n_grid = np.logspace(np.log10(max(MIN_CELL, fv.phq_n.min())), np.log10(fv.phq_n.max() * 1.1), 200)
lim = {}
for z, nm in [(1.96, "95%"), (3.09, "99.8%")]:
    lim[nm] = (np.clip(p0 - z * np.sqrt(p0 * (1 - p0) / n_grid), 0, 1), p0 + z * np.sqrt(p0 * (1 - p0) / n_grid))
up = p0 + 3.09 * np.sqrt(p0 * (1 - p0) / fv.phq_n)
lo = p0 - 3.09 * np.sqrt(p0 * (1 - p0) / fv.phq_n)
summary.loc[9, "Value"] = int((fv.dep / fv.phq_n > up).sum())
summary.loc[10, "Value"] = int((fv.dep / fv.phq_n < lo).sum())
summary.to_csv(TAB / "T10b_facility_variation_summary.csv", index=False)

fig, ax = plt.subplots(figsize=(7.5, 4.4))
ax.fill_between(n_grid, 100 * lim["99.8%"][0], 100 * lim["99.8%"][1], color="#e8eef5", label="99.8% limits")
ax.fill_between(n_grid, 100 * lim["95%"][0], 100 * lim["95%"][1], color="#cfdcea", label="95% limits")
ax.axhline(100 * p0, color=MUTED, lw=1, ls="--", label=f"Network mean {100 * p0:.1f}%")
outside = (fv.dep / fv.phq_n > up) | (fv.dep / fv.phq_n < lo)
ax.scatter(fv.phq_n[~outside], fv.dep_pct[~outside], s=22, color=PAL[0], edgecolor="white", lw=0.6, zorder=3,
           label="Facility within limits")
ax.scatter(fv.phq_n[outside], fv.dep_pct[outside], s=26, color=PAL[5], edgecolor="white", lw=0.6, zorder=3,
           label="Facility outside 99.8% limits")
ax.set_xscale("log"); ax.set_xlabel("Patients screened with PHQ-9 at facility (log scale)")
ax.set_ylabel("Depressive symptoms (PHQ-9 ≥5), %"); ax.set_ylim(-0.5, min(40, fv.dep_pct.max() + 3))
ax.set_title("Facility-level positivity of depression screening (funnel plot)", loc="left")
ax.legend(fontsize=8, loc="upper right")
save(fig, "F12_facility_funnel")

fig, ax = plt.subplots(figsize=(7.5, 3.8))
fc = fa.sort_values("coverage_active_pct")
ax.bar(range(len(fc)), fc.coverage_active_pct, color=PAL[0], width=0.8)
pa = d.loc[d.art_status_c == "Active", "mh_screened"].mean()
ax.axhline(100 * pa, color=PAL[1], lw=1.5, ls="--", label=f"Network overall {100 * pa:.1f}%")
ax.set_xticks([]); ax.set_xlabel(f"Facilities with ≥20 active patients (n = {len(fc)}), ordered by coverage")
ax.set_ylabel("Active patients ever screened (%)"); ax.set_ylim(0, 105)
ax.set_title("PHQ-9/GAD-7 screening coverage among patients active on ART, by facility", loc="left"); ax.legend(loc="upper left")
ax.grid(axis="x", visible=False)
save(fig, "F13_facility_coverage")
print(summary.to_string(index=False))
