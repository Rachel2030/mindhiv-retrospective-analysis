"""Shared settings and helper functions for the MindHIV retrospective analysis."""
from pathlib import Path
import re

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# --------------------------------------------------------------------------- paths
ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "mindhiv_deidentified_1.csv"
CLEAN = ROOT / "data" / "analytic_patient_level.pkl"
CLEAN_CSV = ROOT / "data" / "analytic_patient_level.csv.gz"
TAB = ROOT / "outputs" / "tables"
FIG = ROOT / "outputs" / "figures"
for d in (TAB, FIG):
    d.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------------------------------- settings
EXTRACT_DATE = pd.Timestamp("2026-07-31")   # data extract date (latest record is July 2026)
SEED = 2026
VL_UNSUPPRESSED = 1000                       # WHO 2023: >=1000 copies/mL = unsuppressed
VL_DETECTABLE = 200                          # secondary threshold
FOLLOWUP_DAYS = 365                          # window for outcomes measured after a screen
MIN_CELL = 5                                 # suppress facility-level cells below this size

# --------------------------------------------------------------------------- plotting
# Colour-blind-safe categorical order (Okabe-Ito); assigned in fixed order, never cycled
PAL = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#999999"]
INK, MUTED, GRID = "#222222", "#5f5f5f", "#e6e6e6"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 11, "axes.titleweight": "bold",
    "axes.labelcolor": INK, "axes.edgecolor": "#bbbbbb", "axes.spines.top": False,
    "axes.spines.right": False, "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.8, "axes.axisbelow": True, "figure.dpi": 110,
    "savefig.dpi": 300, "savefig.bbox": "tight", "legend.frameon": False,
})


def save(fig, name):
    fig.savefig(FIG / f"{name}.png", facecolor="white")
    plt.close(fig)


# --------------------------------------------------------------------------- parsing
def to_date(s):
    return pd.to_datetime(s, errors="coerce", format="mixed")


SEQ_RE = re.compile(r"(\d{4}-\d{2}-\d{2})\s*:\s*([^|]*)")


def parse_seq(text):
    """'2024-01-05 : Good | 2025-02-01 : Poor' -> list of (Timestamp, value)."""
    if not isinstance(text, str):
        return []
    out = []
    for d, v in SEQ_RE.findall(text):
        v = v.strip()
        if v:
            out.append((pd.Timestamp(d), v))
    return sorted(out, key=lambda x: x[0])


def vl_value(v):
    """Viral load string -> copies/mL (LDL / below detection -> 0)."""
    if not isinstance(v, str):
        return np.nan if pd.isna(v) else float(v)
    v = v.strip().upper().replace(",", "")
    if v in {"LDL", "TND", "UNDETECTABLE", "<LDL"} or v.startswith("<"):
        return 0.0
    try:
        return float(v)
    except ValueError:
        return np.nan


# --------------------------------------------------------------------------- statistics
def wilson(k, n, z=1.959964):
    """Wilson score 95% CI for a proportion; returns (p, lo, hi) in %."""
    k, n = np.asarray(k, float), np.asarray(n, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        p = k / n
        den = 1 + z ** 2 / n
        c = (p + z ** 2 / (2 * n)) / den
        h = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / den
    return 100 * p, 100 * (c - h), 100 * (c + h)


def fmt_pct(k, n):
    p, lo, hi = wilson(k, n)
    return f"{p:.1f} ({lo:.1f}–{hi:.1f})"


def chi2_p(table):
    t = np.asarray(table)
    t = t[t.sum(axis=1) > 0][:, t.sum(axis=0) > 0]
    if t.shape[0] < 2 or t.shape[1] < 2:
        return np.nan
    return stats.chi2_contingency(t)[1]


def fmt_p(p):
    if pd.isna(p):
        return "–"
    return "<0.001" if p < 0.001 else f"{p:.3f}"


def logit_cluster(df, outcome, terms, cluster="facility_id", ref=None):
    """Logistic regression fitted by Newton-Raphson with cluster-robust (facility) sandwich SEs.

    terms: list of column names; categorical columns are dummy-coded with the reference level in
    `ref` (dict col -> level) or the most frequent level.  Returns a tidy table of odds ratios.
    """
    ref = ref or {}
    d = df[[outcome, cluster] + terms].dropna().copy()
    X_parts, names = [np.ones((len(d), 1))], ["Intercept"]
    for t in terms:
        if d[t].dtype.kind in "biuf" and d[t].nunique() > 2 and t not in ref:
            X_parts.append(d[[t]].to_numpy(float)); names.append(t)
        else:
            col = d[t].astype(str)
            base = str(ref.get(t, col.value_counts().index[0]))
            for lev in sorted(col.unique()):
                if lev == base:
                    continue
                X_parts.append((col == lev).to_numpy(float)[:, None]); names.append(f"{t}={lev}")
    X = np.hstack(X_parts)
    keep = X.std(axis=0) > 0
    keep[0] = True
    X, names = X[:, keep], [n for n, k in zip(names, keep) if k]
    y = d[outcome].to_numpy(float)
    beta = np.zeros(X.shape[1])
    beta[0] = np.log(y.mean() / (1 - y.mean()))
    def loglik(b):
        e = X @ b
        return float(np.sum(y * e - np.logaddexp(0, e)))

    ll = loglik(beta)
    for _ in range(200):
        eta = X @ beta
        mu = 1 / (1 + np.exp(-np.clip(eta, -30, 30)))
        W = mu * (1 - mu)
        H = X.T @ (X * W[:, None]) + 1e-8 * np.eye(X.shape[1])
        step = np.linalg.solve(H, X.T @ (y - mu))
        t = 1.0
        while t > 1e-6:                      # step-halving keeps every iteration an improvement
            new_ll = loglik(beta + t * step)
            if new_ll >= ll - 1e-10:
                break
            t /= 2
        beta = beta + t * step
        if abs(new_ll - ll) < 1e-10 and np.max(np.abs(t * step)) < 1e-7:
            ll = new_ll
            break
        ll = new_ll
    eta = np.clip(X @ beta, -30, 30)
    mu = 1 / (1 + np.exp(-eta))
    W = mu * (1 - mu)
    Hinv = np.linalg.inv(X.T @ (X * W[:, None]))
    U = X * (y - mu)[:, None]
    g = pd.DataFrame(U).groupby(d[cluster].to_numpy()).sum().to_numpy()
    G = len(g)
    meat = g.T @ g * (G / (G - 1)) * ((len(y) - 1) / (len(y) - X.shape[1]))
    V = Hinv @ meat @ Hinv
    se = np.sqrt(np.diag(V))
    z = beta / se
    p = 2 * stats.norm.sf(np.abs(z))
    out = pd.DataFrame({"term": names, "beta": beta, "se": se, "OR": np.exp(beta),
                        "lo": np.exp(beta - 1.959964 * se), "hi": np.exp(beta + 1.959964 * se), "p": p})
    out.attrs.update(n=len(y), events=int(y.sum()), clusters=G)
    return out
