"""06 - Feasibility check of the planned adherence-risk classifier (Phase A).

Shows why a machine-learning tool was not pursued: suboptimal adherence is recorded for ~1% of
patients, so even with class weighting or oversampling, precision and F1 for the minority class stay low.
Gradient boosting uses scikit-learn's HistGradientBoostingClassifier (same model family as XGBoost,
which is not available in this environment).

Outputs: T11_ml_baseline.csv, F14_ml_pr_curves, F15_ml_confusion
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.model_selection import StratifiedKFold
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import (roc_auc_score, average_precision_score, precision_recall_curve, precision_score,
                             recall_score, f1_score, cohen_kappa_score, confusion_matrix)

from utils import CLEAN, TAB, PAL, INK, MUTED, SEED, save

d = pd.read_pickle(CLEAN)
m = d[d.adh_subopt.notna()].copy()
y = m.adh_subopt.astype(int).to_numpy()

num = ["age", "years_on_art", "phq_level", "gad_level", "phq2_score", "n_phq_screens", "n_gad_screens", "hypertension",
       "diabetes"]
cat = ["sex", "marital", "education", "occupation_c", "regimen_line", "dtg_regimen", "art_status_c", "alcohol",
       "smoking", "drug_use", "facility_id"]
X = m[num].copy()
for c in num:
    X[c + "_missing"] = X[c].isna().astype(int)
    X[c] = X[c].fillna(X[c].median() if X[c].notna().any() else 0)
X = pd.concat([X, pd.get_dummies(m[cat].astype(str), drop_first=True, dtype=int)], axis=1).to_numpy(float)
prev = y.mean()

MODELS = {
    "Logistic regression (class-weighted)": lambda: LogisticRegression(max_iter=3000, class_weight="balanced", C=0.5),
    "Gradient boosting (class-weighted)": lambda: HistGradientBoostingClassifier(
        max_iter=300, learning_rate=0.05, max_depth=4, class_weight="balanced", random_state=SEED),
    "Gradient boosting (random oversampling)": lambda: HistGradientBoostingClassifier(
        max_iter=300, learning_rate=0.05, max_depth=4, random_state=SEED),
}

skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)
rows, curves, cms = [], {}, {}
rng = np.random.default_rng(SEED)
for name, make in MODELS.items():
    oof = np.zeros(len(y))
    for tr, te in skf.split(X, y):
        Xtr, ytr = X[tr], y[tr]
        if "oversampling" in name:   # oversample minority class inside the training fold only
            pos = np.where(ytr == 1)[0]
            extra = rng.choice(pos, size=(ytr == 0).sum() - len(pos), replace=True)
            Xtr, ytr = np.vstack([Xtr, Xtr[extra]]), np.concatenate([ytr, ytr[extra]])
        if name.startswith("Logistic"):
            sc = StandardScaler().fit(Xtr)
            model = make().fit(sc.transform(Xtr), ytr)
            oof[te] = model.predict_proba(sc.transform(X[te]))[:, 1]
        else:
            model = make().fit(Xtr, ytr)
            oof[te] = model.predict_proba(X[te])[:, 1]
    pr, rc, th = precision_recall_curve(y, oof)
    curves[name] = (rc, pr)
    f1s = 2 * pr * rc / np.clip(pr + rc, 1e-12, None)
    best = np.nanargmax(f1s[:-1])
    for rule, thr in [("Default threshold (0.5)", 0.5), ("Threshold maximising F1", th[best])]:
        pred = (oof >= thr).astype(int)
        tn, fp, fn, tp = confusion_matrix(y, pred).ravel()
        rows.append(dict(model=name, threshold_rule=rule, threshold=round(float(thr), 3), n=len(y), positives=int(y.sum()),
                         prevalence_pct=round(100 * prev, 2), roc_auc=roc_auc_score(y, oof),
                         pr_auc=average_precision_score(y, oof), precision=precision_score(y, pred, zero_division=0),
                         recall=recall_score(y, pred), specificity=tn / (tn + fp), f1=f1_score(y, pred),
                         kappa=cohen_kappa_score(y, pred), tp=int(tp), fp=int(fp), fn=int(fn), tn=int(tn)))
        if rule.startswith("Default"):
            cms[name] = np.array([[tn, fp], [fn, tp]])

res = pd.DataFrame(rows)
res.round(3).to_csv(TAB / "T11_ml_baseline.csv", index=False)

fig, ax = plt.subplots(figsize=(6.4, 4.4))
for i, (name, (rc, pr)) in enumerate(curves.items()):
    ap = res[(res.model == name)].pr_auc.iloc[0]
    ax.plot(rc, pr, lw=2, color=PAL[i], label=f"{name} (PR-AUC {ap:.2f})")
ax.axhline(prev, color=MUTED, ls="--", lw=1, label=f"No-skill line (prevalence {100 * prev:.1f}%)")
ax.set_xlabel("Recall (sensitivity)"); ax.set_ylabel("Precision (positive predictive value)")
ax.set_ylim(0, 1); ax.set_xlim(0, 1)
ax.set_title("Predicting suboptimal adherence: precision–recall\n(5-fold cross-validation)", loc="left")
ax.legend(fontsize=7.8, loc="upper right")
save(fig, "F14_ml_pr_curves")

name = "Gradient boosting (class-weighted)"
cm = cms[name]
fig, ax = plt.subplots(figsize=(4.6, 3.9))
ax.imshow(cm / cm.sum(axis=1, keepdims=True), cmap="Blues", vmin=0, vmax=1)
for i in range(2):
    for j in range(2):
        v = cm[i, j] / cm[i].sum()
        ax.text(j, i, f"{cm[i, j]:,}\n({100 * v:.1f}%)", ha="center", va="center", fontsize=10,
                color="white" if v > 0.5 else INK)
ax.set_xticks([0, 1]); ax.set_xticklabels(["Predicted good", "Predicted suboptimal"])
ax.set_yticks([0, 1]); ax.set_yticklabels(["Observed good", "Observed suboptimal"]); ax.grid(False)
r = res[(res.model == name) & res.threshold_rule.str.startswith("Default")].iloc[0]
ax.set_title(f"{name}, threshold 0.5\nprecision {r.precision:.2f} · recall {r.recall:.2f} · F1 {r.f1:.2f}", loc="left", fontsize=10)
save(fig, "F15_ml_confusion")
print(res[["model", "threshold_rule", "roc_auc", "pr_auc", "precision", "recall", "specificity", "f1", "kappa"]].round(3).to_string())
