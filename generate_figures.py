import os
import pickle
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import lightgbm as lgb
from sklearn.metrics import roc_curve, precision_recall_curve, roc_auc_score, average_precision_score
from epirepair.features import featurize_dataframe
from epirepair.benchmarks import run_benchmark_validation, baseline_sequence_only_score
from epirepair.offtarget import run_offtarget_benchmark

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
})

# 1. Run Primary T-Cell Frameshift Repair Validation & Save Model
df_leenay = pd.read_csv("data/raw/leenay_primary_tcell_frameshift.csv")
df_leenay["high_efficiency_label"] = (df_leenay["Y"] >= 0.75).astype(int)
res_repair = run_benchmark_validation(df_leenay, target_col="high_efficiency_label")

X_rep = featurize_dataframe(df_leenay)
y_rep = df_leenay["high_efficiency_label"].values.astype(int)
rep_model = lgb.LGBMClassifier(
    objective="binary", learning_rate=0.03, num_leaves=31, max_depth=6,
    feature_fraction=0.75, bagging_fraction=0.8, bagging_freq=1,
    min_child_samples=15, n_estimators=220, verbose=-1, random_state=42
)
rep_model.fit(X_rep, y_rep)
os.makedirs("models", exist_ok=True)
with open("models/epirepair_repair_lgbm.pkl", "wb") as f:
    pickle.dump({"model": rep_model, "feature_cols": list(X_rep.columns)}, f)

# 2. Run Leave-One-sgRNA-Out Off-Target Cleavage Validation & Save Model
df_ot = pd.read_csv("data/raw/kleinstiver_guideseq.csv")
res_ot = run_offtarget_benchmark(df_ot, save_model=True)

print("=== FINAL BENCHMARK SUMMARY ===")
print(f"1. Primary T-Cell Frameshift AUROC : {res_repair['EpiRepair_AUROC']} vs Baseline {res_repair['Baseline_AUROC']} (Gain: +{res_repair['AUROC_Gain']}, DeLong p={res_repair['DeLong_p_value']:.2e})")
print(f"2. Off-Target Leave-One-Out AUROC  : {res_ot['EpiRepair_OffTarget_AUROC']} vs Official CFD {res_ot['Official_CFD_AUROC']} (Gain: +{res_ot['AUROC_Improvement_over_CFD']})")
print(f"3. Off-Target Leave-One-Out AUPRC  : {res_ot['EpiRepair_AUPRC']} vs Official CFD {res_ot['Official_CFD_AUPRC']}")

# 3. Generate 4-Panel 300-DPI Publication Figure
fig, axes = plt.subplots(2, 2, figsize=(12, 9.5), dpi=300)

# Panel A: Frameshift ROC
ax = axes[0, 0]
fpr_e, tpr_e, _ = roc_curve(y_rep, res_repair["OOF_Predictions"])
fpr_b, tpr_b, _ = roc_curve(y_rep, baseline_sequence_only_score(df_leenay))
ax.plot(fpr_e, tpr_e, color="#1f77b4", lw=2.3, label=f"EpiRepair-CRISPR (AUROC = {res_repair['EpiRepair_AUROC']:.3f})")
ax.plot(fpr_b, tpr_b, color="#7f7f7f", lw=1.8, ls="--", label=f"Sequence Heuristic (AUROC = {res_repair['Baseline_AUROC']:.3f})")
ax.plot([0, 1], [0, 1], color="#cccccc", lw=1, ls=":")
ax.set_title("A. Primary T-Cell Frameshift Repair (n = 1,521)")
ax.set_xlabel("False Positive Rate")
ax.set_ylabel("True Positive Rate")
ax.legend(loc="lower right", frameon=False)

# Panel B: Off-Target ROC
ax = axes[0, 1]
fpr_ot, tpr_ot, _ = roc_curve(res_ot["y_true"], res_ot["oof_preds"])
fpr_cfd, tpr_cfd, _ = roc_curve(res_ot["y_true"], res_ot["cfd_scores"])
ax.plot(fpr_ot, tpr_ot, color="#d62728", lw=2.3, label=f"EpiRepair-CRISPR (AUROC = {res_ot['EpiRepair_OffTarget_AUROC']:.4f})")
ax.plot(fpr_cfd, tpr_cfd, color="#2ca02c", lw=1.8, ls="--", label=f"Official CFD Score (AUROC = {res_ot['Official_CFD_AUROC']:.4f})")
ax.plot([0, 1], [0, 1], color="#cccccc", lw=1, ls=":")
ax.set_title("B. GUIDE-seq Off-Target Cleavage (n = 95,829, LOGO-CV)")
ax.set_xlabel("False Positive Rate")
ax.set_ylabel("True Positive Rate")
ax.legend(loc="lower right", frameon=False)

# Panel C: Off-Target Precision-Recall
ax = axes[1, 0]
prec_ot, rec_ot, _ = precision_recall_curve(res_ot["y_true"], res_ot["oof_preds"])
prec_cfd, rec_cfd, _ = precision_recall_curve(res_ot["y_true"], res_ot["cfd_scores"])
ax.plot(rec_ot, prec_ot, color="#d62728", lw=2.3, label=f"EpiRepair-CRISPR (AUPRC = {res_ot['EpiRepair_AUPRC']:.4f})")
ax.plot(rec_cfd, prec_cfd, color="#2ca02c", lw=1.8, ls="--", label=f"Official CFD Score (AUPRC = {res_ot['Official_CFD_AUPRC']:.4f})")
ax.set_title("C. Off-Target Precision-Recall (Rare Cleavage Sites)")
ax.set_xlabel("Recall (Sensitivity)")
ax.set_ylabel("Precision (PPV)")
ax.legend(loc="upper right", frameon=False)

# Panel D: Top MMEJ & Thermodynamic Predictors
ax = axes[1, 1]
top_df = res_repair["Top_Features"].head(10).iloc[::-1]
colors = ["#1f77b4" if ("mmej" in f or "tm_" in f or "gc" in f or "cut" in f) else "#9467bd" for f in top_df["feature"]]
ax.barh(top_df["feature"], top_df["importance"], color=colors)
ax.set_title("D. Top Biophysical & Microhomology Predictors")
ax.set_xlabel("Mean Split Importance (5-Fold CV)")

plt.tight_layout(pad=2.0)
os.makedirs("figures", exist_ok=True)
plt.savefig("figures/Fig1_EpiRepair_Validation.png", dpi=300)
print("Saved 300-DPI publication figure to figures/Fig1_EpiRepair_Validation.png")