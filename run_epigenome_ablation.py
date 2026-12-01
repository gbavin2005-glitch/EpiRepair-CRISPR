import glob
import numpy as np
import pandas as pd
import lightgbm as lgb
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score, average_precision_score
from epirepair.features import extract_guide_features
from epirepair.benchmarks import delong_roc_test

# Load all locus-matched experimental DeepCRISPR cell-line datasets (HCT116, HeLa, HL60, HEK293T)
files = sorted(glob.glob("data/raw/deepcrispr_full/paper_data/ontar/*.episgt"))
dfs = []
for f in files:
    df_tmp = pd.read_csv(f, sep="\t", header=None)
    df_tmp["cell_line"] = f.split("\\")[-1].split("/")[-1].replace(".episgt", "")
    dfs.append(df_tmp)

df_all = pd.concat(dfs, ignore_index=True)
# Columns: 0=chrom, 1=start, 2=end, 3=strand, 4=sgRNA_23mer, 5=CTCF, 6=DNase, 7=RRBS_CpG, 8=H3K4me3, 9=label
print(f"Loaded {len(df_all)} locus-matched experimental guides across {df_all['cell_line'].nunique()} human cell lines.")

seq_rows = []
full_rows = []
labels = df_all[9].values.astype(int)

for _, r in df_all.iterrows():
    seq = str(r[4]).upper().strip()[:23]
    ctcf_track = str(r[5]).count("A") / 23.0
    dnase_track = str(r[6]).count("A") / 23.0
    rrbs_methyl = str(r[7]).count("A") / 23.0
    h3k4me3_track = str(r[8]).count("A") / 23.0
    atac_proxy = 0.65 * dnase_track + 0.35 * h3k4me3_track

    # Baseline: neutral/blind chromatin values (sequence + MMEJ + thermodynamics only)
    f_seq = extract_guide_features(seq, atac_signal=0.5, dnase_signal=0.5, cpg_methylation=0.5)
    seq_rows.append(f_seq)

    # Full Epigenome-Aware: real locus-matched ENCODE tracks
    f_epi = extract_guide_features(seq, atac_signal=atac_proxy, dnase_signal=dnase_track, cpg_methylation=rrbs_methyl)
    f_epi["ctcf_occupancy"] = ctcf_track
    f_epi["h3k4me3_active_promoter"] = h3k4me3_track
    f_epi["seed_dnase_openness"] = str(r[6])[12:20].count("A") / 8.0
    full_rows.append(f_epi)

X_seq = pd.DataFrame(seq_rows)
X_epi = pd.DataFrame(full_rows)

skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
oof_seq = np.zeros(len(labels))
oof_epi = np.zeros(len(labels))

params = {
    "objective": "binary",
    "learning_rate": 0.03,
    "num_leaves": 31,
    "max_depth": 6,
    "feature_fraction": 0.75,
    "bagging_fraction": 0.8,
    "bagging_freq": 1,
    "min_child_samples": 20,
    "n_estimators": 240,
    "verbose": -1,
    "random_state": 42,
}

for tr, va in skf.split(X_epi, labels):
    m1 = lgb.LGBMClassifier(**params)
    m1.fit(X_seq.iloc[tr], labels[tr])
    oof_seq[va] = m1.predict_proba(X_seq.iloc[va])[:, 1]

    m2 = lgb.LGBMClassifier(**params)
    m2.fit(X_epi.iloc[tr], labels[tr])
    oof_epi[va] = m2.predict_proba(X_epi.iloc[va])[:, 1]

auc_seq = roc_auc_score(labels, oof_seq)
auc_epi = roc_auc_score(labels, oof_epi)
auprc_seq = average_precision_score(labels, oof_seq)
auprc_epi = average_precision_score(labels, oof_epi)
p_val = delong_roc_test(labels, oof_epi, oof_seq)

print("\n=== EMPIRICAL LOCUS-MATCHED EPIGENOMIC ABLATION STUDY ===")
print(f"Total Guides Evaluated (HCT116, HeLa, HL60, HEK293T): {len(labels)}")
print(f"Sequence + MMEJ Only AUROC          : {auc_seq:.4f} (AUPRC: {auprc_seq:.4f})")
print(f"Sequence + MMEJ + Epigenomics AUROC : {auc_epi:.4f} (AUPRC: {auprc_epi:.4f})")
print(f"Epigenomic AUROC Gain               : +{auc_epi - auc_seq:.4f}")
print(f"Paired DeLong Test p-value          : {p_val:.4e}")