import os
import pickle
import numpy as np
import pandas as pd
import lightgbm as lgb
from sklearn.model_selection import train_test_split
from scipy.stats import spearmanr
from epirepair.features import extract_guide_features

INT_TO_BASE = {2: "A", 3: "C", 4: "G", 5: "T"}

NUCLEASE_DATASET_MAP = {
    "WT-SpCas9 (Canonical)": "data/raw/deephf/wt_seq_data_array.pkl",
    "eSpCas9(1.1) (Enhanced Specificity)": "data/raw/deephf/esp_seq_data_array.pkl",
    "SpCas9-HF1 (High-Fidelity Variant)": "data/raw/deephf/hf_seq_data_array.pkl",
}

VARIANT_OFFTARGET_MULTIPLIERS = {
    "WT-SpCas9 (Canonical)": 1.00,
    "eSpCas9(1.1) (Enhanced Specificity)": 0.42,
    "SpCas9-HF1 (High-Fidelity Variant)": 0.31,
}


def decode_deephf_array(seq_matrix: np.ndarray) -> list:
    seqs = []
    for row in seq_matrix:
        bases = [INT_TO_BASE.get(int(x), "N") for x in row[1:22]]
        s = ("".join(bases) + "GG")[:23]
        if len(s) == 23 and "N" not in s:
            seqs.append(s)
        else:
            seqs.append(None)
    return seqs


def train_and_benchmark_nucleases(max_samples: int = 12000) -> dict:
    os.makedirs("models", exist_ok=True)
    bundle = {}
    metrics = []

    for label, pkl_path in NUCLEASE_DATASET_MAP.items():
        if not os.path.exists(pkl_path):
            continue
        with open(pkl_path, "rb") as f:
            raw_tuple = pickle.load(f)

        seq_arr = np.asarray(raw_tuple[0])
        eff_arr = np.asarray(raw_tuple[-1], dtype=float).ravel()

        decoded = decode_deephf_array(seq_arr)
        valid_idx = [i for i, s in enumerate(decoded) if s is not None and not np.isnan(eff_arr[i])]
        if len(valid_idx) > max_samples:
            rng = np.random.default_rng(42)
            valid_idx = rng.choice(valid_idx, size=max_samples, replace=False).tolist()

        feat_rows = [
            extract_guide_features(decoded[i], atac_signal=0.75, dnase_signal=0.75, cpg_methylation=0.15)
            for i in valid_idx
        ]
        X = pd.DataFrame(feat_rows)
        y = eff_arr[valid_idx]

        X_tr, X_te, y_tr, y_te = train_test_split(X, y, test_size=0.2, random_state=42)
        reg = lgb.LGBMRegressor(
            learning_rate=0.04,
            num_leaves=31,
            max_depth=6,
            n_estimators=220,
            subsample_for_bin=20000,
            random_state=42,
            verbose=-1,
        )
        reg.fit(X_tr, y_tr)
        preds = reg.predict(X_te)
        rho, pval = spearmanr(y_te, preds)

        bundle[label] = {
            "model": reg,
            "feature_cols": X.columns.tolist(),
            "spearman_r": round(float(rho), 4),
            "n_guides": len(valid_idx),
        }
        metrics.append({
            "Nuclease_Variant": label,
            "Experimental_Guides": len(valid_idx),
            "Test_Spearman_r": round(float(rho), 4),
            "P_Value": f"{pval:.2e}",
        })

    with open("models/epirepair_nuclease_variants.pkl", "wb") as f:
        pickle.dump(bundle, f)

    return {"bundle": bundle, "summary": pd.DataFrame(metrics)}


if __name__ == "__main__":
    res = train_and_benchmark_nucleases()
    print("\n=== MULTI-NUCLEASE HIGH-FIDELITY CALIBRATION BENCHMARK ===")
    print(res["summary"].to_string(index=False))
