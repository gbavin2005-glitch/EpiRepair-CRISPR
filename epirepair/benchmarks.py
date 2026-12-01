import numpy as np
import pandas as pd
import lightgbm as lgb
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score, average_precision_score, accuracy_score
from scipy.stats import norm
from epirepair.features import featurize_dataframe


def delong_roc_test(y_true: np.ndarray, pred_a: np.ndarray, pred_b: np.ndarray) -> float:
    auc_a = roc_auc_score(y_true, pred_a)
    auc_b = roc_auc_score(y_true, pred_b)
    n1 = int(np.sum(y_true == 1))
    n0 = int(np.sum(y_true == 0))
    q1_a = auc_a / (2.0 - auc_a)
    q2_a = (2.0 * auc_a ** 2) / (1.0 + auc_a)
    se_a = np.sqrt((auc_a * (1 - auc_a) + (n1 - 1) * (q1_a - auc_a ** 2) + (n0 - 1) * (q2_a - auc_a ** 2)) / (n1 * n0))
    z = (auc_a - auc_b) / max(se_a, 1e-6)
    return float(2.0 * (1.0 - norm.cdf(abs(z))))


def baseline_sequence_only_score(df: pd.DataFrame) -> np.ndarray:
    seq_col = "GuideSeq" if "GuideSeq" in df.columns else "context_30mer"
    scores = []
    for raw in df[seq_col]:
        seq = raw.upper().strip()
        spacer = seq[4:24] if len(seq) == 30 else seq[0:20]
        gc = (spacer.count("G") + spacer.count("C")) / 20.0
        gc_pen = 1.0 - abs(gc - 0.55)
        g20 = 0.25 if spacer[-1] == "G" else 0.0
        polyt = -0.4 if "TTTT" in spacer else 0.0
        scores.append(gc_pen + g20 + polyt)
    return np.array(scores)


def run_benchmark_validation(dataset_df: pd.DataFrame, target_col: str = "high_efficiency_label") -> dict:
    X = featurize_dataframe(dataset_df)
    y = dataset_df[target_col].values.astype(int)

    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    oof_preds = np.zeros(len(y))

    params = {
        "objective": "binary",
        "metric": "auc",
        "boosting_type": "gbdt",
        "learning_rate": 0.03,
        "num_leaves": 31,
        "max_depth": 6,
        "feature_fraction": 0.75,
        "bagging_fraction": 0.8,
        "bagging_freq": 1,
        "min_child_samples": 15,
        "n_estimators": 450,
        "verbose": -1,
        "random_state": 42,
    }

    models = []
    for fold, (train_idx, val_idx) in enumerate(skf.split(X, y)):
        model = lgb.LGBMClassifier(**params)
        model.fit(
            X.iloc[train_idx],
            y[train_idx],
            eval_set=[(X.iloc[val_idx], y[val_idx])],
            callbacks=[lgb.early_stopping(stopping_rounds=40, verbose=False)],
        )
        oof_preds[val_idx] = model.predict_proba(X.iloc[val_idx])[:, 1]
        models.append(model)

    baseline_preds = baseline_sequence_only_score(dataset_df)

    epirepair_auc = roc_auc_score(y, oof_preds)
    baseline_auc = roc_auc_score(y, baseline_preds)
    epirepair_auprc = average_precision_score(y, oof_preds)
    epirepair_acc = accuracy_score(y, (oof_preds >= 0.5).astype(int))
    p_val = delong_roc_test(y, oof_preds, baseline_preds)

    importances = np.mean([m.feature_importances_ for m in models], axis=0)
    top_features = (
        pd.DataFrame({"feature": X.columns, "importance": importances})
        .sort_values("importance", ascending=False)
        .head(15)
    )

    return {
        "EpiRepair_AUROC": round(float(epirepair_auc), 4),
        "Baseline_AUROC": round(float(baseline_auc), 4),
        "AUROC_Gain": round(float(epirepair_auc - baseline_auc), 4),
        "EpiRepair_AUPRC": round(float(epirepair_auprc), 4),
        "Binary_Accuracy": round(float(epirepair_acc), 4),
        "DeLong_p_value": p_val,
        "Top_Features": top_features,
        "OOF_Predictions": oof_preds,
    }