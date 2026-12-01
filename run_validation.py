import pandas as pd
from epirepair.benchmarks import run_benchmark_validation

df = pd.read_csv("data/raw/leenay_primary_tcell_frameshift.csv")
df["high_efficiency_label"] = (df["Y"] >= 0.75).astype(int)

results = run_benchmark_validation(df, target_col="high_efficiency_label")
for k, v in results.items():
    if k not in {"Top_Features", "OOF_Predictions"}:
        print(f"{k}: {v}")
print("\nTop Predictive Features:\n", results["Top_Features"])