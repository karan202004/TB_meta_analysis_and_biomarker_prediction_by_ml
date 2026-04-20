import pandas as pd
import numpy as np
import joblib
import os

merged_exp_path = r"C:\Users\karan\OneDrive\Documents\tb_meta_analysis\QC\merged_expression.csv"
output_file = r"C:\Users\karan\OneDrive\Documents\tb_meta_analysis\QC\ML_model"

print("Loading merged_expression.csv ...")

#loading the files
df = pd.read_csv(merged_exp_path, index_col=0)

values = df.values.astype(float)
values = values[np.isfinite(values)]

train_min = float(values.min())
train_max = float(values.max())

norm_stats = {
    "train_min": train_min,
    "train_max": train_max}

os.makedirs(output_file, exist_ok=True)
joblib.dump(norm_stats, os.path.join(output_file, "normalization_stats.pkl"))

print(f"Normalization range in train_min = {train_min:.4f}")
print(f"Normalization range in train_max = {train_max:.4f}")
print("Saved to normalization_stats.pkl")

