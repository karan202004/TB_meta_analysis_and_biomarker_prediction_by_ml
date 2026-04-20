import joblib
import pandas as pd
import numpy as np
import os

model_path = r"C:\Users\karan\OneDrive\Documents\tb_meta_analysis\QC\ML_model\tb_model.pkl"
feature_path = r"C:\Users\karan\OneDrive\Documents\tb_meta_analysis\QC\ML_model\feature_list.pkl"
norm_path = r"C:\Users\karan\OneDrive\Documents\tb_meta_analysis\QC\ML_model\normalization_stats.pkl"


model = joblib.load(model_path)
features = joblib.load(feature_path)
norm_stats = joblib.load(norm_path)

train_min = norm_stats["train_min"]   # 0.0
train_max = norm_stats["train_max"]   # 18.8953
tolerance = 0.1 * (train_max - train_min)

print("\nPaste gene expression data in the format:")
print("GENE:value, GENE:value, ...")
print("Example: STAT1:6.8, TAP1:7.2, GBP1:5.9\n")

raw_text = input("Paste here and press ENTER:\n")

patient_data = {}

try:
    for pair in raw_text.split(","):
        gene, value = pair.strip().split(":")
        patient_data[gene.strip()] = float(value.strip())
except Exception:
    print("\n Invalid format. Use GENE:value separated by commas.")
    exit()

#normalization check
values = np.array(list(patient_data.values()), dtype=float)
values = values[np.isfinite(values)]

if len(values) == 0:
    print(" No valid numeric values found.")
    exit()

if np.any(values < train_min):
    print("\n Invalid input detected.")
    print("Negative expression values found.")
    print("Please normalize using shift + log2 + quantile normalization (limma).\n")
    exit()

if values.max() > train_max + tolerance:
    print("\nScale mismatch detected.")
    print(f"Input max     : {values.max():.2f}")
    print(f"Training max : {train_max:.2f}")
    print("Please normalize using the same limma pipeline.\n")
    exit()

print(f"\n✔ {len(patient_data)} genes validated successfully.")


#prediction
input_row = [patient_data.get(g, 0.0) for g in features]
input_df = pd.DataFrame([input_row], columns=features)

pred = model.predict(input_df)[0]
prob = model.predict_proba(input_df)[0][pred] * 100

importances = model.feature_importances_
top_idx = np.argsort(importances)[-5:][::-1]
top_genes = [features[i] for i in top_idx]

#output prediction
print("\n")
print("        TB DIAGNOSTIC REPORT")
print()

if pred == 1:
    print("Result     : TB Positive")
else:
    print("Result     : Control (Healthy)")

print(f"Confidence : {prob:.2f}%")
print(f"Key Genes  : {', '.join(top_genes)}")
