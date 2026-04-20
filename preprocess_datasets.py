import pandas as pd
import os

geo_id = "GSE42834"

#load metadata file
meta_file = fr"C:\Users\karan\PycharmProjects\TB_MetaAnalysis_Project\metadata\{geo_id}_metadata.csv"
metadata = pd.read_csv(meta_file)

print(f"\nLoaded metadata for {geo_id} with shape {metadata.shape}")

#find the column with tb and control
disease_col = None
for col in metadata.columns:
    unique_vals = metadata[col].dropna().astype(str).str.lower()
    if any(lbl in unique_vals.values for lbl in [
        "tb", "ptb", "active tb", "tuberculosis patients", "tuberculosis",
        "control", "control (bcg+)", "control (bcg-)",
        "healthy", "hc", "healthy non-infected donors","healthy donor","healthy control"
    ]):
        disease_col = col
        break

if disease_col is None:
    raise ValueError(f"No TB vs Control column detected in {geo_id}!")

print(f"Detected disease column: {disease_col}")
print("Unique values found:", metadata[disease_col].dropna().unique())

#lable change
label_map = {
    # TB labels
    "tb": "TB", "ptb": "TB", "active tb": "TB", "tuberculosis patients": "TB", "tuberculosis": "TB",
    # Control labels
    "control": "Control", "control (bcg+)": "Control", "control (bcg-)": "Control",
    "healthy": "Control", "hc": "Control", "healthy non-infected donors": "Control",
    "healthy donor": "Control", "healthy control": "Control"
}

#fill missing values with "unknown"
metadata[disease_col] = metadata[disease_col].fillna("unknown").astype(str)

#standardize case and spacing
metadata[disease_col] = metadata[disease_col].str.strip().str.lower()

#keep only TB and Control
metadata_filtered = metadata[metadata[disease_col].isin(label_map.keys())].copy()

metadata_filtered[disease_col] = metadata_filtered[disease_col].map(label_map)

dropped = metadata.shape[0] - metadata_filtered.shape[0]
print(f"\nsamples skipped (missing or not TB/Control): {dropped}")
print("final group counts:\n", metadata_filtered[disease_col].value_counts())

#align with the expression matrix
expr_file = fr"C:\Users\karan\PycharmProjects\TB_MetaAnalysis_Project\processed_data\{geo_id}_expression.csv"
expr = pd.read_csv(expr_file, index_col=0)

#keep only common samples
common_samples = [s for s in metadata_filtered['geo_accession'].tolist() if s in expr.columns]
expr_filtered = expr[common_samples]

print("\nfiltered expression shape:", expr_filtered.shape)

#save
out_meta = fr"..\metadata\{geo_id}_metadata_filtered.csv"
out_expr = fr"..\processed_data\{geo_id}_expression_filtered.csv"

os.makedirs(os.path.dirname(out_meta), exist_ok=True)
os.makedirs(os.path.dirname(out_expr), exist_ok=True)

metadata_filtered.to_csv(out_meta, index=False)
expr_filtered.to_csv(out_expr)

print(f"\nfiltered metadata saved → {out_meta}")
print(f"filtered expression saved → {out_expr}")
