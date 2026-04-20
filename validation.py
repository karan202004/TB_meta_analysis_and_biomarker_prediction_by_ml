import pandas as pd
import numpy as np
import os
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import seaborn as sns

from sklearn.preprocessing import StandardScaler, LabelEncoder, FunctionTransformer
from sklearn.decomposition import PCA
from sklearn.cross_decomposition import PLSRegression
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.model_selection import RepeatedKFold, GridSearchCV
from sklearn.metrics import roc_auc_score, r2_score, make_scorer

project_folder = "C:/Users/karan/PycharmProjects/TB_MetaAnalysis_Project"
qc_folder = "C:/Users/karan/OneDrive/Documents/tb_meta_analysis/QC"

processed_data = os.path.join(project_folder, "processed_data")
metadata_data = os.path.join(project_folder, "metadata")

input_top_genes = os.path.join(qc_folder, "META_ANALYSIS_TOP_PRIORITIZED_GENES.csv")

OUTPUT_PCA_PLOT = os.path.join(qc_folder, "VALIDATION_PCA_GSE42834.pdf")
OUTPUT_PLSDA_SUMMARY = os.path.join(qc_folder, "VALIDATION_PLSDA_GSE42834.csv")

GEO_ID = "GSE42834"
GPL_ID = "GPL10558"

lable_column = "characteristics_ch1.2.disease state"
case_lable = "TB"
control_lable = "Control"

r_cutoff = 0.707

def ensure_2d_scores(X_input):
    if isinstance(X_input, tuple):
        X_scores = X_input[0]
    else:
        X_scores = X_input


    X_scores = np.squeeze(X_scores)

    if X_scores.ndim == 1:
        X_scores = X_scores.reshape(-1, 1)
    return X_scores

def load_mapping(gpl_id, geo_id):

    mapping_path = os.path.join(project_folder, "raw_data", geo_id, f"{gpl_id}.txt")

    if not os.path.exists(mapping_path):
        raise FileNotFoundError(f"Mapping file not found: {mapping_path}")

    print(f"Loading mapping file: {mapping_path}")

    df = pd.read_csv(mapping_path, sep="\t", comment="#", low_memory=False)

    #find a valid gene symbol column
    possible = ["Gene Symbol", "GENE_SYMBOL", "Symbol", "gene_symbol"]
    gene_col = None
    for col in possible:
        if col in df.columns:
            df = df.rename(columns={col: "Gene Symbol"})
            gene_col = "Gene Symbol"
            break

    if gene_col is None:
        raise ValueError("No Gene Symbol column found in mapping file.")

    if "ID" not in df.columns:
        raise ValueError("Mapping file missing 'ID' column.")

    df = df[["ID", "Gene Symbol"]].dropna()

    print(f"Loaded {len(df)} probe→gene mappings.")
    return df.set_index("ID")["Gene Symbol"].to_dict()

#load the prioritized genes
try:
    top_genes_df = pd.read_csv(input_top_genes)
    top_genes = top_genes_df["Gene_Symbol"].str.strip().tolist()
    print(f"Loaded {len(top_genes)} meta-analysis genes")
except Exception as e:
    print(f"CRITICAL ERROR: Could not load top genes list from {input_top_genes}. Error: {e}")
    exit()

#load the expressiona and metadata
expr_file = os.path.join(processed_data, f"{GEO_ID}_expression_filtered.csv")
meta_file = os.path.join(metadata_data, f"{GEO_ID}_metadata_filtered.csv")

try:
    expr_raw = pd.read_csv(expr_file, index_col=0)
    meta = pd.read_csv(meta_file)
except FileNotFoundError as e:
    print(f"CRITICAL ERROR: Processed data file not found: {e}")
    exit()

#map to probe to genes
try:
    probe_map = load_mapping(GPL_ID, GEO_ID)
except Exception as e:
    print(f"CRITICAL ERROR during mapping file load: {e}")
    exit()

expr_mapped = expr_raw.rename(index=probe_map)
expr_mapped = expr_mapped.groupby(level=0).median()

print(f"Gene-level matrix shape: {expr_mapped.shape}")

X = expr_mapped.T.astype(float)

#log2 transform
if X.max().max() > 16:
    X = np.log2(X + 1)
    print("Log2 applied")
else:
    print("Log2 not needed")

#matching the sample between the expression data and metadata
samples = sorted(set(X.index) & set(meta["geo_accession"]))

X = X.loc[samples]
meta = meta.set_index("geo_accession").loc[samples]

#encode labels (Control=0, Case=1)
y_labels = meta[lable_column].astype(str)
y_enc = LabelEncoder().fit([control_lable, case_lable]).transform(y_labels)

print(f"Samples matched: {len(samples)}")

#perform only to metaanalysis genes
X_sub = X.filter(items=top_genes)
print(f"Overlap genes: {X_sub.shape[1]}")

if X_sub.shape[1] < 2:
    print("CRITICAL ERROR: Fewer than 2 overlapping genes found. Cannot proceed with modeling.")
    exit()

#Z-score normalization
scaler = StandardScaler()
X_scaled = pd.DataFrame(
    scaler.fit_transform(X_sub),
    index=X_sub.index,
    columns=X_sub.columns)
print("Z-score applied")

# PCA
pdf = PdfPages(OUTPUT_PCA_PLOT)

pca = PCA(n_components=2)
X_pca = pca.fit_transform(X_scaled)

df_plot = pd.DataFrame({
    "PC1": X_pca[:, 0],
    "PC2": X_pca[:, 1],
    "Status": y_labels.values
})
plt.figure(figsize=(8, 6))
sns.scatterplot(data=df_plot, x="PC1", y="PC2", hue="Status",
                palette={control_lable: "blue", case_lable: "red"}, s=90)
plt.title(f"PCA – {GEO_ID}")
pdf.savefig(plt.gcf())
plt.close()

print("PCA saved")

def reduce_collinearity(X_df, cutoff, meta_df):

    cor = X_df.corr()
    genes = list(X_df.columns)
    removed = 0

    pvals = meta_df.set_index("Gene_Symbol")["adj.P.Val.REM"]

    i = 0
    while i < len(genes):
        gi = genes[i]
        j = i + 1
        while j < len(genes):
            gj = genes[j]

            if abs(cor.loc[gi, gj]) >= cutoff:
                p_i = pvals.get(gi, 1.0)
                p_j = pvals.get(gj, 1.0)

                # remove higher p-value
                if p_i > p_j:
                    genes.remove(gi)
                    removed += 1
                    i -= 1
                    break
                else:
                    genes.remove(gj)
                    removed += 1
                    j -= 1
            j += 1
        i += 1

    print(f"Collinearity: {len(X_df.columns)} -> {len(genes)} genes ({removed} removed).")
    return X_df[genes]


X_reduced = reduce_collinearity(X_scaled, r_cutoff, top_genes_df)

if X_reduced.shape[1] < 2:
    print("fewer than 2 genes remaining after collinearity reduction. Cannot proceed with PLS-DA.")
    pdf.close()
    exit()

cv = RepeatedKFold(n_splits=7, n_repeats=20, random_state=42)

auc_scorer = make_scorer(roc_auc_score, response_method='predict_proba')

pipeline = Pipeline([
    ("pls", PLSRegression(scale=True)),
    ("ensure_2d", FunctionTransformer(ensure_2d_scores, validate=False)),
    ("logreg", LogisticRegression(solver="liblinear", random_state=42))])

param_grid = {
    "pls__n_components": list(range(1, min(11, X_reduced.shape[1] + 1)))}

print(f"Starting PLS-DA GridSearch with components: {param_grid['pls__n_components']}")

grid = GridSearchCV(
    pipeline,
    param_grid,
    cv=cv,
    scoring=auc_scorer,
    n_jobs=-1,
    error_score="raise"
)

grid.fit(X_reduced, y_enc)

best = grid.best_estimator_
ncomp = grid.best_params_["pls__n_components"]
auc = grid.best_score_
r2 = r2_score(y_enc, best.predict(X_reduced))

print(f"PLS-DA Complete: Components={ncomp}, R2={r2:.4f}, AUC (CV)={auc:.4f}")

#save
df_results = pd.DataFrame([{
    "Dataset": GEO_ID,
    "Samples": X_reduced.shape[0],
    "Genes_Used": X_reduced.shape[1],
    "Components": ncomp,
    "R2": round(r2, 4),
    "AUC": round(auc, 4)
}])

df_results.to_csv(OUTPUT_PLSDA_SUMMARY, index=False)

pdf.close()

print("\nDONE. Files saved:")
print(" PCA  →", OUTPUT_PCA_PLOT)
print(" PLS-DA Summary →", OUTPUT_PLSDA_SUMMARY)