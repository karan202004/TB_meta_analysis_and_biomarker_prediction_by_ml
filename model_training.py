import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import joblib
import os
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split
from sklearn.metrics import (roc_auc_score, roc_curve, classification_report, confusion_matrix)

data_folder = r"C:\Users\karan\OneDrive\Documents\tb_meta_analysis\QC"
output_file = r"C:\Users\karan\OneDrive\Documents\tb_meta_analysis\QC\ML_model"
os.makedirs(output_file, exist_ok=True)


def train_and_evaluate_tb_model(folder_path):
    merged_expr_path = os.path.join(folder_path, "merged_expression.csv")
    metadata_path = os.path.join(folder_path, "sample_metadata.csv")
    prioritized_genes_path = os.path.join(folder_path, "META_ANALYSIS_TOP_PRIORITIZED_GENES.csv")

    for p in [merged_expr_path, metadata_path, prioritized_genes_path]:
        if not os.path.exists(p):
            print(f" ERROR: Cannot find file at {p}")
            return

    #loading the data
    expr = pd.read_csv(merged_expr_path, index_col=0).T
    meta = pd.read_csv(metadata_path).set_index("SampleID")
    signature_genes = pd.read_csv(prioritized_genes_path)["Gene_Symbol"].tolist()

    #feature selection
    selected_genes = [g for g in signature_genes if g in expr.columns]
    X = expr[selected_genes]
    y = (meta.loc[X.index, "Condition"] == "TB").astype(int)

    print(f"dataset size: {X.shape[0]} samples, {X.shape[1]} genes")

    #train and test split
    X_train, X_test, y_train, y_test = train_test_split(
        X, y, test_size=0.30, stratify=y, random_state=42
    )

    #traing the model
    model = RandomForestClassifier(
        n_estimators=300,
        max_depth=10,
        class_weight="balanced",
        random_state=42
    )
    model.fit(X_train, y_train)

    #model evaluation
    print("\n--- Running Model Evaluation ---")
    y_pred = model.predict(X_test)
    y_prob = model.predict_proba(X_test)[:, 1]

    print(classification_report(y_test, y_pred, target_names=["Control", "TB"]))

    auc_score = roc_auc_score(y_test, y_prob)
    print(f"ROC-AUC Score: {auc_score:.4f}")

    #confussion matrix
    plt.figure(figsize=(5, 4))
    cm = confusion_matrix(y_test, y_pred)
    sns.heatmap(
        cm,
        annot=True,
        fmt='d',
        cmap='Reds',
        xticklabels=['Control', 'TB'],
        yticklabels=['Control', 'TB']
    )
    plt.title("Confusion Matrix")
    plt.ylabel('Actual Label')
    plt.xlabel('Predicted Label')

    cm_path = os.path.join(output_file, "confusion_matrix.png")
    plt.savefig(cm_path, dpi=300, bbox_inches="tight")
    plt.close()

    #roc curve
    fpr, tpr, _ = roc_curve(y_test, y_prob)
    plt.figure(figsize=(5, 4))
    plt.plot(fpr, tpr, label=f'AUC = {auc_score:.2f}', color='darkred')
    plt.plot([0, 1], [0, 1], linestyle='--', color='gray')
    plt.xlabel('False Positive Rate')
    plt.ylabel('True Positive Rate')
    plt.title('ROC Curve')
    plt.legend()

    roc_path = os.path.join(output_file, "roc_curve.png")
    plt.savefig(roc_path, dpi=300, bbox_inches="tight")
    plt.close()

    #save
    model_path = os.path.join(output_file, "tb_model.pkl")
    feature_path = os.path.join(output_file, "feature_list.pkl")

    joblib.dump(model, model_path)
    joblib.dump(selected_genes, feature_path)

    print("\n all files are saved in:")
    print(output_file)
    return model, selected_genes


if __name__ == "__main__":
    train_and_evaluate_tb_model(data_folder)
