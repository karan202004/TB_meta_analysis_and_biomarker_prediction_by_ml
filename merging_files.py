import pandas as pd
import os

dataset_ids = ["GSE19435", "GSE19439", "GSE19444", "GSE28623", "GSE42825",
    "GSE42826", "GSE42830", "GSE42832", "GSE65517", "GSE83456", "GSE54992"]


load_qc = r"C:\Users\karan\OneDrive\Documents\tb_meta_analysis\QC"

final_expression_file = "merged_expression.csv"
final_metadata_file = "sample_metadata.csv"

def run_data_merger():
    expr_frames = []
    meta_frames = []

    print(f"starting process for {len(dataset_ids)} datasets")

    for ds_id in dataset_ids:
        subfolder_path = os.path.join(load_qc, ds_id)

        expr_filename = f"{ds_id}_COMMON_GENES_matrix.csv"
        meta_filename = f"{ds_id}_group_labels.csv"

        expr_path = os.path.join(subfolder_path, expr_filename)
        meta_path = os.path.join(subfolder_path, meta_filename)

        if os.path.exists(expr_path) and os.path.exists(meta_path):
            print(f"Processing: {ds_id} ...", end=" ")

            #load expression
            df_expr = pd.read_csv(expr_path, index_col=0)
            expr_frames.append(df_expr)

            #load metadata
            df_meta = pd.read_csv(meta_path)
            df_meta.columns = ['SampleID', 'Condition']
            meta_frames.append(df_meta)
            print("Done.")
        else:
            print(f"\n skipping {ds_id}: Files not found in {subfolder_path}")

    if not expr_frames:
        print("\n No data was loaded.")
        return

    #merge the data
    print("\n merging all datasets side-by-side...")
    merged_expr = pd.concat(expr_frames, axis=1)
    merged_meta = pd.concat(meta_frames, axis=0, ignore_index=True)

    expr_samples = merged_expr.columns.tolist()
    merged_meta = merged_meta[merged_meta['SampleID'].isin(expr_samples)]

    #save
    out_expr = os.path.join(load_qc, final_expression_file)
    out_meta = os.path.join(load_qc, final_metadata_file)

    merged_expr.to_csv(out_expr)
    merged_meta.to_csv(out_meta, index=False)

    print(f"total combined samples: {merged_expr.shape[1]}")
    print(f"expression saved to:    {out_expr}")
    print(f"metadata saved to:      {out_meta}")


if __name__ == "__main__":
    run_data_merger()