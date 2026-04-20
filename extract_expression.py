import pandas as pd
import os

geo_id = "GSE62525"
series_path = fr"C:\Users\karan\PycharmProjects\TB_MetaAnalysis_Project\raw_data\{geo_id}\{geo_id}_series_matrix.txt.gz"

os.makedirs("../processed_data", exist_ok=True)

#loading the series file
expr = pd.read_csv(series_path, sep='\t', comment='!', index_col=0)

#save
expr.to_csv(f"../processed_data/{geo_id}_expression.csv")

print(f"expression matrix saved at ../processed_data/{geo_id}_expression.csv")
print("shape:", expr.shape)
print("first 5 rows:\n", expr.head())