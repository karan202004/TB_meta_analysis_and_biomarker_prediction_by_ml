import GEOparse
import pandas as pd
import os

geo_id = "GSE62525"
soft_path = fr"C:\Users\karan\PycharmProjects\TB_MetaAnalysis_Project\raw_data\{geo_id}\{geo_id}_family.soft.gz"
metadata_dir = r"C:\Users\karan\PycharmProjects\TB_MetaAnalysis_Project\metadata"

os.makedirs(metadata_dir, exist_ok=True)

#loading
gse = GEOparse.get_GEO(filepath=soft_path)

#extracting the phenotype
metadata = gse.phenotype_data

#save
out_file = os.path.join(metadata_dir, f"{geo_id}_metadata.csv")
metadata.to_csv(out_file, index=False)

print("Metadata saved at", out_file)