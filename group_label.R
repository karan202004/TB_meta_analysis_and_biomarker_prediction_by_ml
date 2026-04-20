library(dplyr)
library(readr)

geo_id <- "GSE83456"

metadata_dir <- "C:/Users/karan/PycharmProjects/TB_MetaAnalysis_Project/metadata"
common_dir   <- "C:/Users/karan/OneDrive/Documents/tb_meta_analysis/QC/GSE83456"

metadata_file <- file.path(metadata_dir, paste0(geo_id, "_metadata_filtered.csv"))
common_file   <- file.path(common_dir, paste0(geo_id, "_common_genes_matrix.csv"))

meta <- read_csv(metadata_file)
expr <- read_csv(common_file)

expr_samples <- colnames(expr)[-1]   #remove Gene column

group_df <- meta %>%
  filter(geo_accession %in% expr_samples) %>%
  select(
    Sample_ID = geo_accession,
    Group = 'characteristics_ch1.3.disease state'   # ← rename here
  ) %>%
  arrange(Sample_ID)

out_file <- file.path(common_dir, paste0(geo_id, "_group_labels.csv"))
write_csv(group_df, out_file)

cat("file saved:", out_file, "\n")
