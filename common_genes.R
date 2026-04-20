library(dplyr)

qc_root_dir <- "C:/Users/karan/OneDrive/Documents/tb_meta_analysis/QC"

datasets_to_process <- c(
  "GSE19435", "GSE19439", "GSE19444", "GSE19491", 
  "GSE28623", "GSE42825", "GSE42826", "GSE42830", 
  "GSE42832", "GSE65517", "GSE83456", "GSE54992"
)

expr_list <- list()

for (id in datasets_to_process) {
  
  file_path <- file.path(qc_root_dir, id, paste0(id, "_final_annotated_matrix.csv"))
  
  if (!file.exists(file_path)) {
    cat(paste0("skipping ", id, " (annotated file missing)\n"))
    next
  }
  
  cat(paste0("loading ", file_path, "\n"))
  
  df <- read.csv(file_path, row.names = 1, check.names = FALSE)
  
  expr_list[[id]] <- df
}

cat("\nFinding common genes across all datasets...\n")

gene_lists <- lapply(expr_list, rownames)

common_genes <- Reduce(intersect, gene_lists)

cat(paste0("total common genes across datasets: ", length(common_genes), "\n"))

for (id in names(expr_list)) {
  
  df <- expr_list[[id]]
  
  df_sub <- df[common_genes, ]
  
  output_file <- file.path(qc_root_dir, id, paste0(id, "_COMMON_GENES_matrix.csv"))
  
  write.csv(df_sub, output_file)
  
  cat(paste0("saved common gene files: ", output_file, "\n"))
