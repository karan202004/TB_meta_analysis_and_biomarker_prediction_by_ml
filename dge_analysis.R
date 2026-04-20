library(limma)
library(readr)
library(dplyr)
library(tibble)

qc_root_dir <- "C:/Users/karan/OneDrive/Documents/tb_meta_analysis/QC"

datasets_to_process <- c(
  "GSE19435", "GSE19439", "GSE19444", "GSE28623", "GSE42825", "GSE42826", "GSE42830", "GSE42832", 
  "GSE65517", "GSE83456", "GSE54992"
)

get_se_from_fit <- function(fit, coef_name) {
  t_stat <- fit$t[, coef_name]
  log_fc <- fit$coefficients[, coef_name]
  #calculate SE
  se <- ifelse(t_stat != 0, log_fc / t_stat, NA) 
  return(se)
}

for (geo_id in datasets_to_process) {
  
  cat(paste0("\n starting DGE (with SE) for ", geo_id, "\n"))
  
  expr_file  <- file.path(qc_root_dir, geo_id, paste0(geo_id, "_common_genes_matrix.csv"))
  group_file <- file.path(qc_root_dir, geo_id, paste0(geo_id, "_group_labels.csv"))
  out_file   <- file.path(qc_root_dir, geo_id, paste0(geo_id, "_DGE_results.csv"))
  
  if (!file.exists(expr_file) || !file.exists(group_file)) {
    cat(paste0("Skipping ", geo_id, ": Input file(s) missing.\n"))
    next
  }
  
  tryCatch({
    expr <- read_csv(expr_file, show_col_types = FALSE)
    groups <- read_csv(group_file, show_col_types = FALSE)
    
    expr_mat <- as.matrix(expr[,-1])
    rownames(expr_mat) <- expr[[1]]
    
    groups <- groups %>% 
      filter(Sample_ID %in% colnames(expr_mat)) %>%
      arrange(match(Sample_ID, colnames(expr_mat)))
    
    if (!all(colnames(expr_mat) == groups$Sample_ID)) {
      stop("Sample mismatch after reordering.")
    }
    
    group_factor <- factor(groups$Group, levels = c("Control", "TB"))
    design <- model.matrix(~ group_factor)
    
    fit <- lmFit(expr_mat, design)
    fit <- eBayes(fit)
    
    #calculate standard error
    contrast_name <- "group_factorTB"
    se_logfc <- get_se_from_fit(fit, contrast_name)
    
    dge <- topTable(fit,
                    coef = contrast_name, 
                    number = Inf,
                    adjust.method = "fdr") %>%
      rownames_to_column("Gene_Symbol")
    
    final_results <- dge %>%
      mutate(
        se.logFC = se_logfc[match(Gene_Symbol, rownames(fit$coefficients))] 
      ) %>%
      select(Gene_Symbol, logFC, P.Value, adj.P.Val, t, se.logFC)
    
    write_csv(final_results, out_file)
    
    cat(paste0("DGE saved for ", geo_id, " (Genes: ", nrow(dge), ").\n"))
    
  }, error = function(e) {
    cat(paste0("DGE error in ", geo_id, ": ", e$message, " !!!\n"))
  })
}

cat("DGE for all files are completed.\n")