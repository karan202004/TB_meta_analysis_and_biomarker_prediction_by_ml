library(dplyr)
library(readr)
library(metap)
library(metafor)
library(tibble)

qc_root_dir <- "C:/Users/karan/OneDrive/Documents/tb_meta_analysis/QC"

datasets_to_process <- c(
  "GSE19435", "GSE19439", "GSE19444", "GSE28623", "GSE42825", "GSE42826", "GSE42830", "GSE42832", 
  "GSE65517", "GSE83456", "GSE54992"
)

clamp_pvals <- function(p_vals) {
  pmin(pmax(p_vals, 1e-16), 1 - 1e-16)
}

all_dge_list <- list()

for (id in datasets_to_process) {
  file_path <- file.path(qc_root_dir, id, paste0(id, "_DGE_results.csv"))
  
  if (!file.exists(file.path(qc_root_dir, id)) || !file.exists(file_path)) {
    cat(paste0("skipping ", id, ": DGE results folder or file missing.\n"))
    next
  }

  df <- read_csv(file_path, show_col_types = FALSE) %>%
    select(Gene_Symbol, logFC, P.Value, se.logFC) %>%
    rename(
      !!paste0("logFC_", id) := logFC,
      !!paste0("P.Value_", id) := P.Value,
      !!paste0("SE_", id) := se.logFC
    )
  
  all_dge_list[[id]] <- df
  cat(paste0("loaded DGE results for ", id, ".\n"))
}

if (length(all_dge_list) < 2) {
  stop("less than two datasets loaded. cannot perform meta-analysis.")
}

#merge all results
merged_results <- all_dge_list[[1]]
for (i in 2:length(all_dge_list)) {
  merged_results <- full_join(merged_results, all_dge_list[[i]], by = "Gene_Symbol")
}

loaded_datasets <- names(all_dge_list)
cat(paste0("\n studies used for Meta-Analysis: ", paste(loaded_datasets, collapse = ", "), "\n"))

#filter out genes present in only one study
gene_counts <- merged_results %>%
  mutate(N_pval = rowSums(!is.na(select(., starts_with("P.Value_")))))

merged_results <- gene_counts %>%
  filter(N_pval >= 2) %>%
  select(-N_pval) 

initial_gene_count <- nrow(gene_counts)
final_gene_count <- nrow(merged_results)

#perform combination methods (Row-wise)
final_data <- merged_results %>% select(Gene_Symbol)


#calculate mean LogFC, direction consistency, and LogFC counts 
logFC_metrics <- merged_results %>%
  rowwise() %>%
  mutate(
    logFC_list = list(c_across(starts_with("logFC_"))),
    vals_clean = logFC_list[[1]][!is.na(logFC_list[[1]])], # Extract and clean the numeric vector
    
    N_logFC = length(vals_clean),
    
    #calculate Mean LogFC
    mean_logFC = if (N_logFC > 0) mean(vals_clean) else NA_real_,
    
    #calculate direction consistency
    consistent_N = if (N_logFC > 0) sum(sign(vals_clean) == sign(mean_logFC)) else 0,
    Direction_Consistency = if (N_logFC > 0) consistent_N / N_logFC else NA_real_
  ) %>%
  ungroup() %>%
  select(Gene_Symbol, mean_logFC, Direction_Consistency, N_logFC)

final_data <- logFC_metrics

#fisher's combination and P-value counts
fisher_results <- merged_results %>%
  rowwise() %>%
  mutate(
    P_vals = list(c_across(starts_with("P.Value_"))[!is.na(c_across(starts_with("P.Value_")))]),
    N_pval = length(P_vals), 
    fisher_p = if (N_pval >= 2) metap::sumlog(P_vals)$p else 1
  ) %>%
  ungroup() %>%
  select(fisher_p, N_pval)

final_data <- bind_cols(final_data, fisher_results)

#stouffer's Z-score combination
stouffer_p_values <- apply(merged_results, 1, function(row) {
  df_row <- data.frame(
    p_val = as.numeric(row[grep("P.Value_", names(row))]),
    log_fc = as.numeric(row[grep("logFC_", names(row))])
  )
  
  #remove rows where either P-value OR logFC is NA
  df_row <- df_row %>% na.omit() 
  
  N_valid <- nrow(df_row)
  if (N_valid < 2) return(1)
  
  #clamp P-values before computing Z-scores
  p_vals_clamped <- clamp_pvals(df_row$p_val)
  
  #calculate Z-scores 
  Z_scores <- sign(df_row$log_fc) * qnorm(p_vals_clamped / 2, lower.tail = FALSE)
  
  valid_z_indices <- is.finite(Z_scores)
  Z_scores <- Z_scores[valid_z_indices]
  N_valid_Z <- length(Z_scores)
  
  if (N_valid_Z < 2) return(1)
  
  w <- rep(1, N_valid_Z)
  Z_combined <- sum(w * Z_scores) / sqrt(sum(w^2))
  p_combined <- 2 * pnorm(-abs(Z_combined))
  
  return(p_combined)
})
final_data <- final_data %>% mutate(stouffer_p = stouffer_p_values)


#random-effects size model
rem_failures_count <- 0
meta_rem_results <- apply(merged_results, 1, function(row) {
  log_fcs <- as.numeric(row[grep("logFC_", names(row))])
  ses <- as.numeric(row[grep("SE_", names(row))])
  
  #filter for studies with valid logFC and SE
  valid_indices <- !is.na(log_fcs) & !is.na(ses) & ses > 0
  log_fcs <- log_fcs[valid_indices]
  ses <- ses[valid_indices]
  
  N_rem <- length(log_fcs)
  
  if (N_rem < 2) {
    return(data.frame(rem_logFC = NA, rem_p = 1, I2 = NA, Q_p = NA, REM_N = N_rem)) 
  }
  
  ses_stabilized <- pmax(ses, 1e-6)
  
  # random effects model
  res <- tryCatch({
    rma(yi = log_fcs, vi = ses_stabilized^2, method = "REML")
  }, error = function(e) {
    rem_failures_count <<- rem_failures_count + 1
    return(NULL) 
  })
  
  if (is.null(res)) {
    return(data.frame(rem_logFC = NA, rem_p = 1, I2 = NA, Q_p = NA, REM_N = N_rem))
  }
  
  return(data.frame(
    rem_logFC = res$b[1], 
    rem_p = res$pval, 
    I2 = res$I2, 
    Q_p = res$QEp, # Added Q-test P-value
    REM_N = N_rem
  ))
})

meta_rem_df <- bind_rows(meta_rem_results)
final_data <- final_data %>% bind_cols(meta_rem_df)


final_meta_results <- final_data %>%
  mutate(
    adj.P.Val.Fisher = p.adjust(fisher_p, method = "fdr"),
    adj.P.Val.Stouffer = p.adjust(stouffer_p, method = "fdr"), 
    adj.P.Val.REM = p.adjust(rem_p, method = "fdr")
  ) %>%
  
  arrange(adj.P.Val.REM) %>%

  mutate(
    mean_logFC = round(mean_logFC, 4),
    rem_logFC = round(rem_logFC, 4),
    Direction_Consistency = round(Direction_Consistency, 4),
    I2 = round(I2, 4),
    Q_p = round(Q_p, 4)
  )

out_file_numeric <- file.path(qc_root_dir, "meta_analysis_triple_method.csv")
write_csv(final_meta_results, out_file_numeric)
cat(paste0("\n results saved for plotting: ", out_file_numeric, "\n"))


diagnostic_data <- final_meta_results %>%
  filter(REM_N < 2 | is.na(rem_logFC)) %>%
  select(Gene_Symbol, REM_N, I2, Q_p, rem_logFC)

out_file_diag <- file.path(qc_root_dir, "meta_analysis_rem_diagnostics.csv")
write_csv(diagnostic_data, out_file_diag)
cat(paste0("REM diagnostics saved for inspection: ", out_file_diag, "\n"))

final_meta_results_text <- final_meta_results %>%
  mutate(
    adj.P.Val.Fisher = format(adj.P.Val.Fisher, scientific = TRUE),
    adj.P.Val.Stouffer = format(adj.P.Val.Stouffer, scientific = TRUE),
    adj.P.Val.REM = format(adj.P.Val.REM, scientific = TRUE)
  ) %>%
  
  select(
    Gene_Symbol, 
    mean_logFC, 
    rem_logFC, 
    Direction_Consistency,
    I2, 
    Q_p, 
    N_logFC,    
    N_pval,     
    REM_N,      
    adj.P.Val.Fisher, 
    adj.P.Val.Stouffer, 
    adj.P.Val.REM 
  ) 

# final save
out_file_text <- file.path(qc_root_dir, "meta_analysis_triple_method.csv")
write_csv(final_meta_results_text, out_file_text)

cat(paste0("\n results saved: ", out_file_text, "\n"))

cat(paste("total unique genes loaded:", initial_gene_count, "\n"))
cat(paste("genes analyzed (≥2 studies):", final_gene_count, "\n"))
cat(paste("REM model failures:", rem_failures_count, "\n"))

valid_i2 <- na.omit(final_meta_results$I2)
if (length(valid_i2) > 0) {
  cat(paste("median heterogeneity (I^2):", round(median(valid_i2), 2), "%\n"))
  cat(paste("I^2 quartiles (25%, 75%):", round(quantile(valid_i2, 0.25), 2), "%,", round(quantile(valid_i2, 0.75), 2), "%\n"))
} else {
  cat("I^2 data not available for summary.\n")
}