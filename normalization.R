library(limma)

geo_id <- "GSE83456"

qc_dir <- "C:/Users/karan/OneDrive/Documents/tb_meta_analysis/QC/GSE83456"
save_dir <- qc_dir     

input_file <- file.path(qc_dir, paste0(geo_id, "_expression_QCpassed.csv"))

cat("Loading QC-passed data from:", input_file, "\n")
if (!file.exists(input_file)) stop("Input file not found! Check the path in 'input_file'.")

#load expression data
expr <- read.csv(input_file, row.names = 1, check.names = FALSE)
expr_mat <- as.matrix(expr)


storage.mode(expr_mat) <- "numeric"

cat("Initial Range: Min =", min(expr_mat, na.rm=TRUE), 
    "| Max =", max(expr_mat, na.rm=TRUE), "\n")

#fix the negative values
min_val <- min(expr_mat, na.rm=TRUE)

if (min_val <= 0) {
  shift_amount <- abs(min_val) + 1
  cat("Negatives/zeros detected. shifting all data up by:", shift_amount, "to enable Log2.\n")
  expr_mat <- expr_mat + shift_amount
} else {
  cat("Data is already positive. No initial shift needed.\n")
}

#log2 transformation 
if (max(expr_mat, na.rm=TRUE) > 50) {
  cat("Max value > 50. Applying Log2 transformation...\n")
  expr_mat <- log2(expr_mat)
} else {
  cat("Data appears already Log2 transformed (Max < 50). skipping Log2.\n")
}


#quantile normalization
expr_norm <- normalizeQuantiles(expr_mat)


#save file
out_file <- file.path(save_dir, paste0(geo_id, "_expression_normalized_probes.csv"))

write.csv(expr_norm, out_file)

cat("Normalized file saved to:\n", out_file, "\n")