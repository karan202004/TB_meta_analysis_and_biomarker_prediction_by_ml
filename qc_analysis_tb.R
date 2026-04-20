library(ggplot2)
library(reshape2)

expr_file <- "C:/Users/karan/PycharmProjects/TB_MetaAnalysis_Project/processed_data/GSE19491_expression_filtered.csv"
meta_file <- "C:/Users/karan/PycharmProjects/TB_MetaAnalysis_Project/metadata/GSE19491_metadata_filtered.csv"

disease_col <- "characteristics_ch1.3.illness"

save_dir <- "C:/Users/karan/OneDrive/Documents/tb_meta_analysis/QC/GSE19491"
if (!dir.exists(save_dir)) dir.create(save_dir, recursive = TRUE)

#detect dataset ID
dataset_id <- gsub("_expression.*", "", basename(expr_file))

#load data
expr_raw <- read.csv(expr_file, row.names = 1, check.names = FALSE)
metadata <- read.csv(meta_file, check.names = FALSE)

cat("Expression:", dim(expr_raw), "\n")
cat("Metadata:", dim(metadata), "\n")

expr_raw[expr_raw == "" |
           expr_raw == " " |
           expr_raw == "  " |
           expr_raw == "-" |
           expr_raw == "NA " |
           expr_raw == "na" |
           expr_raw == "NaN" |
           expr_raw == "?"] <- NA

#detect columns containing non-numeric values
bad_columns <- sapply(expr_raw, function(col) any(is.na(suppressWarnings(as.numeric(col)))))
bad_columns <- names(bad_columns[bad_columns == TRUE])

cat("Columns with non-numeric values:\n")
print(bad_columns)

if (length(bad_columns) > 0) {
  cat("\nPreview of problematic columns:\n")
  print(expr_raw[1:5, bad_columns])
}

expr <- data.frame(
  setNames(lapply(expr_raw, function(col) suppressWarnings(as.numeric(col))),
           colnames(expr_raw)),
  row.names = rownames(expr_raw),
  check.names = FALSE
)

cat("Converted matrix to numeric\n")


na_count <- sum(is.na(expr))
inf_count <- sum(!is.finite(as.matrix(expr)))

cat("Initial NA values:", na_count, "\n")
cat("Initial infinite values:", inf_count, "\n")

#convert Inf → NA
expr[!is.finite(as.matrix(expr))] <- NA

#remove genes with >30% missing
gene_missing_percent <- rowMeans(is.na(expr))
genes_to_remove <- names(gene_missing_percent[gene_missing_percent > 0.30])
cat("Genes removed (>30% missing):", length(genes_to_remove), "\n")

expr <- expr[!(rownames(expr) %in% genes_to_remove), ]

#mean imputation
if (any(is.na(expr))) {
  cat("Performing mean imputation...\n")
  for (i in 1:nrow(expr)) {
    row_vals <- expr[i, ]
    expr[i, is.na(row_vals)] <- mean(row_vals, na.rm = TRUE)
  }
}

#remove zero varience gene only

gene_var <- apply(expr, 1, var)
zero_var_genes <- names(gene_var[gene_var == 0])

cat("zero varience gene only removed:", length(zero_var_genes), "\n")

expr <- expr[gene_var > 0, ]

cat("Expression now:", dim(expr), "\n")

if (!(disease_col %in% colnames(metadata))) {
  stop(paste("Disease column not found:", disease_col))
}

cat("Disease column OK:", disease_col, "\n")


#PCA QC 
pca <- prcomp(t(expr), scale. = TRUE)

pca_df <- data.frame(
  Sample = colnames(expr),
  PC1 = pca$x[,1],
  PC2 = pca$x[,2]
)

metadata$geo_accession <- as.character(metadata$geo_accession)
pca_df <- merge(pca_df, metadata, by.x = "Sample", by.y = "geo_accession")

#save PCA plot
pca_plot <- ggplot(pca_df, aes(PC1, PC2, color = get(disease_col))) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(title = paste(dataset_id, "- PCA Plot"), color = "Group")

ggsave(file.path(save_dir, paste0(dataset_id, "_PCA.png")), pca_plot,
       width = 7, height = 6, dpi = 300)

pca_centroid <- colMeans(pca_df[, c("PC1", "PC2")])
pca_df$PCA_dist <- sqrt((pca_df$PC1 - pca_centroid[1])^2 +
                          (pca_df$PC2 - pca_centroid[2])^2)

pca_threshold <- mean(pca_df$PCA_dist) + 3 * sd(pca_df$PCA_dist)
pca_outliers <- pca_df$Sample[pca_df$PCA_dist > pca_threshold]

#within group correlation analysis QC

group_values <- as.character(metadata[[disease_col]])
groups <- unique(group_values)

within_group_corr <- data.frame(Sample = character(),
                                Group = character(),
                                MeanCorrelation = numeric(),
                                stringsAsFactors = FALSE)

for (g in groups) {
  idx <- which(group_values == g)
  
  if (length(idx) >= 3) {  
    sub_expr <- expr[, idx]
    sub_cor <- cor(sub_expr)
    
    for (i in seq_along(idx)) {
      sample_name <- colnames(sub_expr)[i]
      
      # mean correlation to others in same group
      mean_cor <- mean(sub_cor[i, -i])
      
      within_group_corr <- rbind(
        within_group_corr,
        data.frame(Sample = sample_name,
                   Group = g,
                   MeanCorrelation = mean_cor)
      )
    }
  } else {
    
    for (i in idx) {
      within_group_corr <- rbind(
        within_group_corr,
        data.frame(Sample = colnames(expr)[i],
                   Group = g,
                   MeanCorrelation = NA)
      )
    }
  }
}
#saving the file 
write.csv(within_group_corr,
          file.path(save_dir,
                    paste0(dataset_id, "_WithinGroupCorrelation.csv")),
          row.names = FALSE)

cor_vals <- within_group_corr$MeanCorrelation
cor_threshold <- mean(cor_vals, na.rm = TRUE) - 3 * sd(cor_vals, na.rm = TRUE)

cor_outliers <- within_group_corr$Sample[
  within_group_corr$MeanCorrelation < cor_threshold
]

cat("Within-group correlation outliers:\n")
print(cor_outliers)

#MAD QC
#Compute MAD per sample
mad_vals <- apply(expr, 2, mad)
mad_threshold <- mean(mad_vals) - 3 * sd(mad_vals)

mad_outliers <- names(mad_vals[mad_vals < mad_threshold])

cat("MAD outliers:\n")
print(mad_outliers)

png(file.path(save_dir, paste0(dataset_id, "_MAD.png")),
    width = 1400, height = 900)

plot(mad_vals,
     type = "b",
     pch = 19,
     main = paste(dataset_id, "- MAD per Sample"),
     ylab = "MAD",
     xlab = "Sample",
     xaxt = "n")   # turn off default x-axis

axis(1, at = 1:length(mad_vals),
     labels = names(mad_vals),
     las = 2, cex.axis = 0.6)

abline(h = mad_threshold, col = "red", lwd = 2, lty = 2)

# Highlight outlier points in red
points(which(mad_vals < mad_threshold),
       mad_vals[mad_vals < mad_threshold],
       col = "red", pch = 19, cex = 1.3)

dev.off()

#combine the QC result
all_samples <- colnames(expr)

qc_summary <- data.frame(
  Sample = all_samples,
  PCA_fail = all_samples %in% pca_outliers,
  Cor_fail = all_samples %in% cor_outliers,
  MAD_fail = all_samples %in% mad_outliers
)

qc_summary$Fail_count <- qc_summary$PCA_fail +
  qc_summary$Cor_fail +
  qc_summary$MAD_fail

qc_summary$Remove <- qc_summary$Fail_count >= 1

write.csv(qc_summary,
          file.path(save_dir, paste0(dataset_id, "_QC_summary.csv")),
          row.names = FALSE)

samples_to_remove <- qc_summary$Sample[qc_summary$Remove]
cat("\nSamples to remove (Fail_count >= 1):\n")
print(samples_to_remove)

#save the file
expr_clean <- expr[, !(colnames(expr) %in% samples_to_remove)]
metadata_clean <- metadata[!(metadata$geo_accession %in% samples_to_remove), ]

write.csv(expr_clean,
          file.path(save_dir, paste0(dataset_id, "_expression_QCpassed.csv")))

write.csv(metadata_clean,
          file.path(save_dir, paste0(dataset_id, "_metadata_QCpassed.csv")),
          row.names = FALSE)

cat("\nQC complete. Clean files saved.\n")
