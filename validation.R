library(dplyr)
library(readr)
library(metafor) 

qc_root_dir <- "C:/Users/karan/OneDrive/Documents/tb_meta_analysis/QC"

input_full_data <- file.path(qc_root_dir, "study_level_effect_for_forest_plots.csv") 

input_top_genes <- file.path(qc_root_dir, "meta_analysis_top_prioritized_gene.csv")
output_plot_file <- file.path(qc_root_dir, "meta_analysis_valcono_plot.pdf")

NUM_GENES_TO_PLOT <- 10

cat(paste0("loading data and commencing search for ", NUM_GENES_TO_PLOT, " plottable genes...\n"))

# --- 1. Load Data ---
full_data <- read_csv(input_full_data, show_col_types = FALSE)
top_genes <- read_csv(input_top_genes, show_col_types = FALSE)


top_genes_list <- top_genes$Gene_Symbol

study_logfc_cols <- grep("^logFC_", names(full_data), value = TRUE)
study_se_cols <- grep("^SE_", names(full_data), value = TRUE)
studies <- gsub("logFC_", "", study_logfc_cols)

genes_plotted <- c() 

pdf(output_plot_file, width = 10, height = 7)

#looping
for (gene in top_genes_list) {
  if (length(genes_plotted) >= NUM_GENES_TO_PLOT) {
    break
  }
  
  gene_row <- full_data %>% filter(Gene_Symbol == gene)
  
  if (nrow(gene_row) == 0) {
    next
  }
  
  yi <- as.numeric(unlist(gene_row[1, study_logfc_cols], use.names = FALSE))
  se <- as.numeric(unlist(gene_row[1, study_se_cols], use.names = FALSE))
  
  #filter out NA values and ensure SE > 0
  valid_indices <- !is.na(yi) & !is.na(se) & se > 1e-6
  
  if (sum(valid_indices) < 2) {
    next
  }

  genes_plotted <- c(genes_plotted, gene)
  cat(paste0(" - Found plottable gene (Plot #", length(genes_plotted), "): ", gene, "\n"))
  
  yi_clean <- yi[valid_indices]
  se_clean <- se[valid_indices]
  studies_clean <- studies[valid_indices]
  
  # Running the random effects model for the current gene
  res <- rma(yi = yi_clean, vi = se_clean^2, method = "REML")
  
  #extract I2 and Qp for the plot title
  I2 <- round(res$I2, 2)
  Qp <- format(res$QEp, digits = 2, scientific = TRUE)
  
  #generate the Forest Plot
  tryCatch({
    forest(res, 
           slab = studies_clean,
           main = paste0("Forest Plot: ", gene, " (RE Model)"),
           xlab = "Log2(Fold Change)",
           header = "Study",
           cex = 0.8,
           addfit = TRUE,
           mlab = bquote(atop(
             paste("RE Model (I"^2, " = ", .(I2), "%, Qp = ", .(Qp), ")"),
             paste("overall effect: ", .(round(res$b[1], 4)), " (", .(round(res$ci.lb, 4)), ", ", .(round(res$ci.ub, 4)), ")")
           ))
    )
  }, error = function(e) {
    cat(paste0("Failed to generate plot for ", gene, ". ", e$message, "\n"))
  })
}
dev.off()

cat(paste0("\n Forest Plots for ", length(genes_plotted), " plottable genes saved to: ", output_plot_file, "\n"))

if (length(genes_plotted) < NUM_GENES_TO_PLOT) {
  cat("\n finished, but fewer than ", NUM_GENES_TO_PLOT, " genes were plotted due to insufficient study-level data.\n")
}
cat("\n forest plot were created\n")