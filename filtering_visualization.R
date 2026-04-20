library(dplyr)
library(readr)
library(ggplot2) 

qc_root_dir <- "C:/Users/karan/OneDrive/Documents/tb_meta_analysis/QC"
input_file <- file.path(qc_root_dir, "meta_analysis_triple_method.csv")
output_genes_file <- file.path(qc_root_dir, "meta_analysis_top_prioritized_gene.csv")
output_plot_file <- file.path(qc_root_dir, "meta_analysis_valcono_plot.pdf")

P_VALUE_CUTOFF <- 1e-10 
LOG10_P_CUTOFF <- -log10(P_VALUE_CUTOFF) # This equals 10
LOGFC_CUTOFF <- 0.5 
CONSISTENCY_CUTOFF <- 0.7 

cat(paste0("loading data from: ", input_file, "\n"))

meta_results <- tryCatch({
  read_csv(input_file, show_col_types = FALSE)
}, error = function(e) {
  stop(paste("error loading file:", e))
})

meta_results <- meta_results %>%
  mutate(log10_p = -log10(adj.P.Val.REM)) %>%

  mutate(Significance_Status = case_when(
    adj.P.Val.REM < P_VALUE_CUTOFF & rem_logFC > LOGFC_CUTOFF ~ "Significant Up",
    adj.P.Val.REM < P_VALUE_CUTOFF & rem_logFC < -LOGFC_CUTOFF ~ "Significant Down",
    TRUE ~ "Not Significant"
  ))

top_genes <- meta_results %>%
  filter(adj.P.Val.REM < P_VALUE_CUTOFF) %>%
  
  filter(abs(rem_logFC) > LOGFC_CUTOFF) %>%
  
  filter(Direction_Consistency >= CONSISTENCY_CUTOFF) %>%
  
  select(
    Gene_Symbol, 
    rem_logFC, 
    adj.P.Val.REM, 
    Direction_Consistency, 
    I2, 
    REM_N
  ) %>%

  arrange(adj.P.Val.REM)

write_csv(top_genes, output_genes_file)

cat("\n filtering completed \n")
cat(paste("genes initially loaded:", nrow(meta_results), "\n"))
cat(paste("genes passing all 3 criteria:", nrow(top_genes), "\n"))
cat(paste("filtered list saved to:", output_genes_file, "\n"))

if (nrow(top_genes) > 0) {
  cat("\n top 10 prioritized genes \n")
  print(head(top_genes, 10))
} else {
  cat("\n No genes passed the stringent criteria.so need to reducing the p value cutoff.\n")
}

#Generate Volcano Plot
volcano_plot <- ggplot(meta_results, aes(x = rem_logFC, y = log10_p, color = Significance_Status)) +
  
  geom_point(alpha = 0.6, size = 1.5) +

  geom_hline(yintercept = LOG10_P_CUTOFF, linetype = "dashed", color = "red", linewidth = 0.5) +
  
  geom_vline(xintercept = c(-LOGFC_CUTOFF, LOGFC_CUTOFF), linetype = "dashed", color = "red", linewidth = 0.5) +
  
  scale_color_manual(values = c("Significant Up" = "#E31A1C", 
                                "Significant Down" = "#1F78B4", 
                                "Not Significant" = "grey50")) +
  
  labs(
    title = "Meta-Analysis Volcano Plot (Random Effects Model)",
    subtitle = paste0("Significance Cutoff: adj. P < ", format(P_VALUE_CUTOFF, scientific = TRUE), " | logFC Cutoff: |0.5|"),
    x = "Combined Log2(Fold Change) [rem_logFC]",
    y = "-Log10(Adjusted P-value) [adj.P.Val.REM]",
    color = "Regulatory Status"
  ) +
  
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "bottom",
    panel.grid.major = element_line(colour = "grey90"),
    panel.grid.minor = element_blank()
  )

#save the plot as a PDF
ggsave(output_plot_file, plot = volcano_plot, width = 10, height = 8)
cat(paste0("Volcano plot saved to: ", output_plot_file, "\n"))