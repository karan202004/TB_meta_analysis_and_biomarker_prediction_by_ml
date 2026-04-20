library(limma)
library(dplyr)
library(tidyr)

qc_root_dir <- "C:/Users/karan/OneDrive/Documents/tb_meta_analysis/QC"

datasets_to_process <- c(
  "GSE19435", "GSE19439", "GSE19444", "GSE19491","GSE28623", "GSE42825", "GSE42826", "GSE42830", "GSE42832", 
  "GSE65517", "GSE83456", "GSE54992"
)

possible_symbol_cols <- c(
  "Gene.Symbol",  # The most likely correct column for GPL570 after R loads it
  "Gene.Title",   # Good symbolic fallback
  "Symbol", "SYMBOL", "GENE_SYMBOL", "Gene Symbol", 
  "GENE", "GeneSymbol", "gene_symbol",
  "Gene Title", "Gene Name", "LocusLink",
  "ENTREZ_GENE_ID" 
)

platform_map <- list(
  "GSE19435" = "GPL6947", "GSE19439" = "GPL6947", "GSE19444" = "GPL6947", "GSE19491" = "GPL6947", "GSE28623" = "GPL4133",
  "GSE42825" = "GPL10558","GSE42826" = "GPL10558", "GSE42830" = "GPL10558", "GSE42832" = "GPL10558", "GSE54992" = "GPL570",
  "GSE65517" = "GPL10558", "GSE83456" = "GPL10558"
)
process_and_annotate_dataset <- function(geo_id, qc_root, platform_id) {
  
  cat(paste0("\n starting Processing for ", geo_id, " (platform: ", platform_id, ")\n"))
  
  data_dir <- file.path(qc_root, geo_id)
  input_file <- file.path(data_dir, paste0(geo_id, "_expression_normalized_probes.csv"))
  output_file <- file.path(data_dir, paste0(geo_id, "_final_annotated_matrix.csv"))
  annotation_file <- file.path(qc_root, paste0(platform_id, ".txt"))
  
  if (!file.exists(input_file)) {
    cat(paste0("skipping ", geo_id, ": normalized input file missing.please run the normalization step for this dataset.\n"))
    return(NULL)
  }
  if (!file.exists(annotation_file)) {
    cat(paste0("Missing annotation: ", annotation_file, "\n"))
    return(NULL)
  }
  
  expr_norm <- read.csv(input_file, row.names = 1, check.names = FALSE)
  
  expr_df <- expr_norm %>%
    tibble::rownames_to_column("Probe_ID") %>%
    mutate(Probe_ID = as.character(Probe_ID))
  
  #probe filtering
  cat("performing probe filtering \n")
  
  expr_stats <- expr_df %>%
    rowwise() %>%
    mutate(
      Mean_Expression = mean(c_across(starts_with("GSM")), na.rm = TRUE),
      Variance = var(c_across(starts_with("GSM")), na.rm = TRUE)
    ) %>%
    ungroup()
  
  probes_initial <- nrow(expr_stats)
  
  expr_filtered <- expr_stats %>% filter(Mean_Expression >= 4.0)
  cat(paste0("  - Removed ", probes_initial - nrow(expr_filtered), " probes due to low expression (Mean < 4.0 Log2).\n"))
  
  probes_after_low_exp <- nrow(expr_filtered)
  variance_cutoff <- quantile(expr_filtered$Variance, 0.25, na.rm = TRUE)
  expr_filtered <- expr_filtered %>% filter(Variance >= variance_cutoff)
  cat(paste0("removed an additional ", probes_after_low_exp - nrow(expr_filtered), " probes due to low variance (Bottom 25%).\n"))
  cat(paste0("total probes remaining after filtering: ", nrow(expr_filtered), "\n"))
  
  cat("performing Probe-to-Gene Mapping...\n")
  
  annot <- read.delim(annotation_file, comment.char = "#", stringsAsFactors = FALSE)
  gene_col <- intersect(possible_symbol_cols, colnames(annot))
  
  if (length(gene_col) == 0) {
    stop(paste0("no suitable Gene Symbol column found in ", annotation_file, 
                "columns tried: ", paste(possible_symbol_cols, collapse = ", "), 
                "available columns: ", paste(colnames(annot), collapse = ", ")))
  } else {
    gene_col <- gene_col[1]   # use the first prioritized match
    cat(paste0("auto-detected Gene Symbol column: '", gene_col, "'\n"))
    
    if (gene_col == "ENTREZ_GENE_ID") {
      cat("Using ENTREZ_GENE_ID.\n")
    }
  }
  
  annot_clean <- annot %>%
    mutate(ID = as.character(ID)) %>%
    select(Probe_ID = ID, Gene_Symbol = all_of(gene_col)) %>%
    filter(Gene_Symbol != "") %>%
    # separate rows if multiple gene symbols are combined by " /// " or similar
    mutate(Gene_Symbol = toupper(Gene_Symbol)) %>%
    separate_rows(Gene_Symbol, sep = " /// ") %>%
    #separate by ";" 
    separate_rows(Gene_Symbol, sep = ";") %>%
    #remove any trailing spaces caused by separation
    mutate(Gene_Symbol = trimws(Gene_Symbol)) %>%
    #remove any empty or non-gene symbols(like '-')
    filter(Gene_Symbol != "", Gene_Symbol != "-") %>%
    distinct()
  
  cat(paste0("annotation entries after cleaning/splitting: ", nrow(annot_clean), "\n"))
  
  merged_data <- expr_filtered %>%
    left_join(annot_clean, by = "Probe_ID") %>%
    filter(!is.na(Gene_Symbol), Gene_Symbol != "-")
  
  cat(paste0("probes mapped to a unique gene symbol: ", nrow(merged_data), "\n"))

  final_annotated_data <- merged_data %>%
    group_by(Gene_Symbol) %>%
    slice_max(order_by = Variance, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    select(starts_with("GSM"), Gene_Symbol)
  
  cat(paste0("final unique genes in matrix: ", nrow(final_annotated_data), "\n"))
  
  final_matrix <- final_annotated_data %>%
    tibble::column_to_rownames("Gene_Symbol")
  
  write.csv(final_matrix, output_file)
  
  cat(paste0("Saved: ", output_file, "\n"))
}

#loop through again
for (id in datasets_to_process) {
  
  platform_id <- platform_map[[id]]
  
  if (is.null(platform_id)) {
    cat(paste0("\n no platform mapping for ", id, "\n"))
    next
  }
  
  process_and_annotate_dataset(geo_id = id, qc_root = qc_root_dir, platform_id = platform_id)
}
cat("probe to gene mapping was done.\n")