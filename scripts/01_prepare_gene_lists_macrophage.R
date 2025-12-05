# load required packages
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

# ensure base directories exist
if (!dir.exists("data")) {
  dir.create("data", recursive = TRUE)
}

base_results_dir <- file.path("results", "enrichment")
if (!dir.exists(base_results_dir)) {
  dir.create(base_results_dir, recursive = TRUE)
}

# input files present in data/ (annotated DESeq2 results)
contrast_files <- c(
  IFNg_vs_naive       = "deseq2_macrophage_IFNg_vs_naive_annotated.csv",
  IFNgSL1344_vs_naive = "deseq2_macrophage_IFNgSL1344_vs_naive_annotated.csv",
  SL1344_vs_naive     = "deseq2_macrophage_SL1344_vs_naive_annotated.csv"
) 

# thresholds for significance
padj_cutoff <- 0.05      # adjusted p-value threshold
log2fc_cutoff <- 1       # absolute log2 fold-change threshold

# loop over contrasts
for (contrast in names(contrast_files)) {
  message("--------------------------------------------------")
  message("Processing contrast: ", contrast)
  
  input_file <- file.path("data", contrast_files[[contrast]])
  
  # check that input file exists
  if (!file.exists(input_file)) {
    warning("Input file not found: ", input_file, ". Skipping this contrast.")
    next
  }
  
  # read DESeq2 results
  res <- read_csv(input_file, show_col_types = FALSE)
  
  message("Total number of rows (raw): ", nrow(res))
  message("Number of NAs per column (raw):")
  print(colSums(is.na(res)))
  
  # remove rows with NA in padj or SYMBOL
  res_clean <- res %>%
    filter(!is.na(padj)) %>%
    filter(!is.na(SYMBOL))
  
  message("Number of rows after removing NA in padj and SYMBOL: ", nrow(res_clean))
  
  # save cleaned table for reuse
  clean_file <- file.path(
    "data",
    paste0("deseq2_macrophage_", contrast, "_results_annotated_clean.csv")
  )
  write_csv(res_clean, clean_file)
  message("Cleaned results written to: ", clean_file)
  
  # filter significant genes
  res_sig <- res_clean %>%
    filter(padj < padj_cutoff, abs(log2FoldChange) >= log2fc_cutoff)
  
  message("Number of significant genes: ", nrow(res_sig))
  
  # split into up- and down-regulated (by SYMBOL)
  up_genes <- res_sig %>%
    filter(log2FoldChange > 0) %>%
    pull(SYMBOL) %>%
    unique() %>%
    sort()
  
  down_genes <- res_sig %>%
    filter(log2FoldChange < 0) %>%
    pull(SYMBOL) %>%
    unique() %>%
    sort()
  
  # define background: all genes with valid SYMBOL after cleaning
  background_genes <- res_clean %>%
    pull(SYMBOL) %>%
    unique() %>%
    sort()
  
  message("Number of background genes: ", length(background_genes))
  message("Number of up-regulated genes: ", length(up_genes))
  message("Number of down-regulated genes: ", length(down_genes))
  
  # create output directory for this contrast
  output_dir <- file.path("results", "enrichment", contrast, "gene_lists")
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # write gene lists (one gene symbol per line, no headers)
  write.table(
    up_genes,
    file = file.path(
      output_dir,
      paste0("macrophage_", contrast, "_up_genes_symbol.txt")
    ),
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  
  write.table(
    down_genes,
    file = file.path(
      output_dir,
      paste0("macrophage_", contrast, "_down_genes_symbol.txt")
    ),
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  
  write.table(
    background_genes,
    file = file.path(
      output_dir,
      paste0("macrophage_", contrast, "_background_genes_symbol.txt")
    ),
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  
  message("Gene lists written to: ", output_dir)
}

message("--------------------------------------------------")
message("All contrasts processed (or skipped if input was missing).")
