# load required packages
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(writexl)
})

# contrasts to summarize
contrasts <- c(
  "IFNg_vs_naive",
  "IFNgSL1344_vs_naive",
  "SL1344_vs_naive"
)

base_enrich_dir <- file.path("results", "enrichment")
top_n <- 10   # number of top terms per list

for (contrast in contrasts) {
  message("--------------------------------------------------")
  message("Summarizing enrichment results for contrast: ", contrast)
  
  go_dir   <- file.path(base_enrich_dir, contrast, "go")
  kegg_dir <- file.path(base_enrich_dir, contrast, "kegg")
  
  # paths for GO
  go_up_tsv   <- file.path(go_dir,   paste0("macrophage_", contrast, "_GO_BP_up_results.tsv"))
  go_down_tsv <- file.path(go_dir,   paste0("macrophage_", contrast, "_GO_BP_down_results.tsv"))
  go_gsea_tsv <- file.path(go_dir,   paste0("macrophage_", contrast, "_GO_BP_gsea_results.tsv"))
  
  # paths for KEGG
  kegg_up_tsv   <- file.path(kegg_dir, paste0("macrophage_", contrast, "_KEGG_up_results.tsv"))
  kegg_down_tsv <- file.path(kegg_dir, paste0("macrophage_", contrast, "_KEGG_down_results.tsv"))
  kegg_gsea_tsv <- file.path(kegg_dir, paste0("macrophage_", contrast, "_KEGG_gsea_results.tsv"))
  
  # helper function for ORA top terms
  prepare_ora_top <- function(path, n = 10) {
    if (!file.exists(path)) return(NULL)
    df <- read_tsv(path, show_col_types = FALSE)
    if (!"p.adjust" %in% names(df)) return(NULL)
    
    df %>%
      arrange(p.adjust) %>%
      mutate(Description = str_trunc(Description, width = 80)) %>%
      slice_head(n = n)
  }
  
  # helper for GSEA positive / negative NES
  prepare_gsea_top <- function(path, n = 10) {
    if (!file.exists(path)) return(list(pos = NULL, neg = NULL))
    df <- read_tsv(path, show_col_types = FALSE)
    if (!all(c("NES", "p.adjust") %in% names(df))) {
      return(list(pos = NULL, neg = NULL))
    }
    
    pos <- df %>%
      filter(NES > 0) %>%
      arrange(p.adjust, desc(NES)) %>%
      mutate(Description = str_trunc(Description, width = 80)) %>%
      slice_head(n = n)
    
    neg <- df %>%
      filter(NES < 0) %>%
      arrange(p.adjust, NES) %>%  # more negative NES at the top
      mutate(Description = str_trunc(Description, width = 80)) %>%
      slice_head(n = n)
    
    list(pos = pos, neg = neg)
  }
  
  # GO ORA
  go_up_top   <- prepare_ora_top(go_up_tsv, top_n)
  go_down_top <- prepare_ora_top(go_down_tsv, top_n)
  
  # GO GSEA
  go_gsea     <- prepare_gsea_top(go_gsea_tsv, top_n)
  go_gsea_pos <- go_gsea$pos
  go_gsea_neg <- go_gsea$neg
  
  # KEGG ORA
  kegg_up_top   <- prepare_ora_top(kegg_up_tsv, top_n)
  kegg_down_top <- prepare_ora_top(kegg_down_tsv, top_n)
  
  # KEGG GSEA
  kegg_gsea     <- prepare_gsea_top(kegg_gsea_tsv, top_n)
  kegg_gsea_pos <- kegg_gsea$pos
  kegg_gsea_neg <- kegg_gsea$neg
  
  # build list of sheets (skip NULLs)
  sheets <- list()
  
  if (!is.null(go_up_top))        sheets[["GO_ORA_up_top10"]]         <- go_up_top
  if (!is.null(go_down_top))      sheets[["GO_ORA_down_top10"]]       <- go_down_top
  if (!is.null(go_gsea_pos))      sheets[["GO_GSEA_NESpos_top10"]]    <- go_gsea_pos
  if (!is.null(go_gsea_neg))      sheets[["GO_GSEA_NESneg_top10"]]    <- go_gsea_neg
  
  if (!is.null(kegg_up_top))      sheets[["KEGG_ORA_up_top10"]]       <- kegg_up_top
  if (!is.null(kegg_down_top))    sheets[["KEGG_ORA_down_top10"]]     <- kegg_down_top
  if (!is.null(kegg_gsea_pos))    sheets[["KEGG_GSEA_NESpos_top10"]]  <- kegg_gsea_pos
  if (!is.null(kegg_gsea_neg))    sheets[["KEGG_GSEA_NESneg_top10"]]  <- kegg_gsea_neg
  
  if (length(sheets) == 0) {
    message("No enrichment results found for ", contrast, " (no summary created).")
    next
  }
  
  # write Excel summary for this contrast
  summary_xlsx <- file.path(
    base_enrich_dir,
    contrast,
    paste0("macrophage_", contrast, "_enrichment_summary_top10.xlsx")
  )
  
  write_xlsx(sheets, path = summary_xlsx)
  message("Summary Excel written to: ", summary_xlsx)
  
  # small text summary
  summary_txt <- file.path(
    base_enrich_dir,
    contrast,
    paste0("macrophage_", contrast, "_enrichment_summary_report.txt")
  )
  
  lines <- c(
    paste0("Enrichment summary for contrast: ", contrast),
    "",
    paste0("GO ORA up file:   ", basename(go_up_tsv)),
    paste0("GO ORA down file: ", basename(go_down_tsv)),
    paste0("GO GSEA file:     ", basename(go_gsea_tsv)),
    paste0("KEGG ORA up file:   ", basename(kegg_up_tsv)),
    paste0("KEGG ORA down file: ", basename(kegg_down_tsv)),
    paste0("KEGG GSEA file:     ", basename(kegg_gsea_tsv)),
    "",
    "Top 10 terms for each available analysis have been saved to:",
    basename(summary_xlsx)
  )
  
  writeLines(lines, con = summary_txt)
  message("Text summary written to: ", summary_txt)
}

message("--------------------------------------------------")
message("Summary of enrichment finished for all contrasts.")

