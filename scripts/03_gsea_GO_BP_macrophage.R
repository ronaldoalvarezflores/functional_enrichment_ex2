# load required packages
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(readr)
  library(dplyr)
  library(writexl)
  library(ggplot2)
  library(enrichplot)
})

# define contrasts to process
contrasts <- c(
  "IFNg_vs_naive",
  "IFNgSL1344_vs_naive",
  "SL1344_vs_naive"
)

base_enrich_dir <- file.path("results", "enrichment")

for (contrast in contrasts) {
  message("--------------------------------------------------")
  message("Running GO GSEA for contrast: ", contrast)
  
  # cleaned DESeq2 results created by script 01
  clean_file <- file.path(
    "data",
    paste0("deseq2_macrophage_", contrast, "_results_annotated_clean.csv")
  )
  
  if (!file.exists(clean_file)) {
    warning("Cleaned DESeq2 file not found for ", contrast, ": ", clean_file,
            ". Skipping this contrast.")
    next
  }
  
  # output directory for GO results
  go_dir <- file.path(base_enrich_dir, contrast, "go")
  if (!dir.exists(go_dir)) {
    dir.create(go_dir, recursive = TRUE)
  }
  
  # read cleaned DESeq2 results
  res_clean <- read_csv(clean_file, show_col_types = FALSE)
  
  message("Rows in cleaned DESeq2 table: ", nrow(res_clean))
  
  # keep rows with non-missing SYMBOL and log2FoldChange
  res_clean <- res_clean %>%
    filter(!is.na(SYMBOL)) %>%
    filter(!is.na(log2FoldChange))
  
  message("Rows after removing NA in SYMBOL/log2FoldChange: ", nrow(res_clean))
  
  # remove duplicated SYMBOL keeping lowest padj
  res_clean <- res_clean %>%
    arrange(padj) %>%
    distinct(SYMBOL, .keep_all = TRUE)
  
  message("Rows after removing duplicated SYMBOL: ", nrow(res_clean))
  
  # map gene symbols to Entrez IDs
  symbol_to_entrez <- bitr(
    res_clean$SYMBOL,
    fromType = "SYMBOL",
    toType   = "ENTREZID",
    OrgDb    = org.Hs.eg.db
  )
  
  if (nrow(symbol_to_entrez) == 0) {
    warning("No SYMBOL -> Entrez mapping found for contrast ", contrast,
            ". Skipping GSEA.")
    next
  }
  
  # merge Entrez IDs back to results table
  res_merged <- res_clean %>%
    inner_join(symbol_to_entrez, by = "SYMBOL")
  
  message("Rows after merging with Entrez IDs: ", nrow(res_merged))
  
  # create ranked gene list (names = Entrez IDs, values = log2FoldChange)
  gene_list <- res_merged$log2FoldChange
  names(gene_list) <- res_merged$ENTREZID
  
  # sort in decreasing order (required for GSEA)
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  message("Number of genes in ranked list: ", length(gene_list))
  
  # run GSEA for GO Biological Process
  gsea_go_bp <- gseGO(
    geneList      = gene_list,
    OrgDb         = org.Hs.eg.db,
    ont           = "BP",
    minGSSize     = 10,
    maxGSSize     = 500,
    pvalueCutoff  = 0.05,
    verbose       = FALSE
  )
  
  gsea_go_bp_df <- as.data.frame(gsea_go_bp)
  
  if (nrow(gsea_go_bp_df) > 0) {
    # write TSV and XLSX
    gsea_tsv  <- file.path(go_dir, paste0("macrophage_", contrast, "_GO_BP_gsea_results.tsv"))
    gsea_xlsx <- file.path(go_dir, paste0("macrophage_", contrast, "_GO_BP_gsea_results.xlsx"))
    
    write.table(
      gsea_go_bp_df,
      file = gsea_tsv,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
    
    write_xlsx(
      gsea_go_bp_df,
      path = gsea_xlsx
    )
    
    message("GSEA GO BP results written to TSV and XLSX for ", contrast)
    
    # ridgeplot with smaller text
    p_ridge <- ridgeplot(gsea_go_bp, showCategory = 20) +
      theme(
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8)
      )
    
    gsea_pdf <- file.path(go_dir, paste0("macrophage_", contrast, "_GO_BP_gsea_ridgeplot.pdf"))
    pdf(gsea_pdf, width = 9, height = 7)
    print(p_ridge)
    dev.off()
    message("GSEA GO BP ridgeplot written to: ", gsea_pdf)
  } else {
    message("No significant GO BP terms found by GSEA for contrast ", contrast)
  }
}

message("--------------------------------------------------")
message("GO GSEA finished for all contrasts (with results if available).")
