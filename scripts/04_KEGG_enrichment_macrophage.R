# load required packages
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(readr)
  library(dplyr)
  library(writexl)
  library(ggplot2)
  library(stringr)
})

# define contrasts to process
contrasts <- c(
  "IFNg_vs_naive",
  "IFNgSL1344_vs_naive",
  "SL1344_vs_naive"
)

base_enrich_dir <- file.path("results", "enrichment")

# helper function to read gene lists (one symbol per line)
read_gene_list <- function(path) {
  # read one gene symbol per line
  genes <- read_lines(path)
  # remove empty strings and duplicates
  genes <- unique(genes[genes != ""])
  return(genes)
}

# helper function to map SYMBOL to Entrez IDs
map_symbols_to_entrez <- function(symbols_vec) {
  mapping <- bitr(
    symbols_vec,
    fromType = "SYMBOL",
    toType   = "ENTREZID",
    OrgDb    = org.Hs.eg.db
  )
  unique(mapping$ENTREZID)
}

for (contrast in contrasts) {
  message("--------------------------------------------------")
  message("Running KEGG enrichment for contrast: ", contrast)
  
  gene_dir <- file.path(base_enrich_dir, contrast, "gene_lists")
  kegg_dir <- file.path(base_enrich_dir, contrast, "kegg")
  
  # create output directory if it does not exist
  if (!dir.exists(kegg_dir)) {
    dir.create(kegg_dir, recursive = TRUE)
  }
  
  # input gene-list paths (SYMBOL)
  up_file <- file.path(
    gene_dir,
    paste0("macrophage_", contrast, "_up_genes_symbol.txt")
  )
  down_file <- file.path(
    gene_dir,
    paste0("macrophage_", contrast, "_down_genes_symbol.txt")
  )
  background_file <- file.path(
    gene_dir,
    paste0("macrophage_", contrast, "_background_genes_symbol.txt")
  )
  
  # check existence
  if (!file.exists(up_file)) {
    warning("Up gene list not found for ", contrast, ". Skipping.")
    next
  }
  if (!file.exists(down_file)) {
    warning("Down gene list not found for ", contrast, ". Skipping.")
    next
  }
  if (!file.exists(background_file)) {
    warning("Background gene list not found for ", contrast, ". Skipping.")
    next
  }
  
  # read SYMBOL gene lists
  up_symbols   <- read_gene_list(up_file)
  down_symbols <- read_gene_list(down_file)
  bg_symbols   <- read_gene_list(background_file)
  
  message("Number of up-regulated SYMBOLs: ", length(up_symbols))
  message("Number of down-regulated SYMBOLs: ", length(down_symbols))
  message("Number of background SYMBOLs: ", length(bg_symbols))
  
  # map to Entrez IDs
  up_entrez   <- map_symbols_to_entrez(up_symbols)
  down_entrez <- map_symbols_to_entrez(down_symbols)
  bg_entrez   <- map_symbols_to_entrez(bg_symbols)
  
  message("Number of up-regulated Entrez IDs: ", length(up_entrez))
  message("Number of down-regulated Entrez IDs: ", length(down_entrez))
  message("Number of background Entrez IDs: ", length(bg_entrez))
  
  #========================
  # 1) KEGG ORA (enrichKEGG)
  #========================
  
  # KEGG ORA for up-regulated genes
  ekegg_up <- enrichKEGG(
    gene          = up_entrez,
    universe      = bg_entrez,
    organism      = "hsa",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05
  )
  
  ekegg_up_df <- as.data.frame(ekegg_up)
  
  if (nrow(ekegg_up_df) > 0) {
    up_tsv  <- file.path(kegg_dir, paste0("macrophage_", contrast, "_KEGG_up_results.tsv"))
    up_xlsx <- file.path(kegg_dir, paste0("macrophage_", contrast, "_KEGG_up_results.xlsx"))
    
    write.table(
      ekegg_up_df,
      file = up_tsv,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
    
    write_xlsx(
      ekegg_up_df,
      path = up_xlsx
    )
    
    message("KEGG ORA results for UP genes written to TSV and XLSX for ", contrast)
    
    # dotplot for up genes
    p_up <- dotplot(ekegg_up, showCategory = 20, font.size = 8) +
      theme(
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8)
      ) +
      scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 40))
    
    up_pdf <- file.path(kegg_dir, paste0("macrophage_", contrast, "_KEGG_up_dotplot.pdf"))
    pdf(up_pdf, width = 9, height = 7)
    print(p_up)
    dev.off()
    message("KEGG dotplot for UP genes written to: ", up_pdf)
  } else {
    message("No significant KEGG pathways for UP genes in contrast ", contrast)
  }
  
  # KEGG ORA for down-regulated genes
  ekegg_down <- enrichKEGG(
    gene          = down_entrez,
    universe      = bg_entrez,
    organism      = "hsa",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05
  )
  
  ekegg_down_df <- as.data.frame(ekegg_down)
  
  if (nrow(ekegg_down_df) > 0) {
    down_tsv  <- file.path(kegg_dir, paste0("macrophage_", contrast, "_KEGG_down_results.tsv"))
    down_xlsx <- file.path(kegg_dir, paste0("macrophage_", contrast, "_KEGG_down_results.xlsx"))
    
    write.table(
      ekegg_down_df,
      file = down_tsv,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
    
    write_xlsx(
      ekegg_down_df,
      path = down_xlsx
    )
    
    message("KEGG ORA results for DOWN genes written to TSV and XLSX for ", contrast)
    
    # dotplot for down genes
    p_down <- dotplot(ekegg_down, showCategory = 20, font.size = 8) +
      theme(
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8)
      ) +
      scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 40))
    
    down_pdf <- file.path(kegg_dir, paste0("macrophage_", contrast, "_KEGG_down_dotplot.pdf"))
    pdf(down_pdf, width = 9, height = 7)
    print(p_down)
    dev.off()
    message("KEGG dotplot for DOWN genes written to: ", down_pdf)
  } else {
    message("No significant KEGG pathways for DOWN genes in contrast ", contrast)
  }
  
  #========================
  # 2) KEGG GSEA (gseKEGG)
  #========================
  
  # cleaned DESeq2 results from script 01
  clean_file <- file.path(
    "data",
    paste0("deseq2_macrophage_", contrast, "_results_annotated_clean.csv")
  )
  
  if (!file.exists(clean_file)) {
    warning("Cleaned DESeq2 file not found for GSEA in contrast ", contrast,
            ": ", clean_file)
    next
  }
  
  res_clean <- read_csv(clean_file, show_col_types = FALSE)
  
  # keep rows with non-missing SYMBOL and log2FoldChange
  res_clean <- res_clean %>%
    filter(!is.na(SYMBOL)) %>%
    filter(!is.na(log2FoldChange)) %>%
    arrange(padj) %>%
    distinct(SYMBOL, .keep_all = TRUE)
  
  # map SYMBOL to Entrez for ranked list
  symbol_to_entrez <- bitr(
    res_clean$SYMBOL,
    fromType = "SYMBOL",
    toType   = "ENTREZID",
    OrgDb    = org.Hs.eg.db
  )
  
  if (nrow(symbol_to_entrez) == 0) {
    warning("No SYMBOL -> Entrez mapping for ranked list in contrast ", contrast,
            ". Skipping KEGG GSEA.")
    next
  }
  
  res_merged <- res_clean %>%
    inner_join(symbol_to_entrez, by = "SYMBOL")
  
  gene_list <- res_merged$log2FoldChange
  names(gene_list) <- res_merged$ENTREZID
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  message("Number of genes in ranked list for KEGG GSEA (", contrast, "): ",
          length(gene_list))
  
  gsea_kegg <- gseKEGG(
    geneList     = gene_list,
    organism     = "hsa",
    minGSSize    = 10,
    maxGSSize    = 500,
    pvalueCutoff = 0.05,
    verbose      = FALSE
  )
  
  gsea_kegg_df <- as.data.frame(gsea_kegg)
  
  if (nrow(gsea_kegg_df) > 0) {
    gsea_tsv  <- file.path(kegg_dir, paste0("macrophage_", contrast, "_KEGG_gsea_results.tsv"))
    gsea_xlsx <- file.path(kegg_dir, paste0("macrophage_", contrast, "_KEGG_gsea_results.xlsx"))
    
    write.table(
      gsea_kegg_df,
      file = gsea_tsv,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
    
    write_xlsx(
      gsea_kegg_df,
      path = gsea_xlsx
    )
    
    message("KEGG GSEA results written to TSV and XLSX for ", contrast)
    
    # ridgeplot
    p_ridge <- ridgeplot(gsea_kegg, showCategory = 20) +
      theme(
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8)
      )
    
    gsea_pdf <- file.path(kegg_dir, paste0("macrophage_", contrast, "_KEGG_gsea_ridgeplot.pdf"))
    pdf(gsea_pdf, width = 9, height = 7)
    print(p_ridge)
    dev.off()
    message("KEGG GSEA ridgeplot written to: ", gsea_pdf)
  } else {
    message("No significant KEGG pathways found by GSEA for contrast ", contrast)
  }
}

message("--------------------------------------------------")
message("KEGG enrichment finished for all contrasts (with results if available).")
