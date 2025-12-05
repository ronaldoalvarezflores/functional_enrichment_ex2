# load required packages
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(readr)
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

for (contrast in contrasts) {
  message("--------------------------------------------------")
  message("Running GO enrichment for contrast: ", contrast)
  
  gene_dir <- file.path(base_enrich_dir, contrast, "gene_lists")
  go_dir   <- file.path(base_enrich_dir, contrast, "go")
  
  # create output directory if it does not exist
  if (!dir.exists(go_dir)) {
    dir.create(go_dir, recursive = TRUE)
  }
  
  # define input gene-list paths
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
  
  # check files exist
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
  
  # read gene lists
  up_genes        <- read_gene_list(up_file)
  down_genes      <- read_gene_list(down_file)
  background_genes <- read_gene_list(background_file)
  
  message("Number of up-regulated genes: ", length(up_genes))
  message("Number of down-regulated genes: ", length(down_genes))
  message("Number of background genes: ", length(background_genes))
  
  # sanity checks
  if (length(up_genes) < 5) {
    warning("Very few up-regulated genes for ", contrast,
            ", GO enrichment for up genes may not be informative.")
  }
  if (length(down_genes) < 5) {
    warning("Very few down-regulated genes for ", contrast,
            ", GO enrichment for down genes may not be informative.")
  }
  
  #--------------------
  # GO ORA for up genes
  #--------------------
  ego_up <- enrichGO(
    gene          = up_genes,
    universe      = background_genes,
    OrgDb         = org.Hs.eg.db,
    keyType       = "SYMBOL",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    readable      = TRUE
  )
  
  ego_up_df <- as.data.frame(ego_up)
  
  if (nrow(ego_up_df) > 0) {
    # write tables
    up_tsv  <- file.path(go_dir, paste0("macrophage_", contrast, "_GO_BP_up_results.tsv"))
    up_xlsx <- file.path(go_dir, paste0("macrophage_", contrast, "_GO_BP_up_results.xlsx"))
    
    write.table(
      ego_up_df,
      file = up_tsv,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
    
    write_xlsx(
      ego_up_df,
      path = up_xlsx
    )
    
    message("GO BP ORA results for UP genes written to TSV and XLSX for ", contrast)
    
    # dotplot with smaller text and wrapped labels
    p_up <- dotplot(ego_up, showCategory = 20, font.size = 8) +
      theme(
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8)
      ) +
      scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 40))
    
    up_pdf <- file.path(go_dir, paste0("macrophage_", contrast, "_GO_BP_up_dotplot.pdf"))
    pdf(up_pdf, width = 9, height = 7)
    print(p_up)
    dev.off()
    message("Dotplot for UP genes written to: ", up_pdf)
  } else {
    message("No significant GO BP terms for UP genes in contrast ", contrast)
  }
  
  #----------------------
  # GO ORA for down genes
  #----------------------
  ego_down <- enrichGO(
    gene          = down_genes,
    universe      = background_genes,
    OrgDb         = org.Hs.eg.db,
    keyType       = "SYMBOL",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    readable      = TRUE
  )
  
  ego_down_df <- as.data.frame(ego_down)
  
  if (nrow(ego_down_df) > 0) {
    # write tables
    down_tsv  <- file.path(go_dir, paste0("macrophage_", contrast, "_GO_BP_down_results.tsv"))
    down_xlsx <- file.path(go_dir, paste0("macrophage_", contrast, "_GO_BP_down_results.xlsx"))
    
    write.table(
      ego_down_df,
      file = down_tsv,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
    
    write_xlsx(
      ego_down_df,
      path = down_xlsx
    )
    
    message("GO BP ORA results for DOWN genes written to TSV and XLSX for ", contrast)
    
    # dotplot with smaller text and wrapped labels
    p_down <- dotplot(ego_down, showCategory = 20, font.size = 8) +
      theme(
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8)
      ) +
      scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 40))
    
    down_pdf <- file.path(go_dir, paste0("macrophage_", contrast, "_GO_BP_down_dotplot.pdf"))
    pdf(down_pdf, width = 9, height = 7)
    print(p_down)
    dev.off()
    message("Dotplot for DOWN genes written to: ", down_pdf)
  } else {
    message("No significant GO BP terms for DOWN genes in contrast ", contrast)
  }
}

message("--------------------------------------------------")
message("GO enrichment finished for all contrasts (with results if available).")
