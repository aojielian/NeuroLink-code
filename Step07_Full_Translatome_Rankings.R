# ==============================================================================
# Project: NeuroLink
# Script: Step07_Full_Translatome_Rankings_v2.R
# Goal: Calculate Genome-wide Translational Efficiency (ΔTE) using edgeR
# Fix: Resolved dplyr/AnnotationDbi select() conflict
# ==============================================================================

rm(list = ls())
setwd("/Users/aojie/PROJECTs/NeuroLink")

suppressMessages({
  library(edgeR)
  library(tidyverse)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

if(!dir.exists("Output_Step07")) dir.create("Output_Step07")

# 1. Metadata Reconstruction
cat(">>> Setting up metadata...\n")
meta_df <- data.frame(
  SampleID = c(
    "GSM7664327", "GSM7664328", "GSM7664329", "GSM7664330", "GSM7664331", "GSM7664332",
    "GSM7664339", "GSM7664340", "GSM7664341", "GSM7664342", "GSM7664343", "GSM7664344"
  ),
  Genotype = c(rep("WT", 6), rep("KO", 6)),
  Type = rep(c("Total", "Polysome"), 6)
)
rownames(meta_df) <- meta_df$SampleID

# 2. Load Raw Counts
cat(">>> Loading raw count matrix...\n")
local_file <- "GSE239412_raw_counts_GRCh38.p13_NCBI.tsv.gz"
if(!file.exists(local_file)) stop("Raw count file not found: ", local_file)

raw_counts <- read.table(local_file, header = TRUE, row.names = 1, check.names = FALSE)

# 3. Gene ID Conversion (Entrez to Symbol)
cat(">>> Converting Entrez IDs to Symbols...\n")
gene_symbols <- AnnotationDbi::mapIds(org.Hs.eg.db, 
                                     keys = rownames(raw_counts), 
                                     column = "SYMBOL", 
                                     keytype = "ENTREZID", 
                                     multiVals = "first")

valid_idx <- !is.na(gene_symbols)
raw_counts <- raw_counts[valid_idx, ]
raw_counts$Symbol <- gene_symbols[valid_idx]

cat(">>> Aggregating duplicate gene symbols...\n")
clean_counts <- raw_counts %>%
  group_by(Symbol) %>%
  summarise(across(everything(), \(x) mean(x, na.rm = TRUE))) %>%
  column_to_rownames("Symbol")

common_samples <- intersect(meta_df$SampleID, colnames(clean_counts))
counts_final <- clean_counts[, common_samples]
meta_final <- meta_df[common_samples, ]

# 4. Differential Expression Function
run_full_de <- function(data_type) {
  cat(">>> Analyzing all genes in", data_type, "fraction...\n")
  
  samps <- rownames(meta_final)[meta_final$Type == data_type]
  sub_counts <- counts_final[, samps]
  sub_group <- factor(meta_final[samps, "Genotype"], levels = c("WT", "KO"))
  
  y <- DGEList(counts = sub_counts, group = sub_group)
  y <- calcNormFactors(y)
  design <- model.matrix(~sub_group)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  qlf <- glmQLFTest(fit) 
  
  res <- as.data.frame(topTags(qlf, n = Inf)$table)
  res$Gene <- rownames(res)
  return(res)
}

# 5. Execute and Calculate Delta TE
res_total <- run_full_de("Total")
res_poly  <- run_full_de("Polysome")

cat(">>> Merging results and calculating ΔTE...\n")

# Use explicit dplyr::select to avoid the AnnotationDbi conflict
df_te_full <- inner_join(
  res_total %>% dplyr::select(Gene, LogFC_Total = logFC, Pval_Total = PValue),
  res_poly  %>% dplyr::select(Gene, LogFC_Poly = logFC, Pval_Poly = PValue),
  by = "Gene"
)

# Delta TE calculation
df_te_full$TE_Change <- df_te_full$LogFC_Poly - df_te_full$LogFC_Total

# 6. Save results
write.csv(df_te_full, "Output_Step07/Translatome_GenomeWide_TE.csv", row.names = FALSE)

cat(">>> SUCCESS: Genome-wide TE rankings generated.\n")
cat(">>> Result saved to: Output_Step07/Translatome_GenomeWide_TE.csv\n")
cat(">>> Total valid genes in final list:", nrow(df_te_full), "\n")
