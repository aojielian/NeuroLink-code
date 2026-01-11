# ==============================================================================
# Step 07: Translatome (Polysome Profiling) Data Preparation
# Author: Aojie
# Goal: Generate Log2FC for Transcriptome and Translatome to calculate Delta TE.
# ==============================================================================

setwd("/gpfs/hpc/home/lijc/lianaoj/autism_scRNA/NeuroLink")
library(edgeR)
library(tidyverse)
library(org.Hs.eg.db)

if(!dir.exists("Input_For_Plots")) dir.create("Input_For_Plots")

# 1. Load Original Hub Genes ---------------------------------------------------
load("Output_Step02/Target_Module_Genes.RData") 
# target_genes, hubs

# 2. Read Local Count Data -----------------------------------------------------
cat(">>> Reading GSE239412 counts...\n")
file_path <- "GSE239412_raw_counts_GRCh38.p13_NCBI.tsv.gz"
raw_counts <- read.table(file_path, header = TRUE, row.names = 1, check.names = FALSE)

# 3. ID Conversion (Entrez to Symbol) ------------------------------------------
gene_symbols <- mapIds(org.Hs.eg.db, keys = rownames(raw_counts), column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")
raw_counts <- raw_counts[!is.na(gene_symbols), ]
rownames(raw_counts) <- gene_symbols[!is.na(gene_symbols)]
# Aggregate duplicates
raw_counts <- limma::avereps(raw_counts)

# 4. Manual Metadata Construction (Based on GSM info) --------------------------
meta <- data.frame(
  SampleID = colnames(raw_counts),
  Genotype = ifelse(grepl("TSC1null", colnames(raw_counts)) | colnames(raw_counts) %in% c("GSM7664339", "GSM7664340", "GSM7664342", "GSM7664343", "GSM7664344"), "KO", "WT"),
  Type = ifelse(grepl("Poly", colnames(raw_counts)) | as.numeric(gsub("GSM","",colnames(raw_counts))) %% 2 == 0, "Polysome", "Total"),
  Treatment = ifelse(grepl("Rapamycin", colnames(raw_counts)), "Rapa", "DMSO")
)
rownames(meta) <- meta$SampleID

# Filter: Only use DMSO (basal state) to see the effect of TSC1 loss
meta_basal <- meta %>% filter(Treatment == "DMSO")
counts_basal <- raw_counts[, rownames(meta_basal)]

# 5. Differential Expression (KO vs WT) ----------------------------------------
run_de <- function(cnts, mta, type_filter) {
  samps <- rownames(mta)[mta$Type == type_filter]
  sub_counts <- cnts[, samps]
  sub_group <- factor(mta[samps, "Genotype"], levels = c("WT", "KO"))
  
  dge <- DGEList(counts = sub_counts, group = sub_group)
  dge <- calcNormFactors(dge)
  design <- model.matrix(~sub_group)
  dge <- estimateDisp(dge, design)
  fit <- glmQLFit(dge, design)
  res <- topTags(glmQLFTest(fit), n = Inf)$table
  res$Gene <- rownames(res)
  return(res)
}

res_total <- run_de(counts_basal, meta_basal, "Total")
res_poly  <- run_de(counts_basal, meta_basal, "Polysome")

# 6. Calculate Delta TE --------------------------------------------------------
te_df <- merge(res_total[,c("Gene","logFC","PValue")], 
               res_poly[,c("Gene","logFC","PValue")], 
               by="Gene", suffixes = c("_Total", "_Poly"))

# Delta TE = Log2FC_Poly - Log2FC_Total
te_df$Delta_TE <- te_df$logFC_Poly - te_df$logFC_Total

# Filter for our Hub Genes
final_te_input <- te_df %>% filter(Gene %in% target_genes)

write.csv(final_te_input, "Input_For_Plots/Translatome_TE_Results.csv", row.names = FALSE)
cat(">>> Step 07 Data Ready: Input_For_Plots/Translatome_TE_Results.csv\n")
