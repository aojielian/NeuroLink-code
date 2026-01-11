# ==============================================================================
# Step 08: TSC2-Mutant Organoid Data Preparation (Bulk & SC)
# Author: Aojie
# Goal: Causal proof of TSC2 deficiency in human neural tissue.
# ==============================================================================

setwd("/gpfs/hpc/home/lijc/lianaoj/autism_scRNA/NeuroLink")
library(Seurat); library(DESeq2); library(edgeR); library(tidyverse)

# 1. Part A: Bulk Organoid (GSE247367) -----------------------------------------
cat(">>> Processing Bulk Organoid (GSE247367)...\n")
bulk_counts <- read.csv("GSE247367_raw_read_counts.csv", row.names = 1, check.names = FALSE)

# Meta from column names
sample_info <- data.frame(SampleID = colnames(bulk_counts)) %>%
  mutate(
    Genotype = factor(ifelse(grepl("^CTRL", SampleID), "Control", "TSC_Mutant"), levels = c("Control", "TSC_Mutant")),
    Day = factor(str_extract(SampleID, "Day\\d+"))
  )

# GLM with Day as Covariate
dge <- DGEList(counts = bulk_counts, group = sample_info$Genotype)
dge <- calcNormFactors(dge)
design <- model.matrix(~ Day + Genotype, data = sample_info)
dge <- estimateDisp(dge, design)
fit <- glmQLFit(dge, design)
res_bulk <- topTags(glmQLFTest(fit, coef = "GenotypeTSC_Mutant"), n = Inf)$table
res_bulk$Gene <- rownames(res_bulk)

write.csv(res_bulk, "Input_For_Plots/Organoid_Bulk_Full_Stats.csv")

# 2. Part B: Single-Cell Organoid (GSE247368) -----------------------------------
cat(">>> Processing Single-cell Organoid (GSE247368)...\n")
# Note: Assuming seu_neu (Excitatory Neurons) from previous steps is saved as RDS
# If not, this part requires loading the 12 .h5 files as done in Step 14B.

# For reproducibility, we provide the Pseudobulk logic here:
# (Assuming seu_neu is loaded)
# seu_neu <- readRDS("seu_neu_organoid.rds") 

# Aggregate by SampleID (Donor-level)
pb_counts <- AggregateExpression(seu_neu, group.by = "SampleID", assays = "RNA", return.seurat = FALSE)$RNA

# Build Metadata for SC
sc_meta_pb <- data.frame(SampleID = colnames(pb_counts)) %>%
  mutate(Genotype = factor(ifelse(grepl("CTRL", SampleID), "Control", "TSC_Mutant"), levels = c("Control", "TSC_Mutant"))) %>%
  column_to_rownames("SampleID")

# DESeq2 for SC Pseudobulk
dds_sc <- DESeqDataSetFromMatrix(countData = round(pb_counts), colData = sc_meta_pb, design = ~ Genotype)
dds_sc <- DESeq(dds_sc, fitType='local')
res_sc_pb <- as.data.frame(results(dds_sc))
res_sc_pb$Gene <- rownames(res_sc_pb)

write.csv(res_sc_pb, "Input_For_Plots/Organoid_SC_Pseudobulk_Stats.csv")
cat(">>> Step 08 Data Ready. Check Input_For_Plots/.\n")
