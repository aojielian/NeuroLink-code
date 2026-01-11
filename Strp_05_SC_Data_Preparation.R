# ==============================================================================
# Step 05: Single-Cell Core Data Preparation (Real Data - Pseudobulk)
# Author: Aojie
# Goal: Generate high-quality input files for Figure 3, 4, and 5.
# ==============================================================================

setwd("/gpfs/hpc/home/lijc/lianaoj/autism_scRNA/NeuroLink")
if(!dir.exists("Input_For_Plots")) dir.create("Input_For_Plots")

library(Seurat)
library(Matrix)
library(data.table)
library(tidyverse)
library(DESeq2)

# 1. Load Turquoise Hubs (from Step 02) ----------------------------------------
load("Output_Step02/Target_Module_Genes.RData") 
# Variables: target_genes, hubs

# ==============================================================================
# 2. Process Velmeshev et al. (Science 2019)
# ==============================================================================
cat(">>> Processing Velmeshev 2019...\n")
vel_path <- "/gpfs/hpc/home/lijc/lianaoj/autism_scRNA/Velmeshev_scRNA"

# Read Matrix
expr <- fread(file.path(vel_path, "exprMatrix.tsv.gz"), data.table = F)
raw_genes <- expr[,1]
expr <- as.matrix(expr[,-1])
# Clean Gene Names (ENSG|Symbol -> Symbol)
clean_genes <- sapply(strsplit(raw_genes, "\\|"), function(x) if(length(x)>1) x[2] else x[1])
clean_genes <- make.unique(clean_genes)
rownames(expr) <- clean_genes

# Read Meta
meta <- fread(file.path(vel_path, "meta.tsv"), data.table = F)
rownames(meta) <- meta$cell

# Create Seurat
vel_seu <- CreateSeuratObject(counts = expr, meta.data = meta)
vel_seu <- NormalizeData(vel_seu)
vel_seu$Diagnosis <- ifelse(grepl("ASD", vel_seu$diagnosis), "ASD", "Control")
vel_seu$CellType <- vel_seu$cluster
rm(expr); gc()

# --- [A] Calculate Module Scores for Figure 3A ---
cat("   Calculating Module Scores...\n")
valid_genes <- intersect(target_genes, rownames(vel_seu))
vel_seu <- AddModuleScore(vel_seu, features = list(valid_genes), name = "Turquoise_Score")

# Save Score Data (For Figure 3A Violin)
score_data <- vel_seu@meta.data %>% select(CellType, Diagnosis, Turquoise_Score1)
write.csv(score_data, "Input_For_Plots/Velmeshev_CellType_Scores.csv")

# --- [B] Pseudobulk DE Analysis for L5/6 (For Figure 3C) ---
cat("   Running Pseudobulk for L5/6...\n")
target_cells <- grep("L5/6", unique(vel_seu$CellType), value = T)
seu_l56 <- subset(vel_seu, subset = CellType %in% target_cells)

# Aggregate by individual (Donor-level)
pb_counts <- AggregateExpression(seu_l56, group.by = "individual", assays = "RNA", return.seurat = FALSE)$RNA
sample_info <- seu_l56@meta.data %>%
  group_by(individual) %>%
  summarise(Diagnosis = unique(Diagnosis)) %>%
  column_to_rownames("individual")
sample_info$Diagnosis <- factor(sample_info$Diagnosis, levels = c("Control", "ASD"))

# DESeq2
dds <- DESeqDataSetFromMatrix(countData = round(pb_counts), colData = sample_info, design = ~ Diagnosis)
dds <- DESeq(dds, fitType='local')
res_pb <- as.data.frame(results(dds, contrast = c("Diagnosis", "ASD", "Control")))
res_pb$Gene <- rownames(res_pb)

# Save DE results (For Figure 3C Lollipop)
write.csv(res_pb, "Input_For_Plots/Velmeshev_L56_Pseudobulk_DEGs.csv")

# Save TSC2 specific data for Figure 3B
tsc2_res <- res_pb %>% filter(Gene == "TSC2")
write.csv(tsc2_res, "Input_For_Plots/TSC2_DonorLevel_Velmeshev.csv")

# Save the subset for Metabolic/TF analysis in later steps
saveRDS(seu_l56, "Input_For_Plots/Velmeshev_L56_Clean.rds")
rm(vel_seu, seu_l56); gc()

# ==============================================================================
# 3. Process PsychENCODE (Science 2024)
# ==============================================================================
cat("\n>>> Processing PsychENCODE 2024...\n")
pe_path <- "/gpfs/hpc/home/lijc/lianaoj/autism_scRNA/PsychENCODE_Science_2024"

pe_counts <- ReadMtx(
  mtx = file.path(pe_path, "counts_matrix.mtx.gz"),
  features = file.path(pe_path, "counts_features.tsv.gz"),
  cells = file.path(pe_path, "counts_barcodes.tsv.gz")
)
pe_seu <- CreateSeuratObject(counts = pe_counts)
pe_meta <- fread(file.path(pe_path, "meta.tsv"), data.table = F)
rownames(pe_meta) <- pe_meta[,1]
pe_seu <- AddMetaData(pe_seu, metadata = pe_meta)
pe_seu <- NormalizeData(pe_seu)

# Standardize Columns
pe_seu$Diagnosis <- ifelse(grepl("ASD", pe_seu$Diagnosis), "ASD", "Control")
pe_seu$CellType <- pe_seu$Subtype # Based on debug info
rm(pe_counts); gc()

# --- [C] Pseudobulk for TSC2 Validation ---
cat("   Running Pseudobulk for TSC2 validation...\n")
target_pe <- grep("L5|L6|Deep", unique(pe_seu$CellType), value = T)
seu_pe_sub <- subset(pe_seu, subset = CellType %in% target_pe)

# Individual based aggregation
pb_pe <- AggregateExpression(seu_pe_sub, group.by = "individual_ID", assays = "RNA", return.seurat = FALSE)$RNA
pe_info <- seu_pe_sub@meta.data %>%
  group_by(individual_ID) %>%
  summarise(Diagnosis = unique(Diagnosis)) %>%
  column_to_rownames("individual_ID")
pe_info$Diagnosis <- factor(pe_info$Diagnosis, levels = c("Control", "ASD"))

dds_pe <- DESeqDataSetFromMatrix(countData = round(pb_pe), colData = pe_info, design = ~ Diagnosis)
dds_pe <- DESeq(dds_pe, fitType='local')
res_pe <- as.data.frame(results(dds_pe, contrast = c("Diagnosis", "ASD", "Control")))
res_pe$Gene <- rownames(res_pe)

# Save result (For Figure 3B)
write.csv(res_pe %>% filter(Gene == "TSC2"), "Input_For_Plots/TSC2_DonorLevel_PsychENCODE.csv")

cat("\n>>> Step 05 Finished. All input files generated in Input_For_Plots/.\n")
