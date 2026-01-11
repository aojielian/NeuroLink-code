# ==============================================================================
# Project: NeuroLink
# Step 02: WGCNA Network Construction and Genetic Anchoring
# Author: Aojie
# ==============================================================================

rm(list = ls())
setwd("/Users/aojie/PROJECTs/NeuroLink")

# 1. Load Libraries ------------------------------------------------------------
suppressMessages({
  library(WGCNA)
  library(tidyverse)
  library(magrittr)
})

# Enable multi-threading for WGCNA
allowWGCNAThreads(nThreads = 4) 

if(!dir.exists("Output_Step02")) dir.create("Output_Step02")

# 2. Load Data from Step 01 ----------------------------------------------------
cat(">>> Loading processed discovery data (GSE102741)...\n")
load("Output_Step01/GSE102741_Discovery_Processed.RData")
# Objects: datExpr_discovery (Gene x Sample), meta_discovery

# WGCNA requires: row = sample, col = gene
datExpr <- t(datExpr_discovery)
cat("    Matrix dimensions:", dim(datExpr)[1], "samples x", dim(datExpr)[2], "genes\n")

# Prepare Traits (ASD=1, Control=0)
traits <- meta_discovery %>%
  mutate(ASD_Status = ifelse(diagnosis == "ASD", 1, 0)) %>%
  dplyr::select(ASD_Status)
rownames(traits) <- rownames(datExpr)

# 3. Soft Thresholding (Pick Beta) ---------------------------------------------
cat(">>> Calculating soft-thresholding powers...\n")
powers <- c(c(1:10), seq(from = 12, to = 20, by = 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 3)

# 4. Network Construction ------------------------------------------------------
# Pick power based on R^2 > 0.85 or manual override
softPower <- sft$powerEstimate
if(is.na(softPower)) softPower <- 16 # Empirical fallback for signed networks

cat(">>> Constructing signed network with power:", softPower, "\n")
net <- blockwiseModules(datExpr, power = softPower,
                        TOMType = "signed", 
                        minModuleSize = 30,
                        reassignThreshold = 0, 
                        mergeCutHeight = 0.25,
                        numericLabels = FALSE, 
                        pamRespectsDendro = FALSE,
                        saveTOMs = FALSE, 
                        verbose = 3)

moduleColors <- net$colors
MEs0 <- moduleEigengenes(datExpr, moduleColors)$eigengenes
MEs <- orderMEs(MEs0)

# 5. Module-Trait Correlation --------------------------------------------------
cat(">>> Calculating module-trait relationships...\n")
moduleTraitCor <- cor(MEs, traits, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nrow(datExpr))

# 6. Genetic Anchoring with SFARI ----------------------------------------------
cat(">>> Loading real SFARI risk genes from local path...\n")
sfari_file <- "/Users/aojie/Desktop/safari.genes.Sand1.txt"
sfari_raw <- read.table(sfari_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
sfari_genes <- unique(sfari_raw[[1]]) # Assume first column is Symbol

cat(">>> Running Fisher's Exact Test for each module...\n")
all_bg_genes <- colnames(datExpr)
enrich_results <- list()

for(mod in unique(moduleColors)) {
  if(mod == "grey") next
  mod_genes <- colnames(datExpr)[moduleColors == mod]
  
  overlap <- length(intersect(mod_genes, sfari_genes))
  n_mod <- length(mod_genes)
  n_sfari <- length(sfari_genes)
  n_total <- length(all_bg_genes)
  
  # Contingency Table
  mat <- matrix(c(overlap, n_mod - overlap, 
                  n_sfari - overlap, n_total - n_mod - n_sfari + overlap), 
                nrow = 2)
  ft <- fisher.test(mat, alternative = "greater")
  
  enrich_results[[mod]] <- data.frame(
    Module = mod,
    Pval = ft$p.value,
    OR = ft$estimate,
    Overlap = overlap
  )
}

enrich_df <- bind_rows(enrich_results) %>% arrange(Pval)
print(head(enrich_df))

# 7. Hub Gene Extraction (kME) -------------------------------------------------
# Based on Step 6, we know 'turquoise' is the target
target_mod <- "turquoise"
cat(">>> Extracting hubs for module:", target_mod, "\n")

datKME <- signedKME(datExpr, MEs)
kme_col <- paste0("kME", target_mod)
target_genes <- colnames(datExpr)[moduleColors == target_mod]

gene_kmes <- datKME[target_genes, kme_col]
names(gene_kmes) <- target_genes
hubs <- sort(gene_kmes[gene_kmes > 0.8], decreasing = TRUE)

# 8. Save Final Results --------------------------------------------------------
cat(">>> Saving results to Output_Step02...\n")
save(datExpr, traits, sft, net, moduleColors, MEs, moduleTraitCor, moduleTraitPvalue, 
     enrich_df, target_mod, target_genes, hubs, datKME,
     file = "Output_Step02/02_WGCNA_Result_Final.RData")

save(target_genes, hubs, target_mod, file = "Output_Step02/Target_Module_Genes.RData")

write.csv(enrich_df, "Output_Step02/Module_SFARI_Enrichment.csv", row.names = FALSE)
write.csv(data.frame(Gene=names(hubs), kME=hubs), "Output_Step02/Hub_Genes_List.csv", row.names = FALSE)

cat(">>> Step 02 Complete!\n")
