# ==============================================================================
# Project: NeuroLink (ASD Multi-Omics Analysis)
# Step 01: Separate Bulk Data Preprocessing (Discovery vs Validation Strategy)
# Author: Aojie
# Date: 2025-01-01
# Description: 
#   - Process GSE102741 as Discovery Cohort (for WGCNA)
#   - Process GSE64018 as Validation Cohort (for cross-cohort verification)
# ==============================================================================

rm(list = ls()) 
setwd("/Users/aojie/PROJECTs/NeuroLink") 

# 1. Load Libraries ------------------------------------------------------------
suppressMessages({
  library(GEOquery)
  library(edgeR)
  library(limma)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(tidyverse)
})

if(!dir.exists("Output_Step01")) dir.create("Output_Step01")

# 2. Helper Functions ----------------------------------------------------------

# Function A: ID Conversion and Duplicates Aggregation (Entrez/Ensembl -> Symbol)
transID_and_aggregate <- function(counts_matrix, id_type) {
  genes <- rownames(counts_matrix)
  # Explicitly use AnnotationDbi::select to avoid namespace conflicts
  map <- AnnotationDbi::select(org.Hs.eg.db, keys = genes, columns = "SYMBOL", keytype = id_type)
  map <- map[!is.na(map$SYMBOL), ]
  
  counts_sub <- counts_matrix[map[,1], ]
  cat(paste0("   Mapping successful. Aggregating ", nrow(counts_sub), " rows to unique Symbols...\n"))
  
  # Use limma::avereps to handle many-to-one mapping by taking the mean
  clean_counts <- limma::avereps(counts_sub, ID = map$SYMBOL)
  return(as.data.frame(clean_counts))
}

# Function B: Normalization Pipeline (Filter -> TMM -> Voom)
process_dataset <- function(counts_df, diagnosis_vec, prefix) {
  cat(paste0(">>> Normalizing ", prefix, "...\n"))
  
  group <- factor(diagnosis_vec, levels = c("Control", "ASD"))
  
  # Filter low-expression genes (CPM > 1 in at least 20% of samples)
  keep <- rowSums(edgeR::cpm(counts_df) > 1) >= (0.2 * ncol(counts_df))
  counts_filt <- counts_df[keep, ]
  cat(paste0("   Genes remaining after filtering: ", nrow(counts_filt), "\n"))
  
  # TMM Normalization
  dge <- DGEList(counts = counts_filt, group = group)
  dge <- calcNormFactors(dge, method = "TMM")
  
  # Voom transformation for log2-scale expression values
  v <- voom(dge, design = model.matrix(~group), plot = FALSE)
  
  return(list(E = v$E, targets = group)) 
}

# Function C: Core ID Extraction (Specific for GSE64018 formatting)
extract_core_id <- function(x) {
  matches <- regmatches(x, regexpr("(AN|UMB)[0-9]+", x))
  if(length(matches) == 0) return(NA)
  return(matches)
}

# 3. Process Discovery Cohort: GSE102741 ---------------------------------------
cat("\n===========================================================\n")
cat("Starting Part 1: Discovery Cohort (GSE102741)\n")
cat("===========================================================\n")

# Read raw counts (NCBI Entrez ID)
cat("Reading counts...\n")
file_102741 <- "/Users/aojie/PROJECTs/ASD/GEO_RDS/GSE102741_raw_counts_GRCh38.p13_NCBI.tsv.gz"
counts_102741 <- read.table(file_102741, header = T, row.names = 1, check.names = F)

# Fetch Metadata
cat("Fetching metadata via GEOquery...\n")
gse1 <- getGEO("GSE102741", GSEMatrix = TRUE, getGPL = FALSE)[[1]]
meta_raw_1 <- pData(gse1)

# Auto-detect diagnosis column
meta_char <- as.data.frame(lapply(meta_raw_1, as.character), stringsAsFactors=FALSE)
target_col <- NULL
for(col in colnames(meta_char)) {
  vals <- meta_char[[col]]
  if(any(grepl("Autism|ASD", vals, ignore.case = T)) & any(grepl("Control", vals, ignore.case = T))) {
    target_col <- col
    break
  }
}
cat(paste0("Detected Diagnosis Column: ", target_col, "\n"))

meta_1 <- meta_raw_1 %>%
  dplyr::select(geo_accession, raw_diagnosis = all_of(target_col)) %>%
  mutate(diagnosis = case_when(
    grepl("Autism|ASD", raw_diagnosis, ignore.case = TRUE) ~ "ASD",
    grepl("Control", raw_diagnosis, ignore.case = TRUE) ~ "Control",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(diagnosis))

# Align samples
common_1 <- intersect(colnames(counts_102741), rownames(meta_1))
counts_102741 <- counts_102741[, common_1]
meta_1 <- meta_1[common_1, ]
cat(paste0("Aligned Samples: ", ncol(counts_102741), "\n"))

# ID Conversion (ENTREZID -> SYMBOL)
cat("Converting Entrez IDs...\n")
counts_102741_sym <- transID_and_aggregate(counts_102741, "ENTREZID")

# Normalization
res_102741 <- process_dataset(counts_102741_sym, meta_1$diagnosis, "GSE102741")

# Save Output
datExpr_discovery <- res_102741$E
meta_discovery    <- meta_1
save(datExpr_discovery, meta_discovery, file = "Output_Step01/GSE102741_Discovery_Processed.RData")


# 4. Process Validation Cohort: GSE64018 ----------------------------------------
cat("\n===========================================================\n")
cat("Starting Part 2: Validation Cohort (GSE64018)\n")
cat("===========================================================\n")

# Read raw counts (Ensembl ID)
cat("Reading counts...\n")
file_64018 <- "/Users/aojie/PROJECTs/ASD/GEO_RDS/GSE64018_countlevel_12asd_12ctl.txt.gz"
counts_64018 <- read.table(file_64018, header = T, row.names = 1, check.names = F)
rownames(counts_64018) <- gsub("\\..*", "", rownames(counts_64018)) # Remove Ensembl version dots

# Fetch Metadata
cat("Fetching metadata via GEOquery...\n")
gse2 <- getGEO("GSE64018", GSEMatrix = TRUE, getGPL = FALSE)[[1]]
meta_raw_2 <- pData(gse2)

# Sample ID Matching using Regex
cat("Matching sample IDs using regex...\n")
counts_ids <- sapply(colnames(counts_64018), extract_core_id)
meta_ids   <- sapply(meta_raw_2$title, extract_core_id)
match_indices <- match(counts_ids, meta_ids)

if(any(is.na(match_indices))) stop("Error: Failed to match sample IDs in GSE64018.")

meta_2 <- meta_raw_2[match_indices, ]

# Extract Diagnosis from Title (Format: ASD_... or CTL_...)
meta_2 <- meta_2 %>%
  mutate(diagnosis = case_when(
    grepl("ASD|Autism", title, ignore.case = TRUE) ~ "ASD",
    grepl("CTL|Control", title, ignore.case = TRUE) ~ "Control",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(diagnosis))

# Final Alignment
valid_samples <- rownames(meta_2)
counts_64018 <- counts_64018[, valid_samples]

cat(paste0("Aligned Samples: ", ncol(counts_64018), "\n"))
print(table(meta_2$diagnosis))

# ID Conversion (ENSEMBL -> SYMBOL)
cat("Converting Ensembl IDs...\n")
counts_64018_sym <- transID_and_aggregate(counts_64018, "ENSEMBL")

# Normalization
res_64018 <- process_dataset(counts_64018_sym, meta_2$diagnosis, "GSE64018")

# Save Output
datExpr_validation <- res_64018$E
meta_validation    <- meta_2
save(datExpr_validation, meta_validation, file = "Output_Step01/GSE64018_Validation_Processed.RData")

cat("\n===========================================================\n")
cat("Step 01 Complete! Datasets saved to Output_Step01/\n")
cat("===========================================================\n")
