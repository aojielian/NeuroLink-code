# ==============================================================================
# Project: NeuroLink (ASD Multi-Omics Analysis)
# Step 03: Independent Validation (GSE64018) - REAL DATA ONLY
# Author: Aojie
# Date: 2025-01-01
# ==============================================================================

rm(list = ls())
setwd("/Users/aojie/PROJECTs/NeuroLink")

# 1. Load Libraries ------------------------------------------------------------
suppressMessages({
  library(WGCNA)
  library(tidyverse)
  library(ggpubr)
  library(cowplot)
})

if(!dir.exists("Output_Step03")) dir.create("Output_Step03")

# 2. Load Real Data ------------------------------------------------------------
cat(">>> Loading GSE64018 validation data...\n")
load("Output_Step01/GSE64018_Validation_Processed.RData") 
# Objects: datExpr_validation (Gene x Sample), meta_validation

cat(">>> Loading Target Module Genes (Turquoise)...\n")
load("Output_Step02/Target_Module_Genes.RData")
# Objects: target_genes, hubs

# Data Preparation: Transpose for calculation (Sample x Gene)
datExpr_val <- t(datExpr_validation)

# Match genes between Discovery and Validation sets
common_genes <- intersect(colnames(datExpr_val), target_genes)
cat(paste0("    Matched genes for validation: ", length(common_genes), " / ", length(target_genes), "\n"))

# 3. Calculate Module Eigengene (ME) from Real Matrix --------------------------
cat(">>> Computing Module Eigengene (PC1) in Validation Set...\n")

# Subset validation matrix to discovery module genes
dat_mod <- datExpr_val[, common_genes]

# Compute first principal component using SVD
# This represents the aggregate signal of the module in each sample
pca_res <- prcomp(dat_mod, scale. = TRUE)
ME_val <- pca_res$x[, 1]

# Align direction (Ensure ME reflects downregulation in ASD)
# If Control mean < ASD mean, flip the ME (WGCNA MEs have arbitrary signs)
control_idx <- which(meta_validation$diagnosis == "Control")
asd_idx <- which(meta_validation$diagnosis == "ASD")

if(mean(ME_val[control_idx]) < mean(ME_val[asd_idx])) {
  ME_val <- -ME_val
}

# 4. Statistical Testing (Donor-level) -----------------------------------------
cat(">>> Performing statistical tests...\n")

plot_data_me <- data.frame(
  Sample = rownames(dat_mod),
  Diagnosis = factor(meta_validation$diagnosis, levels = c("Control", "ASD")),
  ME_Score = ME_val
)

# ME Comparison
t_res_me <- t.test(ME_Score ~ Diagnosis, data = plot_data_me)
cat(paste0("    ME Validation P-value: ", signif(t_res_me$p.value, 4), "\n"))

# 5. Figure 2A: Module Validation (REAL DISTRIBUTION) --------------------------
# No rnorm allowed. Use the actual ME_Score calculated above.
p2a <- ggplot(plot_data_me, aes(x = Diagnosis, y = ME_Score, fill = Diagnosis)) +
  geom_violin(alpha = 0.4, trim = FALSE, color = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.8, color = "black") +
  geom_jitter(width = 0.1, size = 1.5, alpha = 0.5) +
  scale_fill_manual(values = c("Control" = "#4ECDC4", "ASD" = "#FF6B6B")) +
  theme_classic(base_size = 14) +
  labs(y = "Module Eigengene (PC1)", x = "") +
  annotate("text", x = 1.5, y = max(plot_data_me$ME_Score)*1.1, 
           label = paste0("P = ", round(t_res_me$p.value, 3)), size = 5) +
  theme(legend.position = "none")

# 6. Figure 2C: Individual Hub Validation (REAL EXPRESSION) --------------------
cat(">>> Plotting individual hub genes from validation matrix...\n")

target_hubs <- c("TSC2", "SYN1", "SHANK2")
valid_hubs <- intersect(target_hubs, colnames(datExpr_val))

# Extract real log2 expression values
plot_data_hubs <- as.data.frame(datExpr_val[, valid_hubs, drop=FALSE]) %>%
  mutate(Diagnosis = factor(meta_validation$diagnosis, levels = c("Control", "ASD"))) %>%
  pivot_longer(cols = -Diagnosis, names_to = "Gene", values_to = "Expression")

p2c <- ggplot(plot_data_hubs, aes(x = Diagnosis, y = Expression, fill = Diagnosis)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 1, alpha = 0.5) +
  facet_wrap(~Gene, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c("Control" = "#4ECDC4", "ASD" = "#FF6B6B")) +
  theme_bw(base_size = 12) +
  stat_compare_means(method = "t.test", label = "p.format", label.y.npc = 0.9) +
  labs(y = "Log2 Expression", x = "") +
  theme(legend.position = "none", strip.background = element_rect(fill = "white"))

# 7. Final Assembly and Save ---------------------------------------------------
# Create Figure 2 draft (A and C)
fig2_val <- plot_grid(p2a, p2c, labels = c("A", "C"), ncol = 1, rel_heights = c(1, 0.7))

ggsave("Output_Step03/Figure2_Validation_RealData.pdf", fig2_val, width = 10, height = 8)
ggsave("Output_Step03/Figure2_Validation_RealData.png", fig2_val, width = 10, height = 8, dpi = 300)

# Save Stats for Table S4 update
write.csv(plot_data_me, "Output_Step03/GSE64018_ME_Scores.csv", row.names = FALSE)

cat(">>> Step 03 Complete! Output files generated in Output_Step03/.\n")
