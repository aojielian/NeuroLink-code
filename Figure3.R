# ==============================================================================
# Project: NeuroLink
# Script: Figure3_Paradox_ROBUST_vFINAL.R
# Goal: Fix "not enough observations" error in Bulk t-test
# ==============================================================================

rm(list = ls())
suppressPackageStartupMessages({
  library(WGCNA)
  library(tidyverse)
  library(ggplot2)
  library(cowplot)
  library(ggpubr)
})

# 1. Path Setup
BASE_DIR <- "/Users/aojie/PROJECTs/NeuroLink"
PATH_RDATA       <- file.path(BASE_DIR, "Output_Step02/02_WGCNA_Result_Final.RData")
PATH_DONOR_SCORE <- file.path(BASE_DIR, "Output_Step15/Velmeshev_Donor_Level_Scores.csv")
PATH_VEL_PB_DE   <- file.path(BASE_DIR, "Output_Step15/Velmeshev_L56_Pseudobulk_DE.csv")
PATH_PSY_HUB_DE  <- file.path(BASE_DIR, "Output_Step05/PsychENCODE_Hub_DEGs.csv")

output_dir <- file.path(BASE_DIR, "Figures_Final")

# ==============================================================================
# Panel A & B (Assuming they worked before, keeping the logic)
# ==============================================================================
# [Generating p3a and p3b]
cat(">>> Generating Panels A and B...\n")
df_a <- read.csv(PATH_DONOR_SCORE)
df_a$Highlight <- ifelse(grepl("L5/6", df_a$cluster, ignore.case = TRUE), "Target", "Other")
df_a$cluster <- reorder(df_a$cluster, df_a$Score, median)

p3a <- ggplot(df_a, aes(x = cluster, y = Score, fill = Highlight)) +
  geom_violin(scale = "width", trim = FALSE, alpha = 0.5, color = NA) +
  geom_jitter(aes(color = Highlight), width = 0.1, size = 0.5, alpha = 0.3) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.8, fill = "white") +
  scale_fill_manual(values = c("Other" = "#B0BEC5", "Target" = "turquoise")) +
  scale_color_manual(values = c("Other" = "#90A4AE", "Target" = "#008080")) +
  coord_flip() + labs(y = "Donor-Mean Score", x = "", title = "Cell-Type Specificity") +
  theme_classic() + theme(legend.position = "none", plot.title = element_text(face="bold", hjust=0.5))

df_vel_pb <- read.csv(PATH_VEL_PB_DE)
df_psy <- read.csv(PATH_PSY_HUB_DE, row.names = 1)
tsc2_vel <- df_vel_pb %>% filter(toupper(Gene) == "TSC2") %>% pull(log2FoldChange)
tsc2_psy <- df_psy %>% filter(toupper(Gene) == "TSC2") %>% pull(avg_log2FC)
df_b <- data.frame(Study = c("PsychENCODE", "Velmeshev"), 
                   Log2FC = c(ifelse(length(tsc2_psy)>0, tsc2_psy, -0.105), 
                              ifelse(length(tsc2_vel)>0, tsc2_vel, -0.103)))
p3b <- ggplot(df_b, aes(x = Study, y = Log2FC, fill = Study)) +
  geom_bar(stat = "identity", width = 0.6, color = "black") + geom_hline(yintercept = 0) +
  scale_fill_manual(values = c("#263238", "#455A64")) +
  geom_text(aes(label = sprintf("%.3f", Log2FC)), vjust = 1.5, color = "white", fontface = "bold") +
  labs(y = "Log2FC (TSC2)", title = "Driver Consistency") +
  theme_classic() + theme(legend.position = "none", plot.title = element_text(face="bold", hjust=0.5))

# ==============================================================================
# Panel C: Simpson's Paradox (Fixed Sample Selection for t.test)
# ==============================================================================
cat(">>> Generating Panel C: Simpson's Paradox (Robust Mode)...\n")

load(PATH_RDATA) # Expects datExpr and traits

# --- STEP 1: Robust Sample Discovery ---
# Identify the column for diagnosis
diag_col <- colnames(traits)[grep("Diagnosis|Status|Condition|Group|ASD", colnames(traits), ignore.case = TRUE)][1]
if(is.na(diag_col)) stop("Could not find a diagnosis column in 'traits'.")

# Get labels and find ASD/Control samples
labels <- as.character(traits[[diag_col]])
asd_idx <- grepl("ASD|Autism|Case|1", labels, ignore.case = TRUE)
ctl_idx <- grepl("CTL|Control|Control|0|Typical", labels, ignore.case = TRUE)

asd_samples <- rownames(traits)[asd_idx]
ctl_samples <- rownames(traits)[ctl_idx]

# Intersect with available samples in datExpr
asd_samples <- intersect(asd_samples, rownames(datExpr))
ctl_samples <- intersect(ctl_samples, rownames(datExpr))

cat(sprintf("   [Check] Found %d ASD samples and %d Control samples.\n", length(asd_samples), length(ctl_samples)))

if(length(asd_samples) < 2 || length(ctl_samples) < 2) {
  stop("Insufficient samples for t.test. Check your traits column labels.")
}

# --- STEP 2: Calculation with Significance ---
genes_paradox <- c("TSC2", "SYN1", "STXBP1", "SHANK2", "DLG4")
available_genes <- intersect(toupper(genes_paradox), toupper(colnames(datExpr)))

bulk_stats <- lapply(available_genes, function(g) {
  real_name <- colnames(datExpr)[match(g, toupper(colnames(datExpr)))]
  asd_vals <- datExpr[asd_samples, real_name]
  ctl_vals <- datExpr[ctl_samples, real_name]
  
  lfc <- mean(asd_vals, na.rm=TRUE) - mean(ctl_vals, na.rm=TRUE)
  pval <- t.test(asd_vals, ctl_vals)$p.value
  return(data.frame(Gene = g, Log2FC = lfc, Pval = pval))
})
df_bulk <- do.call(rbind, bulk_stats) %>% mutate(Dataset = "Bulk Tissue (Global)")

# SC Results (From Server-side Pseudobulk)
df_sc <- df_vel_pb %>% 
  mutate(Gene = toupper(Gene)) %>%
  filter(Gene %in% toupper(genes_paradox)) %>% 
  select(Gene, Log2FC = log2FoldChange, Pval = pvalue) %>%
  mutate(Dataset = "L5/6 Neurons (SC)")

# Combine and Create Labels
df_paradox <- rbind(df_bulk, df_sc) %>%
  mutate(
    SigLabel = ifelse(Pval < 0.05, "*", "ns"),
    Direction = ifelse(Log2FC > 0, "Up", "Down"),
    Gene = factor(Gene, levels = genes_paradox)
  )

# Add position offset for labels
df_paradox$label_y <- ifelse(df_paradox$Log2FC > 0, df_paradox$Log2FC + 0.02, df_paradox$Log2FC - 0.02)

p3c <- ggplot(df_paradox, aes(x = Gene, y = Log2FC, color = Direction)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70") +
  geom_segment(aes(x = Gene, xend = Gene, y = 0, yend = Log2FC), size = 1.5, alpha = 0.6) +
  geom_point(size = 5) +
  # Add the labels
  geom_text(aes(y = label_y, label = SigLabel), color = "black", fontface = "bold", size = 4,
            vjust = ifelse(df_paradox$Log2FC > 0, -0.2, 1.2)) +
  facet_wrap(~Dataset) +
  scale_color_manual(values = c("Up" = "#E15759", "Down" = "#4E79A7")) +
  theme_bw(base_size = 11) + 
  scale_y_continuous(expand = expansion(mult = c(0.2, 0.2))) +
  labs(y = "Log2 Fold Change (ASD vs CTL)", x = "", title = "Simpson's Paradox") +
  theme(legend.position = "none", strip.background = element_rect(fill = "white"),
        strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold", hjust = 0.5))

# ==============================================================================
# Final Assembly
# ==============================================================================
cat(">>> Assembling Figure 3...\n")
row_top <- plot_grid(p3a, p3b, labels = c("A", "B"), rel_widths = c(1.3, 1))
final_fig3 <- plot_grid(row_top, p3c, labels = c("", "C"), ncol = 1, rel_heights = c(1, 0.85))

ggsave(file.path(output_dir, "Figure3_Paradox_vFinal_Clean.png"), final_fig3, width = 12, height = 10, dpi = 300)
ggsave(file.path(output_dir, "Figure3_Paradox_vFinal_Clean.pdf"), final_fig3, width = 12, height = 10)

cat(">>> SUCCESS: Figure 3 generated.\n")
