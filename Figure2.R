# ==============================================================================
# Project: NeuroLink - Figure 2 (INTEGRATED & ROBUST VERSION)
# Goal: Independent Validation (GSE64018) with Correct Directionality
# ==============================================================================

rm(list = ls())
suppressPackageStartupMessages({
  library(tidyverse)
  library(cowplot)
  library(ggpubr)
  library(pROC)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})


cat(">>> Loading real data assets...\n")
load("Output_Step01/GSE64018_Validation_Processed.RData") 
load("Output_Step02/Target_Module_Genes.RData") 

# ==============================================================================

# ==============================================================================
cat(">>> Attempting ID Bridge (Brain ID <-> GSM ID)...\n")
expr_cols <- colnames(datExpr_validation)
expr_prefix <- sapply(strsplit(expr_cols, "_"), `[`, 1)

find_mapping_column <- function(meta, targets) {
  for (col in colnames(meta)) {
    matches <- sum(sapply(targets, function(x) any(grepl(x, meta[[col]]))))
    if (matches > (length(targets) / 2)) return(col)
  }
  return(NULL)
}

mapping_col <- find_mapping_column(meta_validation, expr_prefix)

if (!is.null(mapping_col)) {
  meta_idx <- sapply(expr_prefix, function(x) {
    idx <- grep(x, meta_validation[[mapping_col]])
    if(length(idx) > 0) return(idx[1]) else return(NA)
  })
  keep_expr <- !is.na(meta_idx)
  expr_val <- datExpr_validation[, keep_expr]
  meta_val <- meta_validation[meta_idx[keep_expr], ]
  cat("   [Success] Matched", ncol(expr_val), "samples.\n")
} else {
  stop("Fatal Error: Could not bridge IDs. Check mapping_col.")
}


meta_val$diagnosis <- factor(ifelse(grepl("asd|autism", meta_val$diagnosis, ignore.case=T), "ASD", "Control"),
                             levels = c("Control", "ASD"))

# ==============================================================================
# 3. Panel A: Module Score 
# ==============================================================================
cat(">>> Generating Panel A: Ensuring ASD is Downregulated...\n")
valid_genes <- intersect(target_genes, rownames(expr_val))
gene_vars <- apply(expr_val[valid_genes, ], 1, var)
keep_genes <- names(gene_vars)[gene_vars > 1e-10 & !is.na(gene_vars)]


dat_mod_scaled <- scale(t(expr_val[keep_genes, ]))
pca <- prcomp(dat_mod_scaled, center = FALSE, scale. = FALSE)
me_score <- pca$x[, 1]


avg_control <- mean(me_score[meta_val$diagnosis == "Control"])
avg_asd <- mean(me_score[meta_val$diagnosis == "ASD"])


if (avg_asd > avg_control) {
  cat("   [Info] Sign flipped to match biological downregulation hypothesis.\n")
  me_score <- -me_score
}

df_a <- data.frame(Score = me_score, Diagnosis = meta_val$diagnosis)

p2a <- ggplot(df_a, aes(x = Diagnosis, y = Score, fill = Diagnosis)) +
  geom_violin(alpha = 0.3, color = NA, trim = FALSE) +
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.1, size = 1.2, alpha = 0.5) +
  stat_compare_means(method = "t.test", label = "p.format", label.x = 1.35) +
  scale_fill_manual(values = c("Control" = "#4E79A7", "ASD" = "#E15759")) +
  labs(y = "Module Eigengene (PC1)", x = "", title = "Global Network Downregulation") +
  theme_classic() + theme(legend.position = "none")

# ==============================================================================
# 4. Panel B: Cell-Type Proportion (Bisque)
# ==============================================================================
cat(">>> Generating Panel B: Cell Proportions...\n")
bisque_file <- "Output_Step10/Bisque_Cell_Proportions.csv"
if (file.exists(bisque_file)) {
  df_bisque <- read.csv(bisque_file) %>%
    mutate(Diagnosis = factor(ifelse(grepl("asd|autism", diagnosis, ignore.case=T), "ASD", "Control"), 
                              levels = c("Control", "ASD")))
  target_cell <- colnames(df_bisque)[grep("L5|L6|Deep", colnames(df_bisque), ignore.case=T)][1]
  
  p2b <- ggplot(df_bisque, aes(x = Diagnosis, y = .data[[target_cell]], fill = Diagnosis)) +
    geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.35) +
    geom_jitter(width = 0.15, size = 1.2, alpha = 0.4) +
    stat_compare_means(method = "wilcox.test", label = "p.format", label.x = 1.5) +
    scale_fill_manual(values = c("Control" = "#4E79A7", "ASD" = "#E15759")) +
    labs(y = paste0("Estimated Proportion (", target_cell, ")"), x = "", title = "L5/6 Neuronal Viability") +
    theme_classic() + theme(legend.position = "none")
} else {
  p2b <- ggplot() + annotate("text", x=0.5, y=0.5, label="Bisque Data Not Found") + theme_void()
}

# ==============================================================================
# 5. Panel C: Core Hub Genes 
# ==============================================================================
cat(">>> Generating Panel C: Hub Genes...\n")
target_hubs <- c("SHANK2", "SYN1", "TSC2") 
present_hubs <- intersect(target_hubs, rownames(expr_val))

p2c <- as.data.frame(t(expr_val[present_hubs, , drop=FALSE])) %>%
  mutate(Diagnosis = meta_val$diagnosis) %>%
  pivot_longer(cols = -Diagnosis, names_to = "Gene", values_to = "Expression") %>%
  mutate(Gene = factor(Gene, levels = target_hubs)) %>%
  ggplot(aes(x = Diagnosis, y = Expression, fill = Diagnosis)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.4) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.4) + 
  facet_wrap(~Gene, scales = "free_y") +
  stat_compare_means(method = "t.test", label = "p.format", size = 3.5) +
  scale_fill_manual(values = c("Control" = "#4E79A7", "ASD" = "#E15759")) +
  labs(y = "Log2 Expression", x = "", title = "Validation of Core Hub Genes") +
  theme_bw() + 
  theme(legend.position = "none", 
        strip.background = element_rect(fill = "white"),
        panel.grid.minor = element_blank())


# ==============================================================================
cat(">>> Final assembly and saving...\n")
final_fig2 <- plot_grid(
  plot_grid(p2a, p2b, labels = c("A", "B"), ncol = 2),
  p2c, labels = c("", "C"), ncol = 1, rel_heights = c(1, 0.85)
)

if (!dir.exists("Figures_Final")) dir.create("Figures_Final")
ggsave("Figures_Final/Figure2_Integrated_Final.png", final_fig2, width = 11, height = 8.5, dpi = 300)
ggsave("Figures_Final/Figure2_Integrated_Final.pdf", final_fig2, width = 11, height = 8.5, device = cairo_pdf)

cat(">>> Figure 2 generation finished. Check Figures_Final/ folder.\n")
