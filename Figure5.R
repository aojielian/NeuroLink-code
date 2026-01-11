
setwd("/gpfs/hpc/home/lijc/lianaoj/autism_scRNA/NeuroLink")

suppressMessages({
  library(Seurat)
  library(CellChat)
  library(tidyverse)
  library(ggplot2)
  library(cowplot)
  library(ComplexHeatmap)
  library(circlize)
  library(UCell)
  library(data.table)
  library(GSEABase)
  library(ggpubr)
  library(grid)
})

if (!dir.exists("Figures_Final")) dir.create("Figures_Final", recursive = TRUE)

# ==============================================================================
# PART 1: Metabolic Analysis (Panel A)
# ==============================================================================

# 1.1 Load Data
cat(">>> Loading Data...\n")
vel_path <- "/gpfs/hpc/home/lijc/lianaoj/autism_scRNA/Velmeshev_scRNA"
meta <- fread(file.path(vel_path, "meta.tsv"), sep = "\t", data.table = FALSE)
expr <- fread(file.path(vel_path, "exprMatrix.tsv.gz"), sep = "\t", data.table = FALSE)

# Process symbols
raw_genes <- expr[, 1]
expr_mat  <- as.matrix(expr[, -1])
clean_genes <- sapply(strsplit(raw_genes, "\\|"), function(x) if (length(x) > 1) x[2] else x[1])
rownames(expr_mat) <- make.unique(clean_genes)
rm(expr); gc()

# Create Seurat
rownames(meta) <- meta$cell
common_cells <- intersect(colnames(expr_mat), rownames(meta))
seu <- CreateSeuratObject(counts = expr_mat[, common_cells], meta.data = meta[common_cells, ])
rm(expr_mat, meta); gc()

seu$Diagnosis <- ifelse(grepl("ASD", seu$diagnosis, ignore.case=TRUE), "ASD", "Control")
l56_clusters <- grep("L5/6", unique(seu$cluster), value = TRUE)
seu_l56 <- subset(seu, subset = cluster %in% l56_clusters)
seu_l56 <- NormalizeData(seu_l56)

# 1.2 Calculate Scores with keywords
cat(">>> Calculating Metabolic Scores...\n")
gmt_file <- "Database/c2.all.v2025.1.Hs.symbols.gmt"
full_gene_sets <- getGmt(gmt_file)

# Define keywords to search for in GMT
keywords <- c("GLYCOLYSIS", "OXIDATIVE_PHOSPHORYLATION", "CITRATE_CYCLE_TCA")
pathway_list <- list()
for (kw in keywords) {
  matched <- grep(kw, names(full_gene_sets), value = TRUE)
  if(length(matched) > 0) pathway_list[[matched[1]]] <- intersect(geneIds(full_gene_sets[[matched[1]]]), rownames(seu_l56))
}

scores <- ScoreSignatures_UCell(seu_l56@assays$RNA@data, features = pathway_list, maxRank = 5000)
seu_l56 <- AddMetaData(seu_l56, metadata = as.data.frame(scores))


cat(">>> Aggregating to Donor-level...\n")
actual_cols <- colnames(scores)

]
mapping_df <- data.frame(RawName = actual_cols) %>%
  mutate(CleanName = case_when(
    grepl("GLYCOLYSIS", RawName, ignore.case = T) ~ "Glycolysis",
    grepl("OXIDATIVE", RawName, ignore.case = T) ~ "OxPhos",
    grepl("CITRATE|TCA", RawName, ignore.case = T) ~ "TCA Cycle",
    TRUE ~ "Unknown"
  ))

donor_metabolism <- seu_l56@meta.data %>%
  group_by(individual, Diagnosis) %>%
  
  summarise(across(all_of(actual_cols), \(x) mean(x, na.rm = TRUE)), .groups = "drop") %>%
  pivot_longer(cols = all_of(actual_cols), names_to = "RawName", values_to = "Value") %>%
  left_join(mapping_df, by = "RawName") %>%
  filter(CleanName != "Unknown") %>%
  mutate(
    Pathway_Clean = factor(CleanName, levels = c("Glycolysis", "OxPhos", "TCA Cycle")),
    Diagnosis = factor(Diagnosis, levels = c("ASD", "Control"))
  )


if(nrow(donor_metabolism) == 0) stop("Error: donor_metabolism is empty. Check UCell column names.")

# 1.4 Plot Panel A
p5a <- ggplot(donor_metabolism, aes(x = Diagnosis, y = Value, fill = Diagnosis)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.55, color = "black", size = 0.4) +
  geom_jitter(width = 0.18, size = 1.2, alpha = 0.5, color = "grey30") +
  facet_wrap(~Pathway_Clean, scales = "free_y", nrow = 1) +
  stat_compare_means(method = "t.test", label = "p.format", size = 3.3, label.x = 1.2) +
  scale_fill_manual(values = c("ASD" = "#FF9999", "Control" = "#66CCCC")) +
  labs(y = "Donor-Mean Activity (UCell)", x = "", title = "Bioenergetic Trends") +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text = element_text(face = "bold", size = 10),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(face = "bold", size = 10)
  )

# ==============================================================================

# ==============================================================================
cat("\n>>> Processing CellChat...\n")
cellchat <- readRDS("Output_Step09/CellChat_Object.rds")

# Panel B
mat_con <- cellchat@net[[1]]$weight
mat_asd <- cellchat@net[[2]]$weight
mat_diff <- mat_asd - mat_con
col_fun <- colorRamp2(c(-0.4, 0, 0.4), c("#3498DB", "white", "#E74C3C"))
p5b_grob <- grid.grabExpr(draw(Heatmap(mat_diff, name = "Strength Diff", col = col_fun,
                                       cluster_rows = T, cluster_columns = T,
                                       row_names_gp = gpar(fontsize = 8),
                                       column_names_gp = gpar(fontsize = 8),
                                       heatmap_legend_param = list(direction = "horizontal")),
                               heatmap_legend_side = "bottom"))
p5b <- ggdraw() + draw_grob(p5b_grob)

# Panel C
df_pathway <- rankNet(cellchat, mode = "comparison", sources.use = "L5/6", 
                      targets.use = "AST-FB", stacked = T, return.data = T)
top_paths <- df_pathway$signaling.contribution %>%
  filter(group == "ASD") %>% arrange(desc(contribution)) %>% head(6)

p5c <- ggplot(top_paths, aes(y = reorder(name, contribution), x = contribution)) +
  geom_segment(aes(x = 0, xend = contribution, yend = name), linewidth = 1.2, color = "grey80") +
  geom_point(size = 5.5, color = "#E74C3C") +
  geom_text(aes(label = sprintf("%.2f", contribution)), hjust = -0.3, size = 3.5, fontface = "bold") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.35))) +
  theme_minimal(base_size = 11) +
  labs(x = "Contribution Score", y = NULL, title = "L5/6 -> AST Signaling (ASD)") +
  theme(axis.text.y = element_text(face = "bold", size = 10), panel.grid.major.y = element_blank())

# ==============================================================================
# Final Assembly
# ==============================================================================
cat(">>> Assembling final Figure 5...\n")
top_row <- plot_grid(p5a, p5c, labels = c("A", "C"), rel_widths = c(1.3, 0.7))
final_fig5 <- plot_grid(top_row, p5b, labels = c("", "B"), ncol = 1, rel_heights = c(1, 1.2))

ggsave("Figures_Final/Figure_5_FINAL_v5_SUCCESS.png", final_fig5, width = 12, height = 11, dpi = 300)
ggsave("Figures_Final/Figure_5_FINAL_v5_SUCCESS.pdf", final_fig5, width = 12, height = 11)

cat(">>> Figure 5 v5 generated successfully.\n")
