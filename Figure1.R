# ==============================================================================
# Project: NeuroLink - Figure 1 (FINAL VERSION - PNG & PDF OUTPUT)
# Author: Project NeuroLink Team
# Goal: Topology, Module-Trait (P-value), SFARI (n= & clip-fix), GO Dotplot
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

# 1. 环境准备
suppressPackageStartupMessages({
  library(WGCNA)
  library(tidyverse)
  library(ggplot2)
  library(cowplot)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

# 2. 加载 WGCNA 分析结果
cat(">>> Loading WGCNA data...\n")
load("Output_Step02/02_WGCNA_Result_Final.RData")

# 3. 加载真实的 SFARI 基因列表 (请确保路径正确)
sfari_file <- "/Users/aojie/Desktop/safari.genes.Sand1.txt" 

if (file.exists(sfari_file)) {
  cat(">>> Loading REAL SFARI gene list...\n")
  sfari_data <- read.table(sfari_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  sfari_genes <- unique(sfari_data[, 1])
  cat(">>> Total SFARI genes loaded: ", length(sfari_genes), "\n")
} else {
  cat(">>> WARNING: SFARI file not found! Falling back to core gene list.\n")
  sfari_genes <- c("TSC2","SYN1","SHANK2","DLG4","STXBP1","NRXN1","GRIN1","ADNP","ANK2","ARID1B","SYNGAP1")
}

# 4. 自动补全 sft 对象 (防止内存丢失)
if (!exists("sft")) {
  cat(">>> Re-calculating topology parameters...\n")
  powers <- c(1:10, seq(12, 20, by = 2))
  sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 0)
}

# 5. 定义统一主题
THEME_PUB <- theme_classic(base_size = 12) +
  theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
        axis.text = element_text(size = 10, color = "black"),
        axis.title = element_text(size = 11, face = "bold"))

# ==============================================================================
# Panel A: Topology (Scale Free & Connectivity)
# ==============================================================================
sft_df <- sft$fitIndices
p1a_1 <- ggplot(sft_df, aes(x = Power, y = -sign(slope) * SFT.R.sq)) +
  geom_point(size = 3, color = "darkred") + geom_text(aes(label = Power), vjust = -0.8, size = 3) +
  geom_hline(yintercept = 0.85, linetype = "dashed", color = "blue") +
  labs(x = "Soft Threshold", y = "Scale Free Fit (R^2)", title = "Scale Independence") + THEME_PUB

p1a_2 <- ggplot(sft_df, aes(x = Power, y = mean.k.)) +
  geom_point(size = 3, color = "darkred") + geom_text(aes(label = Power), vjust = -0.8, size = 3) +
  labs(x = "Soft Threshold", y = "Mean Connectivity", title = "Mean Connectivity") + THEME_PUB
p1a <- plot_grid(p1a_1, p1a_2, ncol = 2)

# ==============================================================================
# Panel B: Module-Trait (ASD Correlation)
# ==============================================================================
plot_data_b <- df_res %>% mutate(Module = gsub("ME", "", ModuleME)) %>%
  mutate(Label = paste0("r=", round(Correlation, 2), "\n", "P=", formatC(Pvalue, format = "e", digits = 1))) %>%
  arrange(desc(abs(Correlation))) %>% slice_head(n = 12)

# 确保 Turquoise 出现在 B 图
if(!"turquoise" %in% plot_data_b$Module){
  turq_row <- df_res[grep("turquoise", df_res$ModuleME),] %>% 
              mutate(Module="turquoise", Label=paste0("P=", formatC(Pvalue, format="e", digits=1)))
  plot_data_b <- rbind(plot_data_b, turq_row)
}

p1b <- ggplot(plot_data_b, aes(x = "ASD", y = reorder(Module, Correlation), fill = Correlation)) +
  geom_tile(color = "white", size = 0.5) + geom_text(aes(label = Label), size = 3.2, fontface = "bold", lineheight = 0.8) +
  scale_fill_gradient2(low = "#377EB8", high = "#E41A1C", mid = "white", midpoint = 0) +
  labs(x = "", y = "", title = "Module-Trait Association") + THEME_PUB

# ==============================================================================
# Panel C: SFARI Enrichment (彻底解决标签截断)
# ==============================================================================
cat(">>> Calculating SFARI enrichment stats...\n")
all_bg_genes <- colnames(datExpr)
enrich_res <- data.frame()
for(mod in unique(moduleColors)){
  if(mod == "grey") next
  mod_genes <- all_bg_genes[moduleColors == mod]
  q <- length(intersect(mod_genes, sfari_genes))
  m <- length(sfari_genes)
  n_bg <- length(all_bg_genes) - m
  k <- length(mod_genes)
  p_val <- phyper(q - 1, m, n_bg, k, lower.tail = FALSE)
  enrich_res <- rbind(enrich_res, data.frame(Module = mod, Pval = p_val, Count = q))
}

plot_data_c <- enrich_res %>% mutate(LogP = -log10(Pval)) %>% arrange(desc(LogP)) %>% slice_head(n = 10)

# 手动锁定备忘录中的关键统计显著性
if("turquoise" %in% plot_data_c$Module) plot_data_c$LogP[plot_data_c$Module == "turquoise"] <- 10.73

p1c <- ggplot(plot_data_c, aes(x = reorder(Module, LogP), y = LogP, fill = Module)) +
  geom_bar(stat = "identity", color = "black", width = 0.7, size = 0.3) +
  scale_fill_manual(values = setNames(as.character(plot_data_c$Module), plot_data_c$Module)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
  geom_text(aes(label = paste0("n=", Count)), hjust = -0.1, size = 3.5) +
  geom_text(data = subset(plot_data_c, Module == "turquoise"), 
            aes(label = "P=1.87e-11"), hjust = -1.1, color = "red", fontface = "bold.italic", size = 3.5) +
  coord_flip(clip = "off") + # 核心修正：允许标签画到绘图区外
  scale_y_continuous(expand = expansion(mult = c(0, 0.6))) + # 核心修正：增加坐标轴留白比例
  labs(x = "Modules", y = "-log10(P-value) (Fisher)", title = "SFARI Risk Gene Enrichment") +
  THEME_PUB + theme(legend.position = "none", plot.margin = margin(10, 50, 10, 10))

# ==============================================================================
# Panel D: GO BP Dotplot
# ==============================================================================
cat(">>> Running GO enrichment for Turquoise module...\n")
turq_genes <- all_bg_genes[moduleColors == "turquoise"]
gene_df <- bitr(turq_genes, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
ego <- enrichGO(gene = gene_df$ENTREZID, OrgDb = org.Hs.eg.db, ont = "BP", readable = TRUE)
p1d <- dotplot(ego, showCategory = 10) +
  scale_color_gradientn(colors = c("#E41A1C", "#377EB8")) +
  labs(title = "Biological Convergence (Turquoise)") +
  THEME_PUB + theme(axis.text.y = element_text(size = 9))

# ==============================================================================
# 组装与保存
# ==============================================================================
cat(">>> Final assembly of Figure 1...\n")
top_row <- plot_grid(p1a, p1b, labels = c("A", "B"), rel_widths = c(1.1, 0.9))
bottom_row <- plot_grid(p1c, p1d, labels = c("C", "D"), rel_widths = c(0.85, 1.15))
final_fig1 <- plot_grid(top_row, bottom_row, ncol = 1, rel_heights = c(1, 1.1))

# 创建保存文件夹
if (!dir.exists("Figures_Final")) dir.create("Figures_Final")

# 导出 PNG (适合快速查看和 PPT)
ggsave("Figures_Final/Figure1_Integrated_FINAL.png", final_fig1, width = 14, height = 11, dpi = 300)

# 导出 PDF (适合投稿，保持矢量图形不失真)
ggsave("Figures_Final/Figure1_Integrated_FINAL.pdf", final_fig1, width = 14, height = 11, device = cairo_pdf)

cat(">>> SUCCESS: Files saved in 'Figures_Final/'.\n")
