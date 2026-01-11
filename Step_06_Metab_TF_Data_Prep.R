# ==============================================================================
# Step 06: Metabolism and TF Activity Input Generation
# Author: Aojie
# ==============================================================================

setwd("/gpfs/hpc/home/lijc/lianaoj/autism_scRNA/NeuroLink")
library(Seurat); library(UCell); library(GSEABase); library(decoupleR); library(tidyverse)

# 1. Load subset data from Step 05
seu_l56 <- readRDS("Input_For_Plots/Velmeshev_L56_Clean.rds")

# 2. Metabolic Scoring (Official GMT) -----------------------------------------
gmt_file <- "Database/c2.all.v2025.1.Hs.symbols.gmt"
full_gene_sets <- getGmt(gmt_file)
target_paths <- c("KEGG_GLYCOLYSIS_GLUCONEOGENESIS", "KEGG_OXIDATIVE_PHOSPHORYLATION", "KEGG_CITRATE_CYCLE_TCA_CYCLE")

pathway_list <- list()
for (p in target_paths) {
  genes <- geneIds(full_gene_sets[[p]])
  pathway_list[[p]] <- intersect(genes, rownames(seu_l56))
}

scores <- ScoreSignatures_UCell(seu_l56@assays$RNA@data, features = pathway_list)
# Save raw scores for Boxplot distribution
metab_plot_input <- as.data.frame(scores)
metab_plot_input$Diagnosis <- seu_l56$Diagnosis
write.csv(metab_plot_input, "Input_For_Plots/Metabolism_Score_Distribution.csv")

# 3. TF Activity Inference (DoRothEA) ------------------------------------------
# Load local DoRothEA network
env <- new.env(); load("/gpfs/hpc/home/lijc/lianaoj/autism_scRNA/dorothea_hs.rda", envir = env)
net <- env[[ls(env)[1]]]
net <- net %>% filter(confidence %in% c("A", "B", "C")) %>% rename(source=tf)

# Run Inference
tf_acts <- run_wmean(mat = as.matrix(seu_l56@assays$RNA@data), network = net, 
                     .source = "source", .target = "target", .mor = "mor", times = 100)

# Calculate Donor-level mean activity for Volcano plot
tf_plot_input <- tf_acts %>%
  filter(statistic == "norm_wmean") %>%
  group_by(source, condition) %>% # condition here is cell barcode
  left_join(seu_l56@meta.data %>% select(Diagnosis), by = c("condition" = "row.names")) %>%
  group_by(source, Diagnosis) %>%
  summarise(Activity = mean(score, na.rm=T)) %>%
  pivot_wider(names_from = Diagnosis, values_from = Activity)

cat(">>> Step 06 Finished. Metabolic and TF data ready.\n")
