# ==============================================================================
# Project: NeuroLink
# Script: Figure4_Mechanism_Integrated_FINAL.R
# Goal: Combine Translatome (A), TF Activity (B), and Flowchart (C)
# Data Source: Strictly using Output_Step07/Mechanism_Results_Final.csv
# ==============================================================================

rm(list = ls())
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(cowplot)
  library(ggrepel)
})

# 1. Path Configuration
BASE_DIR <- "/Users/aojie/PROJECTs/NeuroLink"
PATH_MECHANISM <- file.path(BASE_DIR, "Output_Step07/Mechanism_Results_Final.csv")
PATH_TF        <- file.path(BASE_DIR, "Output_Step05/TF_Activity_Inference_DoRothEA.csv")
output_dir     <- file.path(BASE_DIR, "Figures_Final")

if(!dir.exists(output_dir)) dir.create(output_dir)

# ==============================================================================
# Panel A: Translatome Uncoupling (Real Data from Step 07)
# ==============================================================================
cat(">>> Generating Panel A from Step 07 CSV...\n")
df_a <- read.csv(PATH_MECHANISM, row.names = 1)

# Categorize for visualization
df_a$Highlight <- case_when(
  df_a$TE_Change > 0.2 & df_a$LogFC_Poly > 0 ~ "Boost",
  df_a$Gene %in% c("TSC1", "TSC2") ~ "Driver",
  TRUE ~ "Stable"
)

p4a <- ggplot(df_a, aes(x = LogFC_Total, y = LogFC_Poly)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey60") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_point(aes(color = Highlight, size = abs(TE_Change)), alpha = 0.7) +
  scale_color_manual(values = c("Boost" = "#E74C3C", "Stable" = "#BDC3C7", "Driver" = "#2C3E50")) +
  geom_text_repel(aes(label = Gene), fontface = "bold", size = 3.5, box.padding = 0.5, max.overlaps = 20) +
  theme_bw(base_size = 12) +
  labs(x = "Transcriptome Log2FC (Total)", y = "Translatome Log2FC (Polysome)", 
       title = "Transcriptome-Translatome Uncoupling") +
  theme(legend.position = "none", plot.title = element_text(face = "bold", hjust = 0.5)) +
  annotate("text", x = -1, y = 2, label = "Translational Boost", color = "#E74C3C", fontface = "italic")

# ==============================================================================
# Panel B: TF Activity Volcano (Real Data from Step 05)
# ==============================================================================
cat(">>> Generating Panel B from Step 05 CSV...\n")
df_tf_raw <- read.csv(PATH_TF)

# Auto-identify columns based on typical DoRothEA output
df_tf <- df_tf_raw %>%
  select(TF = matches("TF|Gene|Symbol")[1], 
         Delta = matches("Delta|Activity|Stat")[1], 
         Pval = matches("P.Val|P_Val|pvalue")[1]) %>%
  mutate(LogP = -log10(Pval))

# Filter for key TFs mentioned in hypothesis
key_tfs <- c("FOXP1", "CREB1", "EGR1", "MYC", "FOS", "JUN", "ASCL1", "MEF2C")

p4b <- ggplot(df_tf, aes(x = Delta, y = LogP)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(aes(fill = Delta > 0), shape = 21, size = 3, alpha = 0.6, stroke = 0.2) +
  scale_fill_manual(values = c("TRUE" = "#E74C3C", "FALSE" = "#3498DB")) +
  geom_text_repel(data = filter(df_tf, TF %in% key_tfs | LogP > 1.3),
                  aes(label = TF), fontface = "bold", size = 3, box.padding = 0.3) +
  theme_classic(base_size = 12) +
  labs(x = "TF Activity Delta (ASD - CTL)", y = "-log10(P-value)", 
       title = "L5/6 Regulatory Activity") +
  theme(legend.position = "none", plot.title = element_text(face = "bold", hjust = 0.5))

# ==============================================================================
# Panel C: Pathogenic Flowchart (The Scientific Model)
# ==============================================================================
cat(">>> Generating Panel C: Mechanism Flowchart...\n")

p4c <- ggplot() + 
  scale_x_continuous(limits = c(0, 10)) + scale_y_continuous(limits = c(0, 10)) +
  theme_void() +
  # Arrows and Lines
  annotate("segment", x=2, xend=3.5, y=8, yend=8, arrow=arrow(length=unit(0.2,"cm")), size=1) +
  annotate("segment", x=5, xend=5, y=7.2, yend=5.8, arrow=arrow(length=unit(0.2,"cm")), size=1) +
  annotate("segment", x=5, xend=5, y=4.2, yend=2.8, arrow=arrow(length=unit(0.2,"cm")), size=1) +
  annotate("segment", x=8, xend=8, y=7.2, yend=2.8, arrow=arrow(length=unit(0.2,"cm")), size=1, linetype="dotted") +
  
  # Logic Boxes
  annotate("rect", xmin=0.5, xmax=2, ymin=7.2, ymax=8.8, fill="#2C3E50", alpha=0.8) +
  annotate("text", x=1.25, y=8, label="TSC2 Loss", color="white", fontface="bold", size=3.5) +
  
  annotate("rect", xmin=3.5, xmax=6.5, ymin=7.2, ymax=8.8, fill="#E74C3C", alpha=0.8) +
  annotate("text", x=5, y=8, label="mTORC1\nActivation", color="white", fontface="bold", size=3.5) +
  
  annotate("rect", xmin=7, xmax=9, ymin=7.2, ymax=8.8, fill="#F39C12", alpha=0.8) +
  annotate("text", x=8, y=8, label="TF Activity\n(FOXP1/CREB1)", color="white", fontface="bold", size=3.5) +
  
  annotate("rect", xmin=3, xmax=7, ymin=4.2, ymax=5.8, fill="#FFCC80", alpha=0.6, color="black", linetype="dashed") +
  annotate("text", x=5, y=5, label="Enhanced Translation Efficiency (ΔTE)\nSYN1, STXBP1, DLG4", fontface="bold.italic", size=3.5) +
  
  annotate("rect", xmin=2, xmax=8, ymin=1.2, ymax=2.8, fill="#40E0D0", alpha=0.8) +
  annotate("text", x=5, y=2, label="L5/6 Synaptic Overgrowth & Circuit Overdrive", color="black", fontface="bold", size=4) +
  
  labs(title = "Figure 4C | Proposed Pathogenic Model") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 13))

# ==============================================================================
# FINAL ASSEMBLY
# ==============================================================================
cat(">>> Assembling and Saving Figure 4...\n")
top_row <- plot_grid(p4a, p4b, labels = c("A", "B"), ncol = 2)
final_fig4 <- plot_grid(top_row, p4c, labels = c("", "C"), ncol = 1, rel_heights = c(1, 0.7))

ggsave(file.path(output_dir, "Figure4_Mechanism_RealData_Integrated.png"), final_fig4, width = 12, height = 10, dpi = 300)
ggsave(file.path(output_dir, "Figure4_Mechanism_RealData_Integrated.pdf"), final_fig4, width = 12, height = 10, device = cairo_pdf)

cat(">>> Figure 4 generated successfully.\n")
