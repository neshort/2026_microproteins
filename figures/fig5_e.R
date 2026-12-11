
# Set working directory ---------------------------------------------------
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Load requirements -------------------------------------------------------
library(ggplot2)
library(rstudioapi)
library(RColorBrewer)
library(pheatmap)
library(tidyr)
library(dplyr)


# Import data -------------------------------------------------------------
rnaseq1_annotated_sigs_p5 <- read.delim("../../2026_microproteins_zenodo/figures/fig5_bcd/rnaseq1_celegans_P5_significant_results_annotated.csv", header = TRUE, row.names = 1, sep = ",")
colnames(rnaseq1_annotated_sigs_p5)[colnames(rnaseq1_annotated_sigs_p5) == "gene_name"] <- "gene_id"

rnaseq2_annotated_sigs_p5 <- read.delim("../../2026_microproteins_zenodo/figures/fig5_bcd/rnaseq2_celegans_P5_significant_results_annotated.csv", header = TRUE, sep = ",")
shared_gene_ids <- read.delim("../../2026_microproteins_zenodo/figures/fig5_e/shared_geneids.csv", header = TRUE, se = ",")

# Filter only 15 gene gene ids
filtered_rnaseq1 <- rnaseq1_annotated_sigs_p5[
  rnaseq1_annotated_sigs_p5$gene_id %in% shared_gene_ids$gene_id, 
]

filtered_rnaseq2 <- rnaseq2_annotated_sigs_p5[
  rnaseq2_annotated_sigs_p5$gene_id %in% shared_gene_ids$gene_id, 
]

# Merge the data frames by 'gene_id'
merged_df <- merge(filtered_rnaseq1, filtered_rnaseq2, by = "gene_id", suffixes = c("_exp1", "_exp2"))


# Reshape the data to long format
long_df <- merged_df %>%
  pivot_longer(cols = starts_with("log2foldchange"), 
               names_to = "experiment", 
               values_to = "log2foldchange")

# Create gene order based on log2foldchange in RNA-seq 1
gene_order <- long_df %>%
  filter(experiment == "log2FoldChange_exp1") %>%
  arrange(desc(log2foldchange)) %>%
  pull(gene_id)

# Set gene_id as a factor with levels in the desired order
long_df$gene_id <- factor(long_df$gene_id, levels = gene_order)

# Set gene_name as a factor with levels in the desired order
gene_order <- long_df %>%
  filter(experiment == "log2FoldChange_exp1") %>%
  arrange(desc(log2foldchange)) %>%
  pull(preferredName_exp1)

long_df$preferredName_exp1 <- factor(long_df$preferredName_exp1, levels = gene_order)

# Create the plot with short_annotation labels
p2 <- ggplot(long_df, aes(x = preferredName_exp1, y = log2foldchange, color = experiment)) +
  geom_point(size = 2) + 
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +  # Adjusted angle for x-axis labels
  labs(x = "Gene name", y = "Log2 Fold Change") +
  scale_y_continuous(breaks = seq(-3, 3, by = 1)) + 
  scale_color_manual(
    values = c("log2FoldChange_exp1" = "black", "log2FoldChange_exp2" = "seagreen"), 
    labels = c("RNA-seq 1", "RNA-seq 2")) + # Change legend labels

  theme(
    panel.grid = element_blank(),         # Removes all grid lines
    panel.background = element_blank(),   # Removes the plot background
    axis.line = element_line(linewidth = 0.4, color = "black"),  # Adds and thickens axis lines
    text = element_text(face = "bold", color = 'black')
  ) + 
  
  theme(
    text = element_text(face = "plain", color = 'black'),
    plot.title = element_text(size = 10, face = "bold"),     # Title size and bold text
    axis.title.x = element_text(size = 10, face="bold"),                 # X-axis title size
    axis.title.y = element_text(size = 10, face='bold'),                 # Y-axis title size
    axis.text.x = element_text(size = 10, margin = margin(t = 2), color = 'black', vjust = 0.5),  # X-axis tick label size
    axis.text.y = element_text(size = 10, color = 'black'),                  # Y-axis tick label size
    axis.ticks.length = unit(0.1, "cm"),                    # Length of tick lines
    axis.ticks = element_line(size = 0.3),                   # Thickness of tick lines
    legend.title = element_text(size = 10, margin = margin(b = 5), face='bold'),                 # Legend title size
    legend.text = element_text(size = 10),                   # Legend text size
    legend.key.size = unit(0.5, "cm"),                         # Height of the legend keys
    legend.spacing.y = grid::unit(0.05, "cm"),
    legend.spacing.x = grid::unit(0.15, "cm"),
    legend.box.spacing = grid::unit(0.2, "cm"),
    legend.margin = margin(0, 0, 0, 0),                 # Space between legend items
  ) +
  
  guides(color = guide_legend(title = "Experiment"))

ggsave("../../2026_microproteins_zenodo/figures/fig5_e/15_shared_geneid_log2fc_genename.png", plot = p2, dpi = 500, width = 3.3, height = 3.2)
