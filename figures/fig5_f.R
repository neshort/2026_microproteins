# Load libraries and data -------------------------------------------------

library(ggplot2)
library(dplyr)
library(readr)

# Set the working directory to the script's location
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Import only the datasets required to build the final plot
rnaseq1_all <- read_tsv(
  "../../2026_microproteins_zenodo/figures/fig5_f/rnaseq1_all_enrichment.KEGG.tsv",
  show_col_types = FALSE
) %>%
  dplyr::rename(
    term = `term description`,
    gene_count = `observed gene count`
  ) %>%
  mutate(source = "RNAseq1")

rnaseq1_up <- read_tsv(
  "../../2026_microproteins_zenodo/figures/fig5_f/rnaseq1_upreg_enrichment.KEGG.tsv",
  show_col_types = FALSE
) %>%
  dplyr::rename(
    term = `term description`,
    gene_count = `observed gene count`
  )

rnaseq1_down <- read_tsv(
  "../../2026_microproteins_zenodo/figures/fig5_f/rnaseq1_downreg_enrichment.KEGG.tsv",
  show_col_types = FALSE
) %>%
  dplyr::rename(
    term = `term description`,
    gene_count = `observed gene count`
  )

rnaseq2_all <- read_tsv(
  "../../2026_microproteins_zenodo/figures/fig5_f/rnaseq2_all_enrichment.KEGG.tsv",
  show_col_types = FALSE
) %>%
  dplyr::rename(
    term = `term description`,
    gene_count = `observed gene count`
  ) %>%
  mutate(source = "RNAseq2")

rnaseq2_up <- read_tsv(
  "../../2026_microproteins_zenodo/figures/fig5_f/rnaseq2_upreg_enrichment.KEGG.tsv",
  show_col_types = FALSE
) %>%
  dplyr::rename(
    term = `term description`,
    gene_count = `observed gene count`
  )

rnaseq2_down <- read_tsv(
  "../../2026_microproteins_zenodo/figures/fig5_f/rnaseq2_downreg_enrichment.KEGG.tsv",
  show_col_types = FALSE
) %>%
  dplyr::rename(
    term = `term description`,
    gene_count = `observed gene count`
  )

# Identify pathways by regulation status ---------------------------------

up_paths <- union(rnaseq1_up$term, rnaseq2_up$term)
down_paths <- union(rnaseq1_down$term, rnaseq2_down$term)

# Combine all-gene enrichment results from both RNA-seq experiments
combined_df <- bind_rows(rnaseq1_all, rnaseq2_all) %>%
  mutate(
    regulation_status = case_when(
      term %in% up_paths & term %in% down_paths ~ "Mixed",
      term %in% up_paths ~ "Upregulated",
      term %in% down_paths ~ "Downregulated",
      TRUE ~ "Unknown"
    )
  ) %>%
  filter(regulation_status != "Unknown")

# Create one background annotation per pathway
bg_df <- combined_df %>%
  select(term, regulation_status) %>%
  distinct()

# Order pathways by mean enrichment strength ------------------------------
term_order <- combined_df %>%
  group_by(term) %>%
  summarise(
    mean_strength = mean(strength, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(mean_strength, term) %>%
  pull(term)

combined_df <- combined_df %>%
  mutate(term = factor(term, levels = term_order))

bg_df <- bg_df %>%
  mutate(term = factor(term, levels = term_order))

# Save the CSV files needed to reproduce the final plot -------------------
write_csv(combined_df, "../../2026_microproteins_zenodo/figures/fig5_f/combined_df.csv")
write_csv(bg_df, "../../2026_microproteins_zenodo/figures/fig5_f/bg_df.csv")

# Build the final plot ----------------------------------------------------

tile_x <- mean(range(combined_df$strength, na.rm = TRUE))

p <- ggplot(combined_df, aes(x = strength, y = term)) +
  geom_tile(
    data = bg_df,
    aes(x = tile_x, y = term, fill = regulation_status),
    width = Inf,
    height = 0.9,
    alpha = 0.25,
    inherit.aes = FALSE
  ) +
  geom_point(
    aes(size = gene_count, color = source),
    alpha = 1
  ) +
  scale_fill_manual(
    values = c(
      "Upregulated" = "red",
      "Downregulated" = "blue",
      "Mixed" = "grey70"
    ),
    labels = c(
      "Upregulated" = "Up",
      "Downregulated" = "Down",
      "Mixed" = "Mixed"
    ),
    name = "Regulation"
  ) +
  scale_color_manual(
    values = c(
      "RNAseq1" = "black",
      "RNAseq2" = "seagreen4"
    ),
    labels = c(
      "RNAseq1" = "RNA-seq 1",
      "RNAseq2" = "RNA-seq 2"
    ),
    name = "Experiment",
    guide = guide_legend(
      override.aes = list(size = 2)
    )
  ) +
  scale_size_continuous(
    name = "Gene Count",
    limits = c(0, 30),
    breaks = c(5, 10, 20, 30),
    range = c(0.1, 5)
  ) +
  labs(
    x = "Enrichment Strength",
    y = "KEGG Pathway"
  ) +
  theme(
    text = element_text(size = 10, face = "bold", color = "black"),
    axis.text.y = element_text(size = 10, color = "black", face = "plain"),
    axis.text.x = element_text(
      size = 10,
      color = "black",
      face = "plain",
      angle = 90,
      hjust = 1
    ),
    axis.title = element_text(size = 10),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 10, face = "plain"),
    legend.key.height = grid::unit(0.35, "cm"),
    legend.key.width = grid::unit(0.45, "cm"),
    legend.spacing.y = grid::unit(0.05, "cm"),
    legend.spacing.x = grid::unit(0.15, "cm"),
    legend.box.spacing = grid::unit(0.2, "cm"),
    legend.margin = margin(0, 0, 0, 0),
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(linewidth = 0.4, color = "black")
  )

# Save only the requested final plots ------------------------------------
ggsave(
  "../../2026_microproteins_zenodo/figures/fig5_f/combined_upreg_kegg_dotplot_background.pdf",
  plot = p,
  width = 6.5,
  height = 3.2,
  units = "in",
  dpi = 300
)

ggsave(
  "../../2026_microproteins_zenodo/figures/fig5_f/combined_upreg_kegg_dotplot_background.png",
  plot = p,
  width = 5.5,
  height = 3.2,
  units = "in",
  dpi = 300
)