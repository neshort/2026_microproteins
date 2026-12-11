# Combined P4, P5, and P6 volcano plots
# Shape indicates assay and whether genes are shared between assays
# Colour indicates regulation
# Non-significant genes are grey
# RNA-seq 1 only: translucent circles
# RNA-seq 2 only: translucent squares
# Shared: opaque triangles
#
# Shared status is treatment-specific:
#   P4 triangles = significant P4 DEGs in both RNA-seq 1 and RNA-seq 2
#   P5 triangles = significant P5 DEGs in both RNA-seq 1 and RNA-seq 2
#   P6 has RNA-seq 2 data only, so all P6 genes are RNA-seq 2 only
#
# Significance requires:
# adjusted P-value <= 0.05 AND absolute log2 fold change >= 1
# Therefore, log2 fold changes of exactly -1 and 1 are significant
#
# P5 labels are added only when -log10 adjusted P-value > 10.
# Labels use preferredName from the P5 annotation files, with gene_id as fallback.

# Set working directory ---------------------------------------------------
if (requireNamespace("rstudioapi", quietly = TRUE) &&
    rstudioapi::isAvailable()) {
  script_path <- rstudioapi::getActiveDocumentContext()$path
  if (nzchar(script_path)) setwd(dirname(script_path))
}

# Load requirements -------------------------------------------------------
required_packages <- c("DESeq2", "ggplot2", "dplyr", "ggrepel")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Install the following packages before running this script: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

library(DESeq2)
library(ggplot2)
library(dplyr)
library(ggrepel)

# Helper functions --------------------------------------------------------
run_deseq <- function(count_file, sample_names, condition_vector) {
  counts <- read.csv(
    count_file,
    header = TRUE,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  if (ncol(counts) != length(sample_names)) {
    stop(
      count_file, " contains ", ncol(counts),
      " sample columns, but ", length(sample_names),
      " sample names were supplied.",
      call. = FALSE
    )
  }
  
  colnames(counts) <- sample_names
  counts <- as.matrix(counts)
  storage.mode(counts) <- "numeric"
  counts <- counts[rowSums(counts) > 0, , drop = FALSE]
  
  condition <- factor(condition_vector)
  coldata <- data.frame(
    row.names = colnames(counts),
    condition = condition
  )
  
  dds <- DESeqDataSetFromMatrix(
    countData = round(counts),
    colData = coldata,
    design = ~ condition
  )
  
  DESeq(dds, quiet = TRUE)
}

extract_results <- function(dds, treatment, assay_name) {
  result <- results(
    dds,
    contrast = c("condition", treatment, "C")
  )
  
  result_df <- as.data.frame(result)
  result_df$gene_id <- rownames(result_df)
  result_df$assay <- assay_name
  result_df$treatment <- treatment
  
  result_df %>%
    mutate(
      # Equality is deliberately included: -1 and +1 are significant.
      significant = !is.na(padj) &
        padj <= 0.05 &
        abs(log2FoldChange) >= 1,
      regulation = case_when(
        significant & log2FoldChange >= 1 ~ "Upregulated",
        significant & log2FoldChange <= -1 ~ "Downregulated",
        TRUE ~ "Not significant"
      )
    ) %>%
    filter(
      is.finite(log2FoldChange),
      !is.na(padj),
      padj > 0
    ) %>%
    mutate(
      neg_log10_padj = -log10(padj)
    )
}

# Read and validate P5 annotation files ----------------------------------
read_p5_annotation <- function(annotation_file) {
  annotation <- read.csv(
    annotation_file,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  required_columns <- c("gene_id", "preferredName")
  missing_columns <- setdiff(required_columns, names(annotation))
  
  if (length(missing_columns) > 0) {
    stop(
      annotation_file,
      " is missing required column(s): ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }
  
  annotation %>%
    select(gene_id, preferredName) %>%
    mutate(
      gene_id = as.character(gene_id),
      preferredName = trimws(as.character(preferredName)),
      preferredName = na_if(preferredName, "")
    ) %>%
    distinct(gene_id, .keep_all = TRUE)
}

add_p5_annotation <- function(results_df, annotation_df) {
  results_df %>%
    mutate(gene_id = as.character(gene_id)) %>%
    left_join(annotation_df, by = "gene_id") %>%
    mutate(
      # Use gene_id if a preferredName is unavailable.
      plot_label = coalesce(preferredName, gene_id)
    )
}

# Mark shared DEGs separately for each treatment --------------------------
# A gene is shared for a treatment only if it is significant in that same
# treatment in both RNA-seq 1 and RNA-seq 2.
mark_shared <- function(rnaseq1_results, rnaseq2_results) {
  shared_ids <- intersect(
    rnaseq1_results$gene_id[rnaseq1_results$significant],
    rnaseq2_results$gene_id[rnaseq2_results$significant]
  )
  
  rnaseq1_results <- rnaseq1_results %>%
    mutate(
      shared = gene_id %in% shared_ids,
      plot_group = if_else(shared, "Shared", "RNA-seq 1 only")
    )
  
  rnaseq2_results <- rnaseq2_results %>%
    mutate(
      shared = gene_id %in% shared_ids,
      plot_group = if_else(shared, "Shared", "RNA-seq 2 only")
    )
  
  list(
    rnaseq1 = rnaseq1_results,
    rnaseq2 = rnaseq2_results,
    shared_ids = shared_ids
  )
}

make_combined_volcano <- function(
    combined_results,
    title_text,
    output_file,
    add_labels = FALSE
) {
  # Add an empty label column when labels are not supplied. This keeps the
  # function safe for P4 and P6, which do not contain P5 annotations.
  if (!"plot_label" %in% names(combined_results)) {
    combined_results$plot_label <- NA_character_
  }
  
  plot_data <- combined_results %>%
    mutate(
      plot_label = as.character(plot_label),
      regulation = factor(
        regulation,
        levels = c("Upregulated", "Downregulated", "Not significant")
      ),
      plot_group = factor(
        plot_group,
        levels = c("RNA-seq 1 only", "RNA-seq 2 only", "Shared")
      )
    )
  
  if (nrow(plot_data) == 0) {
    stop("No plotting data were found.", call. = FALSE)
  }
  
  p <- ggplot(
    plot_data,
    aes(
      x = log2FoldChange,
      y = neg_log10_padj,
      colour = regulation,
      shape = plot_group,
      alpha = plot_group
    )
  ) +
    geom_point(size = 2, stroke = 0) +
    geom_hline(
      yintercept = -log10(0.05),
      linetype = "dotted",
      colour = "black",
      linewidth = 0.4
    ) +
    geom_vline(
      xintercept = c(-1, 1),
      linetype = "dashed",
      colour = "black",
      linewidth = 0.4
    ) +
    scale_colour_manual(
      values = c(
        "Upregulated" = "red",
        "Downregulated" = "blue",
        "Not significant" = "grey70"
      ),
      name = "Regulation",
      drop = FALSE
    ) +
    scale_shape_manual(
      values = c(
        "RNA-seq 1 only" = 16,
        "RNA-seq 2 only" = 15,
        "Shared" = 17
      ),
      name = "Gene status",
      drop = FALSE
    ) +
    scale_alpha_manual(
      values = c(
        "RNA-seq 1 only" = 0.35,
        "RNA-seq 2 only" = 0.35,
        "Shared" = 1
      ),
      guide = "none",
      drop = FALSE
    ) +
    coord_cartesian(xlim = c(-8, 8), ylim = c(0, 40)) +
    labs(
      x = "Log2 Fold Change",
      y = "-Log10 Adjusted P-value",
      title = title_text
    ) +
    theme_classic() +
    theme(
      panel.grid = element_blank(),
      panel.background = element_blank(),
      axis.line = element_line(linewidth = 0.4, color = "black"),
      text = element_text(face = "plain", colour = "black"),
      plot.title = element_text(size = 10, face = "bold"),
      axis.title = element_text(size = 10, face = "bold"),
      axis.text = element_text(size = 10, colour = "black"),
      axis.text.x = element_text(margin = margin(t = 10)),
      axis.ticks = element_line(linewidth = 0.3),
      axis.ticks.length = grid::unit(0.1, "cm"),
      legend.title = element_text(size = 10, face = "bold"),
      legend.text = element_text(size = 10),
      legend.key.size = grid::unit(0.5, "cm"),
      legend.spacing.y = grid::unit(0.05, "cm"),
      legend.spacing.x = grid::unit(0.15, "cm"),
      legend.box.spacing = grid::unit(0.2, "cm"),
      legend.margin = margin(0, 0, 0, 0)
    ) +
    guides(
      colour = guide_legend(
        title = "Regulation",
        order = 1,
        override.aes = list(size = 2.5, alpha = 1)
      ),
      shape = guide_legend(
        title = "Gene status",
        order = 2,
        override.aes = list(size = 2.5, alpha = 1)
      )
    )
  
  # Add the text layer only when labels were explicitly requested.
  # This prevents P4 and P6 from evaluating a missing label aesthetic.
  if (isTRUE(add_labels)) {
    label_data <- plot_data %>%
      filter(
        neg_log10_padj > 10,
        !is.na(plot_label),
        plot_label != ""
      )
    
  #   p <- p + geom_text_repel(
  #     data = label_data,
  #     aes(label = plot_label),
  #     size = 3,
  #     colour = "black",
  #     box.padding = 0.4,
  #     point.padding = 0.25,
  #     max.overlaps = Inf,
  #     min.segment.length = 0,
  #     seed = 123,
  #     inherit.aes = TRUE
  #   )
   }
  
  ggsave(
    filename = output_file,
    plot = p,
    width = 3.5,
    height = 3,
    dpi = 300
  )
  
  print(p)
  invisible(p)
}

# RNA-seq 2 ---------------------------------------------------------------
# ICL assay, March 2025

dds_rnaseq2 <- run_deseq(
  count_file = "../../2026_microproteins_zenodo/figures/fig5_bcd/rnaseq2_count.csv",
  sample_names = c(
    "P4_a", "P4_b", "P4_c",
    "C_a", "C_b", "C_c",
    "P5_a", "P5_b", "P5_c",
    "P6_a", "P6_b", "P6_c"
  ),
  condition_vector = rep(c("P4", "C", "P5", "P6"), each = 3)
)

rnaseq2_p4 <- extract_results(dds_rnaseq2, "P4", "RNA-seq 2")
rnaseq2_p5 <- extract_results(dds_rnaseq2, "P5", "RNA-seq 2")
rnaseq2_p6 <- extract_results(dds_rnaseq2, "P6", "RNA-seq 2") %>%
  mutate(
    shared = FALSE,
    plot_group = "RNA-seq 2 only"
  )

# RNA-seq 1 ---------------------------------------------------------------
# Stanford assay, May 2024

dds_rnaseq1 <- run_deseq(
  count_file = "../../2026_microproteins_zenodo/figures/fig5_bcd/rnaseq1_count_edited.csv",
  sample_names = c(
    "P5_a", "P4_a", "C_a",
    "P5_b", "P4_b", "C_b"
  ),
  condition_vector = c("P5", "P4", "C", "P5", "P4", "C")
)

rnaseq1_p4 <- extract_results(dds_rnaseq1, "P4", "RNA-seq 1")
rnaseq1_p5 <- extract_results(dds_rnaseq1, "P5", "RNA-seq 1")

# Determine shared genes separately for P4 and P5 --------------------------
shared_p4 <- mark_shared(rnaseq1_p4, rnaseq2_p4)
shared_p5 <- mark_shared(rnaseq1_p5, rnaseq2_p5)

# Add P5 preferredName annotations ---------------------------------------
rnaseq1_p5_annotation <- read_p5_annotation(
  "../../2026_microproteins_zenodo/figures/fig5_bcd/rnaseq1_celegans_P5_significant_results_annotated.csv"
)

rnaseq2_p5_annotation <- read_p5_annotation(
  "../../2026_microproteins_zenodo/figures/fig5_bcd/rnaseq2_celegans_P5_significant_results_annotated.csv"
)

shared_p5$rnaseq1 <- add_p5_annotation(
  shared_p5$rnaseq1,
  rnaseq1_p5_annotation
)

shared_p5$rnaseq2 <- add_p5_annotation(
  shared_p5$rnaseq2,
  rnaseq2_p5_annotation
)

# Optional: save treatment-specific shared DEG IDs ------------------------
write.csv(
  data.frame(gene_id = shared_p4$shared_ids),
  "../../2026_microproteins_zenodo/figures/fig5_bcd/P4_shared_DEG_ids.csv",
  row.names = FALSE
)

write.csv(
  data.frame(gene_id = shared_p5$shared_ids),
  "../../2026_microproteins_zenodo/figures/fig5_bcd/P5_shared_DEG_ids.csv",
  row.names = FALSE
)

# Combine matching treatments --------------------------------------------
combined_p4 <- bind_rows(shared_p4$rnaseq1, shared_p4$rnaseq2)
combined_p5 <- bind_rows(shared_p5$rnaseq1, shared_p5$rnaseq2)

# Create plots ------------------------------------------------------------
make_combined_volcano(
  combined_results = combined_p4,
  title_text = "156126",
  output_file = "../../2026_microproteins_zenodo/figures/fig5_bcd/Combined_RNAseq1_RNAseq2_P4_VolcanoPlot.pdf"
)

make_combined_volcano(
  combined_results = combined_p5,
  title_text = "332690",
  output_file = "../../2026_microproteins_zenodo/figures/fig5_bcd/Combined_RNAseq1_RNAseq2_P5_VolcanoPlot.pdf",
  add_labels = TRUE
)

make_combined_volcano(
  combined_results = rnaseq2_p6,
  title_text = "290634",
  output_file = "../../2026_microproteins_zenodo/figures/fig5_bcd/RNAseq2_P6_VolcanoPlot.pdf"
)
