# Set working directory ---------------------------------------------------
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Load libraries ----------------------------------------------------------
library(readxl)
library(tidyverse)
library(ggpattern)
library(showtext)
library(patchwork)
library(cowplot)
library(grid)
library(gtable)
library(gridExtra)

# Font setup --------------------------------------------------------------
font_add("Arial",
         regular    = "/System/Library/Fonts/Supplemental/Arial.ttf",
         bold       = "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
         italic     = "/System/Library/Fonts/Supplemental/Arial Italic.ttf",
         bolditalic = "/System/Library/Fonts/Supplemental/Arial Bold Italic.ttf")
showtext_auto()
showtext_opts(dpi = 300)

# Shared parameters -------------------------------------------------------
cell_size_in <- 0.155
legend_width <- 1.9
y_label_width <- 1.2
n_conditions <- 2
leg_width    <- 0.7

shared_theme <- theme(
  text              = element_text(family = "Arial", face = "bold", color = "black"),
  axis.text.x       = element_text(face = "plain", size = 10, angle = 90,
                                   hjust = 1, vjust = 0.5, color = "black"),
  axis.text.y       = element_text(face = "plain", size = 10, color = "black"),
  axis.title.x      = element_text(size = 10),
  axis.title.y      = element_text(size = 10),
  legend.title      = element_text(margin = margin(b = 10), size = 10),
  legend.text       = element_text(face = "plain", size = 10),
  plot.margin       = margin(0, 0, 0, 0, "pt"),
  panel.grid        = element_blank(),
  panel.border      = element_blank(),
  panel.background  = element_rect(fill = "transparent", colour = NA),
  plot.background   = element_rect(fill = "transparent", colour = NA),
  legend.background = element_rect(fill = "transparent", colour = NA),
  panel.spacing     = unit(0, "pt")
)

shared_tile_params <- list(
  width                    = 1,
  height                   = 1,
  pattern_density          = 0.05,
  pattern_spacing          = 0.09,
  pattern_angle            = 45,
  pattern_key_scale_factor = 0.6,
  color                    = "grey80"
)

shared_colorbar <- guides(
  pattern = "none",
  fill    = guide_colorbar(
    barheight = unit(2,   "cm"),
    barwidth  = unit(0.3, "cm")
  )
)

# Helper function to process data -----------------------------------------
process_heatmap_data <- function(filepath, value_col, drop_cols = NULL) {
  df <- read_csv(filepath)
  
  if (!is.null(drop_cols)) {
    df <- df %>% select(-all_of(drop_cols))
  }
  
  original_conditions <- names(df)[-1] %>%
    str_replace("_\\d+$", "") %>%
    unique()
  
  original_proteins_order <- df$small_protein
  
  df_long <- df %>%
    pivot_longer(-small_protein, names_to = "replicate", values_to = "value") %>%
    mutate(condition = str_replace(replicate, "_\\d+$", ""))
  
  df_avg <- df_long %>%
    group_by(small_protein, condition) %>%
    summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    mutate(
      value         = ifelse(is.nan(value), NA, value),
      is_na         = is.na(value),
      condition     = factor(condition, levels = original_conditions),
      small_protein = factor(small_protein, levels = original_proteins_order)
    ) %>%
    rename(!!value_col := value)
  
  list(
    df_avg                  = df_avg,
    original_conditions     = original_conditions,
    original_proteins_order = original_proteins_order
  )
}

# Helper: extract panel and bottom axis together --------------------------
extract_panel_with_bottom_axis <- function(p, keep_left_y = FALSE) {
  gt <- ggplotGrob(p)
  
  panel_idx <- which(gt$layout$name == "panel")
  if (length(panel_idx) != 1) {
    stop("Expected exactly one panel in plot grob.")
  }
  
  panel_row_t <- gt$layout$t[panel_idx]
  panel_row_b <- gt$layout$b[panel_idx]
  panel_col_l <- gt$layout$l[panel_idx]
  panel_col_r <- gt$layout$r[panel_idx]
  
  axis_b_idx <- which(gt$layout$name == "axis-b")
  if (length(axis_b_idx) == 0) {
    stop("No bottom axis found in plot grob.")
  }
  
  axis_b_idx <- axis_b_idx[1]
  axis_b_row_t <- gt$layout$t[axis_b_idx]
  axis_b_row_b <- gt$layout$b[axis_b_idx]
  
  left_col <- panel_col_l
  if (keep_left_y) {
    axis_l_idx <- which(grepl("^axis-l", gt$layout$name))
    ylab_l_idx <- which(grepl("^ylab-l", gt$layout$name))
    left_candidates <- c(gt$layout$l[axis_l_idx], gt$layout$l[ylab_l_idx], panel_col_l)
    left_col <- min(left_candidates, na.rm = TRUE)
  }
  
  sub_cols <- left_col:panel_col_r
  sub_rows <- panel_row_t:axis_b_row_b
  
  out <- gtable(
    widths = gt$widths[sub_cols],
    heights = gt$heights[sub_rows]
  )
  
  keep <- gt$layout$t >= min(sub_rows) & gt$layout$b <= max(sub_rows) &
    gt$layout$l >= min(sub_cols) & gt$layout$r <= max(sub_cols)
  
  sub_layout <- gt$layout[keep, ]
  sub_grobs  <- gt$grobs[keep]
  
  sub_layout$t <- sub_layout$t - min(sub_rows) + 1
  sub_layout$b <- sub_layout$b - min(sub_rows) + 1
  sub_layout$l <- sub_layout$l - min(sub_cols) + 1
  sub_layout$r <- sub_layout$r - min(sub_cols) + 1
  
  for (i in seq_len(nrow(sub_layout))) {
    out <- gtable_add_grob(
      out,
      grobs = sub_grobs[[i]],
      t = sub_layout$t[i],
      l = sub_layout$l[i],
      b = sub_layout$b[i],
      r = sub_layout$r[i],
      z = sub_layout$z[i],
      clip = sub_layout$clip[i],
      name = sub_layout$name[i]
    )
  }
  
  out
}

# Helper: match panel widths exactly without shrinking labeled plot -------
match_panel_widths_keep_growth_labels <- function(growth_gt, ...) {
  other_grobs <- list(...)
  all_grobs <- c(list(growth_gt), other_grobs)
  
  get_panel_col <- function(gt) {
    idx <- which(gt$layout$name == "panel")[1]
    gt$layout$l[idx]
  }
  
  panel_cols <- lapply(all_grobs, get_panel_col)
  panel_widths <- Map(function(gt, col) gt$widths[col], all_grobs, panel_cols)
  target_panel_width <- do.call(unit.pmax, panel_widths)
  
  for (i in seq_along(all_grobs)) {
    all_grobs[[i]]$widths[panel_cols[[i]]] <- target_panel_width
  }
  
  all_grobs
}

# Helper: bind gtables horizontally with zero gap -------------------------
bind_gtables_zero_gap <- function(...) {
  grobs <- list(...)
  if (length(grobs) == 1) return(grobs[[1]])
  do.call(gridExtra::arrangeGrob, c(grobs, nrow = 1, padding = unit(0, "pt")))
}

# Process expression and growth data --------------------------------------
expr_data <- process_heatmap_data(
  filepath  = "../../2026_microproteins_zenodo/figures/fig3_b/expression_data.csv",
  value_col = "expression",
  drop_cols = c("iptg_and_rhamnose_1", "iptg_and_rhamnose_2")
)

growth_data <- process_heatmap_data(
  filepath  = "../../2026_microproteins_zenodo/figures/fig3_b/growth_data.csv",
  value_col = "growth",
  drop_cols = c("iptg_and_rhamnose_1", "iptg_and_rhamnose_2")
)

df_avg  <- expr_data$df_avg
df2_avg <- growth_data$df_avg

# Align protein order between plots ---------------------------------------
shared_proteins <- intersect(
  levels(df_avg$small_protein),
  levels(df2_avg$small_protein)
)

# ── Exclude specific proteins ─────────────────────────────────────────────
exclude_proteins <- c("387343_A","387343_B")          # add more here if needed
shared_proteins  <- shared_proteins[!shared_proteins %in% exclude_proteins]

df_avg <- df_avg %>%
  filter(small_protein %in% shared_proteins) %>%
  mutate(small_protein = factor(small_protein, levels = rev(shared_proteins)))

df2_avg <- df2_avg %>%
  filter(small_protein %in% shared_proteins) %>%
  mutate(small_protein = factor(small_protein, levels = rev(shared_proteins)))

# Process n_features data -------------------------------------------------
df_nfeat <- read_csv("../../2026_microproteins_zenodo/figures/fig3_b/n_features.csv") %>%
  mutate(
    screen1            = as.numeric(screen1),
    screen2            = as.numeric(screen2),
    screen2_unfiltered = as.numeric(screen2_unfiltered)
  )

# Check for non-numeric values
df_nfeat %>%
  filter(is.na(screen1) | is.na(screen2)) %>%
  print()

# Pivot screen1 + screen2 (filtered)
df3_avg <- df_nfeat %>%
  select(small_protein, screen1, screen2) %>%
  pivot_longer(-small_protein,
               names_to  = "condition",
               values_to = "n_features") %>%
  mutate(
    is_na         = is.na(n_features),
    condition     = factor(condition, levels = c("screen1", "screen2")),
    small_protein = factor(small_protein, levels = rev(shared_proteins))
  ) %>%
  filter(small_protein %in% shared_proteins)

# Pivot screen1 + screen2_unfiltered
df4_avg <- df_nfeat %>%
  select(small_protein, screen1, screen2_unfiltered) %>%
  pivot_longer(-small_protein,
               names_to  = "condition",
               values_to = "n_features") %>%
  mutate(
    is_na         = is.na(n_features),
    condition     = factor(condition, levels = c("screen1", "screen2_unfiltered")),
    small_protein = factor(small_protein, levels = rev(shared_proteins))
  ) %>%
  filter(small_protein %in% shared_proteins)

# Calculate plot dimensions -----------------------------------------------
n_proteins          <- length(shared_proteins)
plot_width          <- n_conditions * cell_size_in + legend_width + y_label_width
plot_height         <- n_proteins   * cell_size_in + 0.6
plot_width_combined <- n_conditions * cell_size_in * 3 + legend_width * 2.5 + y_label_width

# Growth plot -------------------------------------------------------------
p_growth <- ggplot(df2_avg, aes(x = condition, y = small_protein)) +
  do.call(geom_tile_pattern, c(
    list(aes(fill = growth, pattern = is_na),
         pattern_fill = "black"),
    shared_tile_params
  )) +
  scale_pattern_manual(values = c(`TRUE` = "stripe", `FALSE` = "none")) +
  scale_fill_gradient(
    name     = "Growth",
    low      = "gray88",
    high     = "black",
    na.value = "white", 
    limits = c(5,25),
    breaks = c(5,10,15,20,25)
  ) +
  scale_x_discrete(
    labels = c("no_iptg" = "0 mM", "iptg" = "0.5 mM"),
    expand = c(0, 0)
  ) +
  scale_y_discrete(expand = c(0, 0)) +
  coord_fixed(ratio = 1, clip = "off") +
  shared_theme +
  labs(x = NULL, y = NULL) +
  shared_colorbar

# Expression plot ---------------------------------------------------------
p_expr <- ggplot(df_avg, aes(x = condition, y = small_protein)) +
  do.call(geom_tile_pattern, c(
    list(aes(fill = expression, pattern = is_na),
         pattern_fill = "grey"),
    shared_tile_params
  )) +
  scale_pattern_manual(values = c(`TRUE` = "stripe", `FALSE` = "none")) +
  scale_fill_gradient(
    name     = "Expression",
    low      = "antiquewhite2",
    high     = "chocolate4",
    na.value = "white",
    limits = c(0,25),
    breaks = c(0,5,10,15,20,25)
  ) +
  scale_x_discrete(
    labels = c("no_iptg" = "0 mM", "iptg" = "0.5 mM"),
    expand = c(0, 0)
  ) +
  scale_y_discrete(expand = c(0, 0)) +
  coord_fixed(ratio = 1, clip = "off") +
  shared_theme +
  theme(
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank()
  ) +
  labs(x = NULL, y = NULL) +
  shared_colorbar

# N features plot (filtered) ----------------------------------------------
p_nfeat <- ggplot(df3_avg, aes(x = condition, y = small_protein)) +
  do.call(geom_tile_pattern, c(
    list(aes(fill = n_features, pattern = is_na),
         pattern_fill = "grey"),
    shared_tile_params
  )) +
  scale_pattern_manual(values = c(`TRUE` = "stripe", `FALSE` = "none")) +
  scale_fill_gradient(
    name     = "N Features",
    low      = "lightcyan2",
    high     = "darkcyan",
    na.value = "white", 
    breaks = c(100,200,300,400)
  ) +
  scale_x_discrete(
    labels = c("screen1" = "Screen 1",
               "screen2" = "Screen 2"),
    expand = c(0, 0)
  ) +
  scale_y_discrete(expand = c(0, 0)) +
  coord_fixed(ratio = 1, clip = "off") +
  shared_theme +
  theme(
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank(),
    axis.ticks.x = element_blank()
  ) +
  labs(x = NULL, y = NULL) +
  shared_colorbar

# N features plot (unfiltered) --------------------------------------------
p_nfeat_unfilt <- ggplot(df4_avg, aes(x = condition, y = small_protein)) +
  do.call(geom_tile_pattern, c(
    list(aes(fill = n_features, pattern = is_na),
         pattern_fill = "grey"),
    shared_tile_params
  )) +
  scale_pattern_manual(values = c(`TRUE` = "stripe", `FALSE` = "none")) +
  scale_fill_gradient(
    name     = "# features",
    low      = "white",
    high     = "darkcyan",
    na.value = "white", 
    limits = c(0,650),
    breaks = c(0,200,400,600)
  ) +
  scale_x_discrete(
    labels = c("screen1"            = "Screen 1",
               "screen2_unfiltered" = "Screen 2"),
    expand = c(0, 0)
  ) +
  scale_y_discrete(expand = c(0, 0)) +
  coord_fixed(ratio = 1, clip = "off") +
  shared_theme +
  theme(
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank()
    ) +
  labs(x = NULL, y = NULL) +
  shared_colorbar

# Extract legends ---------------------------------------------------------
leg_growth       <- get_legend(p_growth)
leg_expr         <- get_legend(p_expr)
leg_nfeat        <- get_legend(p_nfeat)
leg_nfeat_unfilt <- get_legend(p_nfeat_unfilt)

# Strip legends from plots ------------------------------------------------
p_growth_noleg       <- p_growth       + theme(legend.position = "none")
p_expr_noleg         <- p_expr         + theme(legend.position = "none")
p_nfeat_noleg        <- p_nfeat        + theme(legend.position = "none")
p_nfeat_unfilt_noleg <- p_nfeat_unfilt + theme(legend.position = "none")

# Extract only needed parts of plots --------------------------------------
g_growth_panel <- extract_panel_with_bottom_axis(p_growth_noleg, keep_left_y = TRUE)
g_expr_panel   <- extract_panel_with_bottom_axis(p_expr_noleg, keep_left_y = FALSE)
g_nfeat_panel  <- extract_panel_with_bottom_axis(p_nfeat_noleg, keep_left_y = FALSE)
g_nfeat_unfilt_panel <- extract_panel_with_bottom_axis(p_nfeat_unfilt_noleg, keep_left_y = FALSE)

# Helper: match total gtable heights by equalising the axis-b row ----------
match_gtable_heights <- function(...) {
  grobs <- list(...)
  
  # The axis-b row is always the last row in our extracted gtables
  get_axisb_row <- function(gt) nrow(gt$layout %>% filter(grepl("axis-b", name)) %>% slice(1)) 
  
  # Simpler: axis-b is the last row index
  last_rows <- lapply(grobs, function(gt) length(gt$heights))
  
  # Get the axis-b row heights
  axisb_heights <- lapply(grobs, function(gt) gt$heights[length(gt$heights)])
  
  # Take the maximum
  max_height <- do.call(unit.pmax, axisb_heights)
  
  # Apply to all
  lapply(grobs, function(gt) {
    gt$heights[length(gt$heights)] <- max_height
    gt
  })
}

# Helper: pad left of non-growth gtables to match growth's left margin ----
align_left_margins <- function(growth_gt, ...) {
  other_grobs <- list(...)
  
  # Get the panel column index for growth
  growth_panel_col <- growth_gt$layout$l[which(growth_gt$layout$name == "panel")[1]]
  
  # Sum of all widths to the LEFT of the panel in growth
  if (growth_panel_col > 1) {
    left_margin_width <- Reduce("+", growth_gt$widths[seq_len(growth_panel_col - 1)])
  } else {
    left_margin_width <- unit(0, "pt")
  }
  
  # Pad each other gtable on the left with an empty spacer column
  padded <- lapply(other_grobs, function(gt) {
    gt_panel_col <- gt$layout$l[which(gt$layout$name == "panel")[1]]
    
    if (gt_panel_col > 1) {
      existing_left <- Reduce("+", gt$widths[seq_len(gt_panel_col - 1)])
    } else {
      existing_left <- unit(0, "pt")
    }
    
    # How much extra padding is needed?
    extra <- unit.pmax(left_margin_width, existing_left) 
    
    # Insert a spacer column at position 1 with the difference
    pad_width <- left_margin_width - existing_left  # may be negative-safe via unit.pmax
    
    gtable_add_cols(gt, widths = pad_width, pos = 0)
  })
  
  c(list(growth_gt), padded)
}

# Match only panel widths, preserving growth label area -------------------
matched_filtered <- match_panel_widths_keep_growth_labels(
  g_growth_panel,
  g_expr_panel,
  g_nfeat_panel
)

g_growth_panel2 <- matched_filtered[[1]]
g_expr_panel2   <- matched_filtered[[2]]
g_nfeat_panel2  <- matched_filtered[[3]]

# ✅ NEW: equalise axis-b row heights so all panels are the same total height
height_matched_filtered <- match_gtable_heights(
  g_growth_panel2,
  g_expr_panel2,
  g_nfeat_panel2
)

g_growth_panel2 <- height_matched_filtered[[1]]
g_expr_panel2   <- height_matched_filtered[[2]]
g_nfeat_panel2  <- height_matched_filtered[[3]]

# ✅ NEW: pad left margins so panel columns are horizontally co-registered
left_aligned_filtered <- align_left_margins(
  g_growth_panel2, g_expr_panel2, g_nfeat_panel2
)
g_growth_panel2 <- left_aligned_filtered[[1]]
g_expr_panel2   <- left_aligned_filtered[[2]]
g_nfeat_panel2  <- left_aligned_filtered[[3]]

# Bind
heatmap_row_filtered <- bind_gtables_zero_gap(
  g_growth_panel2, g_expr_panel2, g_nfeat_panel2
)


### 

matched_unfiltered <- match_panel_widths_keep_growth_labels(
  g_growth_panel,
  g_expr_panel,
  g_nfeat_unfilt_panel
)

g_growth_panel3      <- matched_unfiltered[[1]]
g_expr_panel3        <- matched_unfiltered[[2]]
g_nfeat_unfilt_panel2 <- matched_unfiltered[[3]]

# ✅ NEW: equalise axis-b row heights
height_matched_unfiltered <- match_gtable_heights(
  g_growth_panel3,
  g_expr_panel3,
  g_nfeat_unfilt_panel2
)

g_growth_panel3       <- height_matched_unfiltered[[1]]
g_expr_panel3         <- height_matched_unfiltered[[2]]
g_nfeat_unfilt_panel2 <- height_matched_unfiltered[[3]]

# ✅ NEW: pad left margins
left_aligned_unfiltered <- align_left_margins(
  g_growth_panel3, g_expr_panel3, g_nfeat_unfilt_panel2
)
g_growth_panel3       <- left_aligned_unfiltered[[1]]
g_expr_panel3         <- left_aligned_unfiltered[[2]]
g_nfeat_unfilt_panel2 <- left_aligned_unfiltered[[3]]

heatmap_row_unfiltered <- bind_gtables_zero_gap(
  g_growth_panel3, g_expr_panel3, g_nfeat_unfilt_panel2
)

# Build zero-gap heatmap rows ---------------------------------------------
heatmap_row_filtered <- bind_gtables_zero_gap(
  g_growth_panel2,
  g_expr_panel2,
  g_nfeat_panel2
)

heatmap_row_unfiltered <- bind_gtables_zero_gap(
  g_growth_panel3,
  g_expr_panel3,
  g_nfeat_unfilt_panel2
)

p_combined2 <- plot_grid(
  heatmap_row_unfiltered,
  leg_growth,
  leg_expr,
  leg_nfeat_unfilt,
  nrow = 1,
  rel_widths = c(3, leg_width, leg_width, leg_width),
  align = "v",
  axis = "lr"
)

ggsave("../../2026_microproteins_zenodo/figures/fig3_b/combined_growth_expr_nfeat_unfiltered.png",
       plot   = p_combined2,
       width  = plot_width_combined,
       height = plot_height,
       dpi    = 300,
       bg     = "transparent")
