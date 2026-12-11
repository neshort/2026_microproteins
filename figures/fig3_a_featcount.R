
###


# Set working directory ---------------------------------------------------
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Load requirements -------------------------------------------------------
library(readr)
library(tidyr)
library(dplyr)
library(ggplot2)
library(tidyverse)
library(ggbreak)
library(showtext)

font_add("Arial",
         regular = "/System/Library/Fonts/Supplemental/Arial.ttf",
         bold    = "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
         italic  = "/System/Library/Fonts/Supplemental/Arial Italic.ttf",
         bolditalic = "/System/Library/Fonts/Supplemental/Arial Bold Italic.ttf")
showtext_auto()
showtext_opts(dpi = 300)

# Load data ---------------------------------------------------------------

# Read the CSV
df <- read_csv("../../2026_microproteins_zenodo/figures/fig3_a/be001_be002_merged_hits.csv")


# Format data -------------------------------------------------------------

# Separate be001
be001 <- df %>%
  select(starts_with("be001")) %>%
  rename_with(~ str_remove(.x, "be001_")) %>%
  filter(fam_id != "empty") %>%
  mutate(screen = "be001")

# Separate be002
be002 <- df %>%
  select(starts_with("be002")) %>%
  rename_with(~ str_remove(.x, "be002_")) %>%
  filter(fam_id != "empty") %>%
  mutate(screen = "be002")

# Bind them back
combined <- bind_rows(be001, be002)

names(combined)

# Pivot to make 1 line per well code
df_long <- combined %>%
  pivot_longer(
    cols      = c(m2_wc1, m2_wc2, m2_wc3,
                  m2_feats1, m2_feats2, m2_feats3),
    names_to  = c(".value", "index"),          # ← splits column name into prefix + number
    names_pattern = "(m2_wc|m2_feats)(\\d+)"  # ← regex: captures prefix and number separately
  ) %>%
  dplyr::rename(
    well_code = m2_wc,
    n_feats     = m2_feats
  )

# Optional: filter only fam_ids shared across both screens
shared_fams <- combined %>%
  dplyr::distinct(fam_id, screen) %>%
  dplyr::count(fam_id) %>%
  dplyr::filter(n == 2) %>%
  dplyr::pull(fam_id)

df_filtered <- df_long %>%
  filter(fam_id %in% shared_fams)


# Add well code count -----------------------------------------------------

# Read well code counts
well_counts <- read_csv("../../2026_microproteins_zenodo/figures/fig3_a/well_code_counts.csv")

# Merge on screen and well code
df_filtered <- df_filtered %>%
  left_join(
    well_counts,
    by = c("screen" = "screen", "well_code" = "well_code")
  )

# Verify merge
df_filtered %>%
  select(fam_id, screen, well_code, n_feats, n_wells) %>%
  head(20) %>%
  print()

# Check for unmatched well codes
df_filtered %>%
  filter(is.na(n_wells)) %>%
  select(fam_id, screen, well_code) %>%
  distinct() %>%
  print()

# Order by mean -----------------------------------------------------------

# Compute mean value of features per fam_id for be002
be002_means <- df_filtered %>%
  filter(screen == "be002") %>%
  group_by(fam_id) %>%
  summarise(mean_feat = mean(n_feats, na.rm = TRUE)) %>%
  arrange(desc(mean_feat))

df_filtered <- df_filtered %>%
  mutate(fam_id = factor(fam_id, levels = be002_means$fam_id))

summary_df <- df_filtered %>%
  group_by(fam_id, screen) %>%
  summarise(
    mean_value = mean(n_feats, na.rm = TRUE),
    sd_value = sd(n_feats, na.rm = TRUE),
    .groups = "drop"
  )

be002_order <- summary_df %>%
  filter(screen == "be002") %>%
  arrange(desc(mean_value)) %>%
  pull(fam_id)

summary_df <- summary_df %>%
  mutate(fam_id = factor(fam_id, levels = be002_order))


# Plot BE001 & BE002 feat coutns ------------------------------------------

# Define groups
green_fams <- c("387343","386515","377726","347417","391283","332690","290634","357344","368440","156126")

summary_df <- summary_df %>%
  mutate(fam_color = case_when(
    fam_id %in% green_fams ~ "darkcyan",
    fam_id == "Cry6A" ~ "red3",
    fam_id == "Cry6Am" ~ "royalblue4",
    TRUE ~ "other"
  ))

# Merge fam_color into df_filtered
df_filtered <- df_filtered %>%
  mutate(fam_color = case_when(
    fam_id %in% green_fams ~ "darkcyan",
    fam_id == "Cry6A" ~ "red3",
    fam_id == "Cry6Am" ~ "royalblue4",
    TRUE ~ "other"
  ))

df_filtered <- df_filtered %>%
  filter(!is.na(well_code))

# Verify
df_filtered %>%
  summarise(
    n_total        = n(),
    n_na_n_feats   = sum(is.na(n_feats)),
    n_na_well_code = sum(is.na(well_code))
  )


# Compute mean value of features per fam_id for both be002 and be001 combined
combined_means <- df_filtered %>% 
  filter(screen %in% c("be002", "be001")) %>%  # Filter for both screens
  group_by(fam_id) %>% 
  summarise(mean_feat = mean(n_feats, na.rm = TRUE)) %>%  # Compute mean value
  arrange(desc(mean_feat))

# Update fam_id factor levels based on combined means
df_filtered2 <- df_filtered %>% 
  mutate(fam_id = factor(fam_id, levels = combined_means$fam_id))

# Summarize the mean and sd for both be002 and be001 combined across the same fam_id
summary_df2 <- df_filtered2 %>% 
  filter(screen %in% c("be002", "be001")) %>%  # Include both screens
  group_by(fam_id) %>%  # Group by fam_id to combine across both screens
  summarise(
    mean_value = mean(n_feats, na.rm = TRUE),  # Compute mean across both screens for each fam_id
    sd_value = sd(n_feats, na.rm = TRUE),      # Compute standard deviation across both screens
    .groups = "drop"  # Remove the grouping after summarizing
  )

combined_order <- summary_df2 %>%
  arrange(desc(mean_value)) %>%
  pull(fam_id)

summary_df2 <- summary_df2 %>%
  mutate(fam_id = factor(fam_id, levels = combined_order))

# Define groups
green_fams <- c("386515","377726","347417","391283","332690","290634","357344","368440","156126")

summary_df2 <- summary_df2 %>%
  mutate(fam_color = case_when(
    fam_id %in% green_fams ~ "darkcyan",
    fam_id == "Cry6A" ~ "red3",
    fam_id == "Cry6Am" ~ "royalblue4",
    TRUE ~ "other"
  ))

# Merge fam_color into df_filtered
df_filtered2 <- df_filtered2 %>%
  mutate(fam_color = case_when(
    fam_id %in% green_fams ~ "darkcyan",
    fam_id == "Cry6A" ~ "red3",
    fam_id == "Cry6Am" ~ "royalblue4",
    TRUE ~ "other"
  ))


# Plot with error bars ----------------------------------------------------

# ── Summary: mean & SD across both screens per fam_id ───────────────────────
df_summary <- df_filtered2 %>%
  ungroup() %>%
  group_by(fam_id, fam_color) %>%
  summarise(
    mean_val = mean(n_feats, na.rm = TRUE),
    sd_val   = sd(n_feats, na.rm = TRUE),
    n        = sum(!is.na(n_feats)),          # ← correct n
    se_val   = sd_val / sqrt(n),
    .groups  = "drop"
  )

# Verify the n values look correct now
df_summary %>% 
  dplyr::count(n) %>% 
  print()

# ── Plot ─────────────────────────────────────────────────────────────────────
p_log_replicates <- ggplot() +
  
  # Individual replicate points (shape still distinguishes screens)
  geom_point(
    data = df_filtered2,
    aes(x = fam_id, y = n_feats, shape = screen, color = fam_color, size = n_wells),
    alpha = 0.4
  ) +
  
  scale_size_continuous(
    name  = "# Wells",
    range = c(1, 6)          # ← min and max point size
  ) +
  
  # Error bars (SD across both screens combined)
  geom_errorbar(
    data = df_summary %>% filter(n >= 3),   # only where SD is meaningful
    aes(
      x     = fam_id,
      ymin  = pmax(mean_val - sd_val, 1e-1),
      ymax  = mean_val + sd_val,
      color = fam_color
    ),
    width     = 0.3,
    linewidth = 0.6,
    alpha     = 0.85
  ) +
  
  # Mean point (no shape aesthetic — represents both screens combined)
  geom_point(
    data  = df_summary,
    aes(x = fam_id, y = mean_val, color = fam_color),
    shape = 95,           # "—" horizontal dash as mean indicator
    size  = 6,
    alpha = 1
  ) +
  
  # Reference line
  geom_hline(yintercept = 1.5e3, linetype = "dotted", color = "white", linewidth = 0.8) +
  
  # Scales
  scale_y_log10(labels = scales::label_log()) +
  
  scale_color_manual(
    values = c("darkcyan" = "darkcyan", "red3" = "red3",
               "royalblue4" = "royalblue4", "other" = "grey60")
  ) +
  
  scale_shape_manual(
    values = c("be001" = 1, "be002" = 16),
    labels = c("be001" = "Screen 1", "be002" = "Screen 2")
  ) +
  
  # Labels
  labs(
    x     = "Small Protein ID",
    y     = "# Significant Features\n (log scale)",
    shape = "Screen",
    color = "Family Group"
  ) +
  
  # Theme
  theme(
    text              = element_text(family = "Arial", color = "black"),
    axis.text.x       = element_text(size = 10, angle = 90, hjust = 1, vjust = 0.5, color = "black", face = "plain"),
    axis.text.y       = element_text(size = 10, color = "black"),
    axis.title.x      = element_text(size = 10, face = "bold"),
    axis.title.y      = element_text(size = 10, face = "bold"),
    legend.title      = element_text(margin = margin(b = 2), size = 10, face = "bold"),
    legend.text       = element_text(size = 10),
    legend.key.size   = unit(0.3, "cm"),
    legend.spacing.y  = unit(0.1, "cm"),
    legend.margin     = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0),
    panel.grid        = element_blank(),
    panel.background  = element_blank(),
    axis.line         = element_line(linewidth = 0.4, color = "black")
  ) +
  
  guides(color = "none")

# ── Save ─────────────────────────────────────────────────────────────────────
ggsave(
  "../../2026_microproteins_zenodo/figures/fig3_a/be001_be002_merged_hits_log_scale_combined_mean_order_with_error.png",
  plot   = p_log_replicates,
  width  = 7.76,
  height = 2.3,
  dpi    = 300
)
