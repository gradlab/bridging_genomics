# ============================================================================
# 12.19 — GROUND TRUTH VS PHYLO (DOWNSAMPLES) COMPARISON
# ============================================================================
# Purpose: Create unified and side-by-side downsampling plots (no stars)
#          PLUS new plot with proportion sampled on x-axis
# ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(cowplot)
})

# ============================================================================
# 1. SETUP DIRECTORIES
# ============================================================================

# --- repo layout -----------------------------------------------------------
# Paths are relative to the repository root. Run this script from its own
# directory; set ROOT to "." to run from the repository root instead.
ROOT <- "../.."
# ---------------------------------------------------------------------------

FIGURES_DIR <- file.path(ROOT, "figures", "gt_vs_phylo_downsamples")
TABLES_DIR <- file.path(ROOT, "output", "tables", "gt_vs_phylo_downsamples")

dir.create(FIGURES_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLES_DIR, recursive = TRUE, showWarnings = FALSE)

# Provenance. RUN_STARTED is read at the end to tell what this run wrote
# from what was already sitting in the output directories.
source("run_manifest.R")
RUN_STARTED <- Sys.time()

message("📂 Output directories:")
message("   Figures: ", FIGURES_DIR)
message("   Tables:  ", TABLES_DIR)

# ============================================================================
# 2. LOAD DATA
# ============================================================================

message("\n📂 Loading data...")

MASTER_DIR <- file.path(ROOT, "output", "main_analysis_rho")

gt_full <- read.csv(file.path(MASTER_DIR, "MASTER_ground_truth_bridging_results.csv"))
phylo_full <- read.csv(file.path(MASTER_DIR, "MASTER_phylogenetic_bridging_30_results.csv"))
filtering_data <- read.csv(file.path(MASTER_DIR, "MASTER_filtering_aggregated.csv"))

message("✅ Data loaded")

# ============================================================================
# 3. PREPARE PROPORTION LOOKUP TABLE
# ============================================================================

message("\n📊 Preparing proportion lookup...")

# Create lookup table for proportions
proportion_lookup <- filtering_data %>%
  select(population, downsample_rate, median_proportion) %>%
  mutate(
    # Map population names to match phylo data
    population_clean = case_when(
      population == "Detected Only" ~ "detected_only",
      population == "Symptomatic Only" ~ "symptomatic_only",
      population == "Symptomatic Men" ~ "symptomatic_men",
      population == "High Activity Symptomatic Men" ~ "high_activity_symptomatic_men",
      population == "Random Subsample High Activity" ~ "random_subsample_high_activity",
      TRUE ~ population
    )
  )

message("✅ Proportion lookup prepared")

# ============================================================================
# 4. PREPARE DATASETS
# ============================================================================

message("\n🔧 Preparing datasets...")

# Ground truth
gt_phylosims <- gt_full %>%
  pivot_wider(names_from = method, values_from = value) %>%
  mutate(MSM.MSMW = `MSM+MSMW`, MSMW.MSW = `MSMW+MSW`) %>%
  select(-`MSM+MSMW`, -`MSMW+MSW`) %>%
  filter(measure == "total_between_network_proportion") %>%
  mutate(product = MSM.MSMW * MSMW.MSW) %>%
  select(sim_id, p_msmw_w, product)

# Phylo data with downsampling
phylo_full_btn_ntwk <- phylo_full %>%
  filter(measure == "total_between_network_proportion") %>%
  mutate(
    MSM.MSMW = phylo_30_MSM.MSMW,
    MSMW.MSW = phylo_30_MSMW.MSW,
    product = MSM.MSMW * MSMW.MSW
  ) %>%
  select(sim_id, p_msmw_w, population, dataset_type, downsample_rate, replicate, product)

message("✅ Datasets prepared")

# ============================================================================
# 5. PREPARE PLOTTING DATA
# ============================================================================

message("\n📋 Preparing plotting data...")

# Pretty labels
pop_to_pretty <- c(
  "all" = "All Infections",
  "detected_only" = "Detected Only",
  "symptomatic_only" = "Symptomatic Only",
  "symptomatic_men" = "Symptomatic Men",
  "high_activity_symptomatic_men" = "High Activity Symptomatic Men",
  "random_subsample_high_activity" = "Random Subsample High Activity"
)

downsample_levels <- c(100, 50, 25, 10, 5, 4, 3, 2, 1)
method_levels <- unname(pop_to_pretty)

# Prepare downsample plot data
downsamples_plot_data <- phylo_full_btn_ntwk %>%
  mutate(
    population_clean = recode(population, !!!pop_to_pretty),
    downsample_rate_clean = case_when(
      dataset_type == "complete" ~ 100,
      population == "all" & dataset_type == "downsampled" ~ 100,
      TRUE ~ downsample_rate
    )
  ) %>%
  group_by(sim_id, p_msmw_w, population_clean, downsample_rate_clean) %>%
  summarise(product_sim_median = median(product, na.rm = TRUE), .groups = "drop") %>%
  group_by(p_msmw_w, population_clean, downsample_rate_clean) %>%
  summarise(
    median_value = median(product_sim_median, na.rm = TRUE),
    q25 = quantile(product_sim_median, 0.25, na.rm = TRUE),
    q75 = quantile(product_sim_median, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    method_factor = factor(population_clean, levels = method_levels),
    downsample_factor = factor(downsample_rate_clean, levels = downsample_levels),
    facet_label = paste0("rho==", p_msmw_w)
  )

# GT data expanded
gt_data_expanded <- gt_phylosims %>%
  group_by(p_msmw_w) %>%
  summarise(
    median_value = median(product),
    q25 = quantile(product, 0.25),
    q75 = quantile(product, 0.75),
    .groups = "drop"
  ) %>%
  slice(rep(1:n(), each = length(downsample_levels))) %>%
  mutate(
    downsample_rate_clean = rep(downsample_levels, times = n()/length(downsample_levels)),
    downsample_factor = factor(downsample_rate_clean, levels = downsample_levels),
    facet_label = paste0("rho==", p_msmw_w)
  )

message("✅ Plotting data prepared")

# ============================================================================
# 6. PREPARE DATA FOR PROPORTION-BASED PLOT
# ============================================================================

message("\n📊 Preparing proportion-based plot data...")

# Join proportion data to phylo data
downsamples_with_proportions <- phylo_full_btn_ntwk %>%
  mutate(
    downsample_rate_clean = case_when(
      dataset_type == "complete" ~ 100,
      population == "all" & dataset_type == "downsampled" ~ 100,
      TRUE ~ downsample_rate
    )
  ) %>%
  left_join(
    proportion_lookup,
    by = c("population" = "population_clean", "downsample_rate_clean" = "downsample_rate")
  ) %>%
  # For "all" population, set proportion to 1.0
  mutate(
    median_proportion = if_else(population == "all", 1.0, median_proportion),
    population_clean = recode(population, !!!pop_to_pretty)
  ) %>%
  group_by(sim_id, p_msmw_w, population_clean, downsample_rate_clean, median_proportion) %>%
  summarise(product_sim_median = median(product, na.rm = TRUE), .groups = "drop") %>%
  group_by(p_msmw_w, population_clean, downsample_rate_clean, median_proportion) %>%
  summarise(
    median_value = median(product_sim_median, na.rm = TRUE),
    q25 = quantile(product_sim_median, 0.25, na.rm = TRUE),
    q75 = quantile(product_sim_median, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    method_factor = factor(population_clean, levels = method_levels),
    downsample_factor = factor(downsample_rate_clean, levels = downsample_levels),
    facet_label = paste0("rho==", p_msmw_w)
  )

# GT data for proportion plot
gt_data_for_proportion_plot <- gt_phylosims %>%
  group_by(p_msmw_w) %>%
  summarise(
    median_value = median(product),
    q25 = quantile(product, 0.25),
    q75 = quantile(product, 0.75),
    .groups = "drop"
  ) %>%
  mutate(facet_label = paste0("rho==", p_msmw_w))

message("✅ Proportion-based plot data prepared")

# ============================================================================
# 7. BUILD BASE PLOT (UNIFIED - ALL DOWNSAMPLES)
# ============================================================================

message("\n🎨 Creating unified plot...")

plot_unified <- ggplot(
  downsamples_plot_data,
  aes(x = downsample_factor, y = median_value, color = method_factor)
) +
  # GT ribbon & line
  geom_ribbon(
    data = gt_data_expanded,
    aes(x = downsample_factor, ymin = q25, ymax = q75, group = p_msmw_w),
    alpha = 0.35, fill = "#D73027", color = NA, inherit.aes = FALSE
  ) +
  geom_line(
    data = gt_data_expanded,
    aes(x = downsample_factor, y = median_value, group = p_msmw_w),
    color = "#D73027", linewidth = 1, inherit.aes = FALSE
  ) +
  # Phylo points + IQR
  geom_point(alpha = 0.8, position = position_dodge(width = 0.6)) +
  geom_errorbar(
    aes(ymin = q25, ymax = q75),
    width = 0.2, linewidth = 0.8, alpha = 0.8,
    position = position_dodge(width = 0.6)
  ) +
  facet_wrap(~facet_label, nrow = 1, labeller = label_parsed) +
  scale_x_discrete(labels = paste0(downsample_levels)) +
  scale_color_manual(
    values = c(
      "All Infections" = "#4DDADA",
      "Detected Only" = "#52B88F",
      "Symptomatic Only" = "#3FA27A",
      "Symptomatic Men" = "#2C7A78",
      "High Activity Symptomatic Men" = "#164B53",
      "Random Subsample High Activity" = "#2c7bb6"
    ),
    name = "Sampling Scheme",
    limits = method_levels,
    breaks = method_levels
  ) +
  guides(
    color = guide_legend(
      override.aes = list(
        linetype = rep("blank", length(method_levels)),
        shape = rep(16, length(method_levels)),
        alpha = rep(0.8, length(method_levels)),
        size = rep(2, length(method_levels))
      )
    )
  ) +
  theme_classic() +
  theme(
    strip.background = element_rect(fill = "grey90", color = "black", linewidth = 0.5),
    strip.text = element_text(size = 10, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 9),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 9),
    legend.position = "right",
    panel.spacing.x = unit(1.2, "lines"),
    plot.background = element_rect(fill = "white", color = NA),
    legend.key.size = unit(0.6, "lines"),
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5)
  ) +
  labs(
    x = "Coverage Level (%)",
    y = "Bridging Metric",
    title = "All Downsampling Rates"
  )

message("✅ Unified plot created")

# ============================================================================
# 8. BUILD SIDE-BY-SIDE FUNCTION
# ============================================================================

message("\n🎨 Creating side-by-side plots...")

build_panel <- function(levels_vec, panel_title = "") {
  lev <- as.numeric(levels_vec)

  # Filter phylo data by downsample_rate_clean
  phylo_dat <- downsamples_plot_data %>%
    filter(downsample_rate_clean %in% lev) %>%
    mutate(
      downsample_factor = factor(downsample_rate_clean, levels = lev),
      facet_label = paste0("rho==", p_msmw_w)
    )

  # Filter GT data
  gt_dat <- gt_data_expanded %>%
    filter(downsample_rate_clean %in% lev) %>%
    mutate(downsample_factor = factor(downsample_rate_clean, levels = lev))

  # Build plot
  p <- ggplot(phylo_dat, aes(x = downsample_factor, y = median_value, color = method_factor)) +
    # GT ribbon & line
    geom_ribbon(
      data = gt_dat,
      aes(x = downsample_factor, ymin = q25, ymax = q75, group = p_msmw_w),
      alpha = 0.35, fill = "#D73027", color = NA, inherit.aes = FALSE
    ) +
    geom_line(
      data = gt_dat,
      aes(x = downsample_factor, y = median_value, group = p_msmw_w),
      color = "#D73027", linewidth = 1, inherit.aes = FALSE
    ) +
    # Phylo points + IQR
    geom_point(alpha = 0.8, position = position_dodge(width = 0.6)) +
    geom_errorbar(
      aes(ymin = q25, ymax = q75),
      width = 0.2, linewidth = 0.8, alpha = 0.8,
      position = position_dodge(width = 0.6)
    ) +
    facet_wrap(~facet_label, nrow = 1, labeller = label_parsed) +
    scale_x_discrete(labels = paste0(lev, "%")) +
    scale_color_manual(
      values = c(
        "All Infections" = "#4DDADA",
        "Detected Only" = "#52B88F",
        "Symptomatic Only" = "#3FA27A",
        "Symptomatic Men" = "#2C7A78",
        "High Activity Symptomatic Men" = "#164B53",
        "Random Subsample High Activity" = "#2c7bb6"
      ),
      name = "Sampling Scheme",
      limits = method_levels,
      breaks = method_levels
    ) +
    guides(
      color = guide_legend(
        override.aes = list(
          linetype = rep("blank", length(method_levels)),
          shape = rep(16, length(method_levels)),
          alpha = rep(0.8, length(method_levels)),
          size = rep(2, length(method_levels))
        )
      )
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 11, face = "bold"),
      plot.margin = margin(t = 15, r = 5, b = 5, l = 5, "pt"),
      strip.background = element_rect(fill = "grey90", color = "black", linewidth = 0.5),
      strip.text = element_text(size = 10, face = "bold"),
      axis.title = element_text(size = 12, face = "bold"),
      axis.text.y = element_text(size = 9),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      legend.title = element_text(size = 11, face = "bold"),
      legend.text = element_text(size = 9),
      legend.position = "right",
      panel.spacing.x = unit(1.2, "lines"),
      plot.background = element_rect(fill = "white", color = NA),
      legend.key.size = unit(0.6, "lines")
    ) +
    labs(x = "Coverage Level (%)", y = "Bridging Metric", title = panel_title)

  p
}

# Constants
upper_levels <- c(100, 50, 25, 10)
lower_levels <- c(5, 4, 3, 2, 1)

# Build side-by-side panels
left_panel <- build_panel(upper_levels, "100–10%")
right_panel <- build_panel(lower_levels, "5–1%")

# Extract legend
leg <- cowplot::get_legend(left_panel)

# Combine into side-by-side
plot_sidebyside <- cowplot::plot_grid(
  cowplot::plot_grid(
    left_panel + theme(legend.position = "none"),
    right_panel + theme(legend.position = "none"),
    ncol = 2, rel_widths = c(1, 1)
  ),
  leg, ncol = 2, rel_widths = c(1, 0.25)
)

message("✅ Side-by-side plot created")

# ============================================================================
# 9. BUILD NEW PROPORTION-BASED PLOT
# ============================================================================

message("\n🎨 Creating proportion-based plot...")

# Define shape scale for downsampling rates
shape_scale <- c(
  "100" = 16,  # circle
  "50" = 17,   # triangle
  "25" = 15,   # square
  "10" = 18,   # diamond
  "5" = 3,     # plus
  "4" = 4,     # X
  "3" = 8,     # asterisk
  "2" = 7,     # square with X
  "1" = 6      # inverted triangle
)

# Smaller point sizes
size_scale_small <- c(
  "100" = 2.5,
  "50" = 2.2,
  "25" = 1.9,
  "10" = 1.6,
  "5" = 1.3,
  "4" = 1.1,
  "3" = 0.9,
  "2" = 0.7,
  "1" = 0.5
)

# Expand GT data across x-axis for ribbon - FULL LENGTH
gt_ribbon_data <- gt_data_for_proportion_plot %>%
  crossing(median_proportion = seq(0.001, 1, length.out = 500))

plot_proportion_based <- ggplot(
  downsamples_with_proportions,
  aes(x = median_proportion, y = median_value, 
      color = method_factor, shape = downsample_factor)
) +
  # GT ribbon (IQR) - extends full length
  geom_ribbon(
    data = gt_ribbon_data,
    aes(x = median_proportion, ymin = q25, ymax = q75, group = p_msmw_w),
    alpha = 0.35, fill = "#D73027", color = NA, inherit.aes = FALSE
  ) +
  # GT solid line (median)
  geom_hline(
    data = gt_data_for_proportion_plot,
    aes(yintercept = median_value),
    color = "#D73027", linewidth = 1, linetype = "solid"
  ) +
  # Phylo points + IQR (with size mapped to downsampling rate)
  geom_point(aes(size = downsample_factor), alpha = 0.8) +
  geom_errorbar(
    aes(ymin = q25, ymax = q75),
    width = 0.015, linewidth = 0.4, alpha = 0.6
  ) +
  facet_wrap(~facet_label, nrow = 1, labeller = label_parsed) +
  scale_x_continuous(
    trans = c("log10", "reverse"),
    labels = scales::percent_format(accuracy = 0.1),
    breaks = c(1, 0.5, 0.25, 0.1, 0.05, 0.01, 0.005, 0.001),
    limits = c(0.001, 1)
  ) +
  scale_color_manual(
    values = c(
      "All Infections" = "#4DDADA",
      "Detected Only" = "#52B88F",
      "Symptomatic Only" = "#3FA27A",
      "Symptomatic Men" = "#2C7A78",
      "High Activity Symptomatic Men" = "#164B53",
      "Random Subsample High Activity" = "#2c7bb6"
    ),
    name = "Sampling Scheme",
    limits = method_levels,
    breaks = method_levels
  ) +
  scale_shape_manual(
    values = shape_scale,
    name = "Coverage Level (%)",
    labels = paste0(downsample_levels)
  ) +
  scale_size_manual(
    values = size_scale_small,
    name = "Coverage Level (%)",
    labels = paste0(downsample_levels)
  ) +
  theme_classic() +
  theme(
    strip.background = element_rect(fill = "grey90", color = "black", linewidth = 0.5),
    strip.text = element_text(size = 10, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 9),
    legend.title = element_text(size = 9, face = "bold"),
    legend.text = element_text(size = 7.5),
    legend.position = "right",
    panel.spacing.x = unit(1.2, "lines"),
    plot.background = element_rect(fill = "white", color = NA),
    legend.key.size = unit(0.4, "lines"),
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5)
  ) +
  guides(
    color = guide_legend(
      order = 1, 
      override.aes = list(size = 1.5, shape = 16)  # Uniform intermediate size, circle shape
    ),
    shape = guide_legend(
      order = 2,
      override.aes = list(size = c(2.5, 2.2, 1.9, 1.6, 1.3, 1.1, 0.9, 0.7, 0.5))  # Show size variation
    ),
    size = "none"  # Hide separate size legend
  ) +
  labs(
    x = "Proportion of Infections Sampled (log scale, 100% to 0.1%)",
    y = "Bridging Metric",
    title = "Bridging Metric by Proportion Sampled (All ρ)"
  )

message("✅ Proportion-based plot created")

# ============================================================================
# 9B. BUILD SINGLE-FACET PROPORTION PLOT (RHO = 0.5 ONLY)
# ============================================================================

message("\n🎨 Creating single-facet proportion plot (rho = 0.5)...")

# Filter for rho = 0.5
downsamples_rho05 <- downsamples_with_proportions %>%
  filter(p_msmw_w == 0.5)

gt_data_rho05 <- gt_data_for_proportion_plot %>%
  filter(p_msmw_w == 0.5)

# Expand GT data for ribbon - extend across FULL plot range
gt_ribbon_data_rho05 <- gt_data_rho05 %>%
  crossing(median_proportion = seq(0.001, 1, length.out = 500))

# Smaller point sizes
size_scale_small <- c(
  "100" = 2.5,
  "50" = 2.2,
  "25" = 1.9,
  "10" = 1.6,
  "5" = 1.3,
  "4" = 1.1,
  "3" = 0.9,
  "2" = 0.7,
  "1" = 0.5
)

plot_proportion_rho05 <- ggplot(
  downsamples_rho05,
  aes(x = median_proportion, y = median_value, 
      color = method_factor, shape = downsample_factor)
) +
  # GT ribbon (IQR) - extends full length
  geom_ribbon(
    data = gt_ribbon_data_rho05,
    aes(x = median_proportion, ymin = q25, ymax = q75),
    alpha = 0.35, fill = "#D73027", color = NA, inherit.aes = FALSE
  ) +
  # GT solid line (median)
  geom_line(
  data = gt_ribbon_data_rho05,
  aes(x = median_proportion, y = median_value),
  color = "#D73027", linewidth = 1.2, linetype = "solid", inherit.aes = FALSE
) +
  # Phylo points + IQR (with size mapped to downsampling rate)
  geom_point(aes(size = downsample_factor), alpha = 0.8) +
  geom_errorbar(
    aes(ymin = q25, ymax = q75),
    width = 0.02, linewidth = 0.5, alpha = 0.7
  ) +
  scale_x_continuous(
    trans = c("log10", "reverse"),
    labels = scales::percent_format(accuracy = 0.1),
    breaks = c(1, 0.5, 0.25, 0.1, 0.05, 0.01, 0.005, 0.001),
    limits = c(0.001, 1)
  ) +
  scale_color_manual(
    values = c(
      "All Infections" = "#4DDADA",
      "Detected Only" = "#52B88F",
      "Symptomatic Only" = "#3FA27A",
      "Symptomatic Men" = "#2C7A78",
      "High Activity Symptomatic Men" = "#164B53",
      "Random Subsample High Activity" = "#2c7bb6"
    ),
    name = "Sampling Scheme",
    limits = method_levels,
    breaks = method_levels
  ) +
  scale_shape_manual(
    values = shape_scale,
    name = "Coverage Level (%)",
    labels = paste0(downsample_levels)
  ) +
  scale_size_manual(
    values = size_scale_small,
    name = "Coverage Level (%)",
    labels = paste0(downsample_levels)
  ) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 11),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 9),
    legend.position = "right",
    plot.background = element_rect(fill = "white", color = NA),
    legend.key.size = unit(0.6, "lines"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
  ) +
  guides(
    color = guide_legend(
      order = 1, 
      override.aes = list(size = 2, shape = 16)  # Uniform intermediate size, circle shape
    ),
    shape = guide_legend(
      order = 2,
      override.aes = list(size = c(2.5, 2.2, 1.9, 1.6, 1.3, 1.1, 0.9, 0.7, 0.5))  # Show size variation
    ),
    size = "none"  # Hide separate size legend
  ) +
  labs(
    x = "Proportion of Infections Sampled (log scale, 100% to 0.1%)",
    y = "Bridging Metric",
    title = expression(paste("Bridging Metric by Proportion Sampled (", rho, " = 0.5)"))
  )

message("✅ Single-facet proportion plot created (rho = 0.5)")

# ============================================================================
# 9C. PERFORM KRUSKAL-WALLIS + DUNN TESTS
# ============================================================================

message("\n📊 Performing Kruskal-Wallis and Dunn tests...")

suppressPackageStartupMessages({
  library(FSA)
  library(ggtext)
})

# Prepare data for statistical tests
replicate_medians <- phylo_full_btn_ntwk %>%
  group_by(sim_id, p_msmw_w, population, downsample_rate) %>%
  summarise(
    median_product = median(product, na.rm = TRUE),
    n_replicates = n_distinct(replicate),
    .groups = "drop"
  )

# Get unique rho × downsample combinations
kw_strata <- replicate_medians %>%
  distinct(p_msmw_w, downsample_rate)

# Function to perform K-W test
perform_kw <- function(rho, ds_rate, data) {
  stratum_data <- data %>%
    filter(p_msmw_w == rho, downsample_rate == ds_rate)
  
  n_groups <- n_distinct(stratum_data$population)
  if (n_groups < 2) {
    return(tibble(
      p_msmw_w = rho,
      downsample_rate = ds_rate,
      n_populations = n_groups,
      n_observations = nrow(stratum_data),
      H_statistic = NA,
      p_value = NA,
      test_status = "insufficient_groups"
    ))
  }
  
  kw_result <- kruskal.test(median_product ~ population, data = stratum_data)
  
  tibble(
    p_msmw_w = rho,
    downsample_rate = ds_rate,
    n_populations = n_groups,
    n_observations = nrow(stratum_data),
    H_statistic = round(kw_result$statistic, 4),
    p_value = kw_result$p.value,
    test_status = "completed"
  )
}

# Perform K-W tests
kw_results <- map_df(1:nrow(kw_strata), ~{
  row <- kw_strata[.x, ]
  perform_kw(row$p_msmw_w, row$downsample_rate, replicate_medians)
}) %>%
  mutate(
    p_adj_BH = p.adjust(p_value, method = "BH"),
    sig_BH = p_adj_BH < 0.05,
    p_value = round(p_value, 6),
    p_adj_BH = round(p_adj_BH, 6)
  )

message("✅ K-W tests completed: ", sum(!is.na(kw_results$H_statistic)), " tests")

# Function to perform Dunn test
perform_dunn <- function(rho, ds_rate, data) {
  stratum_data <- data %>%
    filter(p_msmw_w == rho, downsample_rate == ds_rate)
  
  n_groups <- n_distinct(stratum_data$population)
  if (n_groups < 2) return(NULL)
  
  dunn_result <- dunnTest(median_product ~ population, 
                          data = stratum_data,
                          method = "bonferroni")
  
  as.data.frame(dunn_result$res) %>%
    as_tibble() %>%
    mutate(
      p_msmw_w = rho,
      downsample_rate = ds_rate,
      .before = everything()
    )
}

# Perform Dunn tests
dunn_results <- map_df(1:nrow(kw_strata), ~{
  row <- kw_strata[.x, ]
  perform_dunn(row$p_msmw_w, row$downsample_rate, replicate_medians)
}) %>%
  group_by(p_msmw_w, downsample_rate) %>%
  mutate(
    p_adj_BH = p.adjust(P.unadj, method = "BH"),
    sig_BH = p_adj_BH < 0.05
  ) %>%
  ungroup() %>%
  mutate(
    P.unadj = round(P.unadj, 6),
    p_adj_BH = round(p_adj_BH, 6)
  )

message("✅ Dunn tests completed: ", nrow(dunn_results), " pairwise comparisons")
message("   Significant at FDR 0.05: ", sum(dunn_results$sig_BH, na.rm = TRUE), " comparisons")

# ============================================================================
# 9D. CREATE DUNN HEATMAP WITH COLORED LABELS
# ============================================================================

message("\n🎨 Creating Dunn heatmap with colored labels...")

# Population order and color mapping
pop_order <- c("detected_only", "symptomatic_only", "symptomatic_men", 
               "high_activity_symptomatic_men", "random_subsample_high_activity")

pop_name_to_color <- c(
  "Detected Only" = "#52B88F",
  "Symptomatic Only" = "#3FA27A",
  "Symptomatic Men" = "#2C7A78",
  "High Activity Symptomatic Men" = "#164B53",
  "Random Subsample High Activity" = "#2c7bb6"
)

# Standardize comparisons
standardize_comparison <- function(comp_string) {
  pops <- str_split(comp_string, " - ")[[1]]
  pop1 <- trimws(pops[1])
  pop2 <- trimws(pops[2])
  
  pos1 <- match(pop1, pop_order)
  pos2 <- match(pop2, pop_order)
  
  if (pos1 < pos2) {
    return(paste(pop1, pop2, sep = " - "))
  } else {
    return(paste(pop2, pop1, sep = " - "))
  }
}

# Prepare dunn data for plotting
dunn_plot_data <- dunn_results %>%
  filter(!grepl("^all", Comparison, ignore.case = TRUE)) %>%
  mutate(
    comparison_standardized = map_chr(Comparison, standardize_comparison),
    comparison_order = case_when(
      comparison_standardized == "detected_only - symptomatic_only" ~ 1,
      comparison_standardized == "detected_only - symptomatic_men" ~ 2,
      comparison_standardized == "detected_only - high_activity_symptomatic_men" ~ 3,
      comparison_standardized == "detected_only - random_subsample_high_activity" ~ 4,
      comparison_standardized == "symptomatic_only - symptomatic_men" ~ 5,
      comparison_standardized == "symptomatic_only - high_activity_symptomatic_men" ~ 6,
      comparison_standardized == "symptomatic_only - random_subsample_high_activity" ~ 7,
      comparison_standardized == "symptomatic_men - high_activity_symptomatic_men" ~ 8,
      comparison_standardized == "symptomatic_men - random_subsample_high_activity" ~ 9,
      comparison_standardized == "high_activity_symptomatic_men - random_subsample_high_activity" ~ 10,
      TRUE ~ 99
    ),
    comparison_pretty = comparison_standardized %>%
      str_replace_all("_", " ") %>%
      str_to_title(),
    comparison_factor = fct_reorder(comparison_pretty, comparison_order)
  )

# Function to create split-colored comparison labels
create_colored_comparison <- function(comparison_text) {
  parts <- str_split(comparison_text, " - ", n = 2)[[1]]
  if (length(parts) != 2) return(comparison_text)
  
  pop1 <- trimws(parts[1])
  pop2 <- trimws(parts[2])
  
  color1 <- pop_name_to_color[pop1]
  color2 <- pop_name_to_color[pop2]
  
  if (is.na(color1)) color1 <- "black"
  if (is.na(color2)) color2 <- "black"
  
  glue::glue(
    "<span style='color:{color1}'>{pop1}</span> - <span style='color:{color2}'>{pop2}</span>"
  )
}

# Create colored labels
dunn_plot_data <- dunn_plot_data %>%
  mutate(
    comparison_colored = sapply(as.character(comparison_pretty), create_colored_comparison)
  )

# Named vector for y-axis labels
colored_labels <- setNames(
  dunn_plot_data$comparison_colored,
  dunn_plot_data$comparison_factor
)

# Create heatmap
heatmap_dunn <- ggplot(dunn_plot_data, 
                       aes(x = factor(downsample_rate, levels = c(100, 50, 25, 10, 5, 4, 3, 2, 1)),
                           y = comparison_factor,
                           fill = sig_BH)) +
  geom_tile(color = "white", linewidth = 0.8) +
  scale_fill_manual(
    values = c("TRUE" = "#8B008B", "FALSE" = "#C0C0E0"),
    labels = c("TRUE" = "Significant (FDR < 0.05)", "FALSE" = "Not Significant"),
    name = "Result"
  ) +
  scale_y_discrete(
    limits = rev(levels(dunn_plot_data$comparison_factor)),
    labels = colored_labels
  ) +
  facet_wrap(~factor(paste0("ρ = ", p_msmw_w), 
                     levels = paste0("ρ = ", sort(unique(p_msmw_w)))), 
             nrow = 1) +
  theme_classic() +
  theme(
    strip.background = element_rect(fill = "grey90", color = "black", linewidth = 0.5),
    strip.text = element_text(size = 11, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text.x = element_text(size = 9, angle = 45, hjust = 1),
    axis.text.y = ggtext::element_markdown(size = 8.5),
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9)
  ) +
  labs(
    title = "Significant Pairwise Comparisons Across Downsampling Rates",
    x = "Coverage Level (%)", y = NULL
  )

message("✅ Dunn heatmap created with colored labels")

# ============================================================================
# 9E. CREATE COMBINED RHO=0.5 FIGURE (PANEL A + PANEL B)
# ============================================================================

message("\n🎨 Creating combined rho=0.5 figure (downsampling + Dunn)...")

# Extract Panel A: Downsampling for rho = 0.5 only (no "All Infections")
downsamples_rho05_no_all <- downsamples_plot_data %>%
  filter(p_msmw_w == 0.5, population_clean != "All Infections")

gt_rho05 <- gt_data_expanded %>%
  filter(p_msmw_w == 0.5)

panel_A_rho05 <- ggplot(
  downsamples_rho05_no_all,
  aes(x = downsample_factor, y = median_value, color = method_factor)
) +
  geom_ribbon(
    data = gt_rho05,
    aes(x = downsample_factor, ymin = q25, ymax = q75, group = p_msmw_w),
    alpha = 0.35, fill = "#D73027", color = NA, inherit.aes = FALSE
  ) +
  geom_line(
    data = gt_rho05,
    aes(x = downsample_factor, y = median_value, group = p_msmw_w),
    color = "#D73027", linewidth = 1.2, inherit.aes = FALSE
  ) +
  geom_point(alpha = 0.8, position = position_dodge(width = 0.6), size = 2) +
  geom_errorbar(
    aes(ymin = q25, ymax = q75),
    width = 0.2, linewidth = 0.8, alpha = 0.8,
    position = position_dodge(width = 0.6)
  ) +
  scale_x_discrete(labels = paste0(downsample_levels)) +
  scale_color_manual(
    values = c(
      "Detected Only" = "#52B88F",
      "Symptomatic Only" = "#3FA27A",
      "Symptomatic Men" = "#2C7A78",
      "High Activity Symptomatic Men" = "#164B53",
      "Random Subsample High Activity" = "#2c7bb6"
    ),
    name = "Sampling Scheme",
    breaks = c("Detected Only", "Symptomatic Only", "Symptomatic Men",
               "High Activity Symptomatic Men", "Random Subsample High Activity")
  ) +
  guides(
    color = guide_legend(
      override.aes = list(
        linetype = "blank",
        shape = 16,
        alpha = 0.8,
        size = 2
      )
    )
  ) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 9),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 8.5),
    legend.position = "right",
    plot.background = element_rect(fill = "white", color = NA),
    legend.key.size = unit(0.5, "lines")
  ) +
  labs(
    x = "Coverage Level (%)",
    y = "Bridging Metric"
  )

# Extract Panel B: Dunn heatmap for rho = 0.5 only
dunn_rho05 <- dunn_plot_data %>%
  filter(p_msmw_w == 0.5)

panel_B_rho05 <- ggplot(dunn_rho05, 
                        aes(x = factor(downsample_rate, levels = c(100, 50, 25, 10, 5, 4, 3, 2, 1)),
                            y = comparison_factor,
                            fill = sig_BH)) +
  geom_tile(color = "white", linewidth = 0.8) +
  scale_fill_manual(
    values = c("TRUE" = "#8B008B", "FALSE" = "#C0C0E0"),
    labels = c("TRUE" = "Significant (FDR < 0.05)", "FALSE" = "Not Significant"),
    name = "Result"
  ) +
  scale_y_discrete(
    limits = rev(levels(dunn_rho05$comparison_factor)),
    labels = colored_labels
  ) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 12, face = "bold"),
    axis.text.x = element_text(size = 8, angle = 45, hjust = 1),
    axis.text.y = ggtext::element_markdown(size = 8),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 8.5),
    legend.key.size = unit(0.5, "lines")
  ) +
  labs(
    x = "Coverage Level (%)", y = NULL
  )

# Extract legends
leg_A_rho05 <- cowplot::get_legend(panel_A_rho05)
leg_B_rho05 <- cowplot::get_legend(panel_B_rho05)

# Combine legends vertically
combined_legends_rho05 <- plot_grid(
  leg_A_rho05,
  leg_B_rho05,
  nrow = 2,
  ncol = 1,
  rel_heights = c(1, 0.6),
  align = "v"
)

# Create plots without legends
panel_A_no_leg <- panel_A_rho05 + theme(legend.position = "none")
panel_B_no_leg <- panel_B_rho05 + theme(legend.position = "none")

# Combine panels side by side
panels_AB_rho05 <- plot_grid(
  panel_A_no_leg,
  panel_B_no_leg,
  nrow = 1,
  ncol = 2,
  labels = c("A", "B"),
  label_size = 14,
  label_fontface = "bold",
  rel_widths = c(1, 1.2)
)

# Add combined legend to the right
combined_rho05_figure <- plot_grid(
  panels_AB_rho05,
  combined_legends_rho05,
  nrow = 1,
  ncol = 2,
  rel_widths = c(1, 0.25)
)

message("✅ Combined rho=0.5 figure created (A: downsampling + B: Dunn)")
# ============================================================================
# 9F. CREATE TRENDLINE VERSIONS OF FIGURES 01 AND 06
# ============================================================================

message("\n🎨 Creating trendline versions of figures...")

# ============================================================================
# FIGURE 01 WITH TRENDLINES: Unified plot with linear regression lines
# ============================================================================

# Create a version with lighter colors for trendlines
trendline_colors <- c(
  "All Infections" = alpha("#4DDADA", 0.4),
  "Detected Only" = alpha("#52B88F", 0.4),
  "Symptomatic Only" = alpha("#3FA27A", 0.4),
  "Symptomatic Men" = alpha("#2C7A78", 0.4),
  "High Activity Symptomatic Men" = alpha("#164B53", 0.4),
  "Random Subsample High Activity" = alpha("#2c7bb6", 0.4)
)

plot_unified_trendlines <- ggplot(
  downsamples_plot_data,
  aes(x = as.numeric(as.character(downsample_factor)), y = median_value, color = method_factor)
) +
  # GT ribbon & line
  geom_ribbon(
    data = gt_data_expanded,
    aes(x = as.numeric(as.character(downsample_factor)), ymin = q25, ymax = q75, group = p_msmw_w),
    alpha = 0.35, fill = "#D73027", color = NA, inherit.aes = FALSE
  ) +
  geom_line(
    data = gt_data_expanded,
    aes(x = as.numeric(as.character(downsample_factor)), y = median_value, group = p_msmw_w),
    color = "#D73027", linewidth = 1, inherit.aes = FALSE
  ) +
  # ADD LINEAR TRENDLINES FIRST (behind points) - with transparent colors
  geom_smooth(
    aes(x = as.numeric(as.character(downsample_factor)), y = median_value, color = method_factor, group = method_factor),
    method = "lm", se = FALSE, linewidth = 0.6
  ) +
  # Phylo points + IQR (on top, more prominent, minimal dodging)
  geom_point(alpha = 0.8) +
  geom_errorbar(
    aes(ymin = q25, ymax = q75),
    width = 0.01, linewidth = 0.8, alpha = 0.8
  ) +
  facet_wrap(~facet_label, nrow = 1, labeller = label_parsed) +
  scale_x_continuous(
    breaks = downsample_levels,
    labels = paste0(downsample_levels),
    trans = scales::compose_trans(scales::log10_trans(), scales::reverse_trans())
  ) +
  scale_color_manual(
    values = trendline_colors,
    name = "Sampling Scheme",
    limits = method_levels,
    breaks = method_levels,
    labels = method_levels
  ) +
  ggnewscale::new_scale_color() +
  geom_point(
    alpha = 0.8,
    aes(color = method_factor)
  ) +
  geom_errorbar(
    aes(ymin = q25, ymax = q75, color = method_factor),
    width = 0.01, linewidth = 0.8, alpha = 0.8
  ) +
  scale_color_manual(
    values = c(
      "All Infections" = "#4DDADA",
      "Detected Only" = "#52B88F",
      "Symptomatic Only" = "#3FA27A",
      "Symptomatic Men" = "#2C7A78",
      "High Activity Symptomatic Men" = "#164B53",
      "Random Subsample High Activity" = "#2c7bb6"
    ),
    name = "Sampling Scheme",
    limits = method_levels,
    breaks = method_levels
  ) +
  guides(
    color = guide_legend(
      override.aes = list(
        linetype = 1,
        shape = 16,
        alpha = 0.8
      )
    )
  ) +
  theme_classic() +
  theme(
    strip.background = element_rect(fill = "grey90", color = "black", linewidth = 0.5),
    strip.text = element_text(size = 10, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 9),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 9),
    legend.position = "right",
    panel.spacing.x = unit(1.2, "lines"),
    plot.background = element_rect(fill = "white", color = NA),
    legend.key.size = unit(0.6, "lines"),
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5)
  ) +
  labs(
    x = "Coverage Level (%)",
    y = "Bridging Metric",
    title = "All Coverage Levels (with trendlines)"
  )

message("✅ Unified plot with trendlines created")

# ============================================================================
# FIGURE 06 WITH TRENDLINES: Panel A with linear regression lines + Panel B unchanged
# ============================================================================

# Lighter colors for panel A trendlines
trendline_colors_5pop <- c(
  "Detected Only" = alpha("#52B88F", 0.4),
  "Symptomatic Only" = alpha("#3FA27A", 0.4),
  "Symptomatic Men" = alpha("#2C7A78", 0.4),
  "High Activity Symptomatic Men" = alpha("#164B53", 0.4),
  "Random Subsample High Activity" = alpha("#2c7bb6", 0.4)
)

panel_A_rho05_trendlines <- ggplot(
  downsamples_rho05_no_all,
  aes(x = as.numeric(as.character(downsample_factor)), y = median_value, color = method_factor)
) +
  geom_ribbon(
    data = gt_rho05,
    aes(x = as.numeric(as.character(downsample_factor)), ymin = q25, ymax = q75, group = p_msmw_w),
    alpha = 0.35, fill = "#D73027", color = NA, inherit.aes = FALSE
  ) +
  geom_line(
    data = gt_rho05,
    aes(x = as.numeric(as.character(downsample_factor)), y = median_value, group = p_msmw_w),
    color = "#D73027", linewidth = 1.2, inherit.aes = FALSE
  ) +
  # ADD LINEAR TRENDLINES FIRST (behind points) - with transparent colors
  geom_smooth(
    aes(x = as.numeric(as.character(downsample_factor)), y = median_value, color = method_factor, group = method_factor),
    method = "lm", se = FALSE, linewidth = 0.6
  ) +
  # Points + error bars (on top, more prominent)
  geom_point(alpha = 0.8) +
  geom_errorbar(
    aes(ymin = q25, ymax = q75),
    width = 0.01, linewidth = 0.8, alpha = 0.8
  ) +
  scale_x_continuous(
    breaks = downsample_levels,
    labels = paste0(downsample_levels),
    trans = scales::compose_trans(scales::log10_trans(), scales::reverse_trans())
  ) +
  scale_color_manual(
    values = trendline_colors_5pop,
    name = "Sampling Scheme",
    breaks = c("Detected Only", "Symptomatic Only", "Symptomatic Men",
               "High Activity Symptomatic Men", "Random Subsample High Activity")
  ) +
  ggnewscale::new_scale_color() +
  geom_point(
    alpha = 0.8,
    aes(color = method_factor)
  ) +
  geom_errorbar(
    aes(ymin = q25, ymax = q75, color = method_factor),
    width = 0.01, linewidth = 0.8, alpha = 0.8
  ) +
  scale_color_manual(
    values = c(
      "Detected Only" = "#52B88F",
      "Symptomatic Only" = "#3FA27A",
      "Symptomatic Men" = "#2C7A78",
      "High Activity Symptomatic Men" = "#164B53",
      "Random Subsample High Activity" = "#2c7bb6"
    ),
    name = "Sampling Scheme",
    breaks = c("Detected Only", "Symptomatic Only", "Symptomatic Men",
               "High Activity Symptomatic Men", "Random Subsample High Activity")
  ) +
  guides(
    color = guide_legend(
      override.aes = list(
        linetype = 1,
        shape = 16,
        alpha = 0.8
      )
    )
  ) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 9),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 8.5),
    legend.position = "right",
    plot.background = element_rect(fill = "white", color = NA),
    legend.key.size = unit(0.5, "lines")
  ) +
  labs(
    x = "Coverage Level (%)",
    y = "Bridging Metric"
  )

# Extract legends for trendline version
leg_A_rho05_trend <- cowplot::get_legend(panel_A_rho05_trendlines)

# Combine legends vertically (Panel A trendline + Panel B unchanged)
combined_legends_rho05_trend <- plot_grid(
  leg_A_rho05_trend,
  leg_B_rho05,
  nrow = 2,
  ncol = 1,
  rel_heights = c(1, 0.6),
  align = "v"
)

# Create plots without legends
panel_A_trend_no_leg <- panel_A_rho05_trendlines + theme(legend.position = "none")

# Combine panels side by side
panels_AB_rho05_trend <- plot_grid(
  panel_A_trend_no_leg,
  panel_B_no_leg,
  nrow = 1,
  ncol = 2,
  labels = c("A", "B"),
  label_size = 14,
  label_fontface = "bold",
  rel_widths = c(1, 1.2)
)

# Add combined legend to the right
combined_rho05_figure_trendlines <- plot_grid(
  panels_AB_rho05_trend,
  combined_legends_rho05_trend,
  nrow = 1,
  ncol = 2,
  rel_widths = c(1, 0.25)
)

message("✅ Combined rho=0.5 figure with trendlines created")
# ============================================================================
# 10. SAVE PLOTS
# ============================================================================

message("\n💾 Saving plots...")

# Unified plot
ggsave(file.path(FIGURES_DIR, "01_downsamples_unified.tiff"),
       plot = plot_unified, width = 11, height = 5, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "01_downsamples_unified.png"),
       plot = plot_unified, width = 11, height = 5, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "01_downsamples_unified.pdf"),
       plot = plot_unified, width = 11, height = 5, dpi = 300, bg = "white")
message("   ✅ 01_downsamples_unified")

# Side-by-side plot
ggsave(file.path(FIGURES_DIR, "02_downsamples_sidebyside.tiff"),
       plot = plot_sidebyside, width = 14, height = 6, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "02_downsamples_sidebyside.png"),
       plot = plot_sidebyside, width = 14, height = 6, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "02_downsamples_sidebyside.pdf"),
       plot = plot_sidebyside, width = 14, height = 6, dpi = 300, bg = "white")
message("   ✅ 02_downsamples_sidebyside")

# Proportion-based plot (all rho)
ggsave(file.path(FIGURES_DIR, "03_downsamples_by_proportion.tiff"),
       plot = plot_proportion_based, width = 16, height = 5, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "03_downsamples_by_proportion.png"),
       plot = plot_proportion_based, width = 16, height = 5, dpi = 300, bg = "white")
message("   ✅ 03_downsamples_by_proportion (all rho)")

# Proportion-based plot (rho = 0.5 only)
ggsave(file.path(FIGURES_DIR, "04_downsamples_by_proportion_rho05.tiff"),
       plot = plot_proportion_rho05, width = 14, height = 5, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "04_downsamples_by_proportion_rho05.png"),
       plot = plot_proportion_rho05, width = 14, height = 5, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "04_downsamples_by_proportion_rho05.pdf"),
       plot = plot_proportion_rho05, width = 14, height = 5, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "04b_downsamples_by_proportion_rho05.png"),
       plot = plot_proportion_rho05, width = 9, height = 4, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "04b_downsamples_by_proportion_rho05.pdf"),
       plot = plot_proportion_rho05, width = 9, height = 4, dpi = 300, bg = "white")
message("   ✅ 04_downsamples_by_proportion_rho05 (single facet)")

# NEW: Dunn heatmap with colored labels
ggsave(file.path(FIGURES_DIR, "05_dunn_heatmap_colored_labels.tiff"),
       plot = heatmap_dunn, width = 13, height = 5, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "05_dunn_heatmap_colored_labels.png"),
       plot = heatmap_dunn, width = 13, height = 5, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "05_dunn_heatmap_colored_labels.pdf"),
       plot = heatmap_dunn, width = 13, height = 5, dpi = 300, bg = "white")
message("   ✅ 05_dunn_heatmap_colored_labels")

# Combined rho=0.5 figure (downsampling + Dunn)
ggsave(file.path(FIGURES_DIR, "06_combined_rho05_downsampling_dunn.tiff"),
       plot = combined_rho05_figure, width = 12, height = 5, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "06_combined_rho05_downsampling_dunn.png"),
       plot = combined_rho05_figure, width = 12, height = 5, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "06_combined_rho05_downsampling_dunn.pdf"),
       plot = combined_rho05_figure, width = 12, height = 5, dpi = 300, bg = "white")
message("   ✅ 06_combined_rho05_downsampling_dunn")

# Unified plot WITH TRENDLINES
ggsave(file.path(FIGURES_DIR, "01b_downsamples_unified_trendlines.tiff"),
       plot = plot_unified_trendlines, width = 11, height = 5, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "01b_downsamples_unified_trendlines.png"),
       plot = plot_unified_trendlines, width = 11, height = 5, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "01b_downsamples_unified_trendlines.pdf"),
       plot = plot_unified_trendlines, width = 11, height = 5, dpi = 300, bg = "white")
message("   ✅ 01b_downsamples_unified_trendlines")

# (keep all your existing saves here...)

# Combined rho=0.5 figure WITH TRENDLINES
ggsave(file.path(FIGURES_DIR, "06b_combined_rho05_downsampling_dunn_trendlines.tiff"),
       plot = combined_rho05_figure_trendlines, width = 12, height = 5, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "06b_combined_rho05_downsampling_dunn_trendlines.png"),
       plot = combined_rho05_figure_trendlines, width = 12, height = 5, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "06b_combined_rho05_downsampling_dunn_trendlines.pdf"),
       plot = combined_rho05_figure_trendlines, width = 12, height = 5, dpi = 300, bg = "white")
message("   ✅ 06b_combined_rho05_downsampling_dunn_trendlines")

# ============================================================================
# 11. SAVE TABLES
# ============================================================================

message("\n📋 Saving tables...")

# Downsampling plot data
write_csv(downsamples_plot_data %>% 
            select(-method_factor, -downsample_factor, -facet_label),
          file.path(TABLES_DIR, "downsamples_plot_data.csv"))
message("   ✅ downsamples_plot_data.csv")

# GT data
write_csv(gt_data_expanded %>%
            select(-downsample_factor, -facet_label),
          file.path(TABLES_DIR, "downsamples_gt_data.csv"))
message("   ✅ downsamples_gt_data.csv")

# Proportion plot data
write_csv(downsamples_with_proportions %>%
            select(-method_factor, -downsample_factor, -facet_label),
          file.path(TABLES_DIR, "downsamples_proportion_plot_data.csv"))
message("   ✅ downsamples_proportion_plot_data.csv")

# Kruskal-Wallis results
kw_summary_table <- kw_results %>%
  select(p_msmw_w, downsample_rate, n_populations, n_observations, 
         H_statistic, p_value, p_adj_BH, sig_BH, test_status) %>%
  rename(
    Rho = p_msmw_w,
    `Downsample Rate (%)` = downsample_rate,
    `N Populations` = n_populations,
    `N Observations` = n_observations,
    `H Statistic` = H_statistic,
    `P-value` = p_value,
    `P-adj (BH)` = p_adj_BH,
    `Significant (FDR 0.05)` = sig_BH,
    `Test Status` = test_status
  )

write_csv(kw_summary_table,
          file.path(TABLES_DIR, "downsampling_kw_results.csv"))
message("   ✅ downsampling_kw_results.csv")

# Dunn results
dunn_summary_table <- dunn_results %>%
  select(p_msmw_w, downsample_rate, Comparison, Z, 
         P.unadj, P.adj, p_adj_BH, sig_BH) %>%
  rename(
    Rho = p_msmw_w,
    `Downsample Rate (%)` = downsample_rate,
    `Population Comparison` = Comparison,
    `Z Statistic` = Z,
    `P (Unadjusted)` = P.unadj,
    `P (Bonferroni)` = P.adj,
    `P (BH)` = p_adj_BH,
    `Significant (FDR 0.05)` = sig_BH
  )

write_csv(dunn_summary_table,
          file.path(TABLES_DIR, "downsampling_dunn_results.csv"))
message("   ✅ downsampling_dunn_results.csv")

# ============================================================================
# 12. SUMMARY
# ============================================================================

message("\n", strrep("=", 80))
message("✨ DOWNSAMPLING & STATISTICAL ANALYSIS COMPLETE!")
message(strrep("=", 80))

message("\n📊 PLOTS CREATED:")
message("   • 01_downsamples_unified (all downsampling rates together)")
message("   • 01b_downsamples_unified_trendlines (with smooth trendlines)")
message("   • 02_downsamples_sidebyside (100-10% left, 5-1% right)")
message("   • 03_downsamples_by_proportion (all rho, log scale x-axis)")
message("   • 04_downsamples_by_proportion_rho05 (rho = 0.5 only, extra wide)")
message("   • 05_dunn_heatmap_colored_labels (pairwise comparisons with colored labels)")
message("   • 06_combined_rho05_downsampling_dunn (Panel A + B for rho = 0.5)")
message("   • 06b_combined_rho05_downsampling_dunn_trendlines (with smooth trendlines)")

message("\n📁 OUTPUT LOCATIONS:")
message(strrep("-", 80))
message("Figures: ", FIGURES_DIR)
message("Tables: ", TABLES_DIR)

message(strrep("=", 80))
message("✅ Script complete!")

write_run_manifest(
  tag     = "gt_vs_phylo_downsamples",
  script  = "12_19_gt_vs_phylo_downsamples.R",
  helpers = character(),
  inputs  = c(
    file.path(ROOT, "output", "main_analysis_rho",
              "MASTER_ground_truth_bridging_results.csv"),
    file.path(ROOT, "output", "main_analysis_rho",
              "MASTER_phylogenetic_bridging_30_results.csv"),
    file.path(ROOT, "output", "main_analysis_rho",
              "MASTER_filtering_aggregated.csv")),
  outputs = c(files_written_since(FIGURES_DIR, RUN_STARTED),
              files_written_since(TABLES_DIR, RUN_STARTED))
)
