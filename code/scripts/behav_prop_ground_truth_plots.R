# ============================================================================
# behav_prop_ground_truth_plots.R
# ============================================================================
# Supplementary Figure 17. The Figure 2 analogue for the MSMW
# population-share sensitivity analysis.
#
# Same structure as prop_hi_ground_truth_plots.R, and it reuses the SAME
# helper, unmodified. What changes is only the swept parameter:
#
#   prop_hi_sens     varied risk_distribution.MSMW.prop_hi   (0.075/0.15/0.3)
#   behav_prop_sens  varies the MSMW share of the population  (0.01/0.02/0.04)
#
# In this sweep prop_hi is HELD FIXED at 0.15 and p_MSMW_W at 0.5. The extra
# MSMW are traded against MSW only, so WSM stays at 0.475 and the men's total
# stays at 0.525 in every arm -- the arms differ in one thing.
#
# Run from this directory:  Rscript behav_prop_ground_truth_plots.R
#
# Input : output/sensitivity_parameter_sweeps/behav_prop/bridging_values.csv
# Output: figures/ground_truth_bridging/      (behav_prop_ prefix)
#         output/tables/ground_truth_bridging/ (behav_prop_ prefix)
#         provenance/behav_prop_ground_truth__RUN_INFO.txt
# ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(cowplot)
})

source("bridging_plot_helpers.R")  # agnostic to the swept parameter
source("run_manifest.R")

# ----------------------------------------------------------------------------
# Paths. Run this script from its own directory; ROOT is the repository root.
# ----------------------------------------------------------------------------

ROOT <- "../.."

BRIDGING_VALUES <- file.path(ROOT, "output", "sensitivity_parameter_sweeps",
                             "behav_prop", "bridging_values.csv")

# NUMERIC on purpose. The helper calls scale_x_continuous(breaks = ...) and
# diff(range(...)) for the error-bar width, both of which need numbers. The
# arms are deliberately NOT equally spaced (0.01, 0.02, 0.04 doubles each
# step), and the axis shows them where they actually fall rather than evenly.
ARM_LEVELS <- c(0.01, 0.02, 0.04)
ARM_LABELS <- c("0.01", "0.02 (baseline)", "0.04")    # legend
ARM_AXIS   <- c("0.01", "0.02", "0.04")               # x-axis, kept short

RHO_FIXED     <- 0.5     # partnerships.p_MSMW_W
PROP_HI_FIXED <- 0.15    # risk_distribution.MSMW.prop_hi

# ----------------------------------------------------------------------------

# Alongside the main ground-truth figures and tables. Every filename this
# script writes carries a behav_prop_ prefix, so nothing collides with the
# gt_ files that main_ground_truth_plots.R writes into the same two
# directories, or with the prop_hi_ files from the other sensitivity script.
FIGURES_DIR <- file.path(ROOT, "figures", "ground_truth_bridging")
TABLES_DIR  <- file.path(ROOT, "output", "tables", "ground_truth_bridging")
dir.create(FIGURES_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLES_DIR,  recursive = TRUE, showWarnings = FALSE)

# Read at the end to tell what this run wrote from what was already there.
RUN_STARTED <- Sys.time()

# ----------------------------------------------------------------------------
# Load
# ----------------------------------------------------------------------------
# read.csv (not readr) on purpose: it mangles "MSM+MSMW" -> "MSM.MSMW", which
# is what the downstream code and the shared helper expect. readr would leave
# the + in place and silently break every reference.

if (!file.exists(BRIDGING_VALUES)) {
  stop(sprintf(paste0(
    "Not found: %s\n",
    "This is the aggregated ground-truth sweep for the MSMW\n",
    "population-share sensitivity analysis. On the cluster it is written to\n",
    "  behav_prop_sens/sim_output/aggregated/bridging_values.csv"),
    BRIDGING_VALUES), call. = FALSE)
}

screen <- read.csv(BRIDGING_VALUES)

message("Loaded ", nrow(screen), " rows from ", BRIDGING_VALUES)

stopifnot(all(c("measure", "MSM.MSMW", "MSMW.MSW", "arm", "replicate")
              %in% names(screen)))

# Guard against plotting the wrong sweep's file. The behav_prop aggregator
# writes a `sweep` column; prop_hi's older output may not have one, so this
# only checks when the column is present.
if ("sweep" %in% names(screen)) {
  sw <- unique(screen$sweep)
  if (!identical(as.character(sw), "behav_prop_sens")) {
    stop(sprintf("This file is from sweep(s) '%s', not 'behav_prop_sens'.",
                 paste(sw, collapse = ", ")))
  }
  message("Sweep column confirms: ", sw)
}

# The arms must be exactly the three expected ones. The helper errors on
# out-of-range values too, but failing here names the problem more clearly.
arms_found <- sort(unique(screen$arm))
if (!isTRUE(all.equal(arms_found, sort(ARM_LEVELS)))) {
  stop(sprintf("Arms in the file (%s) do not match ARM_LEVELS (%s).",
               paste(arms_found, collapse = ", "),
               paste(sort(ARM_LEVELS), collapse = ", ")))
}

btn_ntwk <- screen %>%
  filter(measure == "total_between_network_proportion") %>%
  mutate(product = MSM.MSMW * MSMW.MSW) %>%
  select(arm, replicate, MSM.MSMW, MSMW.MSW, product)

message("Between-network rows: ", nrow(btn_ntwk))

# ----------------------------------------------------------------------------
# Tables
# ----------------------------------------------------------------------------

rep_count <- btn_ntwk %>%
  group_by(arm) %>%
  summarize(n_simulations = n(),
            unique_replicates = n_distinct(replicate),
            .groups = "drop")

write_csv(rep_count, file.path(TABLES_DIR, "behav_prop_rep_count.csv"))
message("\nSimulations surviving the single-lineage filter:")
print(as.data.frame(rep_count))

summary_stats <- btn_ntwk %>%
  pivot_longer(cols = c(MSM.MSMW, MSMW.MSW, product),
               names_to = "measure", values_to = "value") %>%
  group_by(arm, measure) %>%
  summarize(median = median(value, na.rm = TRUE),
            q25    = quantile(value, 0.25, na.rm = TRUE),
            q75    = quantile(value, 0.75, na.rm = TRUE),
            mean   = mean(value, na.rm = TRUE),
            sd     = sd(value, na.rm = TRUE),
            min    = min(value, na.rm = TRUE),
            max    = max(value, na.rm = TRUE),
            n      = sum(!is.na(value)),
            .groups = "drop") %>%
  mutate(measure_label = case_when(
    measure == "MSM.MSMW" ~ "MSMW with MSM",
    measure == "MSMW.MSW" ~ "MSMW with MSW",
    measure == "product"  ~ "Product (Bridging Metric)",
    TRUE ~ measure)) %>%
  select(arm, measure_label, everything(), -measure) %>%
  arrange(measure_label, arm)

write_csv(summary_stats, file.path(TABLES_DIR, "behav_prop_summary_stats.csv"))

raw_values <- btn_ntwk %>%
  pivot_longer(cols = c(MSM.MSMW, MSMW.MSW, product),
               names_to = "measure", values_to = "value") %>%
  arrange(arm, measure, replicate)

write_csv(raw_values, file.path(TABLES_DIR, "behav_prop_raw_values.csv"))

# ----------------------------------------------------------------------------
# Figure
# ----------------------------------------------------------------------------

plots <- create_bridging_plots_grouped(
  data         = screen,
  output_dir   = FIGURES_DIR,
  group_col    = "arm",
  group_levels = ARM_LEVELS,
  group_labels = ARM_LABELS,
  axis_labels  = ARM_AXIS,
  legend_title = "MSMW share\nof population",
  scatter_filename  = "01_behav_prop_bridging_scatter.tiff",
  summary_filename  = "02_behav_prop_bridging_summary.tiff",
  combined_filename = "03_behav_prop_bridging_combined.tiff",
  main_title    = "Ground Truth: Bridging by MSMW Share of the Population",
  # scatter_xlab, scatter_ylab and summary_ylab are deliberately NOT set here.
  # The helper's defaults are the main text's Figure 2 wording -- "Bridging
  # Proportion 1 (MSMW with MSM)" / "Bridging Proportion 2 (MSMW with MSW)" on
  # panel A, and each panel of B titled with its own measure. This script used
  # to override all three, which is why its axes read differently from the
  # published figure. Leaving them unset keeps one source of truth.
  summary_title = "Bridging Values by MSMW Population Share",
  summary_subtitle = sprintf(
    "Ground Truth | Median ± IQR | ρ fixed at %.2f | prop_hi fixed at %.2f",
    RHO_FIXED, PROP_HI_FIXED),
  summary_xlab  = "Proportion of the population classified MSMW"
)

ggsave(file.path(FIGURES_DIR, "01_behav_prop_bridging_scatter_large.tiff"),
       plot = plots$scatter, width = 10, height = 7, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "02_behav_prop_bridging_summary_large.tiff"),
       plot = plots$summary, width = 14, height = 6, dpi = 300, bg = "white")

# ----------------------------------------------------------------------------
# Separation between arms
# ----------------------------------------------------------------------------
# The question the screen exists to answer. Numbers only; reading them is
# MK's job.

message("\n", strrep("=", 70))
message("BRIDGING METRIC BY ARM")
message(strrep("=", 70))

metric_by_arm <- btn_ntwk %>%
  group_by(arm) %>%
  summarize(n = n(),
            median = median(product),
            q25 = quantile(product, 0.25),
            q75 = quantile(product, 0.75),
            .groups = "drop")
print(as.data.frame(metric_by_arm))

fold_change <- NA_real_
if (nrow(metric_by_arm) >= 2) {
  fold_change <- max(metric_by_arm$median) / min(metric_by_arm$median)
  message(sprintf("\nFold-change between extreme arms (median): %.2fx", fold_change))
  message("For reference, the published rho sweep spanned ~12.7x ",
          "(2.16e-4 to 2.74e-3), and the prop_hi screen is in ",
          "output/tables/ground_truth_bridging/ for comparison.")
}

kw <- NULL
if (n_distinct(btn_ntwk$arm) >= 2) {
  kw <- kruskal.test(product ~ factor(arm), data = btn_ntwk)
  message(sprintf("\nKruskal-Wallis across arms: chi-sq = %.2f, df = %d, p = %.3g",
                  kw$statistic, kw$parameter, kw$p.value))
}

# ----------------------------------------------------------------------------
# PROVENANCE MANIFEST
# ----------------------------------------------------------------------------
# Written by the shared helper in run_manifest.R, so this script's manifest
# has the same shape and lives in the same place as every other one.

write_run_manifest(
  tag     = "behav_prop_ground_truth",
  script  = "behav_prop_ground_truth_plots.R",
  helpers = "bridging_plot_helpers.R",
  inputs  = BRIDGING_VALUES,
  outputs = c(files_written_since(FIGURES_DIR, RUN_STARTED),
              files_written_since(TABLES_DIR,  RUN_STARTED)),
  extra   = c(
    sprintf("MSMW share arms: %s", paste(ARM_LEVELS, collapse = ", ")),
    sprintf("rho fixed      : %.2f", RHO_FIXED),
    sprintf("prop_hi fixed  : %.2f", PROP_HI_FIXED),
    sprintf("rows read      : %d", nrow(screen)),
    sprintf("between-network rows: %d", nrow(btn_ntwk)),
    sprintf("fold-change (median, extreme arms): %s",
            ifelse(is.na(fold_change), "n/a", sprintf("%.2fx", fold_change))),
    if (!is.null(kw))
      sprintf("Kruskal-Wallis : chi-sq = %.2f, df = %d, p = %.3g",
              kw$statistic, kw$parameter, kw$p.value)
    else "Kruskal-Wallis : not run (fewer than 2 arms)")
)

message("Figures : ", FIGURES_DIR)
message("Tables  : ", TABLES_DIR)
