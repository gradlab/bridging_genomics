# ============================================================================
# prop_hi_ground_truth_plots.R
# ============================================================================
# Supplementary Figure 13. The Figure 2 analogue for the MSMW prop_hi
# sensitivity analysis: the swept parameter is risk_distribution.MSMW.prop_hi
# instead of p_MSMW_W (rho), which is held fixed at 0.5.
#
# Run from this directory:  Rscript prop_hi_ground_truth_plots.R
#
# Input : output/sensitivity_parameter_sweeps/prop_hi/bridging_values.csv
# Output: figures/ground_truth_bridging/      (prop_hi_ prefix)
#         output/tables/ground_truth_bridging/ (prop_hi_ prefix)
#         provenance/prop_hi_ground_truth__RUN_INFO.txt
# ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(cowplot)
})

source("bridging_plot_helpers.R")   # was prop_hi_plot_helpers.R; renamed
                                    # 2026-11-18, executable code identical
source("run_manifest.R")

# ----------------------------------------------------------------------------
# Paths. Run this script from its own directory; ROOT is the repository root.
# ----------------------------------------------------------------------------

ROOT <- "../.."

BRIDGING_VALUES <- file.path(ROOT, "output", "sensitivity_parameter_sweeps",
                             "prop_hi", "bridging_values.csv")

PROP_HI_LEVELS  <- c(0.075, 0.15, 0.3)
PROP_HI_LABELS  <- c("0.075", "0.15 (baseline)", "0.30")   # legend
PROP_HI_AXIS    <- c("0.075", "0.15", "0.30")              # x-axis, kept short
                                                           # so 0.075 and 0.15
                                                           # don't collide
RHO_FIXED       <- 0.5

# ----------------------------------------------------------------------------

# Alongside the main ground-truth figures and tables. Every filename this
# script writes carries a prop_hi_ prefix, so nothing collides with the
# gt_ files that main_ground_truth_plots.R writes into the same two
# directories.
FIGURES_DIR <- file.path(ROOT, "figures", "ground_truth_bridging")
TABLES_DIR  <- file.path(ROOT, "output", "tables", "ground_truth_bridging")
dir.create(FIGURES_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLES_DIR,  recursive = TRUE, showWarnings = FALSE)

# Read at the end to tell what this run wrote from what was already there.
RUN_STARTED <- Sys.time()

if (!file.exists(BRIDGING_VALUES)) {
  stop(sprintf(paste0(
    "Not found: %s\n",
    "This is the aggregated ground-truth sweep for the MSMW prop_hi\n",
    "sensitivity analysis. On the cluster it is written to\n",
    "  prop_hi_sens/sim_output/aggregated/bridging_values.csv"),
    BRIDGING_VALUES), call. = FALSE)
}

# ----------------------------------------------------------------------------
# Load
# ----------------------------------------------------------------------------
# read.csv (not readr) on purpose: it mangles "MSM+MSMW" -> "MSM.MSMW", which
# is what the downstream code expects. readr would leave the + in place and
# silently break every reference.

screen <- read.csv(BRIDGING_VALUES)

message("Loaded ", nrow(screen), " rows from ", BRIDGING_VALUES)
stopifnot(all(c("measure", "MSM.MSMW", "MSMW.MSW", "prop_hi", "replicate")
              %in% names(screen)))

btn_ntwk <- screen %>%
  filter(measure == "total_between_network_proportion") %>%
  mutate(product = MSM.MSMW * MSMW.MSW) %>%
  select(prop_hi, replicate, MSM.MSMW, MSMW.MSW, product)

message("Between-network rows: ", nrow(btn_ntwk))

# ----------------------------------------------------------------------------
# Tables
# ----------------------------------------------------------------------------

rep_count <- btn_ntwk %>%
  group_by(prop_hi) %>%
  summarize(n_simulations = n(),
            unique_replicates = n_distinct(replicate),
            .groups = "drop")

write_csv(rep_count, file.path(TABLES_DIR, "prop_hi_rep_count.csv"))
message("\nSimulations surviving the single-lineage filter:")
print(rep_count)

summary_stats <- btn_ntwk %>%
  pivot_longer(cols = c(MSM.MSMW, MSMW.MSW, product),
               names_to = "measure", values_to = "value") %>%
  group_by(prop_hi, measure) %>%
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
  select(prop_hi, measure_label, everything(), -measure) %>%
  arrange(measure_label, prop_hi)

write_csv(summary_stats, file.path(TABLES_DIR, "prop_hi_summary_stats.csv"))

raw_values <- btn_ntwk %>%
  pivot_longer(cols = c(MSM.MSMW, MSMW.MSW, product),
               names_to = "measure", values_to = "value") %>%
  arrange(prop_hi, measure, replicate)

write_csv(raw_values, file.path(TABLES_DIR, "prop_hi_raw_values.csv"))

# ----------------------------------------------------------------------------
# Figure
# ----------------------------------------------------------------------------

plots <- create_bridging_plots_grouped(
  data         = screen,
  output_dir   = FIGURES_DIR,
  group_col    = "prop_hi",
  group_levels = PROP_HI_LEVELS,
  group_labels = PROP_HI_LABELS,
  axis_labels  = PROP_HI_AXIS,
  legend_title = "MSMW\nprop_hi",
  scatter_filename  = "01_prop_hi_bridging_scatter.tiff",
  summary_filename  = "02_prop_hi_bridging_summary.tiff",
  combined_filename = "03_prop_hi_bridging_combined.tiff",
  main_title    = "Ground Truth: Bridging by High-Activity Proportion in MSMW",
  # scatter_xlab, scatter_ylab and summary_ylab are deliberately NOT set here.
  # See the matching note in behav_prop_ground_truth_plots.R: the helper's
  # defaults are the main text's Figure 2 wording, and overriding them here is
  # what made these axes read differently from the published figure.
  summary_title = "Bridging Values by MSMW prop_hi",
  summary_subtitle = sprintf(
    "Ground Truth | Median ± IQR | ρ fixed at %.2f", RHO_FIXED),
  summary_xlab  = "Proportion of MSMW classified high activity"
)

ggsave(file.path(FIGURES_DIR, "01_prop_hi_bridging_scatter_large.tiff"),
       plot = plots$scatter, width = 10, height = 7, dpi = 300, bg = "white")
ggsave(file.path(FIGURES_DIR, "02_prop_hi_bridging_summary_large.tiff"),
       plot = plots$summary, width = 14, height = 6, dpi = 300, bg = "white")

# ----------------------------------------------------------------------------
# Does prop_hi move the bridging metric?
# ----------------------------------------------------------------------------
# This is the question the screen exists to answer. If the three arms overlap,
# a Figure 5-style regression at fixed rho will not have the spread it needs,
# and the rho sweep becomes necessary.

message("\n", strrep("=", 70))
message("BRIDGING METRIC BY ARM")
message(strrep("=", 70))

metric_by_arm <- btn_ntwk %>%
  group_by(prop_hi) %>%
  summarize(n = n(),
            median = median(product),
            q25 = quantile(product, 0.25),
            q75 = quantile(product, 0.75),
            .groups = "drop")
print(as.data.frame(metric_by_arm))

# fold_change and kw are declared before their if blocks, not inside them, so
# the manifest below can record them. The names match
# behav_prop_ground_truth_plots.R, so the two analyses' manifests report the
# same quantities under the same labels.
fold_change <- NA_real_
if (nrow(metric_by_arm) >= 2) {
  fold_change <- max(metric_by_arm$median) / min(metric_by_arm$median)
  message(sprintf("\nFold-change between extreme arms (median): %.2fx",
                  fold_change))
  message("For reference, the published rho sweep spanned ~12.7x ",
          "(2.16e-4 to 2.74e-3), which is what gave Figure 5's regression ",
          "its leverage.")
}

kw <- NULL
if (n_distinct(btn_ntwk$prop_hi) >= 2) {
  kw <- kruskal.test(product ~ factor(prop_hi), data = btn_ntwk)
  message(sprintf("\nKruskal-Wallis across arms: chi-sq = %.2f, df = %d, p = %.3g",
                  kw$statistic, kw$parameter, kw$p.value))
}

write_run_manifest(
  tag     = "prop_hi_ground_truth",
  script  = "prop_hi_ground_truth_plots.R",
  helpers = "bridging_plot_helpers.R",
  inputs  = BRIDGING_VALUES,
  outputs = c(files_written_since(FIGURES_DIR, RUN_STARTED),
              files_written_since(TABLES_DIR,  RUN_STARTED)),
  extra   = c(
    sprintf("prop_hi arms   : %s", paste(PROP_HI_LEVELS, collapse = ", ")),
    sprintf("rho fixed      : %.2f", RHO_FIXED),
    sprintf("rows read      : %d", nrow(screen)),
    sprintf("between-network rows: %d", nrow(btn_ntwk)),
    sprintf("fold-change (median, extreme arms): %s",
            ifelse(is.na(fold_change), "n/a", sprintf("%.2fx", fold_change))),
    if (!is.null(kw))
      sprintf("Kruskal-Wallis : chi-sq = %.2f, df = %d, p = %.3g",
              kw$statistic, kw$parameter, kw$p.value)
    else "Kruskal-Wallis : not run (fewer than 2 arms)")
)

message("\nFigures: ", FIGURES_DIR)
message("Tables : ", TABLES_DIR)
