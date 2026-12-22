# ============================================================================
# MAIN ANALYSIS (rho) — Figures 3, 4 and 5
# ============================================================================
# Identical to sensitivity_prop_hi_figures.R except for the CONFIGURATION
# block. Outputs are written under a different ANALYSIS_TAG and every filename
# carries that tag, so the two analyses cannot overwrite each other.
#
# PURPOSE IS TWOFOLD:
#   1. Regenerate the published figures from the generalised code.
#   2. Act as a regression test. If this reproduces the published Figures 3-5,
#      the refactor demonstrably did not change the analysis, and any
#      difference in the sensitivity figures is the DATA. Compare the
#      'gt~phylo' rows printed at the end against Supp Table 3.
#
# This script produces no figure or table that appears in the paper. Figures 3,
# 4 and 5 as published come from run_figures.R with configs/main_rho.R. What is
# kept here is the check itself: compare the 'gt~phylo' rows printed at the end
# against Supplementary Table 3.
#
# The published ground-truth file is in LONG layout (measure/method/value);
# read_ground_truth() detects that and pivots. No edit needed.
#
# NOTE ON AXIS LIMITS: the published script clipped panel A's y axis to the
# IQR envelope of the Figure 3 metric panel, which silently dropped individual
# simulations lying outside it. This version takes the union of that envelope
# and the scatter range and asserts that nothing is clipped. Panel A may
# therefore cover a slightly wider y range than the published figure. That is
# the intended difference — see checklist R17.
# ============================================================================

# ============================================================================
# PATHS
# ============================================================================
# --- repo layout -----------------------------------------------------------
# Paths are relative to the repository root, matching the ROOT convention in
# the other scripts here. Run this script from its own directory:
#   cd code/scripts/superseded && Rscript main_analysis_figures.R
#
# The generalised helpers stay in code/scripts/ with run_figures.R, which is
# still current; only this driver is superseded.

ROOT        <- "../../.."
HELPERS_DIR <- file.path(ROOT, "code", "scripts")
INPUT_DIR   <- file.path(ROOT, "output", "main_analysis_rho")

# Output goes to its own directory so that it cannot collide with the
# main_rho__* files that run_figures.R writes for the published figures — the
# two produce identically named files, main_rho__fig5_regression_results_*.csv
# among them. Not under output/tables/, because this keeps the self-contained
# <base>/<tag>/{figures,tables} layout and nesting a figures/ directory inside
# tables/ would be a lie about what is in it.
OUTPUT_BASE <- file.path(ROOT, "output", "main_analysis_figures_check")

# --- resolution and checks; no need to edit below this line -----------------

.script_dir <- function() {
  a <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (!length(a)) return(NA_character_)
  p <- sub("^--file=", "", a[1])
  # R encodes spaces in --file= as "~+~"; decode before use.
  p <- gsub("~+~", " ", p, fixed = TRUE)
  dirname(normalizePath(p, mustWork = FALSE))
}

.find_helpers <- function(dir_hint) {
  candidates <- c(
    if (!is.null(dir_hint)) file.path(dir_hint, "figure_plot_helpers.R"),
    "figure_plot_helpers.R",
    { s <- .script_dir()
      if (!is.na(s)) file.path(s, "figure_plot_helpers.R") }
  )
  hit <- candidates[file.exists(candidates)]
  if (!length(hit)) {
    stop("Cannot find figure_plot_helpers.R.\n",
         "  working directory : ", getwd(), "\n",
         "  looked in         : ",
         paste(unique(candidates), collapse = "\n                      "), "\n",
         "  Fix: set HELPERS_DIR near the top of this script.", call. = FALSE)
  }
  hit[1]
}

source(.find_helpers(HELPERS_DIR))

.require_input <- function(name) {
  p <- file.path(INPUT_DIR, name)
  if (!file.exists(p)) {
    stop("Input file not found: ", p, "\n",
         "  working directory : ", getwd(), "\n",
         "  Fix: set INPUT_DIR near the top of this script to the directory ",
         "holding the published MASTER CSVs, or cd there before running.",
         call. = FALSE)
  }
  p
}

# ============================================================================
# CONFIGURATION — the only lines that differ between analyses
# ============================================================================

ANALYSIS_TAG <- "main_rho"

PHYLO_CSV <- .require_input("MASTER_phylogenetic_bridging_30_results.csv")
GT_CSV    <- .require_input("MASTER_ground_truth_bridging_results.csv")

GROUP_COL   <- "p_msmw_w"

# rho KEEPS its Greek symbol: it is the manuscript's own notation for the
# probability that an MSMW seeks a WSM partner. Parameters without a symbol of
# their own are spelled out instead (see sensitivity_prop_hi_figures.R), so
# that a Greek letter on these figures always means rho and nothing else.
GROUP_LABEL <- "rho"               # plotmath, renders as Greek rho
PARSE_LABEL <- TRUE
X_LAB       <- bquote(rho ~ " - probability MSMW seek WSM partner")

out <- init_outputs(ANALYSIS_TAG, base = OUTPUT_BASE)

message("\n paths in use:")
message("   working dir : ", getwd())
message("   inputs      : ", normalizePath(INPUT_DIR, mustWork = FALSE))
message("   outputs     : ", normalizePath(OUTPUT_BASE, mustWork = FALSE))

# ============================================================================
# 1. LOAD
# ============================================================================

data <- load_bridging_data(PHYLO_CSV, GT_CSV, GROUP_COL)

message("\n Simulations per ", GROUP_COL, " level:")
sims_per_level <- data %>%
  filter(method == "ground_truth") %>%
  count(.data[[GROUP_COL]], name = "n_sims")
print(sims_per_level)

out$write_manifest(
  inputs    = c(PHYLO_CSV, GT_CSV),
  group_col = GROUP_COL,
  extra     = c("simulations per level:",
                paste0("  ", sims_per_level[[1]], " : ", sims_per_level$n_sims))
)

# ============================================================================
# 2. FIGURE 3 — all sequences, three measures
# ============================================================================

message("\n Building Figure 3...")

fig3 <- build_allseq_comparison(
  data,
  group_col = GROUP_COL,
  x_lab     = X_LAB,
  title     = "Ground Truth vs Phylodynamic Estimates: All Sequences"
)

out$save_plot(fig3$plot, "fig3_allseq_3panel", width = 9, height = 5)
out$save_table(fig3$data, "fig3_allseq_plot_data")
out$save_rds(fig3$plot, "fig3_allseq_3panel")

allseq_diffs <- build_allseq_difference_tables(data, GROUP_COL)
out$save_table(allseq_diffs$raw,     "fig3_allseq_raw_differences")
out$save_table(allseq_diffs$summary, "fig3_allseq_differences_summary")

# ============================================================================
# 3. FIGURE 4 — populations compared
# ============================================================================

message("\n Building Figure 4...")

fig4 <- build_population_comparison(
  data,
  group_col   = GROUP_COL,
  group_label = GROUP_LABEL,
  parse_label = PARSE_LABEL,
  title       = "Complete Populations: Ground Truth vs Phylodynamic Estimates"
)

out$save_plot(fig4$plot, "fig4_complete_pops", width = 11, height = 6)
out$save_table(fig4$data, "fig4_plot_data")

# ============================================================================
# 4. DIFFERENCE TABLES
# ============================================================================

diffs <- build_difference_tables(data, GROUP_COL)
out$save_table(diffs$raw,     "fig4_complete_pops_raw_differences")
out$save_table(diffs$summary, "fig4_complete_pops_differences_summary")

# ============================================================================
# 5. FIGURE 5 — regressions, both orientations
# ============================================================================

# Named for WHERE GROUND TRUTH SITS, not for its relationship to the preprint.
# "as_published" and "flipped" required knowing the publication history to read;
# these say what you are looking at:
#
#   gt_yaxis  lm(gt ~ phylo)  x = phylo, y = ground truth   <- the preprint's
#   gt_xaxis  lm(phylo ~ gt)  x = ground truth, y = phylo   <- conventional
#
# Matches run_figures.R:203. See the ORIENTATION note in figure_plot_helpers.R:
# these are not reciprocals.
ORIENTATIONS <- list(gt_yaxis = "gt~phylo", gt_xaxis = "phylo~gt")
regression_tables <- list()

for (nm in names(ORIENTATIONS)) {

  message("\n Fitting regressions (", ORIENTATIONS[[nm]], ") ...")
  fit  <- fit_regressions(data, direction = ORIENTATIONS[[nm]])
  lims <- allseq_axis_limits(fig3$data, fit, "All Infections")

  pA <- build_regression_single(fit, population = "All Infections",
                                limits = lims)
  out$save_plot(pA, paste0("fig5_allinfections_", nm), width = 5.5, height = 5)

  # Manuscript style — see the note in sensitivity_prop_hi_figures.R.
  out$save_plot(build_regression_grid(fit, layout = "row"),
                paste0("fig5_five_populations_row_", nm),
                width = 16, height = 4)

  pB_grid <- build_regression_grid(fit, layout = "grid")
  out$save_plot(pB_grid, paste0("fig5_five_populations_grid_", nm),
                width = 11, height = 7)

  out$save_plot(build_regression_panels(fit, nrow = 2),
                paste0("fig5_five_populations_faceted_", nm),
                width = 11, height = 7)

  out$save_plot(plot_grid(pA, pB_grid, labels = c("A", "B"), ncol = 1,
                          rel_heights = c(1, 1.4)),
                paste0("fig5_combined_", nm), width = 11, height = 12)

  regression_tables[[nm]] <- fit$results
  out$save_table(fit$results, paste0("fig5_regression_results_", nm))
}

all_regressions <- bind_rows(regression_tables)
out$save_table(all_regressions, "fig5_regression_results_both_directions")

# ============================================================================
# 6. SUMMARY — compare the 'gt~phylo' rows against Supp Table 3
# ============================================================================

message("\n", strrep("=", 76))
message("FIGURES COMPLETE — tag '", ANALYSIS_TAG, "'")
message(strrep("=", 76))
message("\nCompare the 'gt~phylo' rows below against Supp Table 3.")
message("Matching slopes and R^2 confirm the generalised helpers reproduce")
message("the published analysis.\n")

print(all_regressions %>%
        select(direction, pop_label, n_points, slope, slope_se, slope_p,
               r.squared, correlation) %>%
        mutate(across(where(is.numeric), ~round(.x, 4))) %>%
        as.data.frame())

message("\nFigures: ", normalizePath(out$fig, mustWork = FALSE))
message("Tables : ", normalizePath(out$tab, mustWork = FALSE))
message(strrep("=", 76))
