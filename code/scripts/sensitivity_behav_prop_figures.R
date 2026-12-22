# ============================================================================
# SENSITIVITY ANALYSIS (MSMW population share) — Figures 3, 4 and 5 analogues
# ============================================================================
# Calls figure_plot_helpers.R with this analysis's grouping variable. The
# main-analysis caller is main_analysis_figures.R and the prop_hi caller is
# sensitivity_prop_hi_figures.R; all three differ ONLY in the CONFIGURATION
# block below. This file was produced by copying the prop_hi one and editing
# that block — see the diff if you want proof nothing else moved.
#
# In this sweep prop_hi is HELD FIXED at 0.15 and p_MSMW_W at 0.5. The extra
# MSMW are traded against MSW only, so WSM stays at 0.475 and the men's total
# at 0.525 in every arm: the arms differ in one thing.
#
# Run from the directory holding this file:
#   Rscript sensitivity_behav_prop_figures.R
#
# INPUTS  (30 simulations: 10 each at MSMW share 0.01 / 0.02 / 0.04)
#   MASTER_phylogenetic_bridging.csv
#   MASTER_ground_truth_bridging.csv
#
# Both come from behav_prop_sens/phylo_output/aggregated/ on the cluster.
# They carry an `arm` column where the prop_hi files carry `prop_hi`, which is
# what stops the two analyses being mixed up: pointing this script at the
# prop_hi MASTERs fails in require_cols with a named missing column.
#
# OUTPUTS   figure_output/<ANALYSIS_TAG>/{figures,tables}/
# Every filename is prefixed with ANALYSIS_TAG, so outputs from different
# analyses cannot overwrite one another even after being copied into one
# folder. To add another sensitivity analysis, copy this file and change the
# CONFIGURATION block — in particular, give it a NEW tag.
#
# Figure 5 is produced in BOTH orientations:
#   *_as_published  lm(gt ~ phylo), estimate on x   — matches the preprint
#   *_flipped       lm(phylo ~ gt), ground truth on x — the revised orientation
# Same data, same R-squared, different slope. See the ORIENTATION note in the
# helpers for why these are not reciprocals.
#
# AXIS LIMITS are computed from the spread of the data and are asserted to
# contain every point. Nothing is clipped and nothing is hardcoded.
# ============================================================================

# ============================================================================
# PATHS — change these if you run from somewhere else
# ============================================================================
# All paths default to RELATIVE, which assumes the helpers, the two MASTER
# CSVs and this script all sit in the working directory:
#
#   cd <that directory>
#   Rscript sensitivity_prop_hi_figures.R
#
# If you run from elsewhere — a different working directory, an IDE whose
# working directory is the project root, `source()` from another script, or a
# job script that cds somewhere else — set HELPERS_DIR, INPUT_DIR and
# OUTPUT_BASE to absolute paths below. Nothing else in the file needs editing.
#
# When run with Rscript, HELPERS_DIR falls back to this script's own directory
# if the helpers are not in the working directory, which covers the common case
# of `Rscript /some/path/sensitivity_prop_hi_figures.R` from elsewhere. That
# fallback is NOT available when the file is source()d interactively, because R
# does not record the path in that case — set HELPERS_DIR explicitly instead.

HELPERS_DIR <- NULL   # NULL = working directory, then this script's directory
# The MASTER filenames are IDENTICAL across sweeps
# (MASTER_phylogenetic_bridging.csv / MASTER_ground_truth_bridging.csv), so
# every sweep's inputs get their own directory. Pointing this at "." would
# overwrite the prop_hi MASTERs sitting there. The arm/prop_hi column check
# below catches the wrong FILE; only separate directories prevent the wrong
# file existing in the first place.
INPUT_DIR   <- "master_behav_prop"    # where the two MASTER CSVs live
OUTPUT_BASE <- "figure_output"   # parent for <tag>/figures and <tag>/tables

# --- resolution and checks; no need to edit below this line -----------------

.script_dir <- function() {
  a <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (!length(a)) return(NA_character_)
  p <- sub("^--file=", "", a[1])
  # R encodes spaces in the --file= argument as "~+~", so a path containing a
  # directory like "Application Support" comes back as "Application~+~Support"
  # and will not be found. Decode before using it.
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
         "  Fix: set HELPERS_DIR near the top of this script to the directory ",
         "holding figure_plot_helpers.R.", call. = FALSE)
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
         "holding the MASTER CSVs, or cd there before running.", call. = FALSE)
  }
  p
}

# ============================================================================
# CONFIGURATION — the only lines that differ between analyses
# ============================================================================

ANALYSIS_TAG <- "sens_behav_prop"  # namespaces every output file

PHYLO_CSV <- .require_input("MASTER_phylogenetic_bridging.csv")
GT_CSV    <- .require_input("MASTER_ground_truth_bridging.csv")

GROUP_COL   <- "arm"

# As with prop_hi, this parameter has no Greek symbol in the manuscript and is
# NOT being given one — an invented symbol reads as another Greek-letter
# parameter and invites confusion with rho, which is specifically the
# probability that an MSMW seeks a WSM partner. Spelled out in prose instead.
GROUP_LABEL <- "MSMW share of population"   # facet strips, e.g. "... = 0.02"
PARSE_LABEL <- FALSE                        # plain text, not plotmath
X_LAB       <- "Proportion of the population classified MSMW"

# Expected arms. Checked after loading rather than passed to the helpers, which
# derive levels from the data. This catches a MASTER file from the wrong run
# that happens to have an `arm` column — require_cols already catches the
# prop_hi files, which have no `arm` column at all.
EXPECTED_ARMS <- c(0.01, 0.02, 0.04)

# Held fixed in this sweep; recorded in the manifest, not used in computation.
RHO_FIXED     <- 0.5
PROP_HI_FIXED <- 0.15

out <- init_outputs(ANALYSIS_TAG, base = OUTPUT_BASE)

message("\n paths in use:")
message("   working dir : ", getwd())
message("   inputs      : ", normalizePath(INPUT_DIR, mustWork = FALSE))
message("   outputs     : ", normalizePath(OUTPUT_BASE, mustWork = FALSE))

# ============================================================================
# 1. LOAD
# ============================================================================

data <- load_bridging_data(PHYLO_CSV, GT_CSV, GROUP_COL)

arms_found <- sort(unique(data[[GROUP_COL]]))
if (!isTRUE(all.equal(arms_found, sort(EXPECTED_ARMS)))) {
  stop("Arms in the MASTER files (", paste(arms_found, collapse = ", "),
       ") do not match EXPECTED_ARMS (", paste(sort(EXPECTED_ARMS), collapse = ", "),
       ").\n  These may be from a different sweep.", call. = FALSE)
}

message("\n Simulations per ", GROUP_COL, " level:")
sims_per_level <- data %>%
  filter(method == "ground_truth") %>%
  count(.data[[GROUP_COL]], name = "n_sims")
print(sims_per_level)

out$write_manifest(
  inputs    = c(PHYLO_CSV, GT_CSV),
  group_col = GROUP_COL,
  extra     = c(sprintf("held fixed: p_MSMW_W = %.2f, MSMW prop_hi = %.2f",
                        RHO_FIXED, PROP_HI_FIXED),
                "simulations per level:",
                paste0("  ", sims_per_level[[1]], " : ", sims_per_level$n_sims))
)

# ============================================================================
# 2. FIGURE 3 ANALOGUE — all sequences, three measures, group on the x axis
# ============================================================================
# Built before Figure 5: Figure 5's single-population panel widens its limits
# to span this figure's "Bridging Metric" panel as well as its own scatter.

message("\n Building Figure 3 analogue...")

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
# 3. FIGURE 4 ANALOGUE — populations compared, faceted by group
# ============================================================================

message("\n Building Figure 4 analogue...")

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
# 4. DIFFERENCE TABLES — Supp Table 2 analogue, product measure
# ============================================================================

message("\n Building difference tables...")

diffs <- build_difference_tables(data, GROUP_COL)
out$save_table(diffs$raw,     "fig4_complete_pops_raw_differences")
out$save_table(diffs$summary, "fig4_complete_pops_differences_summary")

# ============================================================================
# 5. FIGURE 5 ANALOGUE — regressions, both orientations
# ============================================================================
# Pooled across all grouping levels, as the published Figure 5 pooled across
# the five rho values.

ORIENTATIONS <- list(as_published = "gt~phylo", flipped = "phylo~gt")
regression_tables <- list()

for (nm in names(ORIENTATIONS)) {

  message("\n Fitting regressions (", ORIENTATIONS[[nm]], ") ...")
  fit <- fit_regressions(data, direction = ORIENTATIONS[[nm]])

  # Limits span the union of this scatter and the Figure 3 metric panel, then
  # assert that nothing is clipped. See allseq_axis_limits() in the helpers.
  lims <- allseq_axis_limits(fig3$data, fit, "All Infections")

  pA <- build_regression_single(fit, population = "All Infections",
                                limits = lims)
  out$save_plot(pA, paste0("fig5_allinfections_", nm), width = 5.5, height = 5)

  # Manuscript style: individual titled plots assembled with plot_grid, so no
  # grey strip boxes and the short bottom row is centred. The faceted variant
  # (build_regression_panels) is still available for a quick look.
  pB_row <- build_regression_grid(fit, layout = "row")
  out$save_plot(pB_row, paste0("fig5_five_populations_row_", nm),
                width = 16, height = 4)

  pB_grid <- build_regression_grid(fit, layout = "grid")
  out$save_plot(pB_grid, paste0("fig5_five_populations_grid_", nm),
                width = 11, height = 7)

  pB_facet <- build_regression_panels(fit, nrow = 2)
  out$save_plot(pB_facet, paste0("fig5_five_populations_faceted_", nm),
                width = 11, height = 7)

  combined <- plot_grid(pA, pB_grid, labels = c("A", "B"),
                        ncol = 1, rel_heights = c(1, 1.4))
  out$save_plot(combined, paste0("fig5_combined_", nm), width = 11, height = 12)

  regression_tables[[nm]] <- fit$results
  out$save_table(fit$results, paste0("fig5_regression_results_", nm))
}

# One table carrying both directions, so slopes can never be mixed up: every
# row records which model produced it.
all_regressions <- bind_rows(regression_tables)
out$save_table(all_regressions, "fig5_regression_results_both_directions")

# ============================================================================
# 6. SUMMARY
# ============================================================================

message("\n", strrep("=", 76))
message("FIGURES COMPLETE — tag '", ANALYSIS_TAG, "'")
message(strrep("=", 76))

message("\nRegression results (product measure, pooled across ", GROUP_COL, "):\n")
print(all_regressions %>%
        select(direction, pop_label, n_points, slope, slope_se, slope_p,
               r.squared, correlation) %>%
        mutate(across(where(is.numeric), ~round(.x, 4))) %>%
        as.data.frame())

message("\nSelf-check — slope(gt~phylo) * slope(phylo~gt) should equal R^2:")
print(all_regressions %>%
        select(direction, pop_label, slope) %>%
        pivot_wider(names_from = direction, values_from = slope) %>%
        left_join(all_regressions %>%
                    filter(direction == "gt~phylo") %>%
                    select(pop_label, r_squared = r.squared),
                  by = "pop_label") %>%
        mutate(product = `gt~phylo` * `phylo~gt`,
               agrees  = abs(product - r_squared) < 1e-8) %>%
        select(pop_label, `gt~phylo`, `phylo~gt`, product, r_squared, agrees) %>%
        mutate(across(where(is.numeric), ~round(.x, 5))) %>%
        as.data.frame())

message("\nFigures: ", normalizePath(out$fig, mustWork = FALSE))
message("Tables : ", normalizePath(out$tab, mustWork = FALSE))
message(strrep("=", 76))
