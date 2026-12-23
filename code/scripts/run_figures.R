#!/usr/bin/env Rscript
# ============================================================================
# run_figures.R — ONE driver for Figures 3, 4 and 5 across every analysis
# ============================================================================
#
#   Rscript run_figures.R configs/sens_behav_prop.R
#
# Replaces main_analysis_figures.R, sensitivity_prop_hi_figures.R and
# sensitivity_behav_prop_figures.R, which were three copies of one body that
# differed only in a configuration block.
#
# WHY A CONFIG FILE RATHER THAN A FLAG
# ------------------------------------
# A `--analysis prop_hi` flag would put the differences inside this file as
# branches, and a run would then depend on which branch it took. A config file
# is an artefact: it can be hashed into the manifest, so a set of outputs points
# at the exact configuration that produced it. Adding an analysis means adding a
# file and changing no code.
#
# WHY THIS WAS WORTH DOING
# ------------------------
# The three callers had already drifted. The arm-validation guard existed in
# exactly one of them; the other two would accept MASTER files whose levels came
# from a different sweep. Here the guard lives in the driver, so every analysis
# gets it and `expected_levels` is REQUIRED rather than optional.
#
# CONTRACT
# --------
# A config file assigns a list named CONFIG. Required fields:
#
#   tag             character, namespaces every output file
#   input_dir       directory holding the two MASTER CSVs
#   phylo_csv       basename of the phylodynamic MASTER file
#   gt_csv          basename of the ground-truth MASTER file
#   group_col       grouping column, e.g. "prop_hi", "arm", "p_msmw_w"
#   group_label     facet-strip label
#   parse_label     TRUE for plotmath (Greek), FALSE for plain text
#   x_lab           x-axis label; character, or a call such as bquote(rho ~ ...)
#   expected_levels numeric; the grouping levels this analysis must contain
#
# Optional:
#   output_base     default "figure_output"
#   fixed_params    named numeric, recorded in the manifest, never computed with
#   fig3_title      default below
#   fig4_title      default below
#
# Anything else in the config is an error, so a typo in a field name fails
# loudly instead of silently taking a default.
# ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(broom)
  library(cowplot)
})

# ----------------------------------------------------------------------------
# Arguments
# ----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript run_figures.R <config.R>\n",
       "  e.g. Rscript run_figures.R configs/sens_behav_prop.R\n",
       "  Received ", length(args), " argument(s).", call. = FALSE)
}
CONFIG_PATH <- args[1]

# The config contract, the loader and the path helpers live in figure_config.R,
# shared with run_figures_shared.R. A second copy in a second driver is exactly
# the drift this generalisation was built to remove.
CONFIG_LIB <- local({
  d <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  p <- if (length(d)) dirname(normalizePath(
         gsub("~+~", " ", sub("^--file=", "", d[1]), fixed = TRUE),
         mustWork = FALSE)) else NA_character_
  cands <- c("figure_config.R",
             if (!is.na(p)) file.path(p, "figure_config.R"))
  hit <- cands[file.exists(cands)]
  if (!length(hit)) {
    stop("Cannot find figure_config.R.\n  working directory: ", getwd(),
         "\n  looked in: ", paste(unique(cands), collapse = ", "),
         call. = FALSE)
  }
  hit[1]
})
source(CONFIG_LIB)

HELPERS_PATH <- .find_beside_script("figure_plot_helpers.R")
source(HELPERS_PATH)

# Resolved once, here, so the manifest records the driver that actually ran.
DRIVER_PATH <- { s <- .script_dir()
                 if (is.na(s)) NA_character_ else file.path(s, "run_figures.R") }

cfg <- load_config(CONFIG_PATH)

# ----------------------------------------------------------------------------
# Load, with the two-way level check (see load_analysis in figure_config.R)
# ----------------------------------------------------------------------------
loaded    <- load_analysis(cfg)
data      <- loaded$data
PHYLO_CSV <- loaded$paths$phylo
GT_CSV    <- loaded$paths$gt
GROUP_COL <- cfg$group_col
levels_found <- loaded$levels

out <- init_outputs(cfg$tag,
                    base     = cfg$output_base,
                    fig_dir  = cfg$fig_dir,
                    tab_dir  = cfg$tab_dir,
                    info_dir = cfg$info_dir)

# Repo-relative, like the manifest: console output gets pasted into notes and
# issues, so it should not carry a home directory either.
message("\n paths in use (relative to the repository root):")
message("   working dir : ", .repo_rel(getwd()))
message("   config      : ", .repo_rel(CONFIG_PATH))
message("   helpers     : ", .repo_rel(HELPERS_PATH))
message("   inputs      : ", .repo_rel(cfg$input_dir))
message("   figures     : ", .repo_rel(out$fig))
message("   tables      : ", .repo_rel(out$tab))


message("\n Simulations per ", GROUP_COL, " level:")
sims_per_level <- data %>%
  filter(method == "ground_truth") %>%
  count(.data[[GROUP_COL]], name = "n_sims")
print(sims_per_level)

# ============================================================================
# 2. FIGURE 3 — all sequences, three measures, group on the x axis
# ============================================================================
# Built before Figure 5: Figure 5's single-population panel widens its limits
# to span this figure's "Bridging Metric" panel as well as its own scatter.

message("\n Building Figure 3...")

fig3 <- build_allseq_comparison(
  data,
  group_col = GROUP_COL,
  x_lab     = cfg$x_lab,
  title     = cfg$fig3_title
)

out$save_plot(fig3$plot, "fig3_allseq_3panel", width = 9, height = 5)
out$save_table(fig3$data, "fig3_allseq_plot_data")
out$save_rds(fig3$plot, "fig3_allseq_3panel")

# The manuscript's Figure 3 panel A is the Bridging Metric ALONE, not the
# three-panel strip. Built once here, since it does not depend on the
# regression orientation; combined with panel B inside the loop below.
fig3_metric <- build_allseq_comparison(
  data,
  group_col = GROUP_COL,
  x_lab     = cfg$x_lab,
  measures  = "product",
  title     = NULL
)

allseq_diffs <- build_allseq_difference_tables(data, GROUP_COL)
out$save_table(allseq_diffs$raw,     "fig3_allseq_raw_differences")
out$save_table(allseq_diffs$summary, "fig3_allseq_differences_summary")

# ============================================================================
# 3. FIGURE 4 — populations compared, faceted by group
# ============================================================================

message("\n Building Figure 4...")

fig4 <- build_population_comparison(
  data,
  group_col   = GROUP_COL,
  group_label = cfg$group_label,
  parse_label = cfg$parse_label,
  title       = cfg$fig4_title
)

# MK, 2026-12-20: height 6 -> 4.5 (the published figure, and this driver until
# today, saved 11 x 6). Width is unchanged on purpose — the right-hand legend
# is the widest fixed element, so narrowing clips it while shortening does not.
# Fonts and point size were scaled 1.2x inside build_population_comparison to
# match; see github-triage.md.
out$save_plot(fig4$plot, "fig4_complete_pops", width = 11, height = 4.5)
out$save_table(fig4$data, "fig4_plot_data")

# ============================================================================
# 4. DIFFERENCE TABLES — Supp Table 2 analogue, product measure
# ============================================================================

message("\n Building difference tables...")

diffs <- build_difference_tables(data, GROUP_COL)
out$save_table(diffs$raw,     "fig4_complete_pops_raw_differences")
out$save_table(diffs$summary, "fig4_complete_pops_differences_summary")

# ============================================================================
# 5. FIGURE 5 — regressions, both orientations
# ============================================================================
# Pooled across all grouping levels, as the published Figure 5 pooled across
# the five rho values.

# Named for WHERE GROUND TRUTH SITS, not for its relationship to the preprint.
# "as_published" and "flipped" required knowing the publication history to read;
# these say what you are looking at:
#
#   gt_yaxis  lm(gt ~ phylo)  x = phylo, y = ground truth   <- the preprint's
#   gt_xaxis  lm(phylo ~ gt)  x = ground truth, y = phylo   <- conventional
#
# See the ORIENTATION note in figure_plot_helpers.R: these are not reciprocals.
ORIENTATIONS <- list(gt_yaxis = "gt~phylo", gt_xaxis = "phylo~gt")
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

  # --- the manuscript's Figure 3: A | B side by side ------------------------
  # The published Figure 3 is the three-panel comparison beside the
  # all-infections regression. The original built these in two separate
  # scripts and passed panel A between them through an .rds
  # (11_22_regression_analysis.R:576-616); here both are already in memory, so
  # the round trip through disk is unnecessary. The .rds is still written, in
  # case you want to recombine by hand.
  #
  # Geometry follows the original except for the panel widths: titles stripped
  # from both panels, align_plots on the bottom axis, bold A/B labels at size
  # 14, and a title row occupying 8% of the height.
  #
  # rel_widths was 1.8 / 1.2, which made panel A half again as wide as panel B.
  # MK, 2026-11-24: equal, matching the manuscript. The overall width stays 11
  # inches, so A narrows from 6.6 to 5.5 and B widens from 4.4 to 5.5.
  # 11_22_regression_analysis.R:603 still has the 1.8 / 1.2 version; it is the
  # superseded script this block replaced, and was not edited.
  fig3_A <- fig3_metric$plot +
    labs(title = NULL) + theme(plot.title = element_blank())
  fig3_B <- pA +
    labs(title = NULL) + theme(plot.title = element_blank())

  fig3_aligned <- align_plots(fig3_A, fig3_B, align = "hv", axis = "b")

  # MK, 2026-12-20: the panel labels and the assembly title went 14 -> 16,
  # the same 1.2x applied to every font inside the two panels. Canvas stays
  # 11 x 5; see github-triage.md for why it cannot shrink instead.
  fig3_AB <- plot_grid(fig3_aligned[[1]], fig3_aligned[[2]],
                       ncol = 2, rel_widths = c(1, 1),
                       labels = c("A", "B"),
                       label_size = 16, label_fontface = "bold")

  fig3_combined <- plot_grid(
    ggdraw() + draw_label(cfg$fig3_title, fontface = "bold", size = 16,
                          hjust = 0.5),
    fig3_AB, ncol = 1, rel_heights = c(0.08, 1))

  # Panel B's rightmost x tick label sits flush against the canvas edge: with
  # the sham sweep it reaches the last pixel column (measured 2026-12-20, right
  # margin 0 px of 3300). That was already true at the smaller fonts (4 px) and
  # the 1.2x scale-up closed the gap. A canvas-level right margin keeps the
  # label whole without touching either panel's scales — never shrink the
  # limits to fit a label, which would clip the data instead.
  fig3_combined <- fig3_combined +
    theme(plot.margin = margin(t = 2, r = 12, b = 2, l = 2, unit = "pt"))

  out$save_plot(fig3_combined, paste0("fig3_combined_", nm),
                width = 11, height = 5)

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
# 6. PROVENANCE MANIFEST
# ============================================================================
# Written LAST, on purpose: it hashes every output file, so the manifest
# describes a complete run. A run that died partway leaves no manifest, which
# is the honest signal.

manifest_path <- file.path(out$inf, paste0(cfg$tag, "__RUN_INFO.txt"))

produced <- sort(c(list.files(out$fig, full.names = TRUE),
                   list.files(out$tab, full.names = TRUE)))

pkg_line <- function(p) paste0("  ", p, " ",
                               tryCatch(as.character(packageVersion(p)),
                                        error = function(e) "NOT INSTALLED"))

writeLines(c(
  "============================================================",
  "FIGURE RUN — PROVENANCE",
  "============================================================",
  paste0("analysis tag   : ", cfg$tag),
  paste0("written        : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  # Every path below is written relative to the repository root by .repo_rel().
  # This file is committed, so an absolute path here would publish the home
  # directory of whoever ran it. See .repo_rel() in figure_config.R.
  paste0("working dir    : ", .repo_rel(getwd())),
  "",
  "CODE",
  # .script_dir() returns NA (not NULL) when the script was source()d rather
  # than run with Rscript, so this is an is.na() check, not `%||%`.
  paste0("  driver   : ", if (is.na(DRIVER_PATH)) "unknown (source()d, not Rscript)"
                          else .repo_rel(DRIVER_PATH)),
  paste0("    sha256 : ", if (is.na(DRIVER_PATH)) "UNAVAILABLE"
                          else .sha256(DRIVER_PATH)),
  paste0("  helpers  : ", .repo_rel(HELPERS_PATH)),
  paste0("    sha256 : ", .sha256(HELPERS_PATH)),
  paste0("  config   : ", .repo_rel(CONFIG_PATH)),
  paste0("    sha256 : ", .sha256(CONFIG_PATH)),
  "",
  "CONFIGURATION (as resolved, including defaults)",
  paste0("  group_col       : ", cfg$group_col),
  paste0("  group_label     : ", cfg$group_label),
  paste0("  parse_label     : ", cfg$parse_label),
  paste0("  x_lab           : ", paste(deparse(cfg$x_lab), collapse = " ")),
  paste0("  expected_levels : ", paste(sort(cfg$expected_levels), collapse = ", ")),
  paste0("  figures dir     : ", .repo_rel(out$fig)),
  paste0("  tables dir      : ", .repo_rel(out$tab)),
  if (!is.null(cfg$fixed_params))
    paste0("  held fixed      : ",
           paste(names(cfg$fixed_params), cfg$fixed_params,
                 sep = " = ", collapse = ", ")) else
    "  held fixed      : (none declared)",
  "",
  "INPUTS",
  unlist(lapply(c(PHYLO_CSV, GT_CSV), function(f) c(
    paste0("  ", .repo_rel(f)),
    paste0("    bytes  : ", file.info(f)$size),
    paste0("    sha256 : ", .sha256(f))))),
  "",
  "DATA AS LOADED",
  paste0("  rows            : ", nrow(data)),
  paste0("  levels found    : ", paste(levels_found, collapse = ", ")),
  "  simulations per level:",
  paste0("    ", sims_per_level[[1]], " : ", sims_per_level$n_sims),
  "",
  "ENVIRONMENT",
  paste0("  ", R.version.string),
  paste0("  platform : ", R.version$platform),
  "  packages:",
  vapply(c("tidyverse", "ggplot2", "dplyr", "readr", "broom", "cowplot"),
         pkg_line, character(1), USE.NAMES = FALSE),
  "",
  paste0("OUTPUTS (", length(produced), " files)"),
  vapply(produced, function(f)
    paste0("  ", .sha256(f), "  ", basename(f)),
    character(1), USE.NAMES = FALSE),
  "============================================================"
), manifest_path)

message("   saved: ", basename(manifest_path))

# ============================================================================
# 7. SUMMARY
# ============================================================================

message("\n", strrep("=", 76))
message("FIGURES COMPLETE — tag '", cfg$tag, "'")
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

message("\nFigures  : ", .repo_rel(out$fig))
message("Tables   : ", .repo_rel(out$tab))
message("Manifest : ", .repo_rel(manifest_path))
message(strrep("=", 76))
