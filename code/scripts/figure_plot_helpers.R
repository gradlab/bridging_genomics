# ============================================================================
# FIGURE PLOT HELPERS — generalised builders for Figures 3, 4 and 5
# ============================================================================
# Written for the revision so that ONE set of plotting code serves both the
# main analysis (faceted by rho) and any sensitivity analysis (faceted by
# prop_hi, or by whatever comes next).
#
# Generalises:
#   11_19_gt_vs_phylo_complete_pops.R   -> build_population_comparison()   [Fig 4]
#   11_22_regression_analysis.R         -> build_regression_panels()       [Fig 5]
#
# The grouping variable is an ARGUMENT, not a hardcoded column name. Adding a
# third sensitivity analysis should mean writing a caller script, not editing
# this file.
#
# TWO INPUT FORMATS ARE SUPPORTED for ground truth, because they differ between
# the published run and the sensitivity run:
#   long : columns  measure, method, value, sim_id, <group>   (published)
#   wide : columns  measure, MSM+MSMW, MSMW+MSW, sim_id, <group>   (sensitivity)
# read_ground_truth() detects which and normalises. This is the only structural
# difference between the two runs' outputs.
# ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(cowplot)
  library(broom)
})

# ============================================================================
# CONSTANTS — shared across all three figures
# ============================================================================

# The measure behind Figures 3-5. Everything else in the MASTER files
# (triplet proportions, average times in network) is not plotted here.
MEASURE <- "total_between_network_proportion"

# Dataset identifiers as they appear in MASTER_phylogenetic_bridging*.csv.
# NOTE: the `_complete` suffix is present in BOTH the published run and the
# sensitivity run, even though the sensitivity run was launched with
# --n-replicates 0. The suffix denotes dataset TYPE (100% coverage), not the
# presence of downsampled siblings.
POP_LEVELS <- c(
  "full_sequences",
  "detected_only_complete",
  "symptomatic_only_complete",
  "symptomatic_men_complete",
  "high_activity_symptomatic_men_complete",
  "random_subsample_high_activity_complete"
)

POP_LABELS <- c(
  "full_sequences"                         = "All Infections",
  "detected_only_complete"                 = "Detected Only",
  "symptomatic_only_complete"              = "Symptomatic Only",
  "symptomatic_men_complete"               = "Symptomatic Men",
  "high_activity_symptomatic_men_complete" = "High Activity Symptomatic Men",
  "random_subsample_high_activity_complete"= "Random Subsample High Activity"
)

# Figure 4 includes ground truth as a seventh series; Figure 5 does not.
METHOD_LEVELS <- c("ground_truth", POP_LEVELS)

# MK, 2026-12-20: the "Phylo - " prefix was dropped from the six population
# entries. The legend title now says "Sampling Scheme", which carries that
# information, and the prefix repeated on every row was just making the legend
# wide. "Ground Truth" was never prefixed and is unchanged.
#
# Scope: METHOD_LABELS is used in exactly ONE place, the Figure 4 legend in
# build_population_comparison. POP_LABELS, which it is built from, is left
# alone on purpose — that one supplies the Figure 5 panel titles, and those are
# a separate decision.
METHOD_LABELS <- c(
  "ground_truth" = "Ground Truth",
  POP_LABELS
)

COLOR_PALETTE <- c(
  "ground_truth"                           = "#D73027",
  "full_sequences"                         = "#4DDADA",
  "detected_only_complete"                 = "#52B88F",
  "symptomatic_only_complete"              = "#3FA27A",
  "symptomatic_men_complete"               = "#2C7A78",
  "high_activity_symptomatic_men_complete" = "#164B53",
  "random_subsample_high_activity_complete"= "#2c7bb6"
)

POP_COLORS <- COLOR_PALETTE[POP_LEVELS]
names(POP_COLORS) <- unname(POP_LABELS[POP_LEVELS])

# ============================================================================
# OUTPUT NAMING — every analysis writes under its own tag
# ============================================================================
# Two analyses must never be able to overwrite each other's results. Separate
# output DIRECTORIES are not sufficient on their own: the moment files are
# copied into a manuscript folder, three analyses' `allseq_comparison_plot_data.csv`
# become one file. So the tag goes in BOTH the directory and every filename.
#
#   figure_output/prop_hi/tables/prop_hi__allseq_comparison_plot_data.csv
#   figure_output/main_rho/tables/main_rho__allseq_comparison_plot_data.csv
#
# A within-run registry additionally refuses to write the same path twice, which
# catches the other collision: two calls in one script sharing a name.

.written_paths <- new.env(parent = emptyenv())

#' Create a tagged output context.
#'
#' @param tag   Short identifier for this analysis, e.g. "prop_hi", "main_rho".
#'              Becomes both the output subdirectory and a filename prefix.
#' @param base  Root output directory. Used only to build the defaults for the
#'              three arguments below.
#' @param fig_dir,tab_dir,info_dir  Where figures, tables and the run manifest
#'              go. Default to the self-contained `base/tag/...` layout, which
#'              is what a run outside the repository wants. Pass them
#'              explicitly to put figures and tables in separate trees — the
#'              repository keeps `figures/` and `output/tables/` apart, so a
#'              config that writes there sets all three. See configs/main_rho.R.
#' @return A list with `fig`, `tab`, `save_plot()`, `save_table()`, `save_rds()`.
init_outputs <- function(tag,
                         base     = "figure_output",
                         fig_dir  = NULL,
                         tab_dir  = NULL,
                         info_dir = NULL) {

  if (!is.character(tag) || length(tag) != 1 || !nzchar(tag)) {
    stop("`tag` must be a single non-empty string.", call. = FALSE)
  }
  if (grepl("[^A-Za-z0-9._-]", tag)) {
    stop("`tag` must contain only letters, digits, dot, underscore or hyphen. ",
         "Got: '", tag, "'", call. = FALSE)
  }

  # NULL rather than a default expression referring to `base`, so that a caller
  # passing base = NULL (an absent config key) still gets a usable layout
  # instead of file.path(NULL, ...), which is character(0) and fails later with
  # an error that does not name the cause.
  #
  # Written with is.null() rather than %||%: that operator is defined in
  # figure_config.R, which run_figures.R sources but the standalone drivers
  # (sensitivity_*_figures.R, superseded/main_analysis_figures.R) do not. They
  # source this file alone, so this function must not depend on it.
  if (is.null(base)) base <- "figure_output"
  fig <- if (is.null(fig_dir))  file.path(base, tag, "figures") else fig_dir
  tab <- if (is.null(tab_dir))  file.path(base, tag, "tables")  else tab_dir
  inf <- if (is.null(info_dir)) file.path(base, tag)            else info_dir

  dir.create(fig, recursive = TRUE, showWarnings = FALSE)
  dir.create(tab, recursive = TRUE, showWarnings = FALSE)
  dir.create(inf, recursive = TRUE, showWarnings = FALSE)

  # Fresh registry per context, so re-running one script overwrites its own
  # outputs (expected) while a duplicate name inside one run is caught.
  rm(list = ls(.written_paths), envir = .written_paths)

  register <- function(path) {
    # Key on the constructed path string, NOT normalizePath(): with
    # mustWork = FALSE that returns a relative path while the file is absent
    # and an absolute one once it exists, so the same target registers under
    # two different keys and the guard never fires. Paths here are all built
    # from the same `fig`/`tab` roots within one run, so the string is a
    # reliable identity.
    key <- path
    if (!is.null(.written_paths[[key]])) {
      stop("Refusing to overwrite a file already written in this run:\n  ", path,
           "\nTwo outputs share a name. Rename one.", call. = FALSE)
    }
    .written_paths[[key]] <- TRUE
    path
  }

  list(
    tag = tag,
    fig = fig,
    tab = tab,
    inf = inf,

    save_plot = function(plot, name, width, height, dpi = 300) {
      for (ext in c("png", "tiff")) {
        p <- register(file.path(fig, paste0(tag, "__", name, ".", ext)))
        ggsave(p, plot = plot, width = width, height = height,
               dpi = dpi, bg = "white")
      }
      message("   saved: ", tag, "__", name, ".{png,tiff}")
      invisible(TRUE)
    },

    save_table = function(df, name) {
      p <- register(file.path(tab, paste0(tag, "__", name, ".csv")))
      write_csv(df, p)
      message("   saved: ", basename(p))
      invisible(p)
    },

    save_rds = function(object, name) {
      p <- register(file.path(fig, paste0(tag, "__", name, ".rds")))
      saveRDS(object, p)
      message("   saved: ", basename(p))
      invisible(p)
    },

    # A short record of what produced this directory, so an output folder is
    # self-describing once it has been copied somewhere else.
    write_manifest = function(inputs, group_col, extra = character()) {
      p <- register(file.path(inf, paste0(tag, "__RUN_INFO.txt")))
      writeLines(c(
        paste0("analysis tag : ", tag),
        paste0("written      : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
        paste0("grouping     : ", group_col),
        "inputs:",
        paste0("  ", inputs, "  (", vapply(inputs, function(f)
          if (file.exists(f)) paste0(file.info(f)$size, " bytes") else "MISSING",
          character(1)), ")"),
        extra
      ), p)
      message("   saved: ", basename(p))
      invisible(p)
    }
  )
}

# ============================================================================
# VALIDATION — fail loudly, never silently
# ============================================================================
# Rationale: the characteristic failure of this kind of refactor is a column
# name or factor level that does not match, which yields an all-NA factor and
# a blank or half-empty plot that still saves without complaint. Every one of
# these checks exists because that failure is expensive to spot by eye.

require_cols <- function(df, cols, what) {
  missing <- setdiff(cols, names(df))
  if (length(missing)) {
    stop(what, " is missing required column(s): ",
         paste(missing, collapse = ", "),
         "\n  columns present: ", paste(names(df), collapse = ", "),
         call. = FALSE)
  }
  invisible(TRUE)
}

check_levels <- function(values, levels, what) {
  unmatched <- setdiff(unique(values), levels)
  if (length(unmatched)) {
    stop(what, " contains value(s) not in the expected level set: ",
         paste(unmatched, collapse = ", "),
         "\n  expected: ", paste(levels, collapse = ", "),
         "\n  Fix the level set rather than letting these become NA.",
         call. = FALSE)
  }
  invisible(TRUE)
}

# ============================================================================
# READERS — normalise both runs' outputs to one internal shape
# ============================================================================
# Internal shape, used by every builder below:
#   sim_id | <group_col> | method | MSM.MSMW | MSMW.MSW | product
# ============================================================================

#' Read the ground-truth MASTER file in either layout.
#'
#' @param path       CSV path.
#' @param group_col  Faceting/grouping column, e.g. "p_msmw_w" or "prop_hi".
read_ground_truth <- function(path, group_col) {

  if (!file.exists(path)) stop("Ground-truth file not found: ", path, call. = FALSE)

  gt <- read.csv(path, check.names = TRUE)

  # read.csv's check.names turns "MSM+MSMW" into "MSM.MSMW", which is already
  # the internal name. The long layout needs a pivot first.
  is_long <- all(c("method", "value") %in% names(gt))

  if (is_long) {
    message("   ground truth: LONG layout detected, pivoting")
    gt <- gt %>%
      pivot_wider(names_from = method, values_from = value) %>%
      rename(MSM.MSMW = `MSM+MSMW`, MSMW.MSW = `MSMW+MSW`)
  } else {
    message("   ground truth: WIDE layout detected, no pivot needed")
  }

  require_cols(gt, c("measure", "sim_id", group_col, "MSM.MSMW", "MSMW.MSW"),
               paste0("Ground-truth file (", basename(path), ")"))

  out <- gt %>%
    filter(measure == MEASURE) %>%
    mutate(method = "ground_truth",
           product = MSM.MSMW * MSMW.MSW) %>%
    select(sim_id, all_of(group_col), method, MSM.MSMW, MSMW.MSW, product)

  if (nrow(out) == 0) {
    stop("No ground-truth rows with measure == '", MEASURE, "'.", call. = FALSE)
  }
  message("   ground truth: ", nrow(out), " rows across ",
          n_distinct(out$sim_id), " simulations")
  out
}

#' Read the phylodynamic MASTER file.
#'
#' @param path       CSV path.
#' @param group_col  Faceting/grouping column.
#' @param coverage   downsample_rate to keep. 100 = complete populations.
#'                   Set NULL if the column is absent.
read_phylo <- function(path, group_col, coverage = 100) {

  if (!file.exists(path)) stop("Phylo file not found: ", path, call. = FALSE)

  ph <- read.csv(path, check.names = TRUE)

  require_cols(ph,
               c("sim_id", group_col, "dataset_id", "measure",
                 "phylo_30_MSM.MSMW", "phylo_30_MSMW.MSW"),
               paste0("Phylo file (", basename(path), ")"))

  ph <- ph %>% filter(measure == MEASURE)

  # Guard the coverage filter rather than assuming the column exists: the
  # sensitivity run was launched with --n-replicates 0 and could in principle
  # have omitted it. It did not, but a future run might.
  if (!is.null(coverage)) {
    if ("downsample_rate" %in% names(ph)) {
      ph <- ph %>% filter(downsample_rate == coverage)
    } else {
      message("   phylo: no downsample_rate column; coverage filter skipped")
    }
  }

  check_levels(ph$dataset_id, POP_LEVELS, "dataset_id")

  out <- ph %>%
    mutate(method   = dataset_id,
           MSM.MSMW = phylo_30_MSM.MSMW,
           MSMW.MSW = phylo_30_MSMW.MSW,
           product  = MSM.MSMW * MSMW.MSW) %>%
    select(sim_id, all_of(group_col), method, MSM.MSMW, MSMW.MSW, product)

  if (nrow(out) == 0) {
    stop("No phylo rows survived filtering. Check measure and downsample_rate.",
         call. = FALSE)
  }
  message("   phylo: ", nrow(out), " rows, ",
          n_distinct(out$method), " populations, ",
          n_distinct(out$sim_id), " simulations")
  out
}

#' Load and combine both files.
load_bridging_data <- function(phylo_path, gt_path, group_col, coverage = 100) {
  message("\n Loading data (grouping by '", group_col, "')...")
  gt <- read_ground_truth(gt_path, group_col)
  ph <- read_phylo(phylo_path, group_col, coverage)

  # Every phylo simulation must have a ground-truth partner, or the regression
  # join below silently drops rows.
  orphans <- setdiff(unique(ph$sim_id), unique(gt$sim_id))
  if (length(orphans)) {
    stop(length(orphans), " simulation(s) in the phylo file have no ground ",
         "truth row: ", paste(head(orphans, 5), collapse = ", "),
         if (length(orphans) > 5) ", ..." else "", call. = FALSE)
  }

  bind_rows(gt, ph)
}

# ============================================================================
# FACET LABELLING
# ============================================================================
# Two modes, chosen per analysis:
#
#   parse_label = TRUE   plotmath. "rho==0.5" renders as a Greek rho. Reserved
#                        for parameters that genuinely have a Greek symbol in
#                        the manuscript — at present only rho, the probability
#                        an MSMW seeks a WSM partner.
#
#   parse_label = FALSE  plain prose. "MSMW prop. high activity = 0.15".
#                        For parameters with no symbol of their own. Inventing
#                        one (p_hi and the like) reads like another Greek
#                        parameter and invites confusion with rho, so the name
#                        is spelled out instead.
#
# Plotmath cannot render arbitrary prose with spaces, so the labeller has to
# switch with the mode: label_parsed for one, label_value for the other.

# MK, 2026-12-20. Prose facet labels were being clipped by the strip box.
# "MSMW share of population = 0.01" is 31 characters and does not fit a
# one-of-three facet strip at any font size we use — it was already clipped in
# the published figure at strip.text 10 on an 11 x 6 canvas, reading
# "SMW share of population = 0.0", cut at BOTH ends. ggplot clips strip text to
# the strip box, so this never shows up in a canvas-edge ink measurement; it
# has to be caught by eye.
#
# Fixed by wrapping onto two lines rather than by shrinking the font (which
# would undo today's scale-up) or by abbreviating (which would put different
# words on the figure than in the config and the prose).
#
# `parse_label = TRUE` is untouched. That branch is plotmath, which has no
# newline and does not need one: it is only ever used for rho, whose labels
# ("rho == 0.05") are short and have never clipped. Wrapping is therefore
# applied to the prose branch alone — i.e. the sensitivity analyses. Note that
# this is NOT an invitation to give the sensitivity parameters a Greek symbol
# to shorten them; rho keeps its symbol and nothing else gets one.
#
# wrap_width is in characters and is applied by strwrap, which breaks only at
# spaces and never mid-word. At 20 both sensitivity labels split as
#   "MSMW share of" / "population = 0.01"
#   "MSMW prop. high" / "activity = 0.15"
# both of which sit inside the strip with room to spare.
make_facet_label <- function(values, group_label, parse_label,
                             wrap_width = 20) {
  if (parse_label) return(paste0(group_label, "==", values))

  full <- paste0(group_label, " = ", values)
  vapply(full,
         function(s) paste(strwrap(s, width = wrap_width), collapse = "\n"),
         character(1), USE.NAMES = FALSE)
}

facet_labeller_for <- function(parse_label) {
  if (parse_label) label_parsed else label_value
}

# ============================================================================
# FIGURE 3 — all-sequences comparison, three measures, group on the x axis
# ============================================================================
# Unlike Figure 4, the grouping variable here is the CONTINUOUS x axis rather
# than a facet; the facets are the three measures. Ground truth and the
# all-infections estimate are nudged apart horizontally so their IQR bars do
# not overlap.
#
# The published script hardcoded a nudge of 0.01, which suited rho's 0.05-0.95
# range. prop_hi spans 0.075-0.3, so the nudge is taken as a FRACTION of the
# observed range instead of a fixed number.
#
# CORRECTED 2026-12-20. This comment previously claimed that offset_frac = 0.02
# reproduced "roughly the original offset" at rho's range. It did not:
#
#   original : 0.01 fixed, on a span of 0.90  ->  fraction 0.01111
#   was      : 0.02 fraction, on a span of 0.90  ->  nudge 0.018, 1.8x wider
#
# MK noticed the red and blue points sitting further apart than in the published
# figure, which is exactly this. The default is now 0.0111, the fraction that
# reproduces the published nudge at rho's range.

MEASURE_PANELS <- c("MSM.MSMW", "MSMW.MSW", "product")
MEASURE_PANEL_LABELS <- c("Bridging Prop. 1", "Bridging Prop. 2",
                          "Bridging Metric")

#' @param data         Output of load_bridging_data().
#' @param group_col    Variable for the x axis.
#' @param x_lab        Axis title; may be a bquote()/expression object.
#' @param phylo_method Which phylo population to compare. Figure 3 uses the
#'                     full (all-infections) sequence set.
#' @param offset_frac  Horizontal nudge as a fraction of the x range.
#' @param measures  Which measure panels to draw, a subset of MEASURE_PANELS.
#'                  Defaults to all three. The manuscript's Figure 3 panel A is
#'                  "product" alone.
#' @param y_limits  Optional named list mapping a panel LABEL to c(lo, hi),
#'                  e.g. list("Bridging Metric" = c(0, 0.42)). Applied with
#'                  geom_blank, NOT scale_y_continuous(limits=) — see below.
#'
#' WHY geom_blank AND NOT scale_y_continuous(limits=) OR coord_cartesian():
#'   scale_y_continuous(limits=) DELETES rows outside the range before the plot
#'   is drawn, with only a warning. That is not theoretical here: it silently
#'   dropped 2 of 30 scatter points in the prop_hi data (see allseq_axis_limits
#'   below). coord_cartesian() is safe but applies ONE window to every facet,
#'   which is wrong for this figure because it uses scales = "free_y".
#'   geom_blank adds invisible points at the requested extremes, so a scale can
#'   only ever WIDEN to include them. It is incapable of hiding a real point,
#'   and it respects free_y because the blanks are faceted like any other data.
build_allseq_comparison <- function(data,
                                    group_col,
                                    x_lab,
                                    phylo_method = "full_sequences",
                                    offset_frac = 0.0111,
                                    title = NULL,
                                    measures = MEASURE_PANELS,
                                    y_limits = NULL) {

  bad <- setdiff(measures, MEASURE_PANELS)
  if (length(bad)) {
    stop("Unknown measure(s): ", paste(bad, collapse = ", "),
         "\n  available: ", paste(MEASURE_PANELS, collapse = ", "),
         call. = FALSE)
  }
  if (!length(measures)) {
    stop("`measures` must name at least one panel.", call. = FALSE)
  }
  keep       <- MEASURE_PANELS %in% measures
  panel_lv   <- MEASURE_PANELS[keep]
  panel_lb   <- MEASURE_PANEL_LABELS[keep]

  if (!phylo_method %in% data$method) {
    stop("phylo_method '", phylo_method, "' not present. Available: ",
         paste(setdiff(unique(data$method), "ground_truth"), collapse = ", "),
         call. = FALSE)
  }

  d <- data %>% filter(method %in% c("ground_truth", .env$phylo_method))

  group_vals <- sort(unique(d[[group_col]]))
  span <- diff(range(group_vals))
  if (!is.finite(span) || span == 0) span <- 1   # single level: nudge anyway
  nudge <- offset_frac * span

  plot_df <- d %>%
    pivot_longer(cols = all_of(panel_lv),
                 names_to = "name", values_to = "value") %>%
    group_by(across(all_of(group_col)), name, method) %>%
    summarize(median_value = median(value, na.rm = TRUE),
              q25 = quantile(value, 0.25, na.rm = TRUE),
              q75 = quantile(value, 0.75, na.rm = TRUE),
              n_sims = n_distinct(sim_id),
              .groups = "drop") %>%
    mutate(
      x_offset = if_else(method == "ground_truth",
                         .data[[group_col]] - nudge,
                         .data[[group_col]] + nudge),
      method_label = if_else(method == "ground_truth",
                             "Ground Truth",
                             "Sequences From All Infections"),
      name = factor(name, levels = panel_lv, labels = panel_lb)
    )

  p <- ggplot(plot_df, aes(x = x_offset, y = median_value,
                           color = method_label)) +
    geom_point() +
    geom_errorbar(aes(ymin = q25, ymax = q75),
                  width = nudge * 1.5, linewidth = 0.8) +
    scale_color_manual(
      values = c("Ground Truth" = "#D73027",
                 "Sequences From All Infections" = "#4DDADA"),
      # The published Figure 3 legend reads "Source", not "Base Population".
      # MK, 2026-12-20: restored. The OTHER "Base Population" legend in this
      # file (build_regression_grid, ~line 820) is Figure 5's and is correct
      # there — it really does list base populations. Do not sweep both.
      name = "Source"
    ) +
    # Legend key glyphs only. The plotted points keep their own size, so the
    # panel is unchanged; this enlarges just the dot in the legend.
    guides(color = guide_legend(override.aes = list(size = 3))) +
    scale_x_continuous(breaks = group_vals, labels = as.character(group_vals)) +
    facet_wrap(~name, scales = "free_y", nrow = 1) +
    theme_classic() +
    theme(
      strip.background = element_rect(fill = "grey90", color = "black",
                                      linewidth = 0.5),
      # MK, 2026-12-20: every size here was scaled 1.2x from the published
      # figure's (11 / 12 / 10 / 11 / 10) so the text reads larger at the
      # unchanged 11 x 5 canvas. Shrinking the canvas was the alternative and
      # it clips the legend below ~11 in — see github-triage.md.
      strip.text   = element_text(size = 13, face = "bold", color = "black"),
      axis.title   = element_text(size = 14, face = "bold"),
      axis.text    = element_text(size = 12),
      legend.title = element_text(size = 13, face = "bold"),
      legend.text  = element_text(size = 12),
      legend.position = "bottom",
      panel.spacing = unit(0.8, "lines"),
      plot.background = element_rect(fill = "white", color = NA)
    ) +
    labs(title = title, x = x_lab, y = "Bridging Metric")

  # Shared axes across analyses, if asked for. Additive only: these invisible
  # points can widen a panel's scale, never shrink it, so no real point can be
  # hidden by them. Asserted below anyway.
  if (!is.null(y_limits)) {
    if (!is.list(y_limits) || is.null(names(y_limits))) {
      stop("`y_limits` must be a NAMED list of panel label -> c(lo, hi).",
           call. = FALSE)
    }
    unknown <- setdiff(names(y_limits), as.character(panel_lb))
    if (length(unknown)) {
      stop("y_limits names no such panel: ", paste(unknown, collapse = ", "),
           "\n  panels drawn: ", paste(panel_lb, collapse = ", "),
           call. = FALSE)
    }
    blanks <- do.call(rbind, lapply(names(y_limits), function(nm) {
      v <- y_limits[[nm]]
      if (!is.numeric(v) || length(v) != 2 || any(!is.finite(v))) {
        stop("y_limits[['", nm, "']] must be two finite numbers.", call. = FALSE)
      }
      data.frame(name = factor(nm, levels = panel_lb),
                 median_value = range(v))
    }))

    # The assertion that matters: every drawn interval must sit inside the
    # requested window. A union across analyses satisfies this by construction;
    # this catches a future change that breaks the construction.
    for (nm in names(y_limits)) {
      v   <- range(y_limits[[nm]])
      pan <- plot_df[as.character(plot_df$name) == nm, ]
      if (nrow(pan) &&
          (min(pan$q25, na.rm = TRUE) < v[1] ||
           max(pan$q75, na.rm = TRUE) > v[2])) {
        stop("y_limits for panel '", nm, "' would cut the data: ",
             "panel spans [", signif(min(pan$q25, na.rm = TRUE), 4), ", ",
             signif(max(pan$q75, na.rm = TRUE), 4), "] but limits are [",
             signif(v[1], 4), ", ", signif(v[2], 4), "].", call. = FALSE)
      }
    }

    p <- p + geom_blank(data = blanks,
                        aes(x = NULL, y = median_value, color = NULL),
                        inherit.aes = FALSE)
  }

  list(plot = p, data = plot_df)
}

#' Axis limits for the single-population regression panel.
#'
#' NO CLIPPING. The published script took panel A's y limits from the IQR
#' envelope of the Figure 3 "Bridging Metric" panel:
#'
#'   y_min_A <- min(product_data$q25); y_max_A <- max(product_data$q75)
#'
#' Those are the spread of per-group MEDIANS, but the points drawn are
#' INDIVIDUAL SIMULATIONS, which spread wider. Any simulation outside that
#' envelope was dropped by scale_y_continuous(limits=) with only a warning —
#' 2 of 30 points in the prop_hi data, in the as-published orientation. The
#' fitted line was still fitted on all of them, so the line was right and the
#' scatter was incomplete, which is the most confusing combination.
#'
#' This version takes the UNION of the scatter range and the Figure 3 envelope,
#' so the alignment with Figure 3 is preserved where it can be while every
#' point remains visible. Limits are derived entirely from the data; nothing is
#' hardcoded. The result is asserted to contain all points before it is
#' returned, so this cannot regress silently.
#'
#' @param fig3_data  The `data` element of build_allseq_comparison(), or NULL
#'                   to use the scatter range alone.
#' @param fit        Output of fit_regressions().
#' @param population Which population's scatter the limits must contain.
#' @param pad_frac   Padding as a fraction of the final range.
allseq_axis_limits <- function(fig3_data, fit,
                               population = "All Infections",
                               pad_frac = 0.05) {

  pts <- fit$points %>% filter(pop_label == .env$population)
  if (nrow(pts) == 0) {
    stop("No scatter points for population '", population, "'.", call. = FALSE)
  }

  # Both axes carry the same quantity on the same scale, and the panel shows a
  # y = x reference line, so a shared range keeps that line at 45 degrees.
  lo <- min(pts$x, pts$y, na.rm = TRUE)
  hi <- max(pts$x, pts$y, na.rm = TRUE)

  if (!is.null(fig3_data)) {
    product_panel <- fig3_data %>% filter(name == "Bridging Metric")
    if (nrow(product_panel) == 0) {
      stop("No 'Bridging Metric' panel in the Figure 3 data.", call. = FALSE)
    }
    # UNION, not replacement: extend to the Figure 3 envelope if it is wider,
    # never shrink inside the data.
    lo <- min(lo, product_panel$q25, na.rm = TRUE)
    hi <- max(hi, product_panel$q75, na.rm = TRUE)
  }

  span <- hi - lo
  if (!is.finite(span) || span == 0) span <- max(abs(hi), 1)
  limits <- c(lo - pad_frac * span, hi + pad_frac * span)

  # Assertion, not a comment. If a future edit reintroduces clipping this stops
  # rather than warning.
  outside <- sum(pts$x < limits[1] | pts$x > limits[2] |
                 pts$y < limits[1] | pts$y > limits[2], na.rm = TRUE)
  if (outside > 0) {
    stop("Computed limits would clip ", outside, " of ", nrow(pts),
         " points for '", population, "'. This is a bug in allseq_axis_limits().",
         call. = FALSE)
  }

  list(x = limits, y = limits)
}

# ============================================================================
# FIGURE 4 — population comparison, median and IQR, faceted by group
# ============================================================================

#' @param data         Output of load_bridging_data().
#' @param group_col    Faceting column.
#' @param group_label  Strip text before the value. A plotmath symbol such as
#'                     "rho" when parse_label = TRUE, otherwise plain prose
#'                     such as "MSMW prop. high activity".
#' @param parse_label  TRUE renders group_label as plotmath. See the FACET
#'                     LABELLING note above.
#' @param title        Plot title; NULL for none.
#' @param y_limits Optional c(lo, hi) to widen the shared y scale to, for
#'                 comparing analyses side by side. Applied with geom_blank —
#'                 see the note on build_allseq_comparison for why not
#'                 scale_y_continuous(limits=). This figure uses FIXED scales
#'                 across its facets, so one range covers the whole plot.
build_population_comparison <- function(data,
                                        group_col,
                                        group_label,
                                        parse_label = FALSE,
                                        title = NULL,
                                        y_limits = NULL) {

  check_levels(data$method, METHOD_LEVELS, "method")

  plot_df <- data %>%
    group_by(across(all_of(group_col)), method) %>%
    summarize(median_value = median(product, na.rm = TRUE),
              q25 = quantile(product, 0.25, na.rm = TRUE),
              q75 = quantile(product, 0.75, na.rm = TRUE),
              n_sims = n_distinct(sim_id),
              .groups = "drop") %>%
    mutate(method = factor(method, levels = METHOD_LEVELS),
           facet_label = make_facet_label(.data[[group_col]], group_label,
                                          parse_label))

  if (any(is.na(plot_df$method))) {
    stop("Factor conversion produced NA in `method` — level set is wrong.",
         call. = FALSE)
  }

  p <- ggplot(plot_df, aes(x = method, y = median_value,
                           color = method, fill = method)) +
    # MK, 2026-12-20: point size was the geom default (1.5). The canvas is
    # shortening 6 -> 4.5 in, so the points are enlarged with the fonts rather
    # than left to shrink against the smaller panel. First tried 2.4, which MK
    # judged a touch too big; 2.0 is the settled value.
    geom_point(size = 2.0) +
    # The caps on the error bars ("cross hatches") were always being drawn —
    # geom_errorbar draws them by definition — but at linewidth 1.0 the cap and
    # the stem were the same visual weight on a 0.2-wide cap, so they read as a
    # plain vertical line. Fixed by making the cap wider and the stroke lighter
    # rather than by adding anything. Width went 0.2 -> 0.35, which MK found too
    # prominent, then -> 0.22, still too prominent; settled at 0.15.
    # linewidth 1.0 -> 0.7, still below the published 0.8, which suits the
    # shorter canvas. The cap reads because of the LIGHTER STROKE, not because
    # of its width — which is why 0.15 is legible here while the original 0.2
    # at linewidth 1.0 was not. Anyone later trying to make the caps subtler
    # again should drop linewidth, not width: below about 0.12 the cap stops
    # looking like a cap and starts looking like a rendering artifact.
    geom_errorbar(aes(ymin = q25, ymax = q75), width = 0.15, linewidth = 0.7) +
    # MK, 2026-12-20: "Method" -> "Sampling Scheme". Unlike Figure 3's
    # "Source", this is NOT a restoration — the published figure
    # (11_19_gt_vs_phylo_complete_pops.R:135) also said "Method".
    # MK confirmed the exact wording "Sampling Scheme" (not "Sample Scheme")
    # on 2026-12-20, after being asked about the legend's first entry being
    # "Ground Truth", which is not itself a sampling scheme. Settled; see
    # github-triage.md. Do not "tidy" this back to Method or to Source.
    scale_color_manual(values = COLOR_PALETTE, labels = METHOD_LABELS,
                       name = "Sampling Scheme") +
    # Legend key glyphs only; the plotted points keep the size set above.
    guides(color = guide_legend(override.aes = list(size = 3))) +
    scale_fill_manual(values = COLOR_PALETTE, guide = "none") +
    facet_wrap(~facet_label, nrow = 1,
               labeller = facet_labeller_for(parse_label)) +
    theme_classic() +
    theme(
      strip.background = element_rect(fill = "grey90", color = "black",
                                      linewidth = 0.5),
      # MK, 2026-12-20: every size scaled 1.2x from the published figure's
      # (10 / 12 / 9 / 11 / 10), the same factor used on Figure 3, while the
      # canvas shortens 6 -> 4.5 in. Net effect relative to the published
      # figure is about 1.6x. Width stays 11 in: the legend sits on the right
      # and its longest label is "Phylo - High Activity Symptomatic Men", so
      # narrowing is what would clip, not shortening.
      strip.text   = element_text(size = 12, face = "bold"),
      axis.title   = element_text(size = 14, face = "bold"),
      axis.text.y  = element_text(size = 11),
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank(),
      legend.title = element_text(size = 13, face = "bold"),
      legend.text  = element_text(size = 12),
      legend.position = "right",
      legend.key.size = unit(0.95, "lines"),
      plot.background = element_rect(fill = "white", color = NA),
      panel.spacing.x = unit(1.2, "lines"),
      panel.border = element_blank()
    ) +
    # MK, 2026-12-20: y label "Bridging Value (Product)" -> "Bridging Metric",
    # matching the Figure 3 metric panel. Also not a restoration — the
    # published figure said "Bridging Value (Product)" too.
    labs(x = "", y = "Bridging Metric", title = title)

  if (!is.null(y_limits)) {
    if (!is.numeric(y_limits) || length(y_limits) != 2 ||
        any(!is.finite(y_limits))) {
      stop("`y_limits` must be two finite numbers, c(lo, hi).", call. = FALSE)
    }
    v <- range(y_limits)
    if (min(plot_df$q25, na.rm = TRUE) < v[1] ||
        max(plot_df$q75, na.rm = TRUE) > v[2]) {
      stop("y_limits would cut the data: drawn span is [",
           signif(min(plot_df$q25, na.rm = TRUE), 4), ", ",
           signif(max(plot_df$q75, na.rm = TRUE), 4), "] but limits are [",
           signif(v[1], 4), ", ", signif(v[2], 4), "].", call. = FALSE)
    }
    p <- p + geom_blank(data = data.frame(median_value = v),
                        aes(x = NULL, y = median_value, color = NULL),
                        inherit.aes = FALSE)
  }

  list(plot = p, data = plot_df)
}

# ============================================================================
# FIGURE 5 — regressions of ground truth against phylodynamic estimate
# ============================================================================
# ORIENTATION. The preprint fits lm(gt ~ phylo) and plots x = phylo, y = gt.
# Reviewers found that confusing. Two distinct operations are available:
#
#   direction = "gt~phylo"   as published. Slope > 1 => underestimation.
#   direction = "phylo~gt"   refit. Ground truth on x, estimate on y.
#                            Slope < 1 => underestimation. Conventional.
#
# These are NOT reciprocals of one another. For a simple linear regression
#   slope(gt~phylo)  = r * sd(gt)   / sd(phylo)
#   slope(phylo~gt)  = r * sd(phylo)/ sd(gt)
# so their PRODUCT is r^2, not 1. R-squared and the correlation are identical
# either way; only the slope and intercept change. Reporting a slope from one
# direction while describing the other is exactly the error behind checklist
# item R1, so the direction is recorded in the returned table.

fit_regressions <- function(data, direction = c("gt~phylo", "phylo~gt")) {

  direction <- match.arg(direction)

  wide <- data %>%
    select(sim_id, method, product) %>%
    pivot_wider(names_from = method, values_from = product) %>%
    pivot_longer(cols = all_of(POP_LEVELS),
                 names_to = "population", values_to = "phylo") %>%
    rename(gt = ground_truth) %>%
    drop_na(gt, phylo) %>%
    mutate(pop_label  = recode(population, !!!POP_LABELS),
           pop_factor = factor(pop_label, levels = unname(POP_LABELS)))

  if (nrow(wide) == 0) {
    stop("No paired ground-truth/phylo rows for regression.", call. = FALSE)
  }

  # x is what goes on the horizontal axis; y is the response.
  if (direction == "gt~phylo") {
    wide <- wide %>% mutate(x = phylo, y = gt)
    x_lab <- "Phylodynamic Estimate"
    y_lab <- "Ground Truth"
  } else {
    wide <- wide %>% mutate(x = gt, y = phylo)
    x_lab <- "Ground Truth"
    y_lab <- "Phylodynamic Estimate"
  }

  fits <- wide %>%
    group_by(population, pop_label, pop_factor) %>%
    nest() %>%
    mutate(model       = map(data, ~lm(y ~ x, data = .x)),
           glance_out  = map(model, broom::glance),
           tidy_out    = map(model, broom::tidy),
           correlation = map_dbl(data, ~cor(.x$x, .x$y)),
           n_points    = map_int(data, nrow)) %>%
    ungroup()

  coefs <- map_df(fits$tidy_out, ~tibble(
    intercept = .x$estimate[1],
    slope     = .x$estimate[2],
    slope_se  = .x$std.error[2],
    slope_p   = .x$p.value[2]
  ))

  results <- fits %>%
    unnest(glance_out) %>%
    select(population, pop_label, pop_factor, r.squared, adj.r.squared,
           correlation, n_points) %>%
    bind_cols(coefs) %>%
    mutate(direction = direction) %>%
    ungroup()

  # Fitted lines, drawn across the observed x range of each population.
  lines <- map_df(seq_len(nrow(fits)), ~{
    row <- fits[.x, ]
    d   <- row$data[[1]]
    xr  <- seq(min(d$x), max(d$x), length.out = 100)
    tibble(x = xr,
           y = predict(row$model[[1]], newdata = data.frame(x = xr)),
           population = row$population,
           pop_label  = row$pop_label,
           pop_factor = row$pop_factor)
  })

  annotations <- results %>%
    transmute(pop_factor,
              label = paste0("R² = ", round(r.squared, 3), "\n",
                             "slope = ", round(slope, 3)))

  list(points = wide, lines = lines, results = results,
       annotations = annotations, x_lab = x_lab, y_lab = y_lab,
       direction = direction)
}

#' Faceted regression panel across the five sampled populations.
build_regression_panels <- function(fit,
                                    populations = setdiff(unname(POP_LABELS),
                                                          "All Infections"),
                                    nrow = 1,
                                    title = NULL) {

  # `.env$` for the same reason as in build_regression_single(): pin these to
  # the argument, not to any same-named column.
  pts  <- fit$points      %>% filter(pop_label  %in% .env$populations)
  lns  <- fit$lines       %>% filter(pop_label  %in% .env$populations)
  anns <- fit$annotations %>% filter(pop_factor %in% .env$populations)

  if (nrow(pts) == 0) {
    stop("No points for the requested populations: ",
         paste(populations, collapse = ", "), call. = FALSE)
  }

  ggplot(pts, aes(x = x, y = y)) +
    geom_point(aes(color = pop_factor), alpha = 0.6, size = 2.5) +
    geom_line(data = lns, aes(x = x, y = y, color = pop_factor),
              linewidth = 1.2, alpha = 0.9, inherit.aes = FALSE) +
    # y = x reference. Any departure from this dashed line is bias.
    geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                color = "#D73027", linewidth = 0.8, alpha = 0.4) +
    geom_text(data = anns, aes(label = label), x = -Inf, y = Inf,
              hjust = -0.05, vjust = 1.2, size = 3.5,
              inherit.aes = FALSE, family = "monospace", color = "black") +
    scale_color_manual(values = POP_COLORS, name = "Base Population") +
    facet_wrap(~pop_factor, nrow = nrow) +
    theme_classic() +
    theme(
      strip.background = element_rect(fill = "grey90", color = "black",
                                      linewidth = 0.5),
      strip.text   = element_text(size = 9, face = "bold"),
      axis.title   = element_text(size = 12, face = "bold"),
      axis.text    = element_text(size = 9),
      legend.position = "none",
      plot.background = element_rect(fill = "white", color = NA),
      panel.spacing = unit(1, "lines")
    ) +
    labs(x = fit$x_lab, y = fit$y_lab, title = title)
}

# ----------------------------------------------------------------------------
# Manuscript-style assembly: individual plots, not facets
# ----------------------------------------------------------------------------
# The published Figure 5 panel B is NOT a facet_wrap. Each population is its
# own ggplot with a plain bold centred plot.title, and the panels are assembled
# with cowplot::plot_grid. Two visible consequences:
#
#   * no grey strip boxes — facet_wrap draws those, a plot title does not
#   * the short bottom row is CENTRED, using NULL spacers either side.
#     facet_wrap would left-align it.
#
# build_regression_panels() (facet version) is kept below for a quick look;
# this is the one that matches the manuscript.

#' One regression plot for a single population, titled rather than stripped.
.regression_one <- function(fit, population, point_size = 2.5,
                            title_size = 12, annot_size = 3.2) {

  pts  <- fit$points      %>% filter(pop_label  == .env$population)
  lns  <- fit$lines       %>% filter(pop_label  == .env$population)
  anns <- fit$annotations %>% filter(pop_factor == .env$population)

  if (nrow(pts) == 0) {
    stop("No points for population '", population, "'.", call. = FALSE)
  }

  col <- unname(POP_COLORS[population])
  if (is.na(col)) {
    stop("No colour defined for population '", population, "'.", call. = FALSE)
  }

  ggplot(pts, aes(x = x, y = y)) +
    geom_point(alpha = 0.6, size = point_size, color = col) +
    geom_line(data = lns, aes(x = x, y = y),
              linewidth = 1.1, alpha = 0.9, color = col, inherit.aes = FALSE) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                color = "#D73027", linewidth = 0.7, alpha = 0.4) +
    geom_text(data = anns, aes(label = label), x = -Inf, y = Inf,
              hjust = -0.05, vjust = 1.2, size = annot_size,
              inherit.aes = FALSE, family = "monospace", color = "black") +
    theme_classic() +
    theme(
      axis.title = element_text(size = 11, face = "bold"),
      axis.text  = element_text(size = 9),
      plot.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(size = title_size, face = "bold",
                                hjust = 0.5, color = "black")
    ) +
    labs(x = fit$x_lab, y = fit$y_lab, title = population)
}

#' Figure 5 panel B, assembled the way the manuscript does it.
#'
#' @param fit         Output of fit_regressions().
#' @param populations Populations to show, in display order.
#' @param layout      "grid" splits across two rows with the short row centred,
#'                    as the published figure does. "row" puts them all in one.
#' @param top_n       How many on the top row when layout = "grid". The default
#'                    splits as evenly as possible, which gives 3 + 2 for the
#'                    five sampled populations — the published arrangement.
build_regression_grid <- function(fit,
                                  populations = setdiff(unname(POP_LABELS),
                                                        "All Infections"),
                                  layout = c("grid", "row"),
                                  top_n = NULL,
                                  point_size = 2.5) {

  layout <- match.arg(layout)
  plots  <- lapply(populations, function(p)
    .regression_one(fit, p, point_size = point_size))

  n <- length(plots)

  if (layout == "row" || n <= 2) {
    return(plot_grid(plotlist = plots, nrow = 1, ncol = n))
  }

  if (is.null(top_n)) top_n <- ceiling(n / 2)
  if (top_n >= n || top_n < 1) {
    stop("top_n must be between 1 and ", n - 1, ".", call. = FALSE)
  }
  bottom_n <- n - top_n

  top_row <- plot_grid(plotlist = plots[seq_len(top_n)],
                       nrow = 1, ncol = top_n)

  # Spacers either side of the short row, each half the width of the shortfall,
  # so the bottom row centres under the top one. With 3 on top and 2 below this
  # is c(0.5, 1, 1, 0.5) — the published figure's own values.
  gap <- (top_n - bottom_n) / 2

  bottom_row <- if (gap > 0) {
    plot_grid(plotlist = c(list(NULL), plots[(top_n + 1):n], list(NULL)),
              nrow = 1, ncol = bottom_n + 2,
              rel_widths = c(gap, rep(1, bottom_n), gap))
  } else {
    plot_grid(plotlist = plots[(top_n + 1):n], nrow = 1, ncol = bottom_n)
  }

  plot_grid(top_row, bottom_row, nrow = 2, ncol = 1, rel_heights = c(1, 1))
}

#' Single-population regression plot (the "All Infections" panel of Figure 5).
build_regression_single <- function(fit,
                                    population = "All Infections",
                                    limits = NULL,
                                    title = NULL) {

  # `.env$` is REQUIRED here: `population` is also a column name in fit$points,
  # and dplyr's data masking resolves a bare name to the column, which would
  # silently compare pop_label against the population column instead of against
  # this argument. Every filter below is pinned to the argument.
  pts  <- fit$points      %>% filter(pop_label  == .env$population)
  lns  <- fit$lines       %>% filter(pop_label  == .env$population)
  anns <- fit$annotations %>% filter(pop_factor == .env$population)

  if (nrow(pts) == 0) {
    stop("No points for population '", population, "'.", call. = FALSE)
  }

  # Axis limits. The published script read these from the Figure 3 table so
  # the panels would align. That file is optional here: when `limits` is NULL
  # the limits come from the data, with 5% padding, so Figure 5 can be built
  # before Figure 3 exists.
  if (is.null(limits)) {
    lo <- min(pts$x, pts$y, na.rm = TRUE)
    hi <- max(pts$x, pts$y, na.rm = TRUE)
    pad <- 0.05 * (hi - lo)
    limits <- list(x = c(lo - pad, hi + pad), y = c(lo - pad, hi + pad))
  }

  # Final guard, wherever the limits came from. ggplot drops out-of-range points
  # with a warning that is easy to miss in a long run; this refuses instead.
  clipped <- sum(pts$x < limits$x[1] | pts$x > limits$x[2] |
                 pts$y < limits$y[1] | pts$y > limits$y[2], na.rm = TRUE)
  if (clipped > 0) {
    stop("Supplied limits would clip ", clipped, " of ", nrow(pts),
         " points for '", population, "'. Widen the limits — the fitted line ",
         "is computed from every point, so a clipped scatter misrepresents it.",
         call. = FALSE)
  }

  ggplot(pts, aes(x = x, y = y)) +
    geom_point(aes(color = pop_factor), alpha = 0.6, size = 2.5) +
    geom_line(data = lns, aes(x = x, y = y, color = pop_factor),
              linewidth = 1.2, alpha = 0.9, inherit.aes = FALSE) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed",
                color = "#D73027", linewidth = 0.8, alpha = 0.4) +
    geom_text(data = anns, aes(label = label), x = -Inf, y = Inf,
              hjust = -0.05, vjust = 1.2, size = 4.2,
              inherit.aes = FALSE, family = "monospace", color = "black") +
    scale_color_manual(values = POP_COLORS, guide = "none") +
    scale_x_continuous(limits = limits$x) +
    scale_y_continuous(limits = limits$y) +
    theme_classic() +
    theme(
      # MK, 2026-12-20: 1.2x the published sizes (12 / 10), matching the
      # Figure 3 metric panel so the two halves of the assembly agree. The
      # R-squared / slope annotation above went 3.5 -> 4.2 by the same factor.
      axis.title = element_text(size = 14, face = "bold"),
      axis.text  = element_text(size = 12),
      plot.background = element_rect(fill = "white", color = NA),
      # The last x tick label sits flush against the canvas edge when this
      # panel is saved on its own (fig5_allinfections_*, 5.5 x 5): measured
      # 4 px of clearance at the published font sizes and 0 px after the 1.2x
      # scale-up. A right margin keeps the label whole. Inside the Figure 3
      # assembly this is harmless — align_plots absorbs it.
      plot.margin = margin(t = 5.5, r = 14, b = 5.5, l = 5.5, unit = "pt"),
      legend.position = "none"
    ) +
    labs(x = fit$x_lab, y = fit$y_lab, title = title)
}

# ============================================================================
# DIFFERENCE TABLES — the Supp Table 2 analogue
# ============================================================================

build_difference_tables <- function(data, group_col) {

  diffs <- data %>%
    select(sim_id, all_of(group_col), method, product) %>%
    pivot_wider(names_from = method, values_from = product) %>%
    pivot_longer(cols = all_of(POP_LEVELS),
                 names_to = "phylo_method", values_to = "phylo_value") %>%
    mutate(difference     = phylo_value - ground_truth,
           rel_diff_to_gt = difference / ground_truth,
           rel_diff_to_est= difference / phylo_value,
           method_label   = recode(phylo_method, !!!POP_LABELS))

  summary <- diffs %>%
    group_by(across(all_of(group_col)), method_label) %>%
    summarize(across(c(difference, rel_diff_to_gt, rel_diff_to_est),
                     list(median = ~median(.x, na.rm = TRUE),
                          q25    = ~quantile(.x, 0.25, na.rm = TRUE),
                          q75    = ~quantile(.x, 0.75, na.rm = TRUE))),
              n_sims = n_distinct(sim_id),
              .groups = "drop")

  list(raw = diffs, summary = summary)
}

# ----------------------------------------------------------------------------
# All-sequences differences, across all THREE measures rather than the product
# alone. Counterpart of the Figure 3 script's tables 2 and 3.
# ----------------------------------------------------------------------------

build_allseq_difference_tables <- function(data, group_col,
                                           phylo_method = "full_sequences") {

  measure_labels <- c("MSM.MSMW" = "MSMW with MSM",
                      "MSMW.MSW" = "MSMW with MSW",
                      "product"  = "Product")

  raw <- data %>%
    filter(method %in% c("ground_truth", .env$phylo_method)) %>%
    select(sim_id, all_of(group_col), method,
           all_of(MEASURE_PANELS)) %>%
    pivot_longer(cols = all_of(MEASURE_PANELS),
                 names_to = "measure", values_to = "value") %>%
    pivot_wider(names_from = method, values_from = value) %>%
    rename(phylo_value = all_of(phylo_method)) %>%
    mutate(difference      = phylo_value - ground_truth,
           rel_diff_to_gt  = difference / ground_truth,
           rel_diff_to_est = difference / phylo_value,
           measure_label   = recode(measure, !!!measure_labels))

  summary <- raw %>%
    group_by(across(all_of(group_col)), measure_label) %>%
    summarize(across(c(difference, rel_diff_to_gt, rel_diff_to_est),
                     list(median = ~median(.x, na.rm = TRUE),
                          q25    = ~quantile(.x, 0.25, na.rm = TRUE),
                          q75    = ~quantile(.x, 0.75, na.rm = TRUE))),
              n_sims = n_distinct(sim_id),
              .groups = "drop")

  list(raw = raw, summary = summary)
}

message("figure_plot_helpers.R loaded")
