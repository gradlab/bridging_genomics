#!/usr/bin/env Rscript
# ============================================================================
# run_figures_shared.R — several analyses, drawn separately, on COMMON axes
# ============================================================================
#
#   Rscript run_figures_shared.R configs/meta_sensitivities.R
#
# Each analysis still gets its own figures. The only thing shared is the y
# scale, so the panels can be laid side by side and read against each other.
# This does NOT pool or combine the data.
#
# SCOPE: Figure 3 panel A (the bridging metric) and Figure 4. Figure 5 is
# deliberately excluded — its axes are square so that the y = x reference line
# sits at 45 degrees, and forcing a shared range would break that.
#
# TWO PASSES
#   1. measure  — load every analysis, build each figure's plot data, and take
#                 the union of the drawn q25..q75 envelopes.
#   2. draw     — rebuild each analysis with those limits.
#
# HOW THE LIMITS ARE APPLIED, and why it matters
#   Not scale_y_continuous(limits=), which DELETES data outside the range with
#   only a warning — it silently dropped 2 of 30 scatter points in the prop_hi
#   data once already (see allseq_axis_limits in figure_plot_helpers.R).
#   Not coord_cartesian(), which is safe but applies ONE window to every facet,
#   wrong for Figure 3 because it uses scales = "free_y".
#   Instead geom_blank(), which adds invisible points at the requested extremes
#   so a scale can only ever WIDEN to include them. It cannot hide a real
#   point. The builders assert containment on top of that.
#
# META CONTRACT. The meta config assigns a list named META:
#   configs      character vector of analysis config paths (2 or more)
#   fig_base     where shared-axis FIGURES go; each analysis gets
#                <fig_base>/<tag>/. MUST differ from the per-analysis fig_dir.
#   tab_base     where shared-axis TABLES and the run manifest go; each
#                analysis gets <tab_base>/<tag>/.
#   output_base  legacy single root, used only when fig_base/tab_base are
#                absent; then the layout is <output_base>/<tag>/{figures,tables}.
#                Give either output_base, or both fig_base and tab_base.
#   pad_frac     optional, default 0.05 — padding as a fraction of the span
#   clamp_zero   optional, default TRUE — do not let the lower bound fall
#                below 0 when the data are non-negative
#
# Whichever form is used, the destinations MUST differ from the per-analysis
# ones or the shared-axis figures would overwrite the independent-axis ones.
# The driver resolves both and refuses if they collide.
# ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(broom)
  library(cowplot)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript run_figures_shared.R <meta_config.R>\n",
       "  e.g. Rscript run_figures_shared.R configs/meta_sensitivities.R\n",
       "  Received ", length(args), " argument(s).", call. = FALSE)
}
META_PATH <- args[1]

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
         call. = FALSE)
  }
  hit[1]
})
source(CONFIG_LIB)
HELPERS_PATH <- .find_beside_script("figure_plot_helpers.R")
source(HELPERS_PATH)

DRIVER_PATH <- { s <- .script_dir()
                 if (is.na(s)) NA_character_
                 else file.path(s, "run_figures_shared.R") }

# ----------------------------------------------------------------------------
# Meta config
# ----------------------------------------------------------------------------
load_meta <- function(path) {
  if (!file.exists(path)) {
    stop("Meta config not found: ", path, call. = FALSE)
  }
  env <- new.env(parent = globalenv())
  source(path, local = env)
  if (!exists("META", envir = env, inherits = FALSE)) {
    stop("Meta config ", path, " does not define META. See the META CONTRACT ",
         "in run_figures_shared.R.", call. = FALSE)
  }
  m <- get("META", envir = env)

  known <- c("tag", "configs", "output_base", "fig_base", "tab_base",
             "info_dir", "pad_frac", "clamp_zero")
  unknown <- setdiff(names(m), known)
  if (length(unknown)) {
    stop("Meta config has unrecognised field(s): ",
         paste(unknown, collapse = ", "), call. = FALSE)
  }
  if (!is.character(m$configs) || length(m$configs) < 2) {
    stop("META$configs must name at least TWO analysis configs. ",
         "Shared axes across one analysis is just the normal run.",
         call. = FALSE)
  }
  if (anyDuplicated(m$configs)) {
    stop("META$configs lists the same config twice.", call. = FALSE)
  }

  # Resolve each listed config RELATIVE TO THE META FILE as well as to the
  # working directory. A meta config lists its siblings, so it must work
  # wherever you run from -- this only ever worked before because I happened to
  # run from the directory containing configs/. Found 2026-11-20 by mirroring
  # MK's actual folder layout, where the code sits two levels below the root
  # she runs from.
  meta_dir <- dirname(normalizePath(path, mustWork = FALSE))
  m$configs <- vapply(m$configs, function(p) {
    cands <- unique(c(p, file.path(meta_dir, p), file.path(meta_dir, basename(p))))
    hit <- cands[file.exists(cands)]
    if (!length(hit)) {
      stop("Config listed in ", path, " not found: ", p, "\n",
           "  working directory : ", getwd(), "\n",
           "  looked for        : ",
           paste(unique(cands), collapse = "\n                      "),
           call. = FALSE)
    }
    hit[1]
  }, character(1), USE.NAMES = FALSE)
  .str1 <- function(x) is.character(x) && length(x) == 1 && nzchar(x)

  # The tag names this meta run, and names its manifest. Required, because all
  # manifests now land in one directory: before this key the file was always
  # called SHARED_AXES_RUN_INFO.txt and two meta runs were kept apart only by
  # writing into different directories. Pointing both at one provenance folder
  # would have let the second silently overwrite the first, leaving a manifest
  # that describes a run it did not come from.
  if (!.str1(m$tag)) {
    stop("META$tag is required: a single non-empty string naming this ",
         "shared-axes run. It names the manifest, so two meta configs must ",
         "not share one.", call. = FALSE)
  }
  if (grepl("[^A-Za-z0-9._-]", m$tag)) {
    stop("META$tag must contain only letters, digits, dot, underscore or ",
         "hyphen. Got: '", m$tag, "'", call. = FALSE)
  }

  # Either the split form (fig_base + tab_base) or the legacy single root.
  has_split <- !is.null(m$fig_base) || !is.null(m$tab_base)
  if (has_split) {
    if (!.str1(m$fig_base) || !.str1(m$tab_base)) {
      stop("META gives one of fig_base/tab_base but not both. Figures and ",
           "tables each need a destination; give both as single non-empty ",
           "strings, or give output_base alone for the legacy layout.",
           call. = FALSE)
    }
    if (!is.null(m$output_base)) {
      stop("META gives output_base as well as fig_base/tab_base. Those are ",
           "two different layouts and only one can be in force; drop ",
           "output_base.", call. = FALSE)
    }
  } else if (!.str1(m$output_base)) {
    stop("META must give either output_base, or both fig_base and tab_base.",
         call. = FALSE)
  }
  m$pad_frac   <- m$pad_frac   %||% 0.05
  m$clamp_zero <- m$clamp_zero %||% TRUE
  if (!is.numeric(m$pad_frac) || length(m$pad_frac) != 1 ||
      m$pad_frac < 0 || m$pad_frac > 1) {
    stop("META$pad_frac must be a single number between 0 and 1.",
         call. = FALSE)
  }
  m
}

meta <- load_meta(META_PATH)

# Where this meta run writes, for one analysis. One definition, used by the
# collision guard, by init_outputs and by the closing messages, so the three
# can never disagree about where the files went.
.meta_fig_dir <- function(meta, tag) {
  if (is.null(meta$fig_base)) file.path(meta$output_base, tag, "figures")
  else                        file.path(meta$fig_base, tag)
}
.meta_tab_dir <- function(meta, tag) {
  if (is.null(meta$tab_base)) file.path(meta$output_base, tag, "tables")
  else                        file.path(meta$tab_base, tag)
}
# Where the manifest goes. A run writes to two trees, figures/ and
# output/tables/, so a manifest kept in either one is filed under half of what
# it describes. META$info_dir sends it to the repo's provenance/ directory
# instead; without that key the old behaviour stands, so a config written
# before this change still works.
.meta_info_dir <- function(meta) {
  if (!is.null(meta$info_dir)) return(meta$info_dir)
  if (is.null(meta$tab_base)) meta$output_base else meta$tab_base
}

#' lo..hi padded by pad_frac of the span, with the lower bound optionally
#' prevented from going below zero.
#'
#' MK's rule, 2026-11-19: "clamp at 0 — part of the good thing about IQR is
#' that it can't be negative." So the clamp is a FLOOR at zero, not a forced
#' zero origin: an analysis whose envelope sits well above zero keeps a tight
#' axis rather than being stretched down to the origin.
pad_range <- function(lo, hi, pad_frac, clamp_zero) {
  span <- hi - lo
  if (!is.finite(span) || span <= 0) span <- abs(hi) * 0.1 + 1e-12
  pad <- pad_frac * span
  out_lo <- lo - pad
  if (clamp_zero && lo >= 0) out_lo <- max(0, out_lo)
  c(out_lo, hi + pad)
}

# ============================================================================
# PASS 1 — measure
# ============================================================================

message("\n", strrep("=", 76))
message("PASS 1 of 2 — measuring ", length(meta$configs), " analyses")
message(strrep("=", 76))

analyses <- list()
for (p in meta$configs) {
  message("\n  loading ", p)
  cfg <- load_config(p)

  # Compare against the directories the analysis ACTUALLY writes, not against
  # output_base alone. A config that sets fig_dir/tab_dir leaves output_base at
  # its default, so comparing output_base would let a real collision through.
  .norm <- function(p) normalizePath(p, mustWork = FALSE)
  meta_fig <- .norm(.meta_fig_dir(meta, cfg$tag))
  meta_tab <- .norm(.meta_tab_dir(meta, cfg$tag))
  cfg_fig <- .norm(if (is.null(cfg$fig_dir))
                     file.path(cfg$output_base, cfg$tag, "figures") else cfg$fig_dir)
  cfg_tab <- .norm(if (is.null(cfg$tab_dir))
                     file.path(cfg$output_base, cfg$tag, "tables") else cfg$tab_dir)

  if (identical(meta_fig, cfg_fig) || identical(meta_tab, cfg_tab)) {
    stop("The shared-axis run would write where ", cfg$tag,
         " already writes:\n",
         "    shared figures : ", meta_fig, "\n",
         "    ", cfg$tag, " figures : ", cfg_fig, "\n",
         "    shared tables  : ", meta_tab, "\n",
         "    ", cfg$tag, " tables  : ", cfg_tab, "\n",
         "  Shared-axis figures would overwrite the independent-axis ones. ",
         "Give the meta run its own directory.", call. = FALSE)
  }

  a <- load_analysis(cfg)

  a$fig3 <- build_allseq_comparison(a$data, group_col = cfg$group_col,
                                    x_lab = cfg$x_lab, title = NULL)
  a$fig4 <- build_population_comparison(a$data, group_col = cfg$group_col,
                                        group_label = cfg$group_label,
                                        parse_label = cfg$parse_label,
                                        title = NULL)
  analyses[[cfg$tag]] <- a
  message("    ", cfg$tag, ": levels ", paste(a$levels, collapse = ", "))
}

# Figure 3: one range PER MEASURE, because the figure uses scales = "free_y".
# Collapsing the three measures onto a single range would squash two of them.
fig3_all <- bind_rows(lapply(analyses, function(a)
  a$fig3$data %>% mutate(.tag = a$cfg$tag)))

fig3_limits <- fig3_all %>%
  group_by(name) %>%
  summarize(lo = min(q25, na.rm = TRUE),
            hi = max(q75, na.rm = TRUE), .groups = "drop")

fig3_lims <- setNames(
  lapply(seq_len(nrow(fig3_limits)), function(i)
    pad_range(fig3_limits$lo[i], fig3_limits$hi[i],
              meta$pad_frac, meta$clamp_zero)),
  as.character(fig3_limits$name))

# Figure 4 uses fixed scales across its facets, so a single range covers it.
fig4_all <- bind_rows(lapply(analyses, function(a) a$fig4$data))
fig4_lims <- pad_range(min(fig4_all$q25, na.rm = TRUE),
                       max(fig4_all$q75, na.rm = TRUE),
                       meta$pad_frac, meta$clamp_zero)

message("\n  shared limits (pad ", meta$pad_frac * 100, "%, clamp at zero: ",
        meta$clamp_zero, ")")
for (nm in names(fig3_lims)) {
  message(sprintf("    fig3  %-18s [%.4g, %.4g]", nm,
                  fig3_lims[[nm]][1], fig3_lims[[nm]][2]))
}
message(sprintf("    fig4  %-18s [%.4g, %.4g]", "(all facets)",
                fig4_lims[1], fig4_lims[2]))

# ============================================================================
# PASS 2 — draw
# ============================================================================

message("\n", strrep("=", 76))
message("PASS 2 of 2 — drawing on shared axes")
message(strrep("=", 76))

written <- character()

for (tag in names(analyses)) {
  a   <- analyses[[tag]]
  cfg <- a$cfg
  message("\n  ", tag)

  out <- init_outputs(tag,
                      base     = meta$output_base,
                      fig_dir  = .meta_fig_dir(meta, tag),
                      tab_dir  = .meta_tab_dir(meta, tag),
                      info_dir = .meta_tab_dir(meta, tag))

  # Figure 3 panel A: the bridging metric alone, which is what the manuscript's
  # Figure 3A shows.
  fig3a <- build_allseq_comparison(
    a$data, group_col = cfg$group_col, x_lab = cfg$x_lab,
    measures = "product", title = NULL,
    y_limits = fig3_lims["Bridging Metric"])
  out$save_plot(fig3a$plot, "fig3A_bridging_metric_sharedaxes",
                width = 6, height = 5)
  out$save_table(fig3a$data, "fig3A_bridging_metric_sharedaxes_plot_data")

  # The full three-panel strip, each panel on its own shared scale.
  fig3 <- build_allseq_comparison(
    a$data, group_col = cfg$group_col, x_lab = cfg$x_lab,
    title = NULL, y_limits = fig3_lims)
  out$save_plot(fig3$plot, "fig3_allseq_3panel_sharedaxes",
                width = 9, height = 5)

  fig4 <- build_population_comparison(
    a$data, group_col = cfg$group_col, group_label = cfg$group_label,
    parse_label = cfg$parse_label, title = NULL, y_limits = fig4_lims)
  out$save_plot(fig4$plot, "fig4_complete_pops_sharedaxes",
                width = 11, height = 6)
  out$save_table(fig4$data, "fig4_complete_pops_sharedaxes_plot_data")

  written <- c(written,
               list.files(out$fig, full.names = TRUE),
               list.files(out$tab, full.names = TRUE))
}

# ============================================================================
# PROVENANCE
# ============================================================================

manifest_path <- file.path(.meta_info_dir(meta),
                           paste0(meta$tag, "__RUN_INFO.txt"))
dir.create(dirname(manifest_path), recursive = TRUE, showWarnings = FALSE)

pkg_line <- function(p) paste0("  ", p, " ",
                               tryCatch(as.character(packageVersion(p)),
                                        error = function(e) "NOT INSTALLED"))

writeLines(c(
  "============================================================",
  "SHARED-AXES FIGURE RUN — PROVENANCE",
  "============================================================",
  paste0("meta tag     : ", meta$tag),
  paste0("written      : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  # Every path below is written relative to the repository root by .repo_rel().
  # This file is committed, so an absolute path here would publish the home
  # directory of whoever ran it. See .repo_rel() in figure_config.R.
  paste0("working dir  : ", .repo_rel(getwd())),
  "",
  "CODE",
  paste0("  driver   : ", if (is.na(DRIVER_PATH)) "unknown (source()d)"
                          else .repo_rel(DRIVER_PATH)),
  paste0("    sha256 : ", if (is.na(DRIVER_PATH)) "UNAVAILABLE"
                          else .sha256(DRIVER_PATH)),
  paste0("  config lib: ", .repo_rel(CONFIG_LIB)),
  paste0("    sha256 : ", .sha256(CONFIG_LIB)),
  paste0("  helpers  : ", .repo_rel(HELPERS_PATH)),
  paste0("    sha256 : ", .sha256(HELPERS_PATH)),
  paste0("  meta cfg : ", .repo_rel(META_PATH)),
  paste0("    sha256 : ", .sha256(META_PATH)),
  "",
  "ANALYSES",
  unlist(lapply(names(analyses), function(tag) {
    a <- analyses[[tag]]
    c(paste0("  ", tag),
      paste0("    config : ", .repo_rel(a$cfg$.config_path)),
      paste0("      sha256 : ", .sha256(a$cfg$.config_path)),
      paste0("    phylo  : ", .repo_rel(a$paths$phylo)),
      paste0("      sha256 : ", .sha256(a$paths$phylo)),
      paste0("    gt     : ", .repo_rel(a$paths$gt)),
      paste0("      sha256 : ", .sha256(a$paths$gt)),
      paste0("    levels : ", paste(a$levels, collapse = ", ")),
      paste0("    rows   : ", nrow(a$data)))
  })),
  "",
  "SHARED LIMITS",
  paste0("  pad_frac   : ", meta$pad_frac),
  paste0("  clamp_zero : ", meta$clamp_zero),
  "  applied with geom_blank(), which can only WIDEN a scale -- never",
  "  scale_y_continuous(limits=), which deletes data outside the range.",
  unlist(lapply(names(fig3_lims), function(nm)
    sprintf("  fig3  %-18s [%.6g, %.6g]", nm,
            fig3_lims[[nm]][1], fig3_lims[[nm]][2]))),
  sprintf("  fig4  %-18s [%.6g, %.6g]", "(all facets)",
          fig4_lims[1], fig4_lims[2]),
  "",
  paste0("OUTPUTS (", length(written), " files)"),
  # The whole repo-relative path, not a trimmed tail. Under split
  # fig_base/tab_base a figure and a table share their last two components, so
  # a tail cannot say which tree a file landed in.
  vapply(sort(written), function(f)
    paste0("  ", .sha256(f), "  ", .repo_rel(f)),
    character(1), USE.NAMES = FALSE),
  "============================================================"
), manifest_path)

message("\n", strrep("=", 76))
message("SHARED-AXES FIGURES COMPLETE — ", length(analyses), " analyses")
message(strrep("=", 76))
message("Figures  : ", .repo_rel(
  if (is.null(meta$fig_base)) meta$output_base else meta$fig_base))
message("Tables   : ", .repo_rel(
  if (is.null(meta$tab_base)) meta$output_base else meta$tab_base))
message("Manifest : ", .repo_rel(manifest_path))
message(strrep("=", 76))
