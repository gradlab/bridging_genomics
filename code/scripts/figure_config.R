# ============================================================================
# figure_config.R — the analysis-config contract, shared by both drivers
# ============================================================================
# Sourced by run_figures.R (one analysis) and run_figures_shared.R (several
# analyses on common axes). It lives in its own file for one reason: the whole
# point of the 2026-11-19 generalisation was that three copies of one body had
# drifted apart, and a second driver with its own copy of the config loader
# would recreate that in a day.
#
# CONTRACT. A config file assigns a list named CONFIG. Required fields:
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
#   output_base     default "figure_output". Parent of <tag>/figures and
#                   <tag>/tables — the self-contained layout, for a run outside
#                   the repository.
#   fig_dir         figures go here instead, verbatim; no <tag> is appended
#   tab_dir         tables go here instead, verbatim
#   info_dir        the run manifest goes here instead, verbatim
#                   Set all three to put figures and tables in separate trees,
#                   which is what the repository's figures/ + output/tables/
#                   layout needs. See configs/main_rho.R.
#   fixed_params    named numeric, recorded in the manifest, never computed with
#   fig3_title      default below
#   fig4_title      default below
#
# Anything else is an error, so a typo in a field name fails loudly instead of
# silently taking a default.
# ============================================================================

# Defined explicitly rather than relying on rlang's export or base R >= 4.4,
# so this does not depend on which of those a given machine has.
`%||%` <- function(x, y) if (is.null(x)) y else x

.script_dir <- function() {
  hit <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (!length(hit)) return(NA_character_)
  p <- sub("^--file=", "", hit[1])
  # R encodes spaces in the --file= argument as "~+~", so a path containing a
  # directory like "Application Support" comes back as "Application~+~Support"
  # and will not be found. Decode before using it. (Found by MK 2026-11-19.)
  p <- gsub("~+~", " ", p, fixed = TRUE)
  dirname(normalizePath(p, mustWork = FALSE))
}

#' The repository root, as an absolute path.
#'
#' Scripts here run from their own directory, code/scripts/, so the root is two
#' levels up. Taken from the running script where R reports it, and from the
#' working directory otherwise.
.repo_root <- function() {
  s <- .script_dir()
  base <- if (is.na(s)) getwd() else s
  normalizePath(file.path(base, "..", ".."), mustWork = FALSE)
}

#' A path as a manifest should record it: relative to the repository root.
#'
#' Manifests are committed and public. An absolute path would publish the home
#' directory of whoever ran the script while telling a reader nothing they can
#' use, since it names a location that exists only on that machine. A
#' repo-relative path means the same thing in every clone. A path outside the
#' repo is named but deliberately not located.
.repo_rel <- function(p) {
  if (length(p) != 1L || is.na(p) || !nzchar(p)) return(as.character(p))
  abs  <- normalizePath(p, mustWork = FALSE)
  root <- .repo_root()
  if (identical(abs, root)) return(".")
  prefix <- paste0(root, .Platform$file.sep)
  if (startsWith(abs, prefix)) substring(abs, nchar(prefix) + 1L)
  else paste0("<outside repo>/", basename(abs))
}

#' Find a file in the working directory, else beside the running script.
.find_beside_script <- function(name) {
  candidates <- c(name,
                  { s <- .script_dir()
                    if (!is.na(s)) file.path(s, name) })
  hit <- candidates[file.exists(candidates)]
  if (!length(hit)) {
    stop("Cannot find ", name, ".\n",
         "  working directory : ", getwd(), "\n",
         "  looked in         : ",
         paste(unique(candidates), collapse = "\n                      "),
         call. = FALSE)
  }
  hit[1]
}

.sha256 <- function(path) {
  if (!file.exists(path)) return("MISSING")
  if (requireNamespace("digest", quietly = TRUE)) {
    return(digest::digest(path, algo = "sha256", file = TRUE))
  }
  for (cmd in c("sha256sum", "shasum -a 256")) {
    parts <- strsplit(cmd, " ")[[1]]
    out <- suppressWarnings(
      tryCatch(system2(parts[1], c(parts[-1], shQuote(path)),
                       stdout = TRUE, stderr = FALSE),
               error = function(e) character()))
    if (length(out) && nzchar(out[1])) return(sub(" .*$", "", out[1]))
  }
  "UNAVAILABLE (install the digest package for hashing)"
}

CONFIG_REQUIRED <- c("tag", "input_dir", "phylo_csv", "gt_csv", "group_col",
                     "group_label", "parse_label", "x_lab", "expected_levels")
CONFIG_OPTIONAL <- c("output_base", "fig_dir", "tab_dir", "info_dir",
                     "fixed_params", "fig3_title", "fig4_title")

load_config <- function(path) {

  if (!file.exists(path)) {
    stop("Config file not found: ", path, "\n",
         "  working directory: ", getwd(), call. = FALSE)
  }

  env <- new.env(parent = globalenv())
  source(path, local = env)

  if (!exists("CONFIG", envir = env, inherits = FALSE)) {
    stop("Config file ", path, " does not define CONFIG.\n",
         "  It must assign a list named CONFIG. See the CONTRACT in ",
         "figure_config.R.", call. = FALSE)
  }
  cfg <- get("CONFIG", envir = env)
  if (!is.list(cfg)) stop("CONFIG in ", path, " must be a list.", call. = FALSE)

  missing <- setdiff(CONFIG_REQUIRED, names(cfg))
  if (length(missing)) {
    stop("Config ", path, " is missing required field(s):\n  ",
         paste(missing, collapse = "\n  "),
         "\n  See the CONTRACT block in figure_config.R.", call. = FALSE)
  }

  unknown <- setdiff(names(cfg), c(CONFIG_REQUIRED, CONFIG_OPTIONAL))
  if (length(unknown)) {
    stop("Config ", path, " has unrecognised field(s):\n  ",
         paste(unknown, collapse = "\n  "),
         "\n  A misspelled field would otherwise be ignored and its default used.",
         call. = FALSE)
  }

  chr1 <- function(nm) {
    v <- cfg[[nm]]
    if (!is.character(v) || length(v) != 1 || !nzchar(v)) {
      stop("CONFIG$", nm, " must be a single non-empty string.", call. = FALSE)
    }
  }
  for (nm in c("tag", "input_dir", "phylo_csv", "gt_csv", "group_col",
               "group_label")) chr1(nm)

  if (!is.logical(cfg$parse_label) || length(cfg$parse_label) != 1 ||
      is.na(cfg$parse_label)) {
    stop("CONFIG$parse_label must be TRUE or FALSE.", call. = FALSE)
  }

  # x_lab may be plotmath: main_rho uses bquote(rho ~ ...).
  if (!(is.character(cfg$x_lab) && length(cfg$x_lab) == 1) &&
      !is.call(cfg$x_lab) && !is.name(cfg$x_lab) && !is.expression(cfg$x_lab)) {
    stop("CONFIG$x_lab must be a single string or a plotmath expression ",
         "such as bquote(rho ~ \" ...\").", call. = FALSE)
  }

  if (!is.numeric(cfg$expected_levels) || !length(cfg$expected_levels)) {
    stop("CONFIG$expected_levels must be a non-empty numeric vector.\n",
         "  This is REQUIRED: it is what stops MASTER files from another sweep ",
         "being plotted under this tag.", call. = FALSE)
  }
  if (anyDuplicated(cfg$expected_levels)) {
    stop("CONFIG$expected_levels contains duplicates: ",
         paste(cfg$expected_levels, collapse = ", "), call. = FALSE)
  }

  if (!is.null(cfg$fixed_params)) {
    if (!is.numeric(cfg$fixed_params) || is.null(names(cfg$fixed_params)) ||
        any(!nzchar(names(cfg$fixed_params)))) {
      stop("CONFIG$fixed_params must be a NAMED numeric vector, e.g. ",
           "c(p_MSMW_W = 0.5, MSMW_prop_hi = 0.15).", call. = FALSE)
    }
  }

  cfg$output_base <- cfg$output_base %||% "figure_output"
  cfg$fig3_title  <- cfg$fig3_title  %||%
    "Ground Truth vs Phylodynamic Estimates: All Sequences"
  cfg$fig4_title  <- cfg$fig4_title  %||%
    "Complete Populations: Ground Truth vs Phylodynamic Estimates"

  cfg$.config_path <- path
  cfg
}

#' Resolve and check one analysis's two MASTER files.
resolve_inputs <- function(cfg) {
  req <- function(name) {
    p <- file.path(cfg$input_dir, name)
    if (!file.exists(p)) {
      stop("Input file not found: ", p, "\n",
           "  working directory : ", getwd(), "\n",
           "  Fix: set input_dir in ", cfg$.config_path, " to the directory ",
           "holding the MASTER CSVs, or cd there before running.", call. = FALSE)
    }
    p
  }
  list(phylo = req(cfg$phylo_csv), gt = req(cfg$gt_csv))
}

#' Load one analysis's data and check its grouping levels both ways.
#'
#' check_levels() in figure_plot_helpers.R uses a one-directional setdiff, so it
#' catches values that should not be there but not expected levels that are
#' ABSENT — which is how a truncated or part-copied MASTER file presents. This
#' checks both directions.
load_analysis <- function(cfg) {
  paths <- resolve_inputs(cfg)
  data  <- load_bridging_data(paths$phylo, paths$gt, cfg$group_col)

  found <- sort(unique(data[[cfg$group_col]]))
  want  <- sort(cfg$expected_levels)
  if (!isTRUE(all.equal(found, want))) {
    stop("Grouping levels in the MASTER files do not match expected_levels.\n",
         "  found    : ", paste(found, collapse = ", "), "\n",
         "  expected : ", paste(want,  collapse = ", "), "\n",
         "  config   : ", cfg$.config_path, "\n",
         "  These may be from a different sweep.", call. = FALSE)
  }
  list(cfg = cfg, data = data, paths = paths, levels = found)
}
