# ============================================================================
# run_manifest.R — a provenance record for scripts that are not figure drivers
# ============================================================================
#
# run_figures.R and run_figures_shared.R write their own manifests, because
# they know their config contract and can report it. The analysis scripts have
# no config: they read a MASTER file, compute, and write tables. They still
# need to say what they read, what they wrote and what ran, so this gives them
# one function to call.
#
#   source("run_manifest.R")
#   RUN_STARTED <- Sys.time()
#   ... the analysis ...
#   write_run_manifest(
#     tag     = "rho_kw_tests",
#     script  = "11_19_rho_kw_tests.R",
#     inputs  = c(PHYLO_CSV, GT_CSV),
#     outputs = files_written_since(TABLES_DIR, RUN_STARTED)
#   )
#
# The manifest lands in provenance/<tag>__RUN_INFO.txt, beside the ones the
# figure drivers write, in the same format.
#
# Path and hashing helpers come from figure_config.R rather than being defined
# again here. That file is only definitions — no library() call, no file read,
# every stop() inside a function — so sourcing it from an analysis script costs
# nothing and has no side effect. One definition of "repo-relative" for the
# whole repository is the point: a second copy is how the two drift apart.
# ============================================================================

local({
  # Written without %||% and without .script_dir(): both are defined in
  # figure_config.R, which is what this block is trying to find.
  hits <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  beside <- if (length(hits)) {
    # R encodes a space in --file= as "~+~", so a path under a directory like
    # "Application Support" comes back unusable unless it is decoded first.
    p <- gsub("~+~", " ", sub("^--file=", "", hits[1]), fixed = TRUE)
    file.path(dirname(normalizePath(p, mustWork = FALSE)), "figure_config.R")
  } else {
    NULL
  }
  candidates <- c("figure_config.R", beside)
  hit <- candidates[file.exists(candidates)]
  if (!length(hit)) {
    stop("run_manifest.R needs figure_config.R, which supplies its path and ",
         "hashing helpers.\n",
         "  working directory : ", getwd(), "\n",
         "  looked in         : ",
         paste(unique(candidates), collapse = "\n                      "),
         call. = FALSE)
  }
  source(hit[1], local = FALSE)
})


#' Files in `dir` whose mtime is at or after `since`.
#'
#' Listing the directory outright would claim every file sitting in it,
#' including leftovers from an earlier script. A run should only report what it
#' actually wrote, so the modification time is the filter.
files_written_since <- function(dir, since) {
  if (!dir.exists(dir)) return(character())
  f <- list.files(dir, full.names = TRUE)
  if (!length(f)) return(character())
  sort(f[file.info(f)$mtime >= since])
}


#' Attached packages and their versions, as actually loaded.
#'
#' Read from the session rather than hard-coded, so the manifest cannot claim a
#' package the run did not use, or miss one it did.
.manifest_packages <- function() {
  # Base packages ship with R itself, so their versions say nothing beyond the
  # R version already recorded above. Listing them is noise.
  base_pkgs <- c("base", "compiler", "datasets", "grDevices", "graphics",
                 "grid", "methods", "parallel", "splines", "stats", "stats4",
                 "tcltk", "tools", "utils")
  info <- utils::sessionInfo()
  pkgs <- c(info$otherPkgs, info$loadedOnly)
  if (!length(pkgs)) return("  (none attached)")
  v <- vapply(pkgs, function(p) as.character(p$Version), character(1))
  v <- v[!duplicated(names(v))]
  v <- v[!names(v) %in% base_pkgs]
  if (!length(v)) return("  (none beyond base R)")
  v <- v[order(names(v))]   # by name; sort() alone orders by version string
  paste0("  ", names(v), " ", v)
}


#' Write a provenance record for one run.
#'
#' @param tag     names the manifest: provenance/<tag>__RUN_INFO.txt
#' @param script  the script that ran; its sha256 is recorded
#' @param inputs  files read, each recorded with its size and sha256
#' @param outputs files written, each recorded with its sha256
#' @param extra   optional lines inserted as a SETTINGS section
#' @param helpers other sourced files to hash, e.g. 11_19_helper_functions.R
#' @param dir     where the manifest goes; the repository's provenance/
write_run_manifest <- function(tag,
                               script,
                               inputs   = character(),
                               outputs  = character(),
                               extra    = character(),
                               helpers  = character(),
                               dir      = "../../provenance") {

  if (!is.character(tag) || length(tag) != 1 || !nzchar(tag)) {
    stop("`tag` must be a single non-empty string.", call. = FALSE)
  }
  if (grepl("[^A-Za-z0-9._-]", tag)) {
    stop("`tag` must contain only letters, digits, dot, underscore or hyphen. ",
         "Got: '", tag, "'", call. = FALSE)
  }

  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(dir, paste0(tag, "__RUN_INFO.txt"))

  rule <- strrep("=", 60)

  lines <- c(
    rule,
    "ANALYSIS RUN — PROVENANCE",
    rule,
    paste0("analysis tag   : ", tag),
    paste0("written        : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    # Repo-relative throughout: this file is committed, so an absolute path
    # would publish the home directory of whoever ran it.
    paste0("working dir    : ", .repo_rel(getwd())),
    "",
    "CODE",
    paste0("  script   : ", .repo_rel(script)),
    paste0("    sha256 : ", .sha256(script)),
    unlist(lapply(helpers, function(h) c(
      paste0("  helper   : ", .repo_rel(h)),
      paste0("    sha256 : ", .sha256(h))))),
    paste0("  manifest : ", .repo_rel(.find_beside_script("run_manifest.R"))),
    paste0("    sha256 : ", .sha256(.find_beside_script("run_manifest.R")))
  )

  if (length(extra)) {
    lines <- c(lines, "", "SETTINGS", paste0("  ", extra))
  }

  lines <- c(lines, "", paste0("INPUTS (", length(inputs), ")"))
  if (length(inputs)) {
    lines <- c(lines, unlist(lapply(inputs, function(f) c(
      paste0("  ", .repo_rel(f)),
      paste0("    bytes  : ", if (file.exists(f)) file.info(f)$size else "MISSING"),
      paste0("    sha256 : ", .sha256(f))))))
  } else {
    lines <- c(lines, "  (none declared)")
  }

  lines <- c(lines, "", paste0("OUTPUTS (", length(outputs), ")"))
  if (length(outputs)) {
    lines <- c(lines, vapply(sort(outputs), function(f)
      paste0("  ", .sha256(f), "  ", .repo_rel(f)),
      character(1), USE.NAMES = FALSE))
  } else {
    lines <- c(lines, "  (none written)")
  }

  lines <- c(lines,
    "",
    "ENVIRONMENT",
    paste0("  ", R.version.string),
    paste0("  platform : ", R.version$platform),
    "  packages:",
    .manifest_packages(),
    rule)

  writeLines(lines, path)
  message("   manifest : ", .repo_rel(path))
  invisible(path)
}
