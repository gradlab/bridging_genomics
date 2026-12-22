#!/usr/bin/env Rscript
# ===========================================================================
# Ground-truth median and IQR, for all three bridging measures.
# MK, 2026-12-21.  Checklist item R3.
# ===========================================================================
#
# WHY THIS EXISTS
#
# Supplementary Table 2 prints "Median Ground Truth (IQR)" with a zero-width
# interval -- `2.16e-04 (2.16e-04 - 2.16e-04)` -- because the old formatter
# printed the median three times and no IQR was ever computed.  See R3.
#
# The product measure's real IQR is already available: `fig4_plot_data.csv`
# carries median/q25/q75 for every method including `ground_truth`, because
# those are what draw the Figure 4 error bars.  But Supp Table 2 covers THREE
# measures, and that file has only the product.
#
# WHAT THIS DOES, AND WHY IT NEEDS NO PIPELINE CHANGE
#
# `fig3_allseq_raw_differences.csv` already contains one row per
# (sim_id x group x measure) with a `ground_truth` column, for all three
# measures.  It was written to support the all-sequences difference tables,
# but ground truth does not depend on sampling scheme -- it is a property of
# (sim_id, group, measure) alone -- so those rows are the complete ground
# truth, usable directly.
#
# So this is a summarize over a file that already exists.  Nothing in
# `figure_plot_helpers.R` or `run_figures.R` is modified, no figure changes,
# and no figure needs re-running.
#
# THE SELF-CHECK
#
# Because the product measure appears in BOTH files, the two must agree.  This
# script computes the product rows itself and compares them against
# `fig4_plot_data.csv`'s `ground_truth` rows.  If they disagree the reasoning
# above is wrong somewhere, and the script says so loudly rather than writing
# a table nobody should trust.
#
# USAGE
#
#     Rscript ground_truth_iqr_table.R <tables_dir> [output_dir]
#
# <tables_dir> is the `tables` folder a run_figures.R run wrote, e.g.
#     figure_output/main_rho/tables
# Output defaults to <tables_dir>.  Refuses to overwrite.
# ===========================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript ground_truth_iqr_table.R <tables_dir> [output_dir]",
       call. = FALSE)
}
tables_dir <- args[1]
out_dir    <- if (length(args) >= 2) args[2] else tables_dir

if (!dir.exists(tables_dir)) {
  stop("No such tables directory: ", tables_dir, call. = FALSE)
}

# --- locate the inputs by suffix, so the tag is discovered not assumed ------

find_one <- function(suffix) {
  hits <- list.files(tables_dir, pattern = paste0(suffix, "$"), full.names = TRUE)
  if (length(hits) == 0) {
    stop("No file ending in '", suffix, "' in:\n  ", tables_dir, call. = FALSE)
  }
  if (length(hits) > 1) {
    stop("Several files end in '", suffix, "' in:\n  ", tables_dir,
         "\nThis script expects one run's tables per directory.", call. = FALSE)
  }
  hits
}

raw_path  <- find_one("__fig3_allseq_raw_differences.csv")
fig4_path <- find_one("__fig4_plot_data.csv")

tag <- sub("__fig3_allseq_raw_differences\\.csv$", "", basename(raw_path))
message("Tag       : ", tag)
message("Raw input : ", basename(raw_path))
message("Check file: ", basename(fig4_path))

raw  <- read_csv(raw_path,  show_col_types = FALSE)
fig4 <- read_csv(fig4_path, show_col_types = FALSE)

# --- the grouping column is whatever is not one of the known columns -------

known <- c("sim_id", "measure", "ground_truth", "phylo_value", "difference",
           "rel_diff_to_gt", "rel_diff_to_est", "measure_label")
group_col <- setdiff(names(raw), known)
if (length(group_col) != 1) {
  stop("Could not identify the grouping column. Candidates: ",
       paste(group_col, collapse = ", "), call. = FALSE)
}
message("Group col : ", group_col)

# --- the summary -----------------------------------------------------------

gt <- raw %>%
  filter(!is.na(ground_truth)) %>%
  group_by(across(all_of(group_col)), measure, measure_label) %>%
  summarize(gt_median = median(ground_truth),
            gt_q25    = quantile(ground_truth, 0.25),
            gt_q75    = quantile(ground_truth, 0.75),
            n_sims    = n_distinct(sim_id),
            .groups   = "drop") %>%
  arrange(across(all_of(group_col)), measure)

# --- self-check against the product rows of fig4_plot_data -----------------

check <- fig4 %>%
  filter(method == "ground_truth") %>%
  select(all_of(group_col), f4_median = median_value,
         f4_q25 = q25, f4_q75 = q75, f4_n = n_sims)

cmp <- gt %>%
  filter(measure == "product") %>%
  left_join(check, by = group_col) %>%
  mutate(d_median = abs(gt_median - f4_median),
         d_q25    = abs(gt_q25 - f4_q25),
         d_q75    = abs(gt_q75 - f4_q75),
         n_match  = n_sims == f4_n)

tol <- 1e-12
bad <- cmp %>% filter(d_median > tol | d_q25 > tol | d_q75 > tol | !n_match)

cat("\n--- self-check: product measure, this script vs fig4_plot_data ---\n")
print(as.data.frame(cmp %>%
  select(all_of(group_col), gt_median, f4_median, gt_q25, f4_q25,
         gt_q75, f4_q75, n_sims, f4_n)))

if (nrow(bad) > 0) {
  cat("\n")
  print(as.data.frame(bad))
  stop("SELF-CHECK FAILED: the product rows do not match fig4_plot_data.\n",
       "Nothing was written. The assumption that fig3_allseq_raw_differences\n",
       "carries the complete ground truth does not hold for this run.",
       call. = FALSE)
}
cat("\nSelf-check passed: product rows agree to within ", tol, ".\n", sep = "")

# --- write -----------------------------------------------------------------

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

out_csv <- file.path(out_dir, paste0(tag, "__ground_truth_median_iqr.csv"))
out_man <- file.path(out_dir, paste0(tag, "__GROUND_TRUTH_IQR_MANIFEST.txt"))

for (p in c(out_csv, out_man)) {
  if (file.exists(p)) {
    stop("Refusing to overwrite an existing file:\n  ", p,
         "\nMove or rename it first.", call. = FALSE)
  }
}

write_csv(gt, out_csv)

sha <- function(p) {
  if (requireNamespace("digest", quietly = TRUE)) {
    digest::digest(file = p, algo = "sha256")
  } else {
    tryCatch(sub(" .*", "",
                 system2("shasum", c("-a", "256", shQuote(p)), stdout = TRUE)),
             error = function(e) "unavailable")
  }
}

writeLines(c(
  "GROUND TRUTH MEDIAN AND IQR -- MANIFEST",
  paste("written      :", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
  paste("script       :", "ground_truth_iqr_table.R"),
  paste("tag          :", tag),
  paste("group column :", group_col),
  "",
  "INPUTS",
  paste("  ", basename(raw_path),  sha(raw_path)),
  paste("  ", basename(fig4_path), sha(fig4_path)),
  "",
  "OUTPUT",
  paste("  ", basename(out_csv), sha(out_csv)),
  "",
  "SELF-CHECK",
  paste("  product rows vs fig4_plot_data ground_truth rows: PASSED, tol", tol),
  "",
  "NOTE",
  "  Ground truth does not depend on sampling scheme, so the ground_truth",
  "  column of fig3_allseq_raw_differences is the complete ground truth for",
  "  all three measures. No pipeline code was modified to produce this.",
  "",
  "ENVIRONMENT",
  paste("  ", R.version.string),
  paste("   dplyr", as.character(packageVersion("dplyr")),
        "readr", as.character(packageVersion("readr")),
        "tidyr", as.character(packageVersion("tidyr")))
), out_man)

cat("\nWrote:\n  ", out_csv, "\n  ", out_man, "\n", sep = "")
cat("\nRows:\n")
print(as.data.frame(gt))
