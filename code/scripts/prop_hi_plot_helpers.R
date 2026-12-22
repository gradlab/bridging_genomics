# ============================================================================
# prop_hi_plot_helpers.R — DEPRECATED, kept only so old calls keep working
# ============================================================================
# This file was renamed to bridging_plot_helpers.R on 2026-11-18. The function
# it defined never contained a single reference to prop_hi — only comments
# saying "e.g. prop_hi" — so the old name made it look narrower than it is.
#
# The executable code is byte-identical across the rename (verified by diffing
# with comments stripped: 127 lines, no differences). Nothing about the plots
# changes.
#
# This shim forwards to the new file rather than duplicating the function,
# because two near-identical copies of the same code is exactly the trap that
# C6 in the revision checklist is about.
#
# Nothing in this project sources this file any more. Delete it once you are
# confident no local script of yours does either.
# ============================================================================

.bridging_helpers_path <- "bridging_plot_helpers.R"

if (!file.exists(.bridging_helpers_path)) {
  stop("prop_hi_plot_helpers.R is a forwarding shim and needs ",
       .bridging_helpers_path, ", which is not in the working directory.")
}

warning("prop_hi_plot_helpers.R is deprecated; source('bridging_plot_helpers.R') ",
        "instead. Forwarding for now.", call. = FALSE, immediate. = TRUE)

source(.bridging_helpers_path)
rm(.bridging_helpers_path)
