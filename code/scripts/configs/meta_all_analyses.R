# ============================================================================
# META — main analysis plus both sensitivity analyses, on shared axes
# ============================================================================
#   Rscript run_figures_shared.R configs/meta_all_analyses.R
#
# NEEDS main_rho's inputs present: configs/main_rho.R must have its
# expected_levels filled in (0.05, 0.25, 0.5, 0.75, 0.95) and the published
# MASTER files must be in its input_dir. Until then the run stops with a named
# error, which is the intended behaviour — use configs/meta_sensitivities.R
# for the two sweeps alone.
#
# Each analysis is still drawn SEPARATELY. Only the y scale is shared.
#
# Note the main analysis spans five rho levels against the sweeps' three, so
# including it will generally widen the shared range. That is the point: the
# three become directly comparable by eye.
# ============================================================================

META <- list(

  # Names this run and its manifest, provenance/shared_axes_all__RUN_INFO.txt.
  # Every meta config needs one, and no two may share it: the manifests all
  # land in the same directory now.
  tag = "shared_axes_all",

  configs = c(
    "configs/main_rho.R",
    "configs/sens_prop_hi.R",
    "configs/sens_behav_prop.R"
  ),

  # Relative to code/scripts/. Its own tree: these are the same figures on a
  # shared y scale, so they must not land on the independent-axis ones.
  fig_base = "../../figures/shared_axes_all",
  tab_base = "../../output/tables/shared_axes_all",
  info_dir = "../../provenance",

  pad_frac   = 0.05,
  clamp_zero = TRUE
)
