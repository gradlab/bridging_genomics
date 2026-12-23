# ============================================================================
# META — the two sensitivity analyses on shared axes
# ============================================================================
#   Rscript run_figures_shared.R configs/meta_sensitivities.R
#
# Runs when the main analysis's published MASTER files are not to hand. For all
# three together use configs/meta_all_analyses.R, which additionally needs
# main_rho's inputs present.
#
# Each analysis is still drawn SEPARATELY. Only the y scale is shared, so the
# panels can be set side by side and read against one another. Nothing is
# pooled.
# ============================================================================

META <- list(

  configs = c(
    "configs/sens_prop_hi.R",
    "configs/sens_behav_prop.R"
  ),

  # Relative to code/scripts/. Figures live with the other figures; the tables
  # and the run manifest live with the other tables. These MUST differ from the
  # per-analysis fig_dir/tab_dir, or the shared-axis figures would overwrite the
  # independent-axis ones. The driver resolves both and refuses if they collide.
  fig_base = "../../figures/shared_axes_sensitivities",
  tab_base = "../../output/tables/shared_axes_sensitivities",

  pad_frac   = 0.05,   # 5% of the span, matching allseq_axis_limits()
  clamp_zero = TRUE    # a floor at zero: an IQR of a proportion cannot be < 0
)
