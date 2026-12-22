# ============================================================================
# SENSITIVITY ANALYSIS — MSMW share of the population
# ============================================================================
#   Rscript run_figures.R configs/sens_behav_prop.R
#
# 30 simulations: 10 each at MSMW share 0.01 / 0.02 / 0.04.
#
# In this sweep prop_hi is held at 0.15 and p_MSMW_W at 0.5. The extra MSMW are
# traded against MSW only, so WSM stays at 0.475 and the men's total at 0.525 in
# every arm: the arms differ in one thing.
#
# The MASTER filenames are IDENTICAL to the prop_hi sweep's, so this analysis
# keeps its inputs in their own directory. Pointing input_dir at "." would read
# — or let you overwrite — the prop_hi MASTERs.
# ============================================================================

CONFIG <- list(

  tag       = "sens_behav_prop",

  input_dir = "master_behav_prop",
  phylo_csv = "MASTER_phylogenetic_bridging.csv",
  gt_csv    = "MASTER_ground_truth_bridging.csv",

  group_col = "arm",

  # This parameter has no Greek symbol in the manuscript and is deliberately
  # NOT being given one: an invented symbol reads as another Greek-letter
  # parameter and invites confusion with rho, which is specifically the
  # probability that an MSMW seeks a WSM partner. Spelled out in prose instead.
  group_label = "MSMW share of population",
  parse_label = FALSE,
  x_lab       = "Proportion of the population classified MSMW",

  expected_levels = c(0.01, 0.02, 0.04),

  # Recorded in the manifest; never used in computation.
  fixed_params = c(p_MSMW_W = 0.5, MSMW_prop_hi = 0.15)
)
