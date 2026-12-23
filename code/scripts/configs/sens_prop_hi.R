# ============================================================================
# SENSITIVITY ANALYSIS — MSMW proportion high activity
# ============================================================================
#   Rscript run_figures.R configs/sens_prop_hi.R
#
# 30 simulations: 10 each at prop_hi 0.075 / 0.15 / 0.3.
#
# expected_levels was NOT present in the original sensitivity_prop_hi_figures.R
# — that guard existed only in the behav_prop caller. Adding it here is the
# drift this generalisation was meant to stop: the levels below were read from
# the MASTER files currently in the working directory, not assumed.
# ============================================================================

CONFIG <- list(

  tag       = "sens_prop_hi",

  # That warning has now been acted on: the sweep has its own directory.
  # Relative to code/scripts/: run this from there with
  #   Rscript run_figures.R configs/sens_prop_hi.R
  # Its own directory, not ".": this analysis and sens_behav_prop use the SAME
  # two basenames, so a shared input directory would silently read the wrong
  # sweep.
  input_dir = "../../output/sens_prop_hi",
  phylo_csv = "MASTER_phylogenetic_bridging.csv",
  gt_csv    = "MASTER_ground_truth_bridging.csv",

  # The repository's own two trees, not figure_output/<tag>/ — see the same
  # block in configs/main_rho.R. Manifest goes with the tables.
  fig_dir   = "../../figures/sens_prop_hi",
  tab_dir   = "../../output/tables/sens_prop_hi",
  info_dir  = "../../output/tables/sens_prop_hi",

  group_col = "prop_hi",

  # As with the MSMW-share sweep, no Greek symbol is invented for this
  # parameter. See the note in configs/sens_behav_prop.R.
  group_label = "MSMW prop. high activity",
  parse_label = FALSE,
  x_lab       = "MSMW proportion high activity",

  expected_levels = c(0.075, 0.15, 0.3)
)
