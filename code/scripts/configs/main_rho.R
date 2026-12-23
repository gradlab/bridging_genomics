# ============================================================================
# MAIN ANALYSIS — rho, the probability an MSMW seeks a WSM partner
# ============================================================================
#   Rscript run_figures.R configs/main_rho.R
#
# This is the published analysis. Running it is also the R17 regression test:
# if the gt~phylo slopes reproduce Supp Table 3, the generalised helpers and
# this driver demonstrably did not change the analysis.
#
# ---------------------------------------------------------------------------
# The two published MASTER files are committed to output/main_analysis_rho/,
# so this runs from a clone with no further setup. expected_levels is set.
# ---------------------------------------------------------------------------
# Provenance of the five rho values, since they were not read from the data:
#
#   - The preprint's Results state simulations were run for five values of rho:
#     0.05, 0.25, 0.5, 0.75 and 0.95 (read 2026-11-19 from the .full URL).
#   - `11_22_gt_vs_phylo_allseq.R:129` sets exactly these as the x-axis breaks
#     for the published figure.
#   - MK confirmed them directly.
#
# Three independent sources agreeing is why these are written in rather than
# left for the data to supply. The two-way level check in figure_config.R will
# still fail loudly if the MASTER files disagree with them — which is the point
# of the field, and would itself be worth knowing.
# ---------------------------------------------------------------------------

CONFIG <- list(

  tag       = "main_rho",

  # The published MASTERs do have different basenames from the sensitivity
  # sweeps — note the "_results" suffixes — so "." would not actually collide.
  # They get their own directory anyway: on 2026-11-19 an scp with brace
  # expansion and a missing destination copied one MASTER file over another on
  # the cluster, and the cheapest defence against that class of mistake is that
  # every analysis's inputs live somewhere only that analysis reads.
  # Relative to code/scripts/, matching the ROOT convention in the other
  # scripts: run this from code/scripts/ with
  #   Rscript run_figures.R configs/main_rho.R
  input_dir = "../../output/main_analysis_rho",
  phylo_csv = "MASTER_phylogenetic_bridging_30_results.csv",
  gt_csv    = "MASTER_ground_truth_bridging_results.csv",

  # Figures and tables go to the repository's own two trees rather than the
  # self-contained figure_output/<tag>/ layout, which would put published
  # output inside code/scripts/. Every filename is still prefixed "main_rho__",
  # so these directories stay unambiguous even though the directory name drops
  # the "analysis".
  #
  # This run writes into two trees, figures/ and output/tables/, so its
  # manifest belongs to neither: it goes to the repo's provenance/ directory,
  # where every manifest in the repo can be found together.
  fig_dir   = "../../figures/main_rho",
  tab_dir   = "../../output/tables/main_rho",
  info_dir  = "../../provenance",

  group_col = "p_msmw_w",

  # rho DOES have a Greek symbol in the manuscript, so unlike the two
  # sensitivity analyses this one renders as plotmath.
  group_label = "rho",
  parse_label = TRUE,
  x_lab       = bquote(rho ~ " - probability MSMW seek WSM partner"),

  expected_levels = c(0.05, 0.25, 0.5, 0.75, 0.95)
)
