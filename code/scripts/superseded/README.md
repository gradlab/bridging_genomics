# code/scripts/superseded/

Scripts that were part of this project and are no longer current. They are
kept as part of the record of how the analysis was built, not to be run.

Nothing in the current pipeline calls anything here, and no file in this
repository was produced by one of these scripts.

| script | replaced by |
|---|---|
| `main_analysis_figures.R` | `run_figures.R` with `configs/main_rho.R` |
| `sensitivity_prop_hi_figures.R` | `run_figures.R` with `configs/sens_prop_hi.R` |
| `sensitivity_behav_prop_figures.R` | `run_figures.R` with `configs/sens_behav_prop.R` |
| `11_19_ground_truth_plots.R` | `main_ground_truth_plots.R` |
| `11_19_gt_vs_phylo_complete_pops.R` | `run_figures.R` — Figure 4 |
| `11_19_gt_vs_phylo_downsamples.R` | `12_19_gt_vs_phylo_downsamples.R` |
| `11_19_downsampling_dunn_vis_ordering.R` | `12_19_gt_vs_phylo_downsamples.R` |
| `11_22_downsampling_figs_dunn_analysis.R` | `12_19_gt_vs_phylo_downsamples.R` — Figure 6A and 6B |
| `11_22_regression_analysis.R` | `run_figures.R` — Figures 3 and 5, Supplementary Table 3 |

Only scripts that had already been committed to this repository are here. A
script that was superseded but never published is not included.

## Notes

These do not follow the ROOT convention. The current scripts in
`code/scripts/` set `ROOT <- "../.."` and resolve paths through it; these carry
their original paths, several of which point outside the repository. They are
readable, not runnable.
