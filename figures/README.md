# figures/

Every figure the analysis draws, one directory per analysis. The directories
are named for the `tag` the run files its manifest under, so a figure and the
manifest recording what produced it can be found from each other.

| Directory | Written by | Behind |
|---|---|---|
| `ground_truth_bridging/` | `main_ground_truth_plots.R`, `prop_hi_ground_truth_plots.R`, `behav_prop_ground_truth_plots.R` | Figure 2, Supplementary Figures 13 and 17 |
| `main_rho/` | `run_figures.R` with `configs/main_rho.R` | Figures 3, 4 and 5 |
| `sens_prop_hi/` | `run_figures.R` with `configs/sens_prop_hi.R` | Supplementary Figures 14-16 |
| `sens_behav_prop/` | `run_figures.R` with `configs/sens_behav_prop.R` | Supplementary Figures 18-20 |
| `shared_axes_all/` | `run_figures_shared.R` with `configs/meta_all_analyses.R` | all three analyses on common axes |
| `shared_axes_sensitivities/` | `run_figures_shared.R` with `configs/meta_sensitivities.R` | the two sweeps on common axes |
| `gt_vs_phylo_allseq/` | `11_22_gt_vs_phylo_allseq.R` | Supplementary Figure 1 |
| `gt_vs_phylo_downsamples/` | `12_19_gt_vs_phylo_downsamples.R` | Figure 6, Supplementary Figures 2 and 4 |
| `pairwise_overlay/` | `pairwise_overlay_figure.py` | Supplementary Figure 3 |
| `summary_figures/` | `run_summary_figures.py` | the supplementary summary figures |
| `schematics/` | not generated — drawn by hand | Figures 1 and 7, Supplementary Figure 5 |

Each directory has its own README.

## Formats

Most figures are written as both PNG and TIFF, the TIFF at 300 dpi for
submission and the PNG for looking at. Some are also written as PDF. A few
`.rds` files hold a saved ggplot object so a panel can be passed from one
script to another without redrawing it.

## Regenerating

Everything here except `schematics/` is written by a script in
`code/scripts/`, and the commands are in the root README. Nothing writes into
another analysis's directory: a run resolves its output paths from its config
and refuses to start if two would collide, so no figure can be overwritten by
a different analysis.

Manifests go to `provenance/`. A manifest records the sha256 of every script
and input a run read and of every file it wrote.

`pairwise_overlay/` is the one written by Python rather than R, and its
manifest is `provenance/PAIRWISE_OVERLAY_MANIFEST.json`, named for what it
records rather than for a tag.
