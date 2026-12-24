# output/tables/

Every table the analysis produces, one directory per analysis. Most are named
for the `tag` the analysis files its manifest under, so a table and its
manifest can be found from each other. The exceptions are noted below.

| Directory | Written by | Behind |
|---|---|---|
| `ground_truth_bridging/` | `main_ground_truth_plots.R`, `prop_hi_ground_truth_plots.R`, `behav_prop_ground_truth_plots.R` | Figure 2, Supplementary Figures 13 and 17, Supplementary Table 1 |
| `main_rho/` | `run_figures.R` with `configs/main_rho.R` | Figures 3, 4 and 5, Supplementary Table 3 |
| `sens_prop_hi/` | `run_figures.R` with `configs/sens_prop_hi.R` | Supplementary Figures 14-16 |
| `sens_behav_prop/` | `run_figures.R` with `configs/sens_behav_prop.R` | Supplementary Figures 18-20 |
| `shared_axes_all/` | `run_figures_shared.R` with `configs/meta_all_analyses.R` | all three analyses on common axes |
| `shared_axes_sensitivities/` | `run_figures_shared.R` with `configs/meta_sensitivities.R` | the two sweeps on common axes |
| `absolute_relative_differences/` | `11_19_phylo_vs_gt_master_table.R` | Supplementary Table 2 |
| `downsampling_kw_dunn/` | `11_19_downsampling_kw_dunn_analysis.R` | Supplementary Tables 5 and 6 |
| `kw_dunn_rho_tests/` | `11_19_rho_kw_tests.R` | the tests across ρ |
| `gt_vs_phylo_allseq/` | `11_22_gt_vs_phylo_allseq.R` | Supplementary Figure 1 |
| `gt_vs_phylo_downsamples/` | `12_19_gt_vs_phylo_downsamples.R` | Figure 6, Supplementary Figures 2 and 4, Supplementary Table 7 |
| `summary_figures/` | `run_summary_figures.py` | the supplementary summary figures |
| `pairwise_overlay/` | `pairwise_overlay_figure.py` | Supplementary Figure 3 |

`ground_truth_bridging/` is the first exception. It holds three analyses'
output, so its filenames carry the analysis as a prefix: `gt_param_sweep_*`
for the main ground-truth figure, `prop_hi_*` and `behav_prop_*` for the two
sensitivity versions. Their manifests are filed separately, under
`ground_truth_bridging`, `prop_hi_ground_truth` and `behav_prop_ground_truth`.

`summary_figures/` is the second. Its manifests are named for what they record
rather than for a tag: `SUMMARY_FIGURES_MANIFEST.txt` and
`S6_DEGREE_TABLE_MANIFEST.txt`.

`pairwise_overlay/` is the third, for the same reason — its manifest is
`provenance/PAIRWISE_OVERLAY_MANIFEST.json`. See
`figures/pairwise_overlay/README.md`.

Those three are the only directories here written by Python; the rest come
from R.

## Regenerating

All of the contents of this folder are written by scripts contained in
`code/scripts/` and can therefore be regenerated.

## Figures and manifests

Figures go to `figures/` under the same per-analysis names. Manifests go to
`provenance/` under the same tags. A manifest records the sha256 of every
script and input a run read and of every file it wrote, so a table here can be
traced back to what produced it.
