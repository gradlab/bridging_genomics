# figures/gt_vs_phylo_downsamples/

Ground truth against the phylogenetic estimate across the downsampling
schemes. This directory holds **Figure 6** and **Supplementary Figures 2 and
4**.

```bash
cd code/scripts
Rscript 12_19_gt_vs_phylo_downsamples.R
```

It reads `output/main_analysis_rho/MASTER_filtering_aggregated.csv`.

## What each stem is

| Stem | Paper item |
|---|---|
| `06_combined_rho05_downsampling_dunn` | **Figure 6A and 6B** |
| `04_downsamples_by_proportion_rho05` | **Figure 6C** |
| `05_dunn_heatmap_colored_labels` | **Supplementary Figure 2** |
| `01_downsamples_unified` | **Supplementary Figure 4** |

The rest are alternates kept alongside the published versions:

- `01b_downsamples_unified_trendlines` and
  `06b_combined_rho05_downsampling_dunn_trendlines` add trend lines
- `02_downsamples_sidebyside` is the same comparison laid out side by side
- `03_downsamples_by_proportion` is `04` across all values of ρ rather than
  ρ = 0.5 alone
- `04b_downsamples_by_proportion_rho05` is a second version of `04`

Most stems are written as PNG, TIFF and PDF; `03` and `04b` are not written in
every format.

The manifest is `provenance/gt_vs_phylo_downsamples__RUN_INFO.txt` and the
tables are in `output/tables/gt_vs_phylo_downsamples/`.

Supplementary Figure 3 is not here. `pairwise_overlay_figure.py` builds it by
drawing Supplementary Figure 2's significance pattern on top of the ρ = 0.5
panel of Figure 4; it is in `figures/pairwise_overlay/`.
