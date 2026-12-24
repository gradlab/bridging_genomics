# figures/shared_axes_all/

All three analyses — the main one and the two sensitivity sweeps — on common
axes, so the panels can be set side by side and read against one another.

```bash
cd code/scripts
Rscript run_figures_shared.R configs/meta_all_analyses.R
```

Each analysis is still drawn separately. Only the y scale is shared. Nothing
is pooled across analyses.

## What is here

One subdirectory per analysis — `main_rho/`, `sens_prop_hi/` and
`sens_behav_prop/` — each holding three stems under that analysis's own
prefix, as PNG and TIFF:

| Stem | What it shows |
|---|---|
| `fig3A_bridging_metric_sharedaxes` | the bridging metric panel on its own |
| `fig3_allseq_3panel_sharedaxes` | the comparison across all three measures |
| `fig4_complete_pops_sharedaxes` | the populations compared, faceted by group |

These are not the manuscript figures. They are the independent-axis figures in
`main_rho/`, `sens_prop_hi/` and `sens_behav_prop/` redrawn on a common scale.
The `_sharedaxes` suffix and the separate directory are what keep them from
landing on top of the originals; the driver resolves both roots and refuses to
run if they would collide.

The manifest is `provenance/shared_axes_all__RUN_INFO.txt` and the tables are
in `output/tables/shared_axes_all/`.

`shared_axes_sensitivities/` is the same thing for the two sweeps alone. It
runs when the main analysis's MASTER files are not to hand.
