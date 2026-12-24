# figures/shared_axes_sensitivities/

The two sensitivity sweeps on common axes, so their panels can be set side by
side and read against one another.

```bash
cd code/scripts
Rscript run_figures_shared.R configs/meta_sensitivities.R
```

Each analysis is still drawn separately. Only the y scale is shared. Nothing
is pooled.

This is `shared_axes_all/` without the main analysis, and it runs when the
main analysis's MASTER files are not to hand. The layout is the same: one
subdirectory per analysis, here `sens_prop_hi/` and `sens_behav_prop/`, each
holding the same three stems under its own prefix, as PNG and TIFF:

| Stem | What it shows |
|---|---|
| `fig3A_bridging_metric_sharedaxes` | the bridging metric panel on its own |
| `fig3_allseq_3panel_sharedaxes` | the comparison across all three measures |
| `fig4_complete_pops_sharedaxes` | the populations compared, faceted by group |

The scale is shared only between the two sweeps here, so these are **not** the
same images as the ones of the same name in `shared_axes_all/`, which share a
scale with the main analysis as well. All six files differ between the two
directories.

The manifest is `provenance/shared_axes_sensitivities__RUN_INFO.txt` and the
tables are in `output/tables/shared_axes_sensitivities/`.
