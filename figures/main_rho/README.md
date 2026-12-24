# figures/main_rho/

Figures 3, 4 and 5 of the manuscript: bridging estimated from sequences and
compared against the ground truth, across the five values of ρ.

```bash
cd code/scripts
Rscript run_figures.R configs/main_rho.R
```

Every filename starts with `main_rho__`, the run's tag. The manifest is
`provenance/main_rho__RUN_INFO.txt` and the tables are in
`output/tables/main_rho/`.

## What each stem is

`fig3_combined_<orientation>` is **Figure 3**: panel A the bridging metric on
its own, panel B the regression, assembled side by side.

`fig3_allseq_3panel` is the same comparison across all three bridging
measures rather than the one. It is not the manuscript figure. The `.rds`
beside it holds the saved ggplot object.

`fig4_complete_pops` is **Figure 4**, the populations compared and faceted by
group.

`fig5_*` is **Figure 5**, written in five layouts:

| Stem | Layout |
|---|---|
| `fig5_combined` | the published assembly |
| `fig5_allinfections` | all infections in one panel |
| `fig5_five_populations_faceted` | five populations, faceted |
| `fig5_five_populations_grid` | the same as a grid |
| `fig5_five_populations_row` | the same in one row |

## The orientation suffix

Figures 3 and 5 are written in both regression orientations. The suffix says
where ground truth sits:

- `gt_xaxis` is `lm(phylo ~ gt)` — **the published orientation**
- `gt_yaxis` is `lm(gt ~ phylo)`

Both are kept so the choice is visible rather than implicit.

## The same figures for the sensitivity analyses

`sens_prop_hi/` and `sens_behav_prop/` hold the equivalents, with identical
filenames under their own tag. They come from the same driver on a different
config.
