# figures/sens_prop_hi/

**Supplementary Figures 14-16**: the proportion-high-activity sweep. These are
the equivalents of Figures 3, 4 and 5, built by the same driver on a different
config, varying the share of the population in the high-activity group instead
of ρ.

```bash
cd code/scripts
Rscript run_figures.R configs/sens_prop_hi.R
```

Every filename starts with `sens_prop_hi__`, the run's tag. The manifest is
`provenance/sens_prop_hi__RUN_INFO.txt` and the tables are in
`output/tables/sens_prop_hi/`.

The filenames are identical to those in `figures/main_rho/` apart from that
prefix, and the stems mean the same things. `figures/main_rho/README.md`
explains them, including the five Figure 5 layouts and the `gt_xaxis` /
`gt_yaxis` orientation suffix.

`figures/shared_axes_sensitivities/` holds a subset of these redrawn on axes
shared with the other sweep, so the two can be read against each other.
