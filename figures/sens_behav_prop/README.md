# figures/sens_behav_prop/

**Supplementary Figures 18-20**: the MSMW-share sweep. These are the
equivalents of Figures 3, 4 and 5, built by the same driver on a different
config, varying the proportion of men who have sex with men and women instead
of ρ.

```bash
cd code/scripts
Rscript run_figures.R configs/sens_behav_prop.R
```

Every filename starts with `sens_behav_prop__`, the run's tag. The manifest is
`provenance/sens_behav_prop__RUN_INFO.txt` and the tables are in
`output/tables/sens_behav_prop/`.

The filenames are identical to those in `figures/main_rho/` apart from that
prefix, and the stems mean the same things. `figures/main_rho/README.md`
explains them, including the five Figure 5 layouts and the `gt_xaxis` /
`gt_yaxis` orientation suffix.

This is the one analysis whose config sets `fixed_params`, recording that
ρ = 0.5 and the high-activity share = 0.15 were held fixed while the MSMW
share varied. Those values go into the manifest; nothing is computed from
them.

`figures/shared_axes_sensitivities/` holds a subset of these redrawn on axes
shared with the other sweep, so the two can be read against each other.
