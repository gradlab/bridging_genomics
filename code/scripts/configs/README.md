# code/scripts/configs/

Configuration for `run_figures.R` and `run_figures_shared.R`. The same drivers
produce Figures 3-5 for the main analysis and the equivalent figures for each
sensitivity analysis.

```bash
cd code/scripts
Rscript run_figures.R configs/main_rho.R
```

| config | analysis | driver |
|---|---|---|
| `main_rho.R` | the published analysis, across the five values of ρ | `run_figures.R` |
| `sens_prop_hi.R` | the proportion-high-activity sweep | `run_figures.R` |
| `sens_behav_prop.R` | the MSMW-share sweep | `run_figures.R` |
| `meta_all_analyses.R` | all three on shared axes | `run_figures_shared.R` |
| `meta_sensitivities.R` | the two sensitivity analyses on shared axes | `run_figures_shared.R` |

The shared-axis runs put panels from different analyses on common axes so they
can be compared directly.

## Config fields

`tag` names the run. The manifest in `provenance/` is filed under it.

`input_dir`, `phylo_csv` and `gt_csv` say which MASTER files to read. Each
analysis reads from its own directory, even where the filenames would not
collide, so that a command aimed at one analysis cannot reach another's
inputs.

`fig_dir`, `tab_dir` and `info_dir` are where the figures, tables and manifest
go. Figures and tables are written to separate trees, so a config names both.
All three paths are relative to `code/scripts/`, matching the ROOT convention
the other scripts use.

`group_col`, `group_label`, `parse_label` and `x_lab` say which column the
analysis varies and how to label it.

`expected_levels` lists the values that column should take. `figure_config.R`
checks the data against it in both directions and stops if they disagree. For
the main analysis the five values of ρ are written in rather than read from
the data, so a MASTER file that does not hold exactly those five raises an
error instead of producing a figure with four.

`figure_config.R` defines the contract and validates a config before the
driver uses it.
