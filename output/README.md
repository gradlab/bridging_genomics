# output/

Inputs for scripts and non-figure files written by scripts.

## Inputs

| Directory | Description |
|---|---|
| `main_analysis_rho/` | MASTER tables for the published analysis |
| `sens_prop_hi/` | MASTER tables, proportion-high-activity sweep |
| `sens_behav_prop/` | MASTER tables, MSMW-share sweep |
| `baseline_parameter_sweeps/` | ground truth across ρ, from the sweeps that preceded the main analysis |
| `sensitivity_parameter_sweeps/` | bridging values and screening outcomes for both sensitivity sweeps |
| `summary_figure_simulations/` | ten simulations' tables, gzipped, behind the summary figures |
| `treetime_mugration_example/` | one representative TreeTime mugration run, unmodified |

A MASTER file aggregates one analysis' per-simulation pipeline output. The
per-simulation output itself is too large to commit and stays on the HPC
system. Every figure and table in the manuscript is computed from these
aggregates, so committing them is what makes the manuscript reproducible from
a clone.

`summary_figure_simulations/` is not an aggregate. It contains the simulation
tables for the ten simulations used to generate supplementary summary figures,
gzipped. `sim_io.py` resolves them whether they are stored compressed or not,
so a script reads `edge_df.csv.gz` the same way it would read `edge_df.csv`.

`sensitivity_parameter_sweeps/` and `treetime_mugration_example/` have their
own READMEs.

## Outputs

`tables/` contains every table the analysis produces. See
[tables/README.md](tables/README.md).

Figures go to `figures/` and manifests to `provenance/`.

## Regenerating

Everything under `output/tables/` is written by a script here and can be
deleted and rebuilt.

Everything listed under Inputs is data. Deleting any of it makes the analysis
unrunnable here.
