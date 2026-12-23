# output/sensitivity_parameter_sweeps/

Aggregated ground-truth output from the two sensitivity parameter sweeps.
These are **inputs**, not results: they are what the two ground-truth
sensitivity scripts read.

```text
prop_hi/      MSMW prop_hi swept over 0.075, 0.15, 0.30
behav_prop/   MSMW population share swept over 0.01, 0.02, 0.04
```

In each sweep one parameter varies and the rest are held at their baseline
values. `prop_hi/` holds ρ fixed at 0.5; `behav_prop/` holds ρ at 0.5 and
prop_hi at 0.15. In `behav_prop/` the extra MSMW are traded against MSW only,
so the WSM share and the men's total are the same in every arm.

## Where these came from

Both sweeps ran on the cluster. These files are the aggregated output:

| directory | cluster source |
|---|---|
| `prop_hi/` | `prop_hi_sens/sim_output/aggregated/` |
| `behav_prop/` | `behav_prop_sens/sim_output/aggregated/` |

The simulations themselves are not in this repository — only the aggregated
values the figures are drawn from.

## The files

### `bridging_values.csv` — read by the figure scripts

One row per (simulation × measure). The swept parameter and `replicate`
identify the simulation; `measure` names the quantity; `MSM+MSMW` and
`MSMW+MSW` carry the two bridging proportions.

The ground-truth scripts select `measure == "total_between_network_proportion"`
and form the bridging metric as the product of the two columns, so the row
count they report is much smaller than the file's — one row per simulation
rather than one per measure.

Read by:

| file | script | figure |
|---|---|---|
| `prop_hi/bridging_values.csv` | `code/scripts/prop_hi_ground_truth_plots.R` | Supplementary Figure 13 |
| `behav_prop/bridging_values.csv` | `code/scripts/behav_prop_ground_truth_plots.R` | Supplementary Figure 17 |

Both scripts check for the columns they need and stop with a named error if
any is missing, so pointing one at the wrong sweep fails rather than producing
a wrong figure.

### `screen_outcomes.csv` — recorded for reference, read by nothing

One row per attempted simulation, recording whether it proceeded and why.
**No script in this repository reads it.** It is committed so that the
selection behind each sweep is inspectable rather than implicit.

| column | holds |
|---|---|
| first column | the swept parameter's value (`prop_hi` or `arm`) |
| `replicate`, `seed`, `rho` | which simulation this row is |
| `outcome`, `reason` | whether it proceeded, and the stated reason |
| `total_lineages`, `dominant_fraction` | what the single-lineage check saw |
| `n_msmw`, `n_msmw_hi` | population counts in that run |
| `*_seconds` | wall-clock time per stage, and the total |

The `*_seconds` columns are runtime measurements from the cluster, useful for
estimating cost rather than for any analysis.

## Regenerating the figures

From `code/scripts/`:

```bash
Rscript prop_hi_ground_truth_plots.R
Rscript behav_prop_ground_truth_plots.R
```

Each writes five figures to `figures/ground_truth_bridging/` and three tables
to `output/tables/ground_truth_bridging/`, alongside the main ground-truth
output from `main_ground_truth_plots.R`. Every filename carries a `prop_hi_`
or `behav_prop_` prefix, so the three scripts share those directories without
collision. Each also writes a manifest to `provenance/`.
