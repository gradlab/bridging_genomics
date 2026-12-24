# code/parameters/

The parameter files simulations were run with. `10_16_core_sim.py` takes one
of these files as input. The seed is in the file, so a parameter file plus the
code determines a run.

| | |
|---|---|
| `baseline_parm_selected_seeds/` | 50 files: the selected seeds, ten at each of the five values of ρ |
| the dated files at this level | development and batch runs, kept as a record of what was run when |

## `baseline_parm_selected_seeds/`

Named `params_<ρ>_<replicate>.json`, so `params_0.05_014.json` is replicate
014 at ρ = 0.05. Ten replicates at each of 0.05, 0.25, 0.5, 0.75 and 0.95.

These are the simulations the main analysis runs on. They were chosen from a
larger sweep by `10_30_seed_selector.py`.

## File contents

Six required blocks: `simulation`, `behaviors`, `risk_distribution`,
`partnerships`, `infections` and `output`.

Optional: `optional_outputs`, a list naming extra tables to track during the
run. The simulator defaults it to empty.

ρ is `partnerships.p_MSMW_W`, the probability an MSMW individual seeks a WSM
partner. The same block also holds a lowercase `p_msmw_w`, which is a leftover
and reads 0.5 whatever the run's actual ρ. Read the uppercase one. In the
ρ = 0.5 runs the two agree, which makes the leftover easy to miss.

The timeline is three fields in `simulation`:

| Field | Value | Description |
|---|---|---|
| `partnership_burnin_days` | 2,000 | network forms, no infection yet |
| `transmission_burnin_days` | 10,000 | infection spreads to a steady state |
| `sim_days` | 3,650 | the observation period, 10 years |

15,650 days in total. The summary figures span days 2,000 to 15,649 —
everything after the partnership burn-in, with the transmission burn-in shaded
— and the degree table covers the final 3,650 days only. The two spans are why
a figure and a table over the same quantity can give different numbers.

`output.output_dir` points at where the run wrote on the machine it ran on,
which is not a directory in this repository.

## To run

From `code/scripts/`:

```bash
python3 -I 10_16_core_sim.py ../parameters/baseline_parm_selected_seeds/params_0.05_014.json
```

The simulations were launched through the workflows in `code/snakefiles/`
rather than one at a time. A single run is 10,000 individuals over 15,650
days, so this is an HPC job.
