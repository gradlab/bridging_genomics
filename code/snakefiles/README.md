# code/snakefiles/

The Snakemake pipelines that produced the simulations, run on Harvard FASRC
under SLURM. Each `submit_*.sh` is the sbatch wrapper for one `.smk`.

These are the only part of the analysis that needs a cluster. Everything
downstream — aggregation, figures, tables — runs locally from `code/scripts/`.

## Layout

The files sit flat, in one directory, because that is how they ran: every
submit script does

```bash
cd .../code/snakefiles
snakemake -s <filename>.smk ...
```

with a bare filename. Grouping them into subdirectories breaks that line, so
the grouping lives in this table instead.

## The pipelines

| submit script | snakefile | what it produced |
|---|---|---|
| `submit_param_sweep_1.sh` … `_4.sh` | `param_sweep_baseline_250sims_{1,2,3,4}.smk` | the four batches of the baseline parameter sweep, 250 simulations each |
| `submit_quick_newbridge_sweep.sh` | `param_sweep_batched_100_new_bridge.smk` | 100 short replicates at each ρ, from which the 50 parameter sets of the main analysis were chosen — see below |
| `launch_remainig_47_slurm.sh` | — | submits the remaining simulations of the main set directly, without a snakefile |
| — | `baseline_sim_phylo_combined_fresh.smk` | simulation through phylogenetics for the main analysis, ten simulations at each of five ρ values |
| — | `single_sim_phylo_existing.smk` | the same phylogenetic steps for a simulation that already exists |
| — | `sensitivity_phylo_pipeline_generalized.smk` | both sensitivity analyses, parameterized by which one is being swept |

## Where the output went

The simulation output itself is far too large to commit. What the repository
holds is the aggregated result.

| pipeline | wrote to (cluster) | aggregated by | committed as |
|---|---|---|---|
| the four sweep batches | `output/param_sweep_<timestamp>/` | — | `output/baseline_parameter_sweeps/full/batch{1,2,3,4}/` |
| the selection sweep | `output/param_sweep_brief_param_sweep_10_28_100each/` | `code/scripts/10_30_seed_selector.py` | `output/baseline_parameter_sweeps/brief/` |
| `baseline_sim_phylo_combined_fresh.smk` | `output/baseline_phylo_bridging_complete_fresh_v2/` | `code/scripts/11_7_aggregate_all_bridging_results.py`, `code/scripts/12_7_filtering_analysis.py` | `output/main_analysis_rho/MASTER_*.csv` |
| `sensitivity_phylo_pipeline_generalized.smk` | `output/.../revisions/` | the same aggregation step, per sweep | `output/sens_prop_hi/`, `output/sens_behav_prop/` |

The sweep output directories carry a timestamp, so the committed directory
names are not the names they were written under. The contents are unchanged.

## Where the main analysis parameters came from

The fifty simulations of the main analysis are not fifty arbitrary runs. They
were chosen from five hundred:

```text
param_sweep_batched_100_new_bridge.smk
  100 replicates at each of rho = 0.05, 0.25, 0.5, 0.75, 0.95
  from code/parameters/10_28_batch_params.json
    -> bridging_values.csv, and 500 candidate parameter sets
       committed as output/baseline_parameter_sweeps/brief/

code/scripts/10_30_seed_selector.py <sweep_dir> -n 10 --random-seed 42
  reads bridging_values.csv, takes ten replicates per rho, copies their
  parameter files and records what it did
    -> code/parameters/baseline_parm_selected_seeds/   50 files
    -> code/scripts/selection_summary.csv              50 rows

baseline_sim_phylo_combined_fresh.smk
  PARAM_DIR = "../parameters/baseline_parm_selected_seeds"
    -> the 50 simulations behind Figures 3, 4 and 5
```

`selection_summary.csv` is the record of that choice: one row per selected
simulation, giving its ρ value, replicate number, the parameter file it came
from, where it was copied to, and its seed.

The selection is deterministic — `--random-seed 42`, and it reads only
`bridging_values.csv`, which is committed. The 500 candidate parameter files
are not committed, so the selection can be reproduced as a decision but not
re-run as a copy. The fifty files it chose are committed, so nothing is missing
for reproducing the published results.

## Cluster paths

Each file that needs a location on the cluster builds it from `$USER`:

```python
_USER = os.environ.get("USER", "")
_SOFTWARE = os.environ.get("BRIDGING_SOFTWARE",
    f"/n/holylfs05/LABS/grad_lab/Users/{_USER}/bridging_sims/software")
```

So another account on the same filesystems runs these unchanged, and no
username is published with the code. To point somewhere else, export
`BRIDGING_SOFTWARE`, `BRIDGING_PROJECT` or `BRIDGING_REPO`.

Two external tools are expected under `BRIDGING_SOFTWARE`: Seq-Gen at
`Seq-Gen/source/seq-gen` and LSD2 at `lsd2/src/lsd2`. See `environment/`.

## superseded/

Earlier pipelines, kept as a record. Each writes to an output directory that
nothing else in this repository reads: the single-simulation full runs
(`basic_sim_run_*.smk`, `phylo_finish_baseline_*.smk`, `phylo_dual_test.smk`)
and `11_17_single_sim_phylo.smk`, which wrote to a simulation set superseded by
`baseline_phylo_bridging_complete_fresh_v2`.
