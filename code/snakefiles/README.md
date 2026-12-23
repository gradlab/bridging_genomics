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
| `submit_quick_newbridge_sweep.sh` | `param_sweep_batched_100_new_bridge.smk` | the short sweep used to choose which parameter sets to run in full |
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
| the short sweep | `output/param_sweep_<timestamp>/` | — | `output/baseline_parameter_sweeps/brief/` |
| `baseline_sim_phylo_combined_fresh.smk` | `output/baseline_phylo_bridging_complete_fresh_v2/` | `code/scripts/11_7_aggregate_all_bridging_results.py`, `code/scripts/12_7_filtering_analysis.py` | `output/main_analysis_rho/MASTER_*.csv` |
| `sensitivity_phylo_pipeline_generalized.smk` | `output/.../revisions/` | the same aggregation step, per sweep | `output/sens_prop_hi/`, `output/sens_behav_prop/` |

The sweep output directories carry a timestamp, so the committed directory
names are not the names they were written under. The contents are unchanged.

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
