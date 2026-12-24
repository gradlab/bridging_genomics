# Environment

The analysis ran in two places, and the two use different software stacks.
This directory records both.

## Cluster — the simulation and phylogenetic pipeline

The Snakemake workflows in `code/snakefiles/` run on a SLURM cluster. Every
rule that calls external software declares `conda: "phylo"`, a named conda
environment — 80 rule-level references across 14 of the 19 workflow files.

`environment-cluster.yml` is a full export of that environment (250 packages,
linux-64 builds). Recreate it with:

```
conda env create -n phylo -f environment/environment-cluster.yml
```

The export pins exact build strings, so it will solve on linux-64 and not on
macOS. It records the environment as it ran rather than a portable
specification.

The file is ordered for reading: the 13 packages the pipeline actually calls
come first, grouped by purpose, and the remaining 237 — compilers, graphics
libraries, R package dependencies — sit below a divider. Ordering a conda
dependency list has no effect on how it solves.

Versions of the main external tools, confirmed against the export:

| tool | version |
|---|---|
| Python | 3.13.7 |
| IQ-TREE | 3.0.1 |
| TreeTime | 0.11.4 |
| R | 4.5.1 |
| Biopython | 1.85 |
| DendroPy | 5.0.8 |

Two R scripts also run on the cluster — `10_20_tree_trimmer.R` and
`10_21_tree_additional_trimming.R` — using the `ape` package (5.8-1), which
the export includes.

### Software outside the conda environment

Three pieces of the pipeline are not supplied by `phylo` and must be
provided separately.

**Snakemake itself.** The environment contains the SLURM executor plugin and
the Snakemake interface packages, but not Snakemake. The workflows were
driven by Snakemake 9.13.4 invoked from outside `phylo`, which then activated
`phylo` per rule.

**Seq-Gen 1.3.5** and **LSD2**. Neither is in the environment. Both were
compiled from source into a software directory in lab storage and called by
absolute path. Every snakefile that uses them builds that path the same way:

```python
_SOFTWARE = os.environ.get("BRIDGING_SOFTWARE",
    f"/n/holylfs05/LABS/grad_lab/Users/{_USER}/bridging_sims/software")
SEQGEN_PATH = f"{_SOFTWARE}/Seq-Gen/source/seq-gen"
LSD2_PATH = f"{_SOFTWARE}/lsd2/src/lsd2"
```

So running the workflows elsewhere means building both tools and pointing
`BRIDGING_SOFTWARE` at the directory that holds them. The snakefiles
themselves do not need editing.

Ten snakefiles call these binaries: `baseline_sim_phylo_combined_fresh.smk`,
`sensitivity_phylo_pipeline_generalized.smk` and
`single_sim_phylo_existing.smk`, plus seven under `superseded/`.

The conda environment also carries `lsd=2.2.3`. The explicit path wins, so
that package is not the one the analysis used.

## Local — figures and tables

The R scripts in `code/scripts/` and the Python figure scripts run on a local
macOS machine, not on the cluster. The two stacks are independent and their
versions differ — for example NumPy is 2.3.3 on the cluster and 2.1.3
locally.

- `R-packages-local.tsv` — R 4.5.1 and the packages the scripts load.
- `requirements-local.txt` — Python 3.13.5 and the packages the figure
  scripts import.

The Python versions are confirmed against the environment blocks recorded in
the analysis manifests written alongside the figure outputs. The R scripts do
not call `sessionInfo()`, so the R versions are those installed on the
analysis machine as of 2026-12-22 rather than versions captured at run time.
