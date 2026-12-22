# Inferring Sexual Network Bridging Using Genomics: A Simulation Study

Code and output accompanying Kline, Helekal, Oliveira Roster and Grad.

Preprint: [medRxiv 2026.05.24.26353967](https://doi.org/10.64898/2026.05.24.26353967)

## What this repository contains

A simulated sexual network, a transmission model run over it, sequence evolution
simulated along the resulting transmission trees, and a phylogenetic pipeline that
attempts to recover bridging between behavioral groups from the sequences alone.
The analysis asks how closely a phylogenetic estimate of bridging tracks the known
ground truth, across five values of ρ and six sampling schemes.

Each simulation produces 406 datasets: 400 downsampled, 5 complete-population, and
one containing all sequences.

## Repository structure

```
code/
  scripts/        analysis, figure and table scripts
    configs/      per-analysis configuration for the generalized figure driver
  snakefiles/     Snakemake workflows for simulation and the phylogenetic pipeline
  parameters/     parameter JSONs for every simulation run
output/
  baseline_parameter_sweeps/              ground truth sweeps across ρ
  baseline_phylo_bridging_complete_.../   MASTER result tables
  treetime_mugration_example/             one representative TreeTime mugration run
  tables/                                 analysis tables
figures/          manuscript and supplementary figures
writeup/
```

## A vocabulary note

The manuscript speaks of **coverage level**. The code calls the same quantity
`downsample_rate`. The word "coverage" appears nowhere in the code. A coverage level
of 10% is `downsample_rate = 10`.

Similarly, ρ is `p_MSMW_W` in parameter files and `p_msmw_w` in some result columns.

## Two script lineages

Scripts here come from two generations, and **which lineage a script belongs to
determines where its labels and parameters come from.** They have not been merged.

**Original lineage** — scripts prefixed `11_19_` and `11_22_`, plus
`main_ground_truth_plots.R`. These source `11_19_helper_functions.R` and carry their
settings inline.

**Generalized lineage** — `run_figures.R` driven by files in `code/scripts/configs/`,
using `figure_config.R`, `figure_plot_helpers.R` and `bridging_plot_helpers.R`.
One driver covers Figures 3, 4 and 5 across the main analysis and both sensitivity
analyses. Configuration is data, not code: see `configs/main_rho.R` for the main
analysis.

Where both lineages can produce the same figure, **the generalized lineage is
current** for Figures 3, 4 and 5, and `main_ground_truth_plots.R` is current for
Figure 2.

## Where each paper item comes from

### Main text

| item | script |
|---|---|
| Figure 1 | not generated — schematic drawn by hand |
| Figure 2 | `main_ground_truth_plots.R` |
| Figure 3 | `run_figures.R` with `configs/main_rho.R` |
| Figure 4 | `run_figures.R` with `configs/main_rho.R` |
| Figure 5 | `run_figures.R` with `configs/main_rho.R` |
| Figure 6A, 6B | `11_22_downsampling_figs_dunn_analysis.R` |
| Figure 6C | **not in this repository** — see Known gaps |
| Figure 7 | not generated — schematic drawn by hand |

### Supplementary figures

| item | script |
|---|---|
| S1 | `11_22_gt_vs_phylo_allseq.R` |
| S2 | `11_22_downsampling_figs_dunn_analysis.R` |
| S3 | `pairwise_overlay_figure.py` |
| S4 | `11_22_downsampling_figs_dunn_analysis.R` |
| S5 | not generated — schematic |
| S6–S12 | `summary_figures.py`, `matching_figures.py`, `rolling_concurrency_tables.py` and the diagnostic family, driven by `run_summary_figures.py` |
| S13, S17 | `prop_hi_ground_truth_plots.R`, `behav_prop_ground_truth_plots.R` |
| S14–S16, S18–S20 | `sensitivity_prop_hi_figures.R`, `sensitivity_behav_prop_figures.R` |

### Supplementary tables

| item | script |
|---|---|
| T1 | `main_ground_truth_plots.R` |
| T2 | `11_19_phylo_vs_gt_master_table.R` (requires `11_19_helper_functions.R`) |
| T3 | `run_figures.R` with `configs/main_rho.R` |
| T4, T12 | prose — not generated |
| T5, T6 | `11_19_downsampling_kw_dunn_analysis.R` |
| T7 | **not in this repository** — see Known gaps |
| T8, T9, T11 | parameter JSONs in `code/parameters/` |
| T10 | `estimate_gcnyc_substitution_params.sh`, `run_gcnyc_params.sbatch`, `extract_iqtree_params.py`, `count_constant_sites.py` |
| T13–T18 | the sensitivity scripts above |

## Run order

Two dependencies are real and are not expressed anywhere in the code:

1. `11_19_downsampling_kw_dunn_analysis.R` writes the Dunn results that
   `11_22_downsampling_figs_dunn_analysis.R` reads.
2. `11_22_gt_vs_phylo_allseq.R` writes an `.rds` that `11_22_regression_analysis.R`
   reads.

Run those two first.

Snakemake workflows are invoked from `code/snakefiles/`; their relative paths assume
that working directory.

## Known gaps

Stated plainly so that a reader does not go looking for things that are not here.

- **Paths are not yet harmonized.** Scripts contain the paths they used when they
  ran, which do not match the directory names in this repository. They will not run
  as-is without adjusting the input and output paths at the top of each file.
- **Figure 6C and Supplementary Table 7.** The underlying quantity is produced by
  `10_26_infection_filtering_downsampling.py`, which writes a `filtering_summary.csv`
  per simulation. The script that aggregates those across simulations and plots the
  figure is not in this repository.
- **Not every analysis output is committed.** Several scripts write to directories
  that were not uploaded, including the tables behind Supplementary Table 2 and the
  Kruskal-Wallis and Dunn results.
- **Schematics are not included.** Figures 1, 7 and Supplementary Figure 5 were
  drawn rather than generated.
- **`figures/downsampling_pairwise/`** holds figures with no producing script in this
  repository and no corresponding item in the manuscript.

## Software versions

As reported in the supplement:

| tool | version |
|---|---|
| Python | 3.13.7 |
| R | 4.5.1 |
| Snakemake | 9.13.4 |
| Seq-Gen | 1.3.5 |
| IQ-TREE | 3.0.1 |
| TreeTime | 0.11.4 |
| LSD2 | — |

Package-level versions are not yet pinned.

## License

MIT — see [LICENSE](LICENSE).

The authors do not consent to the use of this code or its outputs for training
machine learning models. This is a statement of preference and is not a term of the
license.
