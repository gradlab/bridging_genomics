# Inferring Sexual Network Bridging Using Genomics: A Simulation Study

Code and output accompanying Kline, Helekal, Oliveira Roster and Grad.

Preprint: [medRxiv 2026.05.24.26353967](https://doi.org/10.64898/2026.05.24.26353967)

GitHub prepared in collaboration with Claude Opus 5 via Harvard Edu.

## What this repository contains

A simulated sexual network, a transmission model run over it, sequence evolution
simulated along the resulting transmission trees, and a phylogenetic pipeline that
attempts to recover bridging between behavioral groups from the sequences alone.
The analysis asks how closely a phylogenetic estimate of bridging tracks the known
ground truth, across five values of ρ and six sampling schemes.

Each simulation produces 406 datasets: 400 downsampled, 5 complete-population, and
one containing all sequences. The main analysis covers 50 simulations — ten at each
of the five values of ρ.

## Repository structure

```
code/
  scripts/        analysis, figure and table scripts — see code/scripts/README.md
    configs/      per-analysis configuration for the generalized figure driver
    superseded/   scripts kept for provenance; they no longer produce a published
                  item, and a current script produces it instead
  snakefiles/     Snakemake workflows for simulation and the phylogenetic pipeline
  parameters/     parameter JSONs for every simulation run
environment/      the two software stacks, and how to recreate them
output/
  main_analysis_rho/            MASTER result tables for the main analysis
  sens_prop_hi/                 MASTER tables, high-activity-proportion sweep
  sens_behav_prop/              MASTER tables, MSMW-share sweep
  baseline_parameter_sweeps/    ground truth sweeps across ρ
  sensitivity_parameter_sweeps/ screening and bridging values for both sweeps
  summary_figure_simulations/   the ten simulations behind the summary figures
  treetime_mugration_example/   one representative TreeTime mugration run
  tables/                       analysis tables, one directory per analysis
figures/          manuscript and supplementary figures, one directory per analysis
                  — see figures/README.md
  schematics/     the three drawn figures — see figures/schematics/README.md
provenance/       one manifest per analysis — see provenance/README.md
writeup/
```

Everything under `figures/` and `output/tables/` is generated. Both trees were
emptied and rebuilt from the current scripts on 2026-12-22, so no file in either
survives from an earlier directory layout.

Figures and tables are written to separate trees: `run_figures.R` with
`configs/main_rho.R` writes figures to `figures/main_rho/` and tables to
`output/tables/main_rho/`. The two shared-axis runs follow the same split, under
`figures/shared_axes_all/` and `figures/shared_axes_sensitivities/`.

### Running the scripts

Each R script declares a single `ROOT` variable at the top and resolves every path
through it. Run a script from its own directory:

```
cd code/scripts
Rscript main_ground_truth_plots.R
Rscript run_figures.R configs/main_rho.R
```

To run from the repository root instead, set `ROOT <- "."` in the script.

### Regenerating every figure and table

Fourteen commands, all from `code/scripts/`, in any order — none reads another's
output:

```
Rscript main_ground_truth_plots.R
Rscript prop_hi_ground_truth_plots.R
Rscript behav_prop_ground_truth_plots.R
Rscript 11_19_downsampling_kw_dunn_analysis.R
Rscript 11_19_phylo_vs_gt_master_table.R
Rscript 11_19_rho_kw_tests.R
Rscript 11_22_gt_vs_phylo_allseq.R
Rscript 12_19_gt_vs_phylo_downsamples.R
Rscript run_figures.R configs/main_rho.R
Rscript run_figures.R configs/sens_prop_hi.R
Rscript run_figures.R configs/sens_behav_prop.R
Rscript run_figures_shared.R configs/meta_sensitivities.R
Rscript run_figures_shared.R configs/meta_all_analyses.R
```

and the summary-figure pipeline, which takes the ten committed simulations and
writes into the same three trees:

```
python3 -I run_summary_figures.py \
  --sims ../../output/summary_figure_simulations/0.5_009 \
         ../../output/summary_figure_simulations/0.5_017 \
         ../../output/summary_figure_simulations/0.5_026 \
         ../../output/summary_figure_simulations/0.5_037 \
         ../../output/summary_figure_simulations/0.5_046 \
         ../../output/summary_figure_simulations/0.5_060 \
         ../../output/summary_figure_simulations/0.5_061 \
         ../../output/summary_figure_simulations/0.5_066 \
         ../../output/summary_figure_simulations/0.5_067 \
         ../../output/summary_figure_simulations/0.5_090 \
  --fig-dir ../../figures/summary_figures \
  --tab-dir ../../output/tables/summary_figures \
  --manifest-dir ../../provenance
```

Every one of these writes a manifest to `provenance/`, recording the sha256 of
each script and input it read, the parameters in force, and the sha256 of each
file it produced. See [provenance/README.md](provenance/README.md).

Snakemake workflows are invoked from `code/snakefiles/`; their relative paths assume
that working directory.

## A vocabulary note

The manuscript speaks of **coverage level**. Most of the code calls the same quantity
`downsample_rate` — a coverage level of 10% is `downsample_rate = 10`. The December
2025 scripts use "Coverage Level" on their axis labels, which is why the manuscript
and some figures agree while the column names do not.

ρ is `p_MSMW_W` in parameter files and `p_msmw_w` in result columns.

In `parameters_used.json` both spellings appear, nested under `partnerships`. Read
the uppercase `p_MSMW_W`: the lowercase key is a leftover that reads 0.5 whatever
the run's actual ρ. In the ρ = 0.5 runs the two agree, which makes the leftover
easy to miss.

## Three script lineages

Scripts here come from three generations, and **which lineage a script belongs to
determines where its labels and parameters come from.** They have not been merged.

**Original lineage** — scripts prefixed `11_19_` and `11_22_`, plus
`main_ground_truth_plots.R`. These source `11_19_helper_functions.R` and carry their
settings inline. Current for Figure 2 and several supplementary tables.

**December 2025 lineage** — `12_7_filtering_analysis.py` and
`12_19_gt_vs_phylo_downsamples.R`. Current for all of Figure 6, Supplementary
Figures 2 and 4, and Supplementary Table 7.

**Generalized lineage** — `run_figures.R` driven by files in `code/scripts/configs/`,
using `figure_config.R`, `figure_plot_helpers.R` and `bridging_plot_helpers.R`.
One driver covers Figures 3, 4 and 5 across the main analysis and both sensitivity
analyses. Configuration is data, not code: see `configs/main_rho.R`.

Where more than one lineage could produce a figure, the superseded script has been
moved to `code/scripts/superseded/`.

Separate from all three is the **Python simulation-plotting pipeline** —
`run_diagnostics.py` for one simulation and `run_summary_figures.py` for a set,
over a shared table and style layer. It never touches the bridging estimates;
it describes the simulated epidemic and network the rest of the analysis runs
on. `code/scripts/README.md` lays it out, with a schematic.

## Where each paper item comes from

### Main text

| item | script |
|---|---|
| Figure 1 | not generated — drawn by hand; `figures/schematics/figure_01.tif` |
| Figure 2 | `main_ground_truth_plots.R` |
| Figure 3 | `run_figures.R` with `configs/main_rho.R` |
| Figure 4 | `run_figures.R` with `configs/main_rho.R` |
| Figure 5 | `run_figures.R` with `configs/main_rho.R` |
| Figure 6A, 6B | `12_19_gt_vs_phylo_downsamples.R` → `06_combined_rho05_downsampling_dunn` |
| Figure 6C | `12_19_gt_vs_phylo_downsamples.R` → `04_downsamples_by_proportion_rho05` |
| Figure 7 | not generated — drawn by hand; `figures/schematics/figure_07.tif` |

Figure 5 is written in five layouts and two regression orientations. The orientation
suffix names where ground truth sits: `gt_xaxis` is `lm(phylo ~ gt)` and is the
published orientation; `gt_yaxis` is `lm(gt ~ phylo)`.

### Supplementary figures

| item | script |
|---|---|
| S1 | `11_22_gt_vs_phylo_allseq.R` |
| S2 | `12_19_gt_vs_phylo_downsamples.R` → `05_dunn_heatmap_colored_labels` |
| S3 | `pairwise_overlay_figure.py` → `pairwise_overlay_ovals` |
| S4 | `12_19_gt_vs_phylo_downsamples.R` → `01_downsamples_unified` |
| S5 | not generated — drawing; `figures/schematics/pipeline_main_analysis_2026-12-19e.pdf` |
| S6–S12 | `run_summary_figures.py`, driving `summary_figures.py`, `matching_figures.py` and the table layer; output in `figures/summary_figures/` |
| S13, S17 | `prop_hi_ground_truth_plots.R`, `behav_prop_ground_truth_plots.R` |
| S14–S16 | `run_figures.R` with `configs/sens_prop_hi.R` |
| S18–S20 | `run_figures.R` with `configs/sens_behav_prop.R` |

### Supplementary tables

| item | script |
|---|---|
| T1 | `main_ground_truth_plots.R` |
| T2 | `11_19_phylo_vs_gt_master_table.R` (requires `11_19_helper_functions.R`); the median and IQR column from `ground_truth_iqr_table.R` |
| T3 | `run_figures.R` with `configs/main_rho.R` |
| T4, T12 | prose — not generated |
| T5, T6 | `11_19_downsampling_kw_dunn_analysis.R` |
| T7 | `12_7_filtering_analysis.py` → `output/main_analysis_rho/MASTER_filtering_aggregated.csv` |
| T8, T9, T11 | parameter JSONs in `code/parameters/` |
| T10 | `estimate_gcnyc_substitution_params.sh`, `run_gcnyc_params.sbatch`, `extract_iqtree_params.py`, `count_constant_sites.py` |
| T13–T18 | the sensitivity scripts above |

## One script that cannot be run from a clone

`12_7_filtering_analysis.py` reads the per-simulation pipeline output — fifty
simulation directories, each holding `filtering/filtering_summary.csv` and
`filtering/dates.txt`. That tree lives on the cluster and is far too large to
commit, so the script will not run here no matter how its paths are set.

It ships as the provenance record for `MASTER_filtering_aggregated.csv`, which **is**
committed. That file is what `12_19_gt_vs_phylo_downsamples.R` reads, so Figure 6C
and Supplementary Table 7 are reproducible from this repository without cluster
access. Point `RUN_DIR` at the pipeline output to regenerate it.

## The TreeTime mugration example

`output/treetime_mugration_example/` holds the unmodified output of a single
TreeTime `mugration` run — `confidence.csv`, `annotated_tree.nexus` and
`GTR.txt`, exactly as TreeTime wrote them. It is there so the format and the
typical confidence structure of the ancestral-state reconstruction step can be
inspected directly, since that step runs inside the pipeline and its output is
not otherwise visible.

The run is from the `prop_hi` sensitivity analysis, not the main analysis, and
was chosen as representative rather than because it differs from the others.
[output/treetime_mugration_example/README.md](output/treetime_mugration_example/README.md)
gives the replicate, the sampling scheme and the grouping.

## Sequence evolution parameters

The substitution parameters used to simulate sequence evolution are reported
alongside parameters estimated from a comparable published dataset: the New York
City *N. gonorrhoeae* collection of Mortimer et al. (2021), whose SNP alignment
and tree are public. These are **not** a recovery of the values used here — they
are an independent estimate from real data, reported as such, because the
original provenance of the simulation's own values could not be established.

Four scripts do it, all in `code/scripts/`:

| script | what it does |
|---|---|
| `estimate_gcnyc_substitution_params.sh` | the driver — fits GTR rates, base frequencies and gamma rate heterogeneity on the published alignment with the published topology held fixed |
| `run_gcnyc_params.sbatch` | runs that driver on the cluster |
| `count_constant_sites.py` | counts the invariant sites a SNP-only alignment leaves out, which the fit needs |
| `extract_iqtree_params.py` | pulls the fitted values out of the IQ-TREE report |

The driver downloads nothing. Its three inputs — the reference genome from NCBI
and the alignment and tree from the GC_NYC repository — are fetched first and
verified against known sha256 values before use;
[code/scripts/DOWNLOAD_INPUTS.md](code/scripts/DOWNLOAD_INPUTS.md) gives the
commands, the expected sizes and hashes, and what each file is. The driver
refuses to start if its output directory already exists, and writes a manifest
of input hashes, tool versions and fitted parameters. The resulting values are
Supplementary Table 10.

## Known gaps

Stated plainly so that a reader does not go looking for things that are not here.

- **The three schematics have no producing script here.** Figures 1 and 7 were
  drawn in PowerPoint; Supplementary Figure 5 is a vector drawing, committed as
  both SVG and PDF. The files are in `figures/schematics/`; nothing in this
  repository generates them.
- **The per-simulation diagnostic figures are not committed.** `run_diagnostics.py`
  is here and runs on any of the ten committed simulations, but its output is not
  checked in; only the across-simulation summary figures are.
- **The simulations themselves cannot be regenerated from this repository.** The
  ten under `output/summary_figure_simulations/` are committed as the gzipped
  tables the plotting pipeline reads, not as the full simulation output. Running
  the simulator again needs the cluster workflows in `code/snakefiles/`.
- **Seq-Gen and LSD2** are invoked through absolute paths to binaries compiled from
  source in lab storage. See [environment/README.md](environment/README.md).

## Software versions

Both software stacks are recorded in [environment/](environment/):

- `environment-cluster.yml` — a full conda export of the `phylo` environment the
  Snakemake workflows use, with the packages the pipeline calls listed first.
- `requirements-local.txt` and `R-packages-local.tsv` — the local machine that
  produced the figures and tables.

| tool | version |
|---|---|
| Python | 3.13.7 (cluster), 3.13.5 (local) |
| R | 4.5.1 |
| Snakemake | 9.13.4 |
| Seq-Gen | 1.3.5 |
| IQ-TREE | 3.0.1 |
| TreeTime | 0.11.4 |

## License

MIT — see [LICENSE](LICENSE).

The authors do not consent to the use of this code or its outputs for training
machine learning models. This is a statement of preference and is not a term of the
license.
