# code/scripts/

Everything that runs on a workstation. The cluster side lives in
`code/snakefiles/`.

Scripts here **expect to be run from this directory**. Each sets
`ROOT <- "../.."` (R) or resolves paths against its own location (Python), so
`Rscript main_ground_truth_plots.R` works and
`Rscript code/scripts/main_ground_truth_plots.R` does not.

Every script that produces analysis output writes a provenance manifest to
`provenance/`. See `provenance/README.md`.

---

## The simulation summary figure plotting pipeline

The simulation figures have two entry points, one for a single simulation and
one for a set. Both read the same five tables and share the same table and
style layers.

A schematic of it is in `figures/schematics/`, as
[SVG](../../figures/schematics/pipeline_main_analysis_2026-12-19e.svg) and
[PDF](../../figures/schematics/pipeline_main_analysis_2026-12-19e.pdf).

The schematic predates `sim_io.py`, which now sits in the shared layer:
`run_summary_figures.py`, `matching_figures.py` and `s6_degree_table.py` take
every input path from it, so a simulation stored as `.csv.gz` reads exactly
like one stored as `.csv`.

### Running it

One simulation, for diagnostics:

```bash
python3 -I run_diagnostics.py --sim ../../output/summary_figure_simulations/0.5_009
```

The supplementary summary figures S1-S6, across all ten simulations:

```bash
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

`--fig-dir`, `--tab-dir` and `--manifest-dir` are optional. Left out,
everything lands under `--out` in one directory, which is convenient for an
ad-hoc run; the repository keeps figures, tables and manifests apart, so the
command above sets all three.

### The layers underneath

`figure_style.py` is the only place figure style is decided: fonts, sizes,
geometry, legend placement.

The table layer computes every number the figures draw; nothing in it plots.
`epidemiology_tables.py` holds incidence and prevalence,
`partnership_tables.py` partnership counts and durations,
`concurrency_tables.py` same-day concurrency, `rolling_concurrency_tables.py`
the same across a sweep of window widths, and `s6_degree_table.py` the degree
distribution behind Supplementary Figure 6.
`aggregate_across_simulations.py` turns the per-simulation tables into the
across-simulation ones.

The figure layer draws them: `diagnostic_figures.py` for one simulation,
`summary_figures.py` for S1-S6, `matching_figures.py` for the seeker and
partner matching figures.

`sim_io.py` resolves a simulation's input paths and hashes their contents.

---

## The ground truth bridging figures

Bridging measured directly from the simulated partnership network, with no
sequences involved. `main_ground_truth_plots.R` produces **Figure 2**. Each
sensitivity analysis has its own copy of that figure, built the same way on
the swept parameter: `prop_hi_ground_truth_plots.R` produces
**Supplementary Figure 13**, and `behav_prop_ground_truth_plots.R` produces
**Supplementary Figure 17**.

```bash
Rscript main_ground_truth_plots.R
Rscript prop_hi_ground_truth_plots.R
Rscript behav_prop_ground_truth_plots.R
```

`ground_truth_iqr_table.R` supplies the "Median Ground Truth (IQR)" column of
Supplementary Table 2, for all three bridging measures. The rest of that table
comes from `11_19_phylo_vs_gt_master_table.R`. It summarizes a file the main
run already wrote, so it changes no figure and needs no re-run of anything
else. Unlike the scripts above it writes no manifest, and its output is not
committed.

The two sensitivity scripts call `create_bridging_plots_grouped` in
`bridging_plot_helpers.R`, which is agnostic to which parameter was swept: the
column, its levels, the axis labels and the legend title are all arguments, so
the two differ from each other only in constants. `main_ground_truth_plots.R`
sits outside that generalization, on `create_bridging_plots_single` in
`11_19_helper_functions.R`.

`prop_hi_plot_helpers.R` is a deprecation shim left from a 2026-11-18 rename.
Nothing in the repository sources it.

---

## The phylogenetic bridging figures — Figures 3, 4 and 5

Bridging estimated from sequences and compared against the ground truth.
`run_figures.R` is the driver for the main and sensitivity analyses. It takes
a config from `configs/` and writes a full set of figures and tables plus a
manifest.

```bash
Rscript run_figures.R configs/main_rho.R
Rscript run_figures.R configs/sens_prop_hi.R
Rscript run_figures.R configs/sens_behav_prop.R
```

`run_figures_shared.R` runs several analyses on shared axes, so panels from
different analyses can be compared directly:

```bash
Rscript run_figures_shared.R configs/meta_all_analyses.R
Rscript run_figures_shared.R configs/meta_sensitivities.R
```

`figure_config.R` defines the config contract and the path and hash helpers.
`figure_plot_helpers.R` holds the plotting and regression functions both
drivers call.

---

## Standalone statistical analyses

Each is run on its own, from this directory, and writes its own manifest.

| script | produces |
|---|---|
| `11_19_phylo_vs_gt_master_table.R` | absolute and relative differences |
| `11_19_downsampling_kw_dunn_analysis.R` | downsampling Kruskal-Wallis and Dunn tests |
| `11_19_rho_kw_tests.R` | Kruskal-Wallis across rho |
| `11_22_gt_vs_phylo_allseq.R` | ground truth against phylogenetic, all sequences |
| `12_19_gt_vs_phylo_downsamples.R` | the same across downsampling schemes, and Supplementary Figure 2 |

`11_19_helper_functions.R` holds functions these call.

---

## Cluster-side scripts

Several scripts here run on the cluster rather than locally, driven by the
snakefiles in `code/snakefiles/`. They are kept with the rest of the code
rather than split off, so the pipeline reads as one thing.

`10_16_core_sim.py` runs a simulation. `10_21_build_hybrid_transmission_tree.py`,
`10_26_infection_filtering_downsampling.py`, `10_27_extract_tip_dates.py` and
`10_27_extract_tip_states.py` prepare its output for phylogenetic inference.
`10_30_ground_truth_bridging.py` computes bridging from the simulated network
and `10_30_treetime_bridging.py` from the ancestral state reconstruction;
`10_30_sampled_bridging.py` is also here.
`11_7_aggregate_all_bridging_results.py` and `12_7_filtering_analysis.py`
aggregate across runs into the `MASTER_*.csv` files under
`output/main_analysis_rho/`.

`10_30_seed_selector.py` picks the simulations the main analysis runs on, from
a parameter sweep. `run_prop_hi_screen.py` and `run_sensitivity_screen.py`
drive the two sensitivity sweeps.

These read a simulation's tables uncompressed, as the simulator writes them.
Only the summary-figure pipeline reads the gzipped copies committed under
`output/summary_figure_simulations/`.

---

## One-off utilities

Run by hand, usually once, on their way to something else.

`count_constant_sites.py` and `extract_iqtree_params.py` support recovering
the evolutionary parameters; `estimate_gcnyc_substitution_params.sh` and
`run_gcnyc_params.sbatch` drive that on the cluster.
`create_full_sequences_downsamples.py` and `sensitivity_create_full_sequences.py`
build the sequence sets phylogenetic inference runs on.
`sensitivity_analysis_seed_selector.py` picks seeds for a sensitivity sweep and
`aggregate_analysis_results.py` collects results from a sweep still running.
`10_17_infection_behavior_classification_analysis.py` and
`10_17_single_lineage_test_script.py` are the screens a candidate simulation has
to pass. `interpret_json_parameters.py` prints a parameter file in readable
form. `pairwise_overlay_figure.py` produces Supplementary Figure 3, which draws
Supplementary Figure 2's significance pattern on top of the ρ = 0.5 panel of
Figure 4.

`10_20_plotting_script.py` and `10_20_plotting_script_split.py` are the earlier
diagnostic plotters, kept because the simulations were first looked at through
them. `diagnostic_figures.py` replaced them.

Two `.backup` files sit beside `10_21_build_hybrid_transmission_tree.py`, and
`selection_summary.csv` records which simulations the seed selector chose.

---

## superseded/

Scripts that were committed, ran at some point, and have been replaced. They
are kept because they are part of the record, not because they should be run.
Nothing in the current pipeline calls them.

---

## Environment

`environment/` records the R and Python package versions. Every manifest also
records the interpreter and package versions in use for that particular run,
which is the more reliable account of what produced a given output.
