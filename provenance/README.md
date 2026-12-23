# provenance/

One file per analysis run, recording how that run's figures and tables were
produced. A run writes into two trees — `figures/` and `output/tables/` — so
its record belongs to neither, and lives here instead.

## Naming

```text
<tag>__RUN_INFO.txt
```

For a config-driven run the tag is the analysis tag from the run's config
(`code/scripts/configs/`), so the manifest for `main_rho` is
`main_rho__RUN_INFO.txt`. For a standalone script the tag is set in the
script's own `write_run_manifest()` call. Tags are unique across the
repository: two runs may not share one, because they would then write the
same file.

## Two writers, one format

| writer | used by |
|---|---|
| `init_outputs()` in `code/scripts/figure_plot_helpers.R` | `run_figures.R` and `run_figures_shared.R` |
| `write_run_manifest()` in `code/scripts/run_manifest.R` | every standalone analysis script |

Both produce the same sections, so a manifest reads the same whichever wrote
it. The config-driven form additionally records CONFIGURATION and DATA AS
LOADED, which only a config run has.

## What a manifest records

| section | contents |
|---|---|
| header | the analysis tag, and when the run finished |
| CODE | every script that ran, with its sha256 |
| CONFIGURATION | the settings as resolved, including defaults not written in the config |
| SETTINGS | for a standalone script, the parameters it held fixed or swept |
| INPUTS | each input file read, with its size and sha256 |
| DATA AS LOADED | row counts and the grouping levels actually found |
| ENVIRONMENT | R version, platform, and the version of every package used |
| OUTPUTS | every file written, with its sha256 |

A standalone script lists as OUTPUTS only the files whose modification time is
at or after the moment that run began. Several scripts write into the same
directory — `figures/ground_truth_bridging/` holds output from three of them —
so a plain listing would claim another script's files as this run's work.

A manifest is written only when a run completes. A run that fails partway
leaves none, which is the honest signal.

## Paths

Every path is written relative to the repository root, so a manifest means the
same thing in any clone. A path outside the repository appears as
`<outside repo>/filename` — named, but not located.

## Reproducing a run

The CODE and INPUTS hashes are what make a manifest useful: hash the files in
your own clone and compare. Identical hashes mean the same code read the same
data, so any difference in the output is yours to explain rather than the
repository's.

| manifest | command, run from `code/scripts/` |
|---|---|
| `main_rho__RUN_INFO.txt` | `Rscript run_figures.R configs/main_rho.R` |
| `sens_prop_hi__RUN_INFO.txt` | `Rscript run_figures.R configs/sens_prop_hi.R` |
| `sens_behav_prop__RUN_INFO.txt` | `Rscript run_figures.R configs/sens_behav_prop.R` |
| `shared_axes_all__RUN_INFO.txt` | `Rscript run_figures_shared.R configs/meta_all_analyses.R` |
| `shared_axes_sensitivities__RUN_INFO.txt` | `Rscript run_figures_shared.R configs/meta_sensitivities.R` |
| `ground_truth_bridging__RUN_INFO.txt` | `Rscript main_ground_truth_plots.R` |
| `prop_hi_ground_truth__RUN_INFO.txt` | `Rscript prop_hi_ground_truth_plots.R` |
| `behav_prop_ground_truth__RUN_INFO.txt` | `Rscript behav_prop_ground_truth_plots.R` |
| `downsampling_kw_dunn__RUN_INFO.txt` | `Rscript 11_19_downsampling_kw_dunn_analysis.R` |
| `kw_dunn_rho_tests__RUN_INFO.txt` | `Rscript 11_19_rho_kw_tests.R` |
| `gt_vs_phylo_allseq__RUN_INFO.txt` | `Rscript 11_22_gt_vs_phylo_allseq.R` |
| `gt_vs_phylo_downsamples__RUN_INFO.txt` | `Rscript 12_19_gt_vs_phylo_downsamples.R` |
| `absolute_relative_differences__RUN_INFO.txt` | `Rscript 11_19_phylo_vs_gt_master_table.R` |
