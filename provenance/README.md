# provenance/

One file per analysis run, recording how that run's figures and tables were
produced. A run writes into two trees — `figures/` and `output/tables/` — so
its record belongs to neither, and lives here instead.

## Naming

```text
<tag>__RUN_INFO.txt
```

The tag is the analysis tag from the run's config (`code/scripts/configs/`),
so the manifest for `main_rho` is `main_rho__RUN_INFO.txt`. Tags are unique
across the repository: two runs may not share one, because they would then
write the same file.

## What a manifest records

| section | contents |
|---|---|
| header | the analysis tag, and when the run finished |
| CODE | every script that ran, with its sha256 |
| CONFIGURATION | the settings as resolved, including defaults not written in the config |
| INPUTS | each input file read, with its size and sha256 |
| DATA AS LOADED | row counts and the grouping levels actually found |
| ENVIRONMENT | R version, platform, and the version of every package used |
| OUTPUTS | every file written, with its sha256 |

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
