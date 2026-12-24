# figures/summary_figures/

The supplementary summary figures: what the simulated epidemic and network
look like, across the ten simulations the main analysis runs on. These
describe the simulations the rest of the analysis is built on; none of them
involves a bridging estimate.

```bash
cd code/scripts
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

The ten simulations are committed, gzipped, under
`output/summary_figure_simulations/`, so this is reproducible from a clone.

## What each file is

| File | What it shows |
|---|---|
| `S1_incidence` | incidence over time, by group and overall |
| `S2_prevalence` | prevalence over time, by symptom status and overall |
| `S3_partnerships` | active partnerships over time |
| `S4_durations` | partnership durations, steady and casual |
| `S5_partner_counts` | the partner-count distribution |
| `S6_degree` | the degree distribution |
| `M2_matching_summary` | seeker and partner matching |

Each is written as PNG and PDF.

**The file names are not the supplement's numbering.** These were named S1-S6
when the pipeline was written; the supplement numbers them S6-S12. The root
README maps paper items to scripts.

## Time windows

The time-series figures span days 2,000 to 15,649 — everything after the
partnership burn-in — with the transmission burn-in shaded at the left. The
degree table in `output/tables/summary_figures/` instead covers the final
3,650 days, the observation period. The two spans are why a figure and a
table over the same quantity can give different numbers.

## Manifests

Two, both in `provenance/`: `SUMMARY_FIGURES_MANIFEST.txt` and
`S6_DEGREE_TABLE_MANIFEST.txt`. They are named for what they record rather
than for a tag, unlike the R runs. Both are written by the one command above.

`run_diagnostics.py` is the matching entry point for a single simulation. Its
output is not committed.
