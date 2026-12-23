# figures/schematics/

Three figures that are drawings rather than results. They sit apart from the
rest of `figures/` because everything else there is written by a script and
accounted for by a manifest in `provenance/`, and the rule that every file
under `figures/` regenerates would otherwise stop being true.

| manuscript item | file |
|---|---|
| Figure 1 | `figure_01.tif` |
| Figure 7 | `figure_07.tif` |
| Supplementary Figure 5 | `pipeline_main_analysis_2026-12-19e.pdf` |

Figures 1 and 7 were drawn in PowerPoint. The TIFFs here are the files that
went to the journal, at print resolution — 18 MB and 27 MB. They are most of
this repository's size. A replacement is stored in full rather than as a
difference, so a revised figure should go in as one considered commit rather
than a series of attempts.

Supplementary Figure 5 is here in two forms:
`pipeline_main_analysis_2026-12-19e.svg` is the drawing itself — vector, and
the master copy — and the PDF is that SVG on a 7.5 × 9.0081 inch page, which is
the version in the manuscript. The `2026-12-19e` is the drawing's revision,
kept because the published figure refers to it by that name.

## What Supplementary Figure 5 shows

The main analysis pipeline, from simulation through to the two MASTER result
tables. It stops there deliberately: an earlier revision carried a band for the
figures, which implied the pipeline produces the whole figure set, and it does
not — Figure 2, Figure 6 and several supplementary figures come from elsewhere.
The band was removed rather than qualified.
