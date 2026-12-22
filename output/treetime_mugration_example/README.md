# TreeTime mugration — representative output

This directory holds the unmodified output of a single TreeTime `mugration` run,
deposited as a worked example of the ancestral-state reconstruction step described
in the Methods. It is provided so that the format and typical confidence structure
of that step can be inspected directly.

## Which run this is

**This example comes from a sensitivity analysis, not from the main analysis.**

| | |
|---|---|
| analysis | `prop_hi` sensitivity |
| proportion high activity | 0.075 |
| replicate | 005 |
| sampling scheme | all sequences, complete |
| grouping | MSMW / MSM |

Original location on the Harvard FASRC cluster:

```
/n/netscratch/grad_lab/Lab/mkline/bridging_project/revisions/output/
  prop_hi_sens/phylo_output/0.075_005/filtering/full_sequences/complete/msmw_msm
```

This replicate was chosen as a representative example, not because it differs from
the others.

## Contents

Every file here is exactly as TreeTime wrote it. Nothing has been filtered,
reformatted, or summarized.

| file | what it is |
|---|---|
| `confidence.csv` | per-node posterior probability for each inferred state |
| `annotated_tree.nexus` | input tree with inferred states attached to nodes |
| `GTR.txt` | the fitted migration-rate model |

TreeTime encodes the states as single letters. `GTR.txt` records the mapping, which
for this run is:

| letter | state |
|---|---|
| `A` | MSMW / MSM |
| `B` | WSM / MSW |
| `C` | unassigned |

The columns of `confidence.csv` use these same letters.

`confidence.csv` sha256, recorded 2026-11-29:

```
886a10d204664324a3cac9d4b3d404a2110216a8ac1b3026e864a3fe21c398b9
```

## Scale

For context on the size of one such run: this reconstruction covers 80,299 nodes —
34,160 internal nodes and 46,139 tips.

## How it was produced

See the Methods for the full pipeline. The mugration step runs on the time-calibrated
tree for each simulation, sampling scheme and population grouping; this directory is
the output for one such combination.
