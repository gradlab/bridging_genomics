# figures/ground_truth_bridging/

Bridging measured directly from the simulated partnership network, with no
sequences involved. Three analyses write here, so the filenames carry the
analysis as a prefix.

| Prefix | Script | Figure |
|---|---|---|
| `gt_` | `main_ground_truth_plots.R` | Figure 2 |
| `prop_hi_` | `prop_hi_ground_truth_plots.R` | Supplementary Figure 13 |
| `behav_prop_` | `behav_prop_ground_truth_plots.R` | Supplementary Figure 17 |

The two sensitivity versions are built the same way as the main one, on the
parameter each sweeps rather than on ρ.

## The three panels

`01_*_bridging_scatter` is the per-replicate scatter, `02_*_bridging_summary`
the summary with error bars, and `03_*_bridging_combined` the two together.

The main analysis writes PNG and TIFF. The two sensitivity analyses write
TIFF, plus a `_large` TIFF of panels 01 and 02 at a bigger canvas. There is no
`_large` version of the main-analysis panels; nothing writes one.

## Running them

From `code/scripts/`:

```bash
Rscript main_ground_truth_plots.R
Rscript prop_hi_ground_truth_plots.R
Rscript behav_prop_ground_truth_plots.R
```

Tables go to `output/tables/ground_truth_bridging/` under the same prefixes.
The three manifests are filed separately, under `ground_truth_bridging`,
`prop_hi_ground_truth` and `behav_prop_ground_truth`.
