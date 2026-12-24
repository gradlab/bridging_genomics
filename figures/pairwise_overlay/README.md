# figures/pairwise_overlay/

**Supplementary Figure 3**: the pairwise significance pattern from
Supplementary Figure 2 drawn on top of the ρ = 0.5 panel of Figure 4, so the
comparison that is significant can be read against the estimate it applies to.

```bash
cd code/scripts
python3 -I pairwise_overlay_figure.py
```

`pairwise_overlay_ovals` is the published figure. `pairwise_overlay_brackets`
is the same content with a different connector glyph, kept as the alternate
that was not used. Both are written as PNG and PDF.

The connectors are drawn in three styles by how often a pair collapses:
solid for never, dash-dot for sometimes, dotted for always.

## What it reads

Four tables from `output/tables/gt_vs_phylo_downsamples/`: the Dunn and
Kruskal-Wallis results, the downsamples plot data and the downsamples ground
truth. All four are committed, so this runs from a clone.

The panel itself is the 100% coverage condition at ρ = 0.5, with the `all`
population excluded. The connectors pool across coverage levels, so a pair can
read differently in the pooled set than in this panel alone; the manifest
records the two pairs where that happens.

## Where its output goes

The same split the R drivers use:

| File | Goes to |
|---|---|
| `pairwise_overlay_ovals.*`, `pairwise_overlay_brackets.*` | this directory |
| `pairwise_collapse_table.csv` | `output/tables/pairwise_overlay/` |
| `PAIRWISE_OVERLAY_MANIFEST.json` | `provenance/` |

A rerun overwrites its own previous output, as every other figure script here
does.

The manifest records the sha256 of the script, of `figure_style.py` and of all
four inputs, so a figure here can be traced back to what produced it.
