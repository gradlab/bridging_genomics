# figures/gt_vs_phylo_allseq/

**Supplementary Figure 1**: ground truth against the phylogenetic estimate
with all sequences, before any downsampling.

```bash
cd code/scripts
Rscript 11_22_gt_vs_phylo_allseq.R
```

`00_allseq_3panel_comparison` is the figure, as PNG and TIFF.
`plot_3panel_allseq.rds` is the same plot saved as a ggplot object, so the
panel can be picked up by another script without being redrawn.

The manifest is `provenance/gt_vs_phylo_allseq__RUN_INFO.txt` and the tables
are in `output/tables/gt_vs_phylo_allseq/`.

The downsampled counterpart is `figures/gt_vs_phylo_downsamples/`.
