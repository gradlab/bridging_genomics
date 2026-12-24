# code/

Everything that runs, split by where it runs.

| directory | what it holds |
|---|---|
| `scripts/` | analysis, figure and table scripts, plus the Python modules the cluster workflows call |
| `snakefiles/` | Snakemake workflows: simulation, the phylogenetic pipeline, the parameter sweeps |
| `parameters/` | the parameter JSONs a simulation was run with |

Each has its own README.

## Where things run

The cluster runs the more computationally-intensive components: multiple
simulations each with the individual-based model (partnership formation and
transmission), transmission trees, simulated sequence evolution along them,
phylogenies, and ancestral state reconstruction. Each run ends in a set of
per-simulation tables, and those are aggregated into the `MASTER_*.csv` files
under `output/`.

The rest can be run locally: the figures and tables in the paper, read from
those MASTER files.

The MASTER files are all present, so the second half is reproducible from a
clone with no HPC access. The per-simulation output behind them is too large to
commit, so the first half is not reproducible here — the workflows are included
as the record of how it ran.

The one exception is `output/summary_figure_simulations/`: ten simulations'
tables, gzipped, so the supplementary summary figures can be regenerated from
committed data like everything else.

## Running anything

Scripts expect to be run from their own directory. See
[scripts/README.md](scripts/README.md) and
[snakefiles/README.md](snakefiles/README.md).

Every script that produces a figure or a table writes a manifest to
`provenance/` recording what it read, what it wrote, and the versions in use.
