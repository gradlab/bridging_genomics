"""Reading a simulation's input tables, gzipped or not.

The ten simulations behind S1-S6 are about 250 MB as plain CSV and about 29 MB
gzipped, so the repository stores them compressed. Three modules load them --
run_summary_figures.py, matching_figures.py and s6_degree_table.py -- and all
three used to name the .csv files directly. That is the whole reason this
module exists: one definition, so the three cannot drift apart.

Nothing here changes what is computed. pandas.read_csv infers compression from
the extension, so a caller that takes its path from sim_input() needs no
branch of its own.
"""
from __future__ import annotations

import gzip
import hashlib
import os

# The tables a simulation directory holds. Not every consumer wants all of
# them: the summary driver reads the first three, matching_figures also reads
# seeker_df and unmatched_df.
SIM_TABLES = ("edge_df", "transmission_df", "nodes_df",
              "seeker_df", "unmatched_df")


def sim_input(sim, name):
    """Path to one of a simulation's input tables.

    Prefers <name>.csv.gz, falls back to <name>.csv, so a working directory
    holding the uncompressed originals still runs unchanged.
    """
    gz = os.path.join(str(sim), f"{name}.csv.gz")
    plain = os.path.join(str(sim), f"{name}.csv")
    if os.path.exists(gz):
        return gz
    if os.path.exists(plain):
        return plain
    raise FileNotFoundError(
        f"{sim}: found neither {name}.csv.gz nor {name}.csv. "
        f"Expected the simulation's input tables in {sim}/."
    )


def sha256(path):
    """Hash a file's CONTENT, transparently decompressing .gz.

    Hashing the compressed bytes would make every recorded input hash disagree
    with the manifest of the run that produced the published figures, for no
    reason but the storage format. Hashing the content keeps the two directly
    comparable: the same simulation gives the same hash whether it sits on disk
    as .csv or .csv.gz.

    gzip also embeds a timestamp, so compressed bytes are not stable even
    across two compressions of the same file. Content hashing sidesteps that.

    Applied to any file, not just simulation inputs, so a manifest can use this
    throughout and have one rule rather than two.
    """
    h = hashlib.sha256()
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()
