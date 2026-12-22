#!/usr/bin/env python3
"""
Create the complete full_sequences dataset — NO DOWNSAMPLING
=============================================================

Revision / sensitivity-analysis variant of create_full_sequences_downsamples.py.

MK's original hardcodes the downsampling grid:

    downsample_rates = [0.5, 0.25, 0.1, 0.05, 0.04, 0.03, 0.02, 0.01]
    n_replicates = 10

with no flag to disable it, so for a no-downsampling analysis it would write
~450,000 sequences across 80 datasets per simulation that nothing would read.
This version keeps the "complete" branch verbatim and omits the downsampling
block entirely.

DIFFERENCES FROM create_full_sequences_downsamples.py
-----------------------------------------------------
1. No downsampling. One dataset out: the complete full_sequences set.
2. **Writes its own summary file** instead of appending to
   `filtering_summary.csv`. Appending created an ordering dependency on
   10_26 having finished; a separate fragment that Snakemake combines later
   removes the race and lets both rules run in parallel.
3. Explicit paths via argparse rather than reconstructing them from
   output_base + sim_id, so Snakemake can declare real inputs and outputs.
4. **Fails loudly on poor sequence matching.** The original silently dropped
   unmatched infections; this one reports the rate and exits non-zero below a
   threshold, so a broken match is an error rather than a quietly empty FASTA.

The infection filter, the matching-key construction and the output file layout
are unchanged, so the dataset produced is identical to the original's
"complete" output.

USAGE
-----
  python sensitivity_create_full_sequences.py \\
      <sim_dir> <sequences_fasta> <filtering_dir> \\
      [--summary-file FILE] [--min-match-rate 0.99]
"""

import argparse
import json
import os
import sys

import pandas as pd
from Bio import SeqIO


def load_base_infections(sim_dir):
    """Post-burn-in, non-superseded, sampled infections — the 'all' population."""
    transmission_df = pd.read_csv(os.path.join(sim_dir, "transmission_df.csv"))

    with open(os.path.join(sim_dir, "parameters_used.json")) as f:
        params = json.load(f)
    tracking_start_day = (params["simulation"]["partnership_burnin_days"]
                          + params["simulation"]["transmission_burnin_days"])

    base_infections = transmission_df[
        (transmission_df["day_of_transmission"] >= tracking_start_day)
        & (transmission_df["superseded_simultaneous"] == False)   # noqa: E712
        & (transmission_df["day_of_sampling"].notna())
    ].copy()

    print(f"  tracking start day : {tracking_start_day}")
    print(f"  full sequences     : {len(base_infections)} infections")
    return base_infections


def build_sequence_index(fasta_file):
    """Map 'node_samplingday' -> SeqRecord.

    FASTA ids are node_samplingday_episode; the episode number is dropped
    because a node cannot have two infections ending on the same absolute day.
    Unchanged from the original, but collisions are now reported.
    """
    sequences = list(SeqIO.parse(fasta_file, "fasta"))
    seq_dict = {}
    collisions = 0
    for seq in sequences:
        parts = seq.id.split("_")
        if len(parts) >= 2:
            key = f"{parts[0]}_{parts[1]}"
            if key in seq_dict:
                collisions += 1
            seq_dict[key] = seq

    print(f"  sequences loaded   : {len(sequences)}")
    if collisions:
        print(f"  WARNING: {collisions} duplicate node_samplingday keys — "
              f"later sequences overwrote earlier ones", file=sys.stderr)
    return seq_dict


def write_dataset(infections_df, seq_dict, dataset_dir, min_match_rate):
    """Match infections to sequences and write infections.csv + sequences.fasta."""
    os.makedirs(dataset_dir, exist_ok=True)

    infections_df = infections_df.copy()
    infections_df["matching_key"] = (
        infections_df["infectee_node"].astype(str) + "_"
        + infections_df["day_of_sampling"].astype(int).astype(str)
    )

    matched_sequences = []
    matched_ids = []
    for _, row in infections_df.iterrows():
        seq = seq_dict.get(row["matching_key"])
        if seq is not None:
            matched_sequences.append(seq)
            matched_ids.append(row["transmission_id"])

    n_want = len(infections_df)
    n_got = len(matched_sequences)
    rate = (n_got / n_want) if n_want else 0.0
    print(f"  matched            : {n_got}/{n_want}  ({rate:.4f})")

    # The original dropped unmatched infections silently. Fail instead.
    if n_want == 0:
        print("ERROR: no infections to match", file=sys.stderr)
        sys.exit(1)
    if rate < min_match_rate:
        print(f"ERROR: match rate {rate:.4f} is below --min-match-rate "
              f"{min_match_rate}. Refusing to write a partial dataset.",
              file=sys.stderr)
        sys.exit(1)

    infections_file = os.path.join(dataset_dir, "infections.csv")
    fasta_out = os.path.join(dataset_dir, "sequences.fasta")

    infections_df[infections_df["transmission_id"].isin(matched_ids)] \
        .to_csv(infections_file, index=False)
    SeqIO.write(matched_sequences, fasta_out, "fasta")

    return n_got, infections_file, fasta_out


def main():
    ap = argparse.ArgumentParser(
        description="Create the complete full_sequences dataset (no downsampling)")
    ap.add_argument("sim_dir", help="Simulation output directory")
    ap.add_argument("sequences_fasta", help="Full alignment from Seq-Gen")
    ap.add_argument("filtering_dir", help="Filtering directory (sibling of the "
                                          "population directories 10_26 writes)")
    ap.add_argument("--summary-file", default=None,
                    help="Summary CSV to write (default: "
                         "<filtering_dir>/full_sequences_summary.csv)")
    ap.add_argument("--min-match-rate", type=float, default=0.99,
                    help="Fail if fewer than this fraction of infections match a "
                         "sequence (default: 0.99)")
    args = ap.parse_args()

    summary_file = args.summary_file or os.path.join(
        args.filtering_dir, "full_sequences_summary.csv")

    print("Creating complete full_sequences dataset (no downsampling)")
    print(f"  sim dir            : {args.sim_dir}")
    print(f"  alignment          : {args.sequences_fasta}")

    base_infections = load_base_infections(args.sim_dir)
    seq_dict = build_sequence_index(args.sequences_fasta)

    dataset_dir = os.path.join(args.filtering_dir, "full_sequences", "complete")
    n_seq, infections_file, fasta_file = write_dataset(
        base_infections, seq_dict, dataset_dir, args.min_match_rate)

    # Same schema as 10_26's filtering_summary.csv, so the two combine cleanly.
    pd.DataFrame([{
        "population": "all",
        "dataset": "full",
        "downsample_rate": "100pct",
        "replicate": "full_sequences",
        "n_infections": len(base_infections),
        "n_sequences": n_seq,
        "infection_file": infections_file,
        "fasta_file": fasta_file,
    }]).to_csv(summary_file, index=False)

    print(f"  summary            : {summary_file}")
    print("Done.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
