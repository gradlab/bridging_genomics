#!/usr/bin/env python3
"""Count the invariant sites missing from a SNP-only alignment.

    python3 -I count_constant_sites.py <reference.fasta> <snp_alignment.fasta> <out.json>

IQ-TREE's -fconst needs the number of constant A, C, G and T sites that were
dropped when the SNP alignment was made. We estimate:

    constant[base] = genome_count[base] - variable_columns_whose_majority_is[base]

Reads only. Writes one JSON file. Nothing is deleted or overwritten in place:
the caller puts <out.json> in a directory it has just created.
"""

import json
import sys
from collections import Counter


def read_single_fasta(path):
    """Return the concatenated sequence of a one-record FASTA, uppercased."""
    chunks = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                continue
            chunks.append(line.strip().upper())
    return "".join(chunks)


def read_fasta_records(path):
    """Yield (name, sequence) for a multi-record FASTA, uppercased."""
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].strip(), []
            else:
                chunks.append(line.strip().upper())
    if name is not None:
        yield name, "".join(chunks)


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    ref_path, aln_path, out_path = sys.argv[1:4]

    # --- the reference genome -------------------------------------------
    ref = read_single_fasta(ref_path)
    genome = Counter(ref)
    genome_len = len(ref)
    ref_acgt = {b: genome.get(b, 0) for b in "ACGT"}
    ref_other = genome_len - sum(ref_acgt.values())

    print(f"  reference length      : {genome_len:,}")
    for b in "ACGT":
        print(f"    {b}                   : {ref_acgt[b]:>10,}")
    if ref_other:
        print(f"    non-ACGT (ambiguous)  : {ref_other:>10,}")

    # --- the SNP alignment, one sequence at a time ----------------------
    # Per-column tallies, so we never hold a transposed copy in memory.
    ncols = None
    ntax = 0
    col_counts = None

    for _name, seq in read_fasta_records(aln_path):
        if ncols is None:
            ncols = len(seq)
            col_counts = [Counter() for _ in range(ncols)]
        elif len(seq) != ncols:
            sys.exit(
                f"ERROR: ragged alignment. Expected {ncols} columns, "
                f"got {len(seq)} for {_name!r}. Nothing written."
            )
        for j, base in enumerate(seq):
            if base in "ACGT":
                col_counts[j][base] += 1
        ntax += 1

    if not ntax:
        sys.exit("ERROR: no sequences read from the alignment. Nothing written.")

    print(f"  alignment             : {ntax:,} taxa x {ncols:,} sites")

    # Majority base per variable column.
    majority = Counter()
    undetermined = 0
    for counts in col_counts:
        if not counts:
            undetermined += 1
            continue
        majority[counts.most_common(1)[0][0]] += 1

    print("  variable columns by majority base:")
    for b in "ACGT":
        print(f"    {b}                   : {majority.get(b, 0):>10,}")
    if undetermined:
        print(f"    all-ambiguous columns : {undetermined:>10,}")

    # --- subtract --------------------------------------------------------
    constant = {}
    for b in "ACGT":
        c = ref_acgt[b] - majority.get(b, 0)
        if c < 0:
            sys.exit(
                f"ERROR: negative constant-site count for {b} "
                f"({ref_acgt[b]:,} in genome, {majority.get(b,0):,} variable). "
                "The alignment and reference do not match. Nothing written."
            )
        constant[b] = c

    print("  constant sites (-fconst):")
    for b in "ACGT":
        print(f"    {b}                   : {constant[b]:>10,}")
    print(f"  total constant        : {sum(constant.values()):>10,}")

    payload = {
        "reference_length": genome_len,
        "reference_acgt": ref_acgt,
        "reference_non_acgt": ref_other,
        "alignment_taxa": ntax,
        "alignment_sites": ncols,
        "variable_by_majority_base": {b: majority.get(b, 0) for b in "ACGT"},
        "all_ambiguous_columns": undetermined,
        "constant": constant,
        "fconst_string": ",".join(str(constant[b]) for b in "ACGT"),
        "approximation_note": (
            "Recombinant regions masked by Gubbins are counted here as constant "
            "sites. They were part of the genome but contributed no columns to "
            "the SNP alignment. This overstates the constant-site counts, which "
            "biases the gamma shape parameter downward and pulls estimated base "
            "frequencies toward raw genome composition."
        ),
    }

    with open(out_path, "w") as fh:
        json.dump(payload, fh, indent=2)
    print(f"\n  wrote {out_path}")


if __name__ == "__main__":
    main()
