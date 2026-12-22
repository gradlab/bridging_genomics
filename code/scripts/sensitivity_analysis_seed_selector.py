#!/usr/bin/env python3
"""
Seed Selection from Successful Parameter Sweep — generalised
============================================================

Generalisation of 10_30_seed_selector.py so it works for ANY swept parameter,
not just p_msmw_w. Written for the MSMW prop_hi sensitivity analysis, and
intended to be reusable for later sensitivity analyses.

Lives in scratch until the revisions are ready to commit.

DIFFERENCES FROM 10_30_seed_selector.py
---------------------------------------
1. `--group-col` names the swept-parameter column. Defaults to "p_msmw_w", so
   the original invocation still behaves identically.
2. The summary gains a `sim_id` column (`<group_value>_<replicate:03d>`), which
   is what downstream pipelines key on, rather than making each one rebuild it.
3. `--no-copy-params` skips copying parameter files, for workflows that reuse
   existing simulation output instead of re-running from the parameters. Seeds
   are still read from the source files for the record.

Everything else — reading `<sweep_dir>/aggregated/bridging_values.csv`, drawing
n per parameter value with a fixed random_state, writing a selection summary —
is unchanged from the original.

Note that `bridging_values.csv` only ever contains simulations that passed the
single-lineage filter, because the aggregation step skips empty
`bridging_analysis.csv` files. So drawing from it is automatically drawing from
successful seeds.

USAGE
-----
  # original behaviour
  python sensitivity_analysis_seed_selector.py <sweep_dir> -n 10

  # MSMW prop_hi sensitivity analysis, reusing existing simulations
  python sensitivity_analysis_seed_selector.py <sweep_dir> \\
      --group-col prop_hi -n 10 --no-copy-params \\
      -s selection_summary.csv --random-seed 42
"""

import pandas as pd
import argparse
import os
import shutil
import json
import sys
import hashlib
import platform
import datetime
from pathlib import Path


def sha256_file(path):
    """SHA-256 of a file's contents, or a marker if it cannot be read.

    This is a fingerprint of CONTENT, not of a run. It answers "was this the
    same file?" — two selections made with the same script share this hash.
    """
    try:
        h = hashlib.sha256()
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(65536), b""):
                h.update(chunk)
        return h.hexdigest()
    except Exception as exc:                         # noqa: BLE001
        return f"UNREADABLE ({exc})"


def load_successful_simulations(bridging_values_file, group_col):
    """Load successful simulations from aggregated bridging results"""

    print(f"📊 Loading successful simulations from: {bridging_values_file}")

    # Read the grouping column as TEXT, not as a number.
    #
    # Arm labels are directory names and are used to rebuild parameter
    # filenames (params_<arm>_<rep>.json). Letting pandas infer a float works
    # only while every label happens to round-trip: "0.01" -> 0.01 -> "0.01"
    # does, but "0.10" -> 0.1 -> "0.1" and "0.040" -> 0.04 -> "0.04" do not.
    # Those would look for a file that does not exist, and the run would end
    # with a short selection and a warning rather than an error.
    #
    # Safe for the earlier sweeps too: "0.075"/"0.15"/"0.3" are unchanged by
    # being read as text, and the filenames they rebuild are identical.
    df = pd.read_csv(bridging_values_file, dtype={group_col: str})

    if group_col not in df.columns:
        raise KeyError(
            f"Column '{group_col}' not found in {bridging_values_file}.\n"
            f"  Available columns: {', '.join(df.columns)}\n"
            f"  Pass the right one with --group-col."
        )
    if 'replicate' not in df.columns:
        raise KeyError(
            f"Column 'replicate' not found in {bridging_values_file}.\n"
            f"  Available columns: {', '.join(df.columns)}"
        )

    successful_sims = df[[group_col, 'replicate']].drop_duplicates()

    print(f"✅ Found {len(successful_sims)} successful simulations")

    counts = successful_sims.groupby(group_col).size()
    print(f"📈 Distribution by {group_col}:")
    for val, count in counts.items():
        print(f"  {val}: {count} successful simulations")

    return successful_sims


def select_simulations(successful_sims, group_col, n_per_param=10, random_seed=42):
    """Select n simulations per parameter value, drawn at random"""

    print(f"\n🎯 Selecting {n_per_param} simulations per {group_col} value "
          f"(random_state={random_seed})...")

    selected_sims = []
    shortfalls = []

    for val in sorted(successful_sims[group_col].unique()):
        param_sims = successful_sims[successful_sims[group_col] == val]

        if len(param_sims) >= n_per_param:
            selected = param_sims.sample(n=n_per_param, random_state=random_seed)
            print(f"  {group_col} = {val}: Selected {len(selected)} from "
                  f"{len(param_sims)} available")
        else:
            selected = param_sims
            print(f"  ⚠️  {group_col} = {val}: Only {len(selected)} available "
                  f"(wanted {n_per_param})")
            shortfalls.append((val, len(selected)))

        selected_sims.append(selected)

    final_selection = pd.concat(selected_sims, ignore_index=True)

    print(f"\n📋 Final selection: {len(final_selection)} simulations")
    if shortfalls:
        print("⚠️  SHORTFALL — these values had fewer successes than requested:")
        for val, n in shortfalls:
            print(f"     {group_col} = {val}: {n} of {n_per_param}")

    return final_selection, shortfalls


def copy_parameter_files(selected_sims, group_col, sweep_dir, output_dir,
                         copy_params=True):
    """Copy parameter files for the selected simulations, and record their seeds.

    With copy_params=False the files are left in place and only read, for
    workflows that reuse existing simulation output rather than re-running.
    """

    if copy_params:
        print(f"\n📁 Copying parameter files to: {output_dir}")
        os.makedirs(output_dir, exist_ok=True)
    else:
        print(f"\n📁 Not copying parameter files (--no-copy-params); "
              f"reading seeds only")

    params_dir = Path(sweep_dir) / "params"
    records = []
    missing = []

    for _, row in selected_sims.iterrows():
        val = row[group_col]
        rep = int(row['replicate'])
        rep_str = f"{rep:03d}"

        source_file = params_dir / f"params_{val}_{rep_str}.json"

        if not source_file.exists():
            print(f"❌ Source file not found: {source_file}")
            missing.append(str(source_file))
            continue

        record = {
            group_col: val,
            'replicate': rep,
            'sim_id': f"{val}_{rep_str}",      # what downstream pipelines key on
            'source': str(source_file),
        }

        if copy_params:
            dest_file = Path(output_dir) / f"params_{val}_{rep_str}.json"
            shutil.copy2(source_file, dest_file)
            record['destination'] = str(dest_file)
        else:
            record['destination'] = None

        try:
            with open(source_file, 'r') as f:
                params = json.load(f)
            record['seed'] = params["simulation"]["seed"]
        except Exception as e:                       # noqa: BLE001
            print(f"    Warning: Could not extract seed from {source_file}: {e}")
            record['seed'] = None

        records.append(record)

    if copy_params:
        print(f"✅ Copied {len(records)} parameter files")
    else:
        print(f"✅ Resolved {len(records)} parameter files")

    if missing:
        print(f"⚠️  {len(missing)} parameter files were missing — the selection "
              f"is incomplete.")

    return records, missing


def save_selection_summary(records, group_col, output_file, n_per_param):
    """Save summary of selected simulations"""

    df = pd.DataFrame(records)
    df.to_csv(output_file, index=False)

    print(f"💾 Saved selection summary to: {output_file}")

    print(f"\n📊 Final Selection Summary:")
    if not df.empty:
        counts = df.groupby(group_col).size()
        for val, count in counts.items():
            flag = "" if count == n_per_param else f"   ⚠️ wanted {n_per_param}"
            print(f"  {group_col} = {val}: {count} simulations{flag}")
        print(f"  Total: {len(df)} simulations ready for phylogenetic analysis")
    else:
        print("  (empty — nothing was selected)")

    return df


def write_manifest(args, bridging_file, summary_df, shortfalls, missing,
                   manifest_path):
    """Record what produced this selection, next to the selection itself.

    WHY THIS EXISTS
    ---------------
    Until 2026-11-18 this script was the only stage in the pipeline that
    produced an analysis artefact and recorded nothing about how. The screen
    driver writes a run manifest; the phylo controller records its invocation
    and hashes its inputs; the snakefile copies itself next to its output. The
    selection — which decides WHICH simulations enter the analysis, arguably
    the most consequential single choice in the chain — had no record at all.

    So the question "which version of the selector produced this
    selection_summary.csv, and from what?" could not be answered from the
    files, only guessed at from timestamps. That is what this fixes.

    WHAT THE HASHES MEAN
    --------------------
    A SHA-256 fingerprints CONTENT, not a run. `script_sha256` answers "was
    this the same selector?" — it is identical across every selection this
    version makes. What distinguishes one run from another is the combination
    of input hash, arguments and random seed, all recorded below.

    The output hash lets a downstream stage assert it read the file this
    manifest describes. The phylo controller records a sha256 of
    selection_summary.csv for exactly that reason, so the two can be compared.
    """
    this_script = Path(__file__).resolve()

    lines = []
    lines.append("SEED SELECTION MANIFEST")
    lines.append("=" * 70)
    lines.append(f"written        : {datetime.datetime.now().isoformat(timespec='seconds')}")
    lines.append(f"user@host      : {os.environ.get('USER', '?')}@{platform.node()}")
    lines.append("")

    lines.append("INPUTS")
    lines.append(f"  sweep_dir    : {Path(args.sweep_dir).resolve()}")
    lines.append(f"  bridging     : {Path(bridging_file).resolve()}")
    lines.append(f"  sha256       : {sha256_file(bridging_file)}")
    lines.append("")

    lines.append("ARGUMENTS  (every one, including defaults not typed)")
    for key, value in sorted(vars(args).items()):
        lines.append(f"  {key:<20s} {value}")
    lines.append("")

    lines.append("SCRIPT")
    lines.append(f"  path         : {this_script}")
    lines.append(f"  sha256       : {sha256_file(this_script)}")
    lines.append("")

    lines.append("SELECTION")
    if summary_df is not None and not summary_df.empty:
        counts = summary_df.groupby(args.group_col).size()
        for val, count in counts.items():
            flag = "" if count == args.n_per_param else f"   << wanted {args.n_per_param}"
            lines.append(f"  {args.group_col} = {val:<12} {count} simulations{flag}")
        lines.append(f"  TOTAL        : {len(summary_df)}")
        seeds = summary_df["seed"].dropna().astype("Int64").tolist()
        lines.append(f"  distinct seeds: {len(set(seeds))} of {len(seeds)} rows")
        lines.append("")
        lines.append("  sim_id -> seed")
        for _, r in summary_df.iterrows():
            lines.append(f"    {str(r['sim_id']):<16} {r['seed']}")
    else:
        lines.append("  (empty — nothing was selected)")
    lines.append("")

    lines.append("WARNINGS")
    if shortfalls:
        lines.append(f"  SHORTFALL — fewer successes available than requested "
                     f"(n={args.n_per_param}):")
        for val, n in shortfalls:
            lines.append(f"    {args.group_col} = {val}: {n}")
        lines.append("  This is a property of the data, not an error: it means")
        lines.append("  that arm had fewer simulations pass the single-lineage")
        lines.append("  filter than were asked for.")
    if missing:
        lines.append(f"  MISSING PARAMETER FILES — {len(missing)}:")
        for m in missing[:20]:
            lines.append(f"    {m}")
        if len(missing) > 20:
            lines.append(f"    ... and {len(missing) - 20} more")
    if not shortfalls and not missing:
        lines.append("  none")
    lines.append("")

    lines.append("ENVIRONMENT")
    lines.append(f"  python       : {sys.version.split()[0]} ({sys.executable})")
    lines.append(f"  pandas       : {pd.__version__}")
    lines.append(f"  conda env    : {os.environ.get('CONDA_DEFAULT_ENV', 'none')}")
    lines.append(f"  slurm job    : {os.environ.get('SLURM_JOB_ID', 'none')}")
    lines.append("")

    lines.append("OUTPUT")
    lines.append(f"  summary      : {Path(args.summary_file).resolve()}")
    lines.append(f"  sha256       : {sha256_file(args.summary_file)}")

    text = "\n".join(lines) + "\n"
    Path(manifest_path).parent.mkdir(parents=True, exist_ok=True)
    with open(manifest_path, "w") as fh:
        fh.write(text)

    print(f"\n🧾 Wrote selection manifest to: {manifest_path}")
    return text


def main():
    parser = argparse.ArgumentParser(
        description='Select simulations from a successful parameter sweep, for '
                    'any swept parameter.'
    )

    parser.add_argument('sweep_dir', help='Parameter sweep output directory')
    parser.add_argument('--group-col', default='p_msmw_w',
                        help='Column naming the swept parameter '
                             '(default: p_msmw_w; use prop_hi for the MSMW '
                             'high-activity sensitivity analysis)')
    parser.add_argument('--n-per-param', '-n', type=int, default=10,
                        help='Simulations to select per parameter value (default: 10)')
    parser.add_argument('--output-dir', '-o', default='selected_params',
                        help='Output directory for selected parameter files')
    parser.add_argument('--summary-file', '-s', default='selection_summary.csv',
                        help='Summary CSV file (default: selection_summary.csv)')
    parser.add_argument('--random-seed', type=int, default=42,
                        help='Random seed for the draw (default: 42)')
    parser.add_argument('--no-copy-params', dest='copy_params',
                        action='store_false',
                        help='Do not copy parameter files; only read their seeds. '
                             'For workflows that reuse existing simulation output.')
    parser.add_argument('--manifest-file', default=None,
                        help='Where to write the provenance manifest '
                             '(default: <summary-file>.manifest.txt)')
    parser.add_argument('--allow-missing', action='store_true',
                        help='Continue even if parameter files cannot be found. '
                             'OFF by default: a missing parameter file means '
                             'something is broken, and the old behaviour was to '
                             'warn and write a short selection that looked '
                             'complete downstream.')

    args = parser.parse_args()

    bridging_file = Path(args.sweep_dir) / "aggregated" / "bridging_values.csv"

    if not bridging_file.exists():
        print(f"❌ Bridging values file not found: {bridging_file}")
        return 1

    print("🌱 Starting simulation selection for phylogenetic analysis...")
    print(f"📂 Sweep directory : {args.sweep_dir}")
    print(f"🏷️  Grouping column : {args.group_col}")
    print(f"🎯 Target per value: {args.n_per_param}")
    print(f"🎲 Random seed     : {args.random_seed}")

    try:
        successful_sims = load_successful_simulations(bridging_file, args.group_col)

        selected_sims, shortfalls = select_simulations(
            successful_sims,
            group_col=args.group_col,
            n_per_param=args.n_per_param,
            random_seed=args.random_seed,
        )

        records, missing = copy_parameter_files(
            selected_sims, args.group_col, args.sweep_dir, args.output_dir,
            copy_params=args.copy_params,
        )

        # A missing parameter file is a BROKEN STATE, not a data property, so
        # it stops the run by default. The old behaviour was to warn and carry
        # on, which wrote a short selection that every downstream stage then
        # treated as complete -- the completeness check compares against the
        # selection, so a 4-simulation selection passes.
        #
        # A SHORTFALL is different and stays a warning: it means that arm
        # genuinely had fewer simulations pass the single-lineage filter than
        # were requested. That is a fact about the data, and the manifest
        # records it.
        if missing and not args.allow_missing:
            print(f"\n❌ {len(missing)} parameter file(s) could not be found. "
                  f"Refusing to write an incomplete selection.")
            for m in missing[:10]:
                print(f"     {m}")
            if len(missing) > 10:
                print(f"     ... and {len(missing) - 10} more")
            print("   Re-run with --allow-missing if this is genuinely expected.")
            return 1

        summary_df = save_selection_summary(records, args.group_col,
                                            args.summary_file, args.n_per_param)

        manifest_path = (args.manifest_file
                         or f"{args.summary_file}.manifest.txt")
        write_manifest(args, bridging_file, summary_df, shortfalls, missing,
                       manifest_path)

        print(f"\n🎉 Selection complete!")
        if args.copy_params:
            print(f"📁 Parameter files ready in: {args.output_dir}")

        return 0

    except Exception as e:                           # noqa: BLE001
        print(f"❌ Selection failed: {e}")
        import traceback
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    exit(main())
