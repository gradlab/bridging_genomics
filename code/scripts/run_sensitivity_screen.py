#!/usr/bin/env python3
"""
Generalised sensitivity screening driver
========================================

Successor to run_prop_hi_screen.py. That script could vary exactly one
parameter, `risk_distribution.MSMW.prop_hi`, because the arm value was a bare
float. This one takes arms as NAMED SETS OF PARAMETER OVERRIDES, so a sweep may
change any number of parameters at once.

The prop_hi sweep becomes one case of this driver; the behaviour-proportion
sweep is another. Nothing about the four pipeline scripts changes -- they are
still called unmodified, in the same order the Snakefile calls them:

    10_16_core_sim.py                                   <param.json>
    10_17_single_lineage_test_script.py                 <run_dir>
    10_17_infection_behavior_classification_analysis.py <run_dir> --both
    10_30_ground_truth_bridging.py                      <run_dir> <classifications.csv>

Steps 3 and 4 run only when the lineage test reports success AND single_lineage,
matching the Snakefile's gate.

THE SWEEP DEFINITION FILE
-------------------------
A sweep is described by a JSON file, not by command-line arguments, so that the
definition is a durable artifact that travels with its output:

    {
      "sweep_name": "behav_prop_sens",
      "description": "free text, carried into the output for provenance",
      "base_seed": 11182026,
      "common": {
        "partnerships.p_MSMW_W": 0.5,
        "risk_distribution.MSMW.prop_hi": 0.15
      },
      "arms": {
        "0.01": {"behaviors.WSM": 0.475, "behaviors.MSW": 0.485,
                 "behaviors.MSM": 0.03,  "behaviors.MSMW": 0.01},
        "0.02": {"behaviors.WSM": 0.475, "behaviors.MSW": 0.475,
                 "behaviors.MSM": 0.03,  "behaviors.MSMW": 0.02}
      }
    }

`common` is applied to every arm before that arm's own overrides. It is where
you record what is being HELD FIXED, which for a sensitivity analysis is as much
a part of the design as what is being varied.

Keys are dotted paths into the base parameter JSON. A path that does not already
exist in the base file is an ERROR, not a new key -- a typo like
`behaviors.MSWM` would otherwise be written silently and simply do nothing.

Usage
-----
Validate the sweep without running anything:

    python run_sensitivity_screen.py --sweep sweep_behav_prop.json \\
        --base-params 11_3_base_params.json --scripts-dir ./scripts \\
        --output-dir ./out --dry-run

Pilot:

    python run_sensitivity_screen.py --sweep sweep_behav_prop.json ... --reps 10

Re-running against the same --output-dir is safe: completed runs are skipped and
their recorded outcomes are carried forward.
"""

import argparse
import copy
import hashlib
import json
import os
import sys
import threading
import time
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

DEFAULT_OPTIONAL_OUTPUTS = ["prevalence_time_series"]

SCRIPT_SIM = "10_16_core_sim.py"
SCRIPT_LINEAGE = "10_17_single_lineage_test_script.py"
SCRIPT_CLASSIFY = "10_17_infection_behavior_classification_analysis.py"
SCRIPT_BRIDGING = "10_30_ground_truth_bridging.py"

_print_lock = threading.Lock()

# Outcome records from a previous invocation, keyed by (arm_name, replicate).
# Keyed on the arm NAME as a string, never on a float: "0.01" and "0.010" are
# different directories but would collide as floats.
PRIOR_RECORDS = {}


def log(msg):
    with _print_lock:
        print(msg, flush=True)


# ===========================================================================
# Dotted-path access into the parameter tree
# ===========================================================================

def set_by_path(d, dotted, value):
    """Set d['a']['b'] = value for 'a.b'.

    REFUSES to create a path that does not already exist. A sweep that sets
    `behaviors.MSWM` by mistake must fail loudly, not add a dead key and leave
    the real MSMW proportion at baseline -- that failure would look like a
    legitimate null result.
    """
    parts = dotted.split(".")
    cur = d
    for i, part in enumerate(parts[:-1]):
        if not isinstance(cur, dict) or part not in cur:
            so_far = ".".join(parts[:i + 1])
            raise KeyError(f"{dotted!r}: no such path (failed at {so_far!r})")
        cur = cur[part]
    if not isinstance(cur, dict) or parts[-1] not in cur:
        raise KeyError(f"{dotted!r}: leaf {parts[-1]!r} does not exist in the base parameters")
    cur[parts[-1]] = value


# ===========================================================================
# Sweep definition
# ===========================================================================

def load_sweep(path):
    """Read and structurally validate a sweep definition."""
    with open(path) as f:
        sweep = json.load(f)

    for key in ("sweep_name", "base_seed", "arms"):
        if key not in sweep:
            raise ValueError(f"sweep file is missing required key {key!r}")

    if not isinstance(sweep["arms"], dict) or not sweep["arms"]:
        raise ValueError("'arms' must be a non-empty object mapping arm name -> overrides")

    for name, overrides in sweep["arms"].items():
        if not isinstance(overrides, dict):
            raise ValueError(f"arm {name!r}: overrides must be an object")
        if "/" in name or name in (".", ".."):
            raise ValueError(f"arm {name!r}: name is used as a directory name")

    sweep.setdefault("common", {})
    sweep.setdefault("description", "")
    if not isinstance(sweep["common"], dict):
        raise ValueError("'common' must be an object")

    return sweep


def sweep_fingerprint(sweep):
    """Stable hash of the parts of a sweep that define what gets simulated.

    Deliberately excludes `description`: rewording a comment should not make the
    driver think it is looking at a different experiment.
    """
    core = {
        "sweep_name": sweep["sweep_name"],
        "base_seed": sweep["base_seed"],
        "common": sweep["common"],
        "arms": sweep["arms"],
    }
    blob = json.dumps(core, sort_keys=True).encode()
    return hashlib.sha256(blob).hexdigest()


# ===========================================================================
# Provenance
#
# A SHA-256 is a fingerprint of a FILE'S CONTENTS, not of a run. The same bytes
# always give the same hash; changing one character gives a completely
# different one. So it identifies a VERSION OF A FILE -- which is exactly what
# is needed to answer "was the script that produced run 47 the same script that
# produced run 3?"
# ===========================================================================

def sha256_file(path):
    """SHA-256 of a file's contents, or a marker string if it cannot be read."""
    try:
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(65536), b""):
                h.update(chunk)
        return h.hexdigest()
    except Exception as exc:                          # noqa: BLE001
        return f"UNREADABLE({exc.__class__.__name__})"


def pipeline_script_hashes(scripts_dir):
    """SHA-256 of each of the four pipeline scripts, in a fixed order."""
    scripts_dir = Path(scripts_dir)
    return {name: sha256_file(scripts_dir / name)
            for name in (SCRIPT_SIM, SCRIPT_LINEAGE, SCRIPT_CLASSIFY, SCRIPT_BRIDGING)}


def scripts_fingerprint(scripts_dir):
    """One short hash standing for the whole set of four pipeline scripts.

    Recomputed for EVERY run and stored in screen_outcomes.csv, so that a script
    edited midway through a screen shows up as a changed value partway down the
    column instead of passing unnoticed.
    """
    joined = "".join(f"{k}:{v};" for k, v in sorted(pipeline_script_hashes(scripts_dir).items()))
    return hashlib.sha256(joined.encode()).hexdigest()[:16]


def write_run_manifest(manifest_dir, sweep, args, out_root, jobs_n):
    """Run-level manifest, written once, beside the output it describes.

    Records what the output came from: the experiment definition, the exact
    version of every script involved, and the environment. Parameters and seeds
    are already covered by params/*.json and screen_outcomes.csv.
    """
    import platform

    manifest_dir.mkdir(parents=True, exist_ok=True)
    stamp = time.strftime("%Y-%m-%d %H:%M:%S")
    slurm_job = os.environ.get("SLURM_JOB_ID") or os.environ.get("SLURM_ARRAY_JOB_ID") or "none"
    path = manifest_dir / f"RUN_MANIFEST_{time.strftime('%Y%m%d_%H%M%S')}.txt"

    lines = []
    lines.append("=" * 70)
    lines.append(f"RUN MANIFEST  --  {sweep['sweep_name']}")
    lines.append("=" * 70)
    lines.append(f"written          : {stamp}")
    lines.append(f"user             : {os.environ.get('USER', 'unknown')}")
    lines.append(f"host             : {platform.node()}")
    lines.append(f"slurm job id     : {slurm_job}")
    lines.append(f"conda env        : {os.environ.get('CONDA_DEFAULT_ENV', 'none')}")
    lines.append(f"python           : {sys.version.split()[0]}  ({sys.executable})")
    lines.append("")
    lines.append("EXPERIMENT")
    lines.append(f"  sweep name     : {sweep['sweep_name']}")
    lines.append(f"  sweep sha256   : {sweep_fingerprint(sweep)}")
    lines.append(f"  base seed      : {sweep['base_seed']}")
    lines.append(f"  arms           : {', '.join(sweep['arms'])}")
    lines.append(f"  replicates/arm : {args.reps}")
    lines.append(f"  total runs     : {jobs_n}")
    lines.append(f"  seeds          : {sweep['base_seed']} .. {sweep['base_seed'] + args.reps - 1}")
    if sweep["common"]:
        lines.append("  held fixed     :")
        for dotted, value in sweep["common"].items():
            lines.append(f"      {dotted} = {value}")
    lines.append("")
    lines.append("PATHS")
    lines.append(f"  root           : {Path(args.root).resolve()}")
    lines.append(f"  sim output     : {out_root.resolve()}")
    lines.append(f"  scripts dir    : {Path(args.scripts_dir).resolve()}")
    lines.append(f"  base params    : {Path(args.base_params).resolve()}")
    lines.append(f"  sweep file     : {Path(args.sweep).resolve()}")
    lines.append("")
    lines.append("SCRIPT CHECKSUMS (sha256)")
    lines.append(f"  combined fingerprint : {scripts_fingerprint(args.scripts_dir)}")
    for name, digest in pipeline_script_hashes(args.scripts_dir).items():
        lines.append(f"  {digest}  {name}")
    lines.append("")
    lines.append("DRIVER AND INPUTS (sha256)")
    for label, p in (("driver     ", __file__),
                     ("sweep file ", args.sweep),
                     ("base params", args.base_params)):
        lines.append(f"  {sha256_file(p)}  {label} {Path(p).name}")
    lines.append("")
    lines.append("NOTE")
    lines.append("  The combined script fingerprint is recorded again on EVERY row of")
    lines.append("  screen_outcomes.csv. If it changes partway down that column, the")
    lines.append("  pipeline scripts were edited while the screen was running and the")
    lines.append("  runs either side of the change are not comparable.")
    lines.append("=" * 70)

    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    log(f"Run manifest -> {path}")
    return path


def apply_overrides(base_params, sweep, arm_name):
    """Base parameters with `common` then this arm's overrides applied."""
    p = copy.deepcopy(base_params)
    for dotted, value in sweep["common"].items():
        set_by_path(p, dotted, value)
    for dotted, value in sweep["arms"][arm_name].items():
        set_by_path(p, dotted, value)
    return p


def validate_arm(params, arm_name):
    """Checks that must pass BEFORE any simulation starts.

    Both of these reproduce conditions that 10_16_core_sim.py enforces at
    runtime. Checking here means a bad arm fails in seconds at submission rather
    than after a scheduler queue wait, and fails for every arm at once rather
    than one run at a time.
    """
    problems = []

    behaviors = params.get("behaviors")
    if isinstance(behaviors, dict) and behaviors:
        total = sum(behaviors.values())
        # initialize_nodes() raises outside 1e-6.
        if abs(total - 1.0) > 1e-6:
            problems.append(
                f"behaviors sum to {total!r}, which is {total - 1.0:+.2e} from 1.0 "
                f"(core sim tolerance is 1e-6)")

        # initialize_nodes() does int(N * v) -- TRUNCATION -- and then raises if
        # the counts do not total N exactly. One agent lost to floating point
        # would fail every single run of this arm.
        N = params.get("simulation", {}).get("N")
        if isinstance(N, int):
            counts = {k: int(N * v) for k, v in behaviors.items()}
            assigned = sum(counts.values())
            if assigned != N:
                detail = ", ".join(f"{k}={v}->{counts[k]}" for k, v in behaviors.items())
                problems.append(
                    f"int(N*v) assigns {assigned} agents but N={N} ({detail}); "
                    f"core sim would raise ValueError on every run")

    return problems


# ===========================================================================
# Per-run machinery
# ===========================================================================

def build_param_file(base_params, sweep, arm_name, rep, args, params_dir, arm_dir):
    """Write one parameter JSON for (arm, replicate)."""
    p = apply_overrides(base_params, sweep, arm_name)

    p["simulation"]["seed"] = sweep["base_seed"] + (rep - 1)
    p["optional_outputs"] = list(args.optional_outputs)
    p["output"]["output_dir"] = str(arm_dir)
    p["output"]["run_name"] = f"rep_{rep:03d}"

    path = params_dir / f"params_{arm_name}_{rep:03d}.json"
    with open(path, "w") as f:
        json.dump(p, f, indent=2)
    return path


def run_step(cmd, log_path, timeout_s):
    """Run one subprocess, tee output to a log file. Returns (returncode, seconds)."""
    t0 = time.time()
    try:
        with open(log_path, "w") as lf:
            proc = subprocess.run(
                cmd, stdout=lf, stderr=subprocess.STDOUT,
                timeout=timeout_s, check=False,
            )
        return proc.returncode, time.time() - t0
    except subprocess.TimeoutExpired:
        with open(log_path, "a") as lf:
            lf.write(f"\n*** TIMED OUT after {timeout_s}s ***\n")
        return -9, time.time() - t0
    except Exception as exc:                          # noqa: BLE001
        with open(log_path, "a") as lf:
            lf.write(f"\n*** DRIVER EXCEPTION: {exc!r} ***\n")
        return -1, time.time() - t0


def realized_hi_msmw(run_dir):
    """How many MSMW were actually assigned high activity.

    Binomial(n_MSMW, prop_hi), not fixed. This matters more in the behaviour
    sweep than it did in the prop_hi sweep: the 0.01 arm has ~100 MSMW agents,
    so the realised high-activity count is both small and variable.
    """
    try:
        import pandas as pd
        nodes = pd.read_csv(run_dir / "nodes_df.csv", index_col=0)
        msmw = nodes[nodes["behavior"] == "MSMW"]
        return int(len(msmw)), int((msmw["hi_risk"] == 1).sum())
    except Exception:                                 # noqa: BLE001
        return None, None


def already_done(run_dir):
    """Finished = bridging output exists and is non-empty, or the lineage test
    recorded a terminal non-single-lineage outcome."""
    bridging = run_dir / "bridging_analysis.csv"
    if bridging.exists() and bridging.stat().st_size > 0:
        return True
    lineage = run_dir / "lineage_test_results.json"
    if lineage.exists():
        try:
            with open(lineage) as f:
                res = json.load(f)
            if not (res.get("success") and res.get("single_lineage")):
                return True
        except Exception:                             # noqa: BLE001
            return False
    return False


def run_one(arm_name, rep, base_params, sweep, args, params_dir, logs_dir):
    """Full four-step chain for one (arm, replicate). Always returns a record."""
    arm_dir = Path(args.output_dir) / arm_name
    run_dir = arm_dir / f"rep_{rep:03d}"
    tag = f"{arm_name}/rep_{rep:03d}"

    rec = {
        "sweep": sweep["sweep_name"],
        "arm": arm_name,
        "replicate": rep,
        "seed": sweep["base_seed"] + (rep - 1),
        "outcome": "unknown",
        "sim_seconds": None,
        "lineage_seconds": None,
        "classify_seconds": None,
        "bridging_seconds": None,
        "total_seconds": None,
        "n_msmw": None,
        "n_msmw_hi": None,
        "dominant_fraction": None,
        "total_lineages": None,
        "reason": "",
        # Recomputed per run, not once: catches a script edited mid-screen.
        "scripts_sha": scripts_fingerprint(args.scripts_dir),
    }
    # Flatten this arm's overrides into columns so screen_outcomes.csv is
    # self-describing: you can read what each arm WAS without the sweep file.
    for dotted, value in sweep["arms"][arm_name].items():
        rec[dotted] = value

    if args.skip_done and already_done(run_dir):
        prior = PRIOR_RECORDS.get((arm_name, int(rep)))
        if prior is not None:
            log(f"[{tag}] already done, reusing recorded outcome ({prior.get('outcome')})")
            return prior
        rec["outcome"] = "skipped_already_done"
        log(f"[{tag}] already done, but no prior record to reuse")
        return rec

    t_start = time.time()
    timeout_s = args.timeout_min * 60
    param_file = build_param_file(base_params, sweep, arm_name, rep, args, params_dir, arm_dir)
    prefix = f"{arm_name}_rep{rep:03d}"

    # --- Step 1: core simulation -------------------------------------------
    log(f"[{tag}] simulating...")
    rc, secs = run_step(
        [sys.executable, str(Path(args.scripts_dir) / SCRIPT_SIM), str(param_file)],
        logs_dir / f"{prefix}_1_sim.log", timeout_s,
    )
    rec["sim_seconds"] = round(secs, 1)
    if rc != 0 or not (run_dir / "transmission_df.csv").exists():
        rec["outcome"] = "sim_failed"
        rec["reason"] = f"core sim returned {rc}"
        rec["total_seconds"] = round(time.time() - t_start, 1)
        log(f"[{tag}] SIM FAILED (rc={rc}) after {secs:.0f}s")
        return rec

    rec["n_msmw"], rec["n_msmw_hi"] = realized_hi_msmw(run_dir)

    # --- Step 2: single-lineage test ---------------------------------------
    log(f"[{tag}] lineage test... (sim took {secs:.0f}s)")
    rc, secs = run_step(
        [sys.executable, str(Path(args.scripts_dir) / SCRIPT_LINEAGE), str(run_dir)],
        logs_dir / f"{prefix}_2_lineage.log", timeout_s,
    )
    rec["lineage_seconds"] = round(secs, 1)

    lineage_file = run_dir / "lineage_test_results.json"
    if rc != 0 or not lineage_file.exists():
        rec["outcome"] = "lineage_failed"
        rec["reason"] = f"lineage test returned {rc}"
        rec["total_seconds"] = round(time.time() - t_start, 1)
        log(f"[{tag}] LINEAGE TEST FAILED (rc={rc})")
        return rec

    with open(lineage_file) as f:
        lin = json.load(f)
    rec["dominant_fraction"] = lin.get("dominant_fraction")
    rec["total_lineages"] = lin.get("total_lineages")
    rec["reason"] = str(lin.get("reason", ""))[:300]

    if not lin.get("success"):
        rec["outcome"] = "died_out"
        rec["total_seconds"] = round(time.time() - t_start, 1)
        log(f"[{tag}] died out")
        return rec
    if not lin.get("single_lineage"):
        rec["outcome"] = "multi_lineage"
        rec["total_seconds"] = round(time.time() - t_start, 1)
        log(f"[{tag}] multiple lineages (dominant={rec['dominant_fraction']})")
        return rec

    # --- Step 3: behavior classification ------------------------------------
    log(f"[{tag}] single lineage -> classifying...")
    rc, secs = run_step(
        [sys.executable, str(Path(args.scripts_dir) / SCRIPT_CLASSIFY), str(run_dir), "--both"],
        logs_dir / f"{prefix}_3_classify.log", timeout_s,
    )
    rec["classify_seconds"] = round(secs, 1)
    classifications = run_dir / "infection_behavior_classifications.csv"
    if rc != 0 or not classifications.exists():
        rec["outcome"] = "classify_failed"
        rec["reason"] = f"classification returned {rc}"
        rec["total_seconds"] = round(time.time() - t_start, 1)
        log(f"[{tag}] CLASSIFICATION FAILED (rc={rc})")
        return rec

    # --- Step 4: ground-truth bridging --------------------------------------
    log(f"[{tag}] bridging... (classify took {secs:.0f}s)")
    rc, secs = run_step(
        [sys.executable, str(Path(args.scripts_dir) / SCRIPT_BRIDGING),
         str(run_dir), str(classifications),
         "--output", str(run_dir / "bridging_analysis.csv"),
         "--detailed-output", str(run_dir / "bridging_detailed.csv")],
        logs_dir / f"{prefix}_4_bridging.log", timeout_s,
    )
    rec["bridging_seconds"] = round(secs, 1)
    bridging = run_dir / "bridging_analysis.csv"
    if rc != 0 or not bridging.exists() or bridging.stat().st_size == 0:
        rec["outcome"] = "bridging_failed"
        rec["reason"] = f"bridging returned {rc}"
        rec["total_seconds"] = round(time.time() - t_start, 1)
        log(f"[{tag}] BRIDGING FAILED (rc={rc})")
        return rec

    rec["outcome"] = "complete"
    rec["total_seconds"] = round(time.time() - t_start, 1)
    log(f"[{tag}] COMPLETE in {rec['total_seconds']:.0f}s")
    return rec


# ===========================================================================
# Aggregation and reporting
# ===========================================================================

def aggregate(args, sweep):
    """Collect per-run bridging_analysis.csv into one tidy CSV."""
    import pandas as pd

    rows = []
    out_root = Path(args.output_dir)
    for arm_name in sweep["arms"]:
        arm_dir = out_root / arm_name
        if not arm_dir.exists():
            continue
        for run_dir in sorted(arm_dir.glob("rep_*")):
            f = run_dir / "bridging_analysis.csv"
            if not f.exists() or f.stat().st_size == 0:
                continue
            try:
                df = pd.read_csv(f, index_col=0).reset_index()
                df["sweep"] = sweep["sweep_name"]
                df["arm"] = arm_name
                df["replicate"] = int(run_dir.name.split("_")[1])
                for dotted, value in sweep["arms"][arm_name].items():
                    df[dotted] = value
                rows.append(df)
            except Exception as exc:                  # noqa: BLE001
                log(f"  could not read {f}: {exc}")

    out_file = out_root / "aggregated" / "bridging_values.csv"
    out_file.parent.mkdir(parents=True, exist_ok=True)
    if rows:
        pd.concat(rows, ignore_index=True).to_csv(out_file, index=False)
        log(f"\nAggregated {len(rows)} successful runs -> {out_file}")
    else:
        pd.DataFrame().to_csv(out_file, index=False)
        log("\nNo successful runs to aggregate.")
    return out_file


def write_outcomes(records, args, sweep):
    import pandas as pd
    out_file = Path(args.output_dir) / "aggregated" / "screen_outcomes.csv"
    out_file.parent.mkdir(parents=True, exist_ok=True)

    df = pd.DataFrame(records)
    # Arm names sort as STRINGS so "0.01" < "0.02" < "0.04" reads naturally,
    # and arms keep the order the sweep file declares them in.
    arm_order = {name: i for i, name in enumerate(sweep["arms"])}
    df["_ord"] = df["arm"].map(arm_order)
    df = df.sort_values(["_ord", "replicate"]).drop(columns="_ord")
    df.to_csv(out_file, index=False)

    log("\n" + "=" * 70)
    log(f"OUTCOMES BY ARM  --  {sweep['sweep_name']}")
    log("=" * 70)
    counts = df.groupby(["arm", "outcome"]).size().unstack(fill_value=0)
    log(counts.to_string())

    attempted = df[df["outcome"] != "skipped_already_done"]
    if not attempted.empty:
        log("\nPass rate (complete / attempted):")
        for arm_name in sweep["arms"]:
            grp = attempted[attempted["arm"] == arm_name]
            if grp.empty:
                continue
            n_ok = (grp["outcome"] == "complete").sum()
            log(f"  {arm_name:>8}:  {n_ok}/{len(grp)}  ({100 * n_ok / len(grp):.0f}%)")

    done = df[df["outcome"] == "complete"]
    if not done.empty:
        log("\nRealised high-activity MSMW:")
        for arm_name in sweep["arms"]:
            grp = done[done["arm"] == arm_name]
            vals = grp["n_msmw_hi"].dropna() if not grp.empty else []
            if len(vals):
                log(f"  {arm_name:>8}:  median {vals.median():.0f}  "
                    f"range {vals.min():.0f}-{vals.max():.0f}  "
                    f"(of {grp['n_msmw'].iloc[0]:.0f} MSMW)")

        log("\nTiming per step (median seconds, completed runs):")
        for col in ["sim_seconds", "lineage_seconds", "classify_seconds", "bridging_seconds"]:
            vals = done[col].dropna()
            if len(vals):
                log(f"  {col:20s} {vals.median():8.0f}   (max {vals.max():.0f})")
        tot = done["total_seconds"].dropna()
        if len(tot):
            log(f"  {'total_seconds':20s} {tot.median():8.0f}   (max {tot.max():.0f})")

    log(f"\nPer-run detail -> {out_file}")
    return out_file


# ===========================================================================
# Output-directory provenance guard
# ===========================================================================

def check_output_dir(out_root, sweep):
    """Write the sweep definition beside its output, and refuse to mix sweeps.

    An output directory belongs to exactly one sweep definition. If a different
    one is already recorded there, stop: writing a second sweep's runs into the
    same tree would make screen_outcomes.csv describe two experiments at once
    and the arm directories ambiguous.
    """
    out_root.mkdir(parents=True, exist_ok=True)
    stamp_path = out_root / "sweep_definition.json"
    fingerprint = sweep_fingerprint(sweep)

    if stamp_path.exists():
        try:
            with open(stamp_path) as f:
                existing = json.load(f)
        except Exception as exc:                      # noqa: BLE001
            raise SystemExit(f"ERROR: {stamp_path} exists but could not be read: {exc}")

        if existing.get("_fingerprint") != fingerprint:
            raise SystemExit(
                f"ERROR: --output-dir already belongs to a different sweep.\n"
                f"       directory : {out_root}\n"
                f"       recorded  : {existing.get('sweep_name')!r} "
                f"[{str(existing.get('_fingerprint'))[:12]}]\n"
                f"       requested : {sweep['sweep_name']!r} [{fingerprint[:12]}]\n"
                f"       Use a different --output-dir. Nothing has been written."
            )
        log(f"Output directory matches the recorded sweep [{fingerprint[:12]}].")
    else:
        stamped = dict(sweep)
        stamped["_fingerprint"] = fingerprint
        with open(stamp_path, "w") as f:
            json.dump(stamped, f, indent=2)
        log(f"Recorded sweep definition -> {stamp_path} [{fingerprint[:12]}]")


# ===========================================================================
# main
# ===========================================================================

def main():
    ap = argparse.ArgumentParser(
        description="Screen a named sensitivity sweep through the ground-truth bridging pipeline.")
    ap.add_argument("--sweep", required=True,
                    help="Sweep definition JSON (arms as parameter overrides)")
    ap.add_argument("--base-params", required=True,
                    help="Baseline parameter JSON (e.g. 11_3_base_params.json)")
    ap.add_argument("--scripts-dir", required=True,
                    help="Directory holding the four pipeline scripts")
    ap.add_argument("--root", required=True,
                    help="Parent directory for all sweeps. The driver creates "
                         "<root>/<sweep_name>/{sim_output,phylo_output} itself, "
                         "reusing them if they already exist, so the layout is a "
                         "property of this code and not of any one machine.")
    ap.add_argument("--reps", type=int, required=True,
                    help="Attempts per arm. No default: the pilot size and the "
                         "full-run size must each be stated deliberately.")
    ap.add_argument("--optional-outputs", nargs="*", default=DEFAULT_OPTIONAL_OUTPUTS,
                    help=f"optional_outputs for every run (default: {DEFAULT_OPTIONAL_OUTPUTS})")
    ap.add_argument("--workers", type=int, default=1,
                    help="Concurrent runs, each a separate python process. Start at 1.")
    ap.add_argument("--timeout-min", type=int, default=180,
                    help="Per-step timeout in minutes (default: 180)")
    ap.add_argument("--no-skip-done", dest="skip_done", action="store_false",
                    help="Re-run even if outputs already exist")
    ap.add_argument("--aggregate-only", action="store_true",
                    help="Skip running; just rebuild the aggregated CSVs")
    ap.add_argument("--dry-run", action="store_true",
                    help="Validate the sweep and print the plan; run nothing, write nothing")
    args = ap.parse_args()

    # --- scripts present -----------------------------------------------------
    scripts_dir = Path(args.scripts_dir)
    missing = [s for s in (SCRIPT_SIM, SCRIPT_LINEAGE, SCRIPT_CLASSIFY, SCRIPT_BRIDGING)
               if not (scripts_dir / s).exists()]
    if missing:
        print("ERROR: scripts not found in --scripts-dir:", file=sys.stderr)
        for m in missing:
            print(f"  {m}", file=sys.stderr)
        return 1

    # --- sweep and base params ----------------------------------------------
    try:
        sweep = load_sweep(args.sweep)
    except Exception as exc:                          # noqa: BLE001
        print(f"ERROR reading sweep definition {args.sweep}: {exc}", file=sys.stderr)
        return 1

    with open(args.base_params) as f:
        base_params = json.load(f)

    # --- derive the whole layout from --root and the sweep's own name --------
    # Created if absent, reused if present. Reuse is safe rather than messy
    # because check_output_dir() below refuses a directory that already belongs
    # to a DIFFERENT sweep definition, so "reuse" can only ever mean extending
    # this same experiment.
    sweep_root = Path(args.root) / sweep["sweep_name"]
    out_root = sweep_root / "sim_output"
    phylo_root = sweep_root / "phylo_output"
    manifest_dir = out_root / "manifest"
    # Downstream functions still read args.output_dir; set it once here so the
    # layout is decided in exactly one place.
    args.output_dir = str(out_root)

    # --- validate EVERY arm before touching anything -------------------------
    log("=" * 70)
    log(f"SENSITIVITY SCREEN  --  {sweep['sweep_name']}")
    log("=" * 70)
    if sweep["description"]:
        log(f"  {sweep['description']}")
    log("")

    resolved = {}
    any_problem = False
    for arm_name in sweep["arms"]:
        try:
            params = apply_overrides(base_params, sweep, arm_name)
        except KeyError as exc:
            log(f"  arm {arm_name:>8} : BAD OVERRIDE  {exc}")
            any_problem = True
            continue
        problems = validate_arm(params, arm_name)
        resolved[arm_name] = params
        if problems:
            any_problem = True
            for p in problems:
                log(f"  arm {arm_name:>8} : INVALID  {p}")
        else:
            beh = params.get("behaviors", {})
            N = params.get("simulation", {}).get("N")
            if beh and isinstance(N, int):
                counts = "  ".join(f"{k}={int(N * v)}" for k, v in beh.items())
                log(f"  arm {arm_name:>8} : ok   {counts}")
            else:
                log(f"  arm {arm_name:>8} : ok")

    if any_problem:
        log("\nERROR: one or more arms are invalid. Nothing has been run.")
        return 1

    if sweep["common"]:
        log("\n  held fixed across all arms:")
        for dotted, value in sweep["common"].items():
            log(f"    {dotted} = {value}")

    jobs = [(arm, rep) for arm in sweep["arms"] for rep in range(1, args.reps + 1)]
    log("")
    log(f"  replicates per arm : {args.reps}")
    log(f"  seeds              : {sweep['base_seed']} .. {sweep['base_seed'] + args.reps - 1}")
    log(f"                       (shared across arms; this does NOT give matched")
    log(f"                        networks, since the overrides change agent")
    log(f"                        assignment and so the whole simulation)")
    log(f"  optional outputs   : {args.optional_outputs}")
    log(f"  total runs         : {len(jobs)}")
    log(f"  workers            : {args.workers}")
    log(f"  scripts sha        : {scripts_fingerprint(args.scripts_dir)}")
    log(f"  sweep sha          : {sweep_fingerprint(sweep)[:16]}")
    log(f"  sim output         : {out_root}")
    log(f"  phylo output       : {phylo_root}   (created empty, for the next stage)")
    log("=" * 70 + "\n")

    if args.dry_run:
        log("DRY RUN -- sweep is valid. Nothing was run and nothing was written.")
        return 0

    # --- create the layout, then claim it for this sweep ---------------------
    phylo_root.mkdir(parents=True, exist_ok=True)
    check_output_dir(out_root, sweep)

    if args.aggregate_only:
        aggregate(args, sweep)
        return 0

    params_dir = out_root / "params"
    logs_dir = out_root / "logs"
    params_dir.mkdir(parents=True, exist_ok=True)
    logs_dir.mkdir(parents=True, exist_ok=True)

    write_run_manifest(manifest_dir, sweep, args, out_root, len(jobs))

    # --- carry forward prior outcomes when extending a screen ----------------
    prior_file = out_root / "aggregated" / "screen_outcomes.csv"
    if args.skip_done and prior_file.exists():
        try:
            import pandas as pd
            prior_df = pd.read_csv(prior_file, dtype={"arm": str})
            for r in prior_df.to_dict("records"):
                if r.get("outcome") == "skipped_already_done":
                    continue
                PRIOR_RECORDS[(str(r["arm"]), int(r["replicate"]))] = r
            log(f"Loaded {len(PRIOR_RECORDS)} prior outcome records from\n  {prior_file}\n")
        except Exception as exc:                      # noqa: BLE001
            log(f"WARNING: could not read prior outcomes ({exc}).\n"
                f"  Runs already on disk will be recorded as 'skipped_already_done'.\n")

    # --- run -----------------------------------------------------------------
    records = []
    t0 = time.time()
    if args.workers == 1:
        for arm_name, rep in jobs:
            records.append(run_one(arm_name, rep, base_params, sweep, args, params_dir, logs_dir))
    else:
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futures = {
                pool.submit(run_one, arm_name, rep, base_params, sweep, args,
                            params_dir, logs_dir): (arm_name, rep)
                for arm_name, rep in jobs
            }
            for fut in as_completed(futures):
                arm_name, rep = futures[fut]
                try:
                    records.append(fut.result())
                except Exception as exc:              # noqa: BLE001
                    log(f"[{arm_name}/rep_{rep:03d}] DRIVER ERROR: {exc!r}")
                    records.append({
                        "sweep": sweep["sweep_name"], "arm": arm_name, "replicate": rep,
                        "outcome": "driver_error", "reason": repr(exc)[:300],
                    })

    elapsed = time.time() - t0
    log(f"\nAll runs finished in {elapsed / 60:.1f} minutes "
        f"({elapsed / 3600:.2f} hours) with {args.workers} worker(s).")

    write_outcomes(records, args, sweep)
    aggregate(args, sweep)
    return 0


if __name__ == "__main__":
    sys.exit(main())
