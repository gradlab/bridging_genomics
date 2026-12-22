#!/usr/bin/env python3
"""
MSMW prop_hi screening driver
=============================

Runs the ground-truth bridging pipeline across three values of MSMW prop_hi,
holding everything else at baseline.

It calls Madeleine's four scripts UNMODIFIED, in exactly the order the
parameter-sweep Snakefile calls them:

    10_16_core_sim.py                              <param.json>
    10_17_single_lineage_test_script.py            <run_dir>
    10_17_infection_behavior_classification_analysis.py <run_dir> --both
    10_30_ground_truth_bridging.py                 <run_dir> <classifications.csv>
                                                   --output <run_dir>/bridging_analysis.csv
                                                   --detailed-output <run_dir>/bridging_detailed.csv

Steps 3 and 4 run only when the lineage test reports success AND single_lineage,
matching the Snakefile's gate.

Unlike the Snakefile, this records WHY each run ended as it did, so the retention
rate per arm is interpretable: a crashed simulation is recorded as `sim_failed`
rather than silently becoming indistinguishable from an epidemic that died out.

Usage
-----
Pilot (one run, verbose timings) -- DO THIS FIRST:

    python run_prop_hi_screen.py --base-params 11_3_base_params.json \\
        --scripts-dir ./scripts --output-dir ./screen_output \\
        --arms 0.15 --reps 1 --workers 1

Full screen:

    python run_prop_hi_screen.py --base-params 11_3_base_params.json \\
        --scripts-dir ./scripts --output-dir ./screen_output \\
        --workers 3

Re-running is safe: completed runs are skipped.
"""

import argparse
import copy
import json
import os
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

# ---------------------------------------------------------------------------
# Defaults chosen with MK on 2026-11-12
# ---------------------------------------------------------------------------
DEFAULT_ARMS = [0.075, 0.15, 0.3]   # MSMW prop_hi; 0.15 is the published baseline
DEFAULT_RHO = 0.5                   # p_MSMW_W held at baseline
DEFAULT_BASE_SEED = 11122026        # today's date, following the 772025 convention
DEFAULT_REPS = 30
DEFAULT_OPTIONAL_OUTPUTS = ["prevalence_time_series"]

SCRIPT_SIM = "10_16_core_sim.py"
SCRIPT_LINEAGE = "10_17_single_lineage_test_script.py"
SCRIPT_CLASSIFY = "10_17_infection_behavior_classification_analysis.py"
SCRIPT_BRIDGING = "10_30_ground_truth_bridging.py"

_print_lock = threading.Lock()

# Outcome records from a previous invocation, keyed by (prop_hi, replicate).
# Populated in main() when extending an existing screen, so that skipped runs
# keep their original outcome, timings and realised counts instead of being
# rewritten as blank "skipped" rows.
PRIOR_RECORDS = {}


def log(msg):
    with _print_lock:
        print(msg, flush=True)


def arm_label(prop_hi):
    """Directory name for an arm. Matches how the Snakefile names p_msmw_w dirs."""
    return str(prop_hi)


def build_param_file(base_params, prop_hi, rep, args, params_dir, arm_dir):
    """Write one parameter JSON. The ONLY field that differs between arms is
    risk_distribution.MSMW.prop_hi."""
    p = copy.deepcopy(base_params)

    p["risk_distribution"]["MSMW"]["prop_hi"] = prop_hi
    p["partnerships"]["p_MSMW_W"] = args.rho
    p["simulation"]["seed"] = args.base_seed + (rep - 1)
    p["optional_outputs"] = list(DEFAULT_OPTIONAL_OUTPUTS)
    p["output"]["output_dir"] = str(arm_dir)
    p["output"]["run_name"] = f"rep_{rep:03d}"

    path = params_dir / f"params_{arm_label(prop_hi)}_{rep:03d}.json"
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
    except Exception as exc:                      # noqa: BLE001
        with open(log_path, "a") as lf:
            lf.write(f"\n*** DRIVER EXCEPTION: {exc!r} ***\n")
        return -1, time.time() - t0


def realized_hi_msmw(run_dir):
    """How many MSMW were actually assigned high activity.

    The count is Binomial(n_MSMW, prop_hi), not fixed, and with only ~200 MSMW
    agents the realised number varies a lot between runs. Worth carrying.
    """
    try:
        import pandas as pd
        nodes = pd.read_csv(run_dir / "nodes_df.csv", index_col=0)
        msmw = nodes[nodes["behavior"] == "MSMW"]
        return int(len(msmw)), int((msmw["hi_risk"] == 1).sum())
    except Exception:                             # noqa: BLE001
        return None, None


def already_done(run_dir):
    """A run counts as finished if bridging output exists and is non-empty, or if
    the lineage test recorded a terminal non-single-lineage outcome."""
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
        except Exception:                          # noqa: BLE001
            return False
    return False


def run_one(prop_hi, rep, base_params, args, params_dir, logs_dir):
    """Run the full four-step chain for one (arm, replicate). Always returns a record."""
    arm_dir = Path(args.output_dir) / arm_label(prop_hi)
    run_dir = arm_dir / f"rep_{rep:03d}"
    tag = f"{arm_label(prop_hi)}/rep_{rep:03d}"

    rec = {
        "prop_hi": prop_hi,
        "replicate": rep,
        "seed": args.base_seed + (rep - 1),
        "rho": args.rho,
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
    }

    if args.skip_done and already_done(run_dir):
        prior = PRIOR_RECORDS.get((float(prop_hi), int(rep)))
        if prior is not None:
            # Carry the original record forward so extending a screen does not
            # blank out the rows for runs that are being skipped.
            log(f"[{tag}] already done, reusing recorded outcome "
                f"({prior.get('outcome')})")
            return prior
        rec["outcome"] = "skipped_already_done"
        log(f"[{tag}] already done, but no prior record to reuse")
        return rec

    t_start = time.time()
    timeout_s = args.timeout_min * 60
    param_file = build_param_file(base_params, prop_hi, rep, args, params_dir, arm_dir)
    prefix = f"{arm_label(prop_hi)}_rep{rep:03d}"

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


def aggregate(args):
    """Collect per-run bridging_analysis.csv into one tidy CSV for the R plots.

    Output columns mirror the published pipeline's bridging_values.csv, with
    `prop_hi` where that one had `p_msmw_w`.
    """
    import pandas as pd

    rows = []
    out_root = Path(args.output_dir)
    for prop_hi in args.arms:
        arm_dir = out_root / arm_label(prop_hi)
        if not arm_dir.exists():
            continue
        for run_dir in sorted(arm_dir.glob("rep_*")):
            f = run_dir / "bridging_analysis.csv"
            if not f.exists() or f.stat().st_size == 0:
                continue
            try:
                df = pd.read_csv(f, index_col=0).reset_index()
                df["prop_hi"] = prop_hi
                df["replicate"] = int(run_dir.name.split("_")[1])
                rows.append(df)
            except Exception as exc:               # noqa: BLE001
                log(f"  could not read {f}: {exc}")

    out_file = out_root / "aggregated" / "bridging_values.csv"
    out_file.parent.mkdir(parents=True, exist_ok=True)
    if rows:
        combined = pd.concat(rows, ignore_index=True)
        combined.to_csv(out_file, index=False)
        log(f"\nAggregated {len(rows)} successful runs -> {out_file}")
    else:
        pd.DataFrame().to_csv(out_file, index=False)
        log("\nNo successful runs to aggregate.")
    return out_file


def write_outcomes(records, args):
    import pandas as pd
    out_file = Path(args.output_dir) / "aggregated" / "screen_outcomes.csv"
    out_file.parent.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(records).sort_values(["prop_hi", "replicate"])
    df.to_csv(out_file, index=False)

    log("\n" + "=" * 70)
    log("OUTCOMES BY ARM")
    log("=" * 70)
    counts = df.groupby(["prop_hi", "outcome"]).size().unstack(fill_value=0)
    log(counts.to_string())

    done = df[df["outcome"] == "complete"]
    if not done.empty:
        log("\nRetention (complete / attempted, excluding skipped):")
        for prop_hi, grp in df[df["outcome"] != "skipped_already_done"].groupby("prop_hi"):
            n_ok = (grp["outcome"] == "complete").sum()
            log(f"  prop_hi={prop_hi}:  {n_ok}/{len(grp)}  ({100 * n_ok / len(grp):.0f}%)")

        log("\nRealised high-activity MSMW (count of MSMW agents assigned hi_risk):")
        for prop_hi, grp in done.groupby("prop_hi"):
            vals = grp["n_msmw_hi"].dropna()
            if len(vals):
                log(f"  prop_hi={prop_hi}:  median {vals.median():.0f}  "
                    f"range {vals.min():.0f}-{vals.max():.0f}  (of {grp['n_msmw'].iloc[0]:.0f} MSMW)")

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


def main():
    ap = argparse.ArgumentParser(
        description="Screen MSMW prop_hi values through the ground-truth bridging pipeline.")
    ap.add_argument("--base-params", required=True,
                    help="Baseline parameter JSON (e.g. 11_3_base_params.json)")
    ap.add_argument("--scripts-dir", required=True,
                    help="Directory holding the four pipeline scripts")
    ap.add_argument("--output-dir", required=True,
                    help="Where to write parameter files, run outputs and aggregates")
    ap.add_argument("--arms", type=float, nargs="+", default=DEFAULT_ARMS,
                    help=f"MSMW prop_hi values (default: {DEFAULT_ARMS})")
    ap.add_argument("--reps", type=int, default=DEFAULT_REPS,
                    help=f"Attempts per arm (default: {DEFAULT_REPS})")
    ap.add_argument("--rho", type=float, default=DEFAULT_RHO,
                    help=f"p_MSMW_W, held fixed (default: {DEFAULT_RHO})")
    ap.add_argument("--base-seed", type=int, default=DEFAULT_BASE_SEED,
                    help=f"Seed for replicate 1; rep N gets base+N-1 (default: {DEFAULT_BASE_SEED})")
    ap.add_argument("--workers", type=int, default=1,
                    help="Concurrent runs. Each is a separate python process; "
                         "memory is the limiting factor, not CPU. Start at 1.")
    ap.add_argument("--timeout-min", type=int, default=180,
                    help="Per-step timeout in minutes (default: 180)")
    ap.add_argument("--no-skip-done", dest="skip_done", action="store_false",
                    help="Re-run even if outputs already exist")
    ap.add_argument("--aggregate-only", action="store_true",
                    help="Skip running; just rebuild the aggregated CSVs")
    args = ap.parse_args()

    scripts_dir = Path(args.scripts_dir)
    missing = [s for s in (SCRIPT_SIM, SCRIPT_LINEAGE, SCRIPT_CLASSIFY, SCRIPT_BRIDGING)
               if not (scripts_dir / s).exists()]
    if missing:
        print("ERROR: scripts not found in --scripts-dir:", file=sys.stderr)
        for m in missing:
            print(f"  {m}", file=sys.stderr)
        return 1

    if args.aggregate_only:
        aggregate(args)
        return 0

    with open(args.base_params) as f:
        base_params = json.load(f)

    baseline_prop_hi = base_params["risk_distribution"]["MSMW"]["prop_hi"]
    out_root = Path(args.output_dir)
    params_dir = out_root / "params"
    logs_dir = out_root / "logs"
    params_dir.mkdir(parents=True, exist_ok=True)
    logs_dir.mkdir(parents=True, exist_ok=True)

    # Extending an existing screen: load the previous outcome records so that
    # skipped runs keep their original rows in screen_outcomes.csv.
    prior_file = out_root / "aggregated" / "screen_outcomes.csv"
    if args.skip_done and prior_file.exists():
        try:
            import pandas as pd
            prior_df = pd.read_csv(prior_file)
            for r in prior_df.to_dict("records"):
                if r.get("outcome") == "skipped_already_done":
                    continue
                PRIOR_RECORDS[(float(r["prop_hi"]), int(r["replicate"]))] = r
            log(f"Loaded {len(PRIOR_RECORDS)} prior outcome records from\n"
                f"  {prior_file}\n")
        except Exception as exc:                   # noqa: BLE001
            log(f"WARNING: could not read prior outcomes ({exc}).\n"
                f"  Runs already on disk will be recorded as "
                f"'skipped_already_done'.\n")

    jobs = [(prop_hi, rep) for prop_hi in args.arms for rep in range(1, args.reps + 1)]

    log("=" * 70)
    log("MSMW prop_hi SCREEN")
    log("=" * 70)
    log(f"  arms (MSMW prop_hi): {args.arms}   (baseline in this JSON: {baseline_prop_hi})")
    log(f"  rho (p_MSMW_W):      {args.rho}  held fixed")
    log(f"  replicates per arm:  {args.reps}")
    log(f"  seeds:               {args.base_seed} .. {args.base_seed + args.reps - 1}")
    log(f"                       (shared across arms -- note this does NOT give")
    log(f"                        matched networks, since prop_hi changes risk")
    log(f"                        assignment and so the whole simulation)")
    log(f"  optional outputs:    {DEFAULT_OPTIONAL_OUTPUTS}")
    log(f"  total runs:          {len(jobs)}")
    log(f"  workers:             {args.workers}")
    log(f"  output:              {out_root.resolve()}")
    log("=" * 70 + "\n")

    records = []
    t0 = time.time()
    if args.workers == 1:
        for prop_hi, rep in jobs:
            records.append(run_one(prop_hi, rep, base_params, args, params_dir, logs_dir))
    else:
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futures = {
                pool.submit(run_one, prop_hi, rep, base_params, args, params_dir, logs_dir):
                    (prop_hi, rep)
                for prop_hi, rep in jobs
            }
            for fut in as_completed(futures):
                prop_hi, rep = futures[fut]
                try:
                    records.append(fut.result())
                except Exception as exc:           # noqa: BLE001
                    log(f"[{arm_label(prop_hi)}/rep_{rep:03d}] DRIVER ERROR: {exc!r}")
                    records.append({
                        "prop_hi": prop_hi, "replicate": rep, "outcome": "driver_error",
                        "reason": repr(exc)[:300],
                    })

    elapsed = time.time() - t0
    log(f"\nAll runs finished in {elapsed / 60:.1f} minutes "
        f"({elapsed / 3600:.2f} hours) with {args.workers} worker(s).")

    write_outcomes(records, args)
    aggregate(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
