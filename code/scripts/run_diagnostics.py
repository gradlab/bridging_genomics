"""
Driver: one simulation -> tables -> per-simulation diagnostic figures + manifest.

    python3 -I run_diagnostics.py --sim 0.5_009 --out diagnostics_output

Replaces the plotting in `10_20_plotting_script.py` for the figures the triage
kept. The old script is not edited -- it has copies on the cluster that have
already produced output.

Every statistic comes from the tested table layer. The tables are written
alongside the figures, so a number on a figure can be found in a file.
"""
from __future__ import annotations

import argparse
import hashlib
import os
import platform
import sys
import time
from datetime import datetime

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import pandas as pd

import epidemiology_tables as ep
import partnership_tables as pt
import concurrency_tables as ct
import figure_style as fstyle
import diagnostic_figures as df_
import matching_figures as mf
from sim_io import sim_input, sha256

STRATA_INC = ["total", "behavior", "activity", "symptom"]
STRATA_PREV = ["total", "behavior", "activity", "symptom", "behavior_activity"]


# Hashes CONTENT, decompressing .gz, so an input's recorded hash is the same
# whether it sits on disk as .csv or .csv.gz. One definition, in sim_io.


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim", required=True, help="simulation directory")
    ap.add_argument("--out", default="diagnostics_output")
    ap.add_argument("--include-unpartnered", action="store_true",
                    help="include never-partnered nodes in the partner-count panels")
    args = ap.parse_args()

    sim = args.sim.rstrip("/")
    tagname = os.path.basename(sim)
    out = os.path.join(args.out, tagname)
    figs = os.path.join(out, "figures")
    tabs = os.path.join(out, "tables")
    os.makedirs(figs, exist_ok=True)
    os.makedirs(tabs, exist_ok=True)

    t0 = time.time()
    print(f"Simulation: {sim}")
    E = pd.read_csv(sim_input(sim, "edge_df"))
    T = pd.read_csv(sim_input(sim, "transmission_df"))
    N = pd.read_csv(sim_input(sim, "nodes_df"))
    nodes = sorted(N[N.columns[0]].astype(int).tolist())
    print(f"  {len(E):,} partnerships, {len(T):,} transmission rows, "
          f"{len(N):,} nodes")

    print("\nBuilding tables...")
    inc = {s: ep.build_incidence(T, N, s) for s in STRATA_INC}
    prev = {s: ep.build_prevalence(T, N, s) for s in STRATA_PREV}
    active = pt.build_active_partnerships(E)
    durations = pt.build_durations(E)
    pcounts = pt.build_partner_counts(E, N)
    iv = ct.build_interval_table(E)
    cns = ct.add_derived(ct.build_node_summary(iv, nodes))

    checks = {
        "incidence totals match real infections":
            ep.check_incidence_totals(inc["total"], T)["ok"],
        "prevalence never negative":
            ep.check_prevalence_nonneg(prev["total"])["ok"],
        "episodes == 2 x partnerships":
            pt.check_partnership_identity(pcounts, E)["ok"],
        "partnership-days == summed durations":
            pt.check_active_vs_durations(active, E)["ok"],
        "every node in the concurrency table":
            int(cns.node_id.nunique()) == len(nodes),
        "real infections (superseded dropped)":
            f"{len(ep.real_infections(T)):,} of {len(T):,}",
        "never-partnered nodes":
            int((~pcounts.ever_partnered).sum()),
    }
    for k, v in checks.items():
        print(f"   {k}: {v}")

    print("\nDrawing...")
    paths = {}
    paths.update(df_.draw_incidence(inc, figs, tagname))
    paths.update(df_.draw_prevalence(prev, figs, tagname))
    paths.update(df_.draw_active_partnerships(active, figs, tagname))
    paths.update(df_.draw_durations(durations, figs, tagname))
    paths.update(df_.draw_partner_counts(pcounts, figs, tagname,
                                         args.include_unpartnered))
    paths.update(df_.draw_max_concurrency(cns, figs, tagname, len(nodes)))
    paths.update(df_.draw_concurrency_mix(cns, figs, tagname))
    paths.update(df_.draw_infection_counts(T, N, figs, tagname))

    # M1 — matching success for THIS simulation (MK, 2026-11-24). It belongs
    # here rather than in a path of its own because it is a per-simulation
    # figure, which is what this driver is for. It needs seeker_df.csv and
    # unmatched_df.csv, which are optional simulator outputs: when they are
    # absent the run says so and carries on, because most simulations do not
    # have them and a diagnostics run must not fail on that.
    for k in paths:
        print(f"   {k}.png")

    m1 = mf.one_simulation(sim, figs, tabs)
    if m1:
        paths["M1_matching"] = m1["M1_matching"]
        print(f"   {os.path.basename(m1['M1_matching'])}"
              f"  (+ {os.path.basename(m1['M1_matching_table'])})")
    else:
        print(f"   M1 skipped: {sim}/ has no "
              f"{' / '.join(mf.TRACKING_FILES)}")

    tables = {f"incidence_{s}": inc[s] for s in STRATA_INC}
    tables.update({f"prevalence_{s}": prev[s] for s in STRATA_PREV})
    tables.update({"active_partnerships": active, "durations": durations,
                   "partner_counts": pcounts, "concurrency_node_summary": cns})
    for name, d in tables.items():
        d.to_csv(os.path.join(tabs, f"{name}.csv"), index=False)

    man = os.path.join(out, "DIAGNOSTICS_MANIFEST.txt")
    with open(man, "w") as fh:
        fh.write("=" * 70 + "\nPER-SIMULATION DIAGNOSTICS — PROVENANCE\n" + "=" * 70 + "\n")
        fh.write(f"written    : {datetime.now().astimezone():%Y-%m-%d %H:%M:%S %Z}\n")
        fh.write(f"simulation : {sim}\n")
        fh.write(f"elapsed    : {time.time()-t0:.1f}s\n\n")
        fh.write("CODE\n")
        for m in (ep, pt, ct, fstyle, df_, mf, sys.modules[__name__]):
            p = os.path.abspath(m.__file__)
            fh.write(f"  {os.path.basename(p):<34} {sha256(p)}\n")
        fh.write(f"\nWINDOW\n  days {ep.WINDOW_START}-{ep.WINDOW_END} "
                 f"({ep.WINDOW_END-ep.WINDOW_START+1} days, "
                 f"{pt.window_years():.4f} years)\n")
        fh.write("  full span including burn-in: for a diagnostic the burn-in\n"
                 "  is the content. Both ends are clips.\n\n")
        fh.write("DEFINITIONS\n")
        fh.write("  a real infection : superseded_simultaneous == False\n")
        fh.write("  partner counts   : EPISODES per node, not distinct partners\n")
        fh.write("  concurrency      : node-days; each partnership counts for both\n")
        fh.write(f"  smoothing        : {df_.SMOOTH}-day centered moving average,\n")
        fh.write("                     drawn over the raw daily values\n\n")
        fh.write("INPUTS\n")
        for lbl in ("edge_df", "transmission_df", "nodes_df", "parameters_used"):
            # The csv tables may be gzipped; parameters_used.json is not.
            if lbl == "parameters_used":
                p = f"{sim}/parameters_used.json"
            else:
                try:
                    p = sim_input(sim, lbl)
                except FileNotFoundError:
                    continue
            if os.path.exists(p):
                fh.write(f"  {lbl}\n    {p}\n    sha256 : {sha256(p)}\n")
        fh.write("\nCHECKS\n")
        for k, v in checks.items():
            fh.write(f"  {k} : {v}\n")
        fh.write("\nOUTPUTS\n")
        for k, p in sorted(paths.items()):
            fh.write(f"  {os.path.basename(p)}  {sha256(p)}\n")
        for name in sorted(tables):
            p = os.path.join(tabs, f"{name}.csv")
            fh.write(f"  {name}.csv  {sha256(p)}\n")
        fh.write("\nENVIRONMENT\n")
        fh.write(f"  python {sys.version.split()[0]}  pandas {pd.__version__}  "
                 f"numpy {np.__version__}\n"
                 f"  platform {platform.system()} {platform.machine()}\n")
        fh.write("\nLIMIT\n  Hashes record what was read at read time. Nothing\n"
                 "  here detects a correct input replaced after it was read.\n")

    print(f"\nDone in {time.time()-t0:.1f}s -> {out}/")


if __name__ == "__main__":
    main()
