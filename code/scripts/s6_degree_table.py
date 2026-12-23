"""
The table that accompanies S6: degree distribution over the OBSERVATION period.

    python3 -I s6_degree_table.py --sims 0.5_009 0.5_017 0.5_026 \
        --out s6_table_output

MK asked for this on 2026-11-24: "the median in the simulation period for % of
nodes with degree 0, 1, 2, 3, or 4 or more with windows 1, 7, 28, 90, 365,
1825, and over the full 10 years. Bc then you could see that only 2% are
unpartnered over the whole period."

THE MEASUREMENT PERIOD
----------------------
Days 12,000-15,649 — the OBSERVATION period, 3,650 days, which is exactly 10.0
years at the 365-day year this codebase uses everywhere
(`partnership_tables.window_years` divides by 365.0). This is NOT the window
S6 itself draws: the figure spans the full run, 2,000-15,649, with the burn-in
shaded. The figure answers "how does this move over the run"; the table
answers "what is it during the period the bridging analysis measures". They
are different questions and will not agree, which is the point of having both.

TWO DIFFERENT NUMBERS, AND WHY BOTH ARE HERE
---------------------------------------------
For a window W, a node's degree is evaluated on a DAY, looking back W days. So
"the share at degree 0 for W = 365" is a different number on every day, and a
table needs one. There are two honest ways to collapse it, and they mean
different things:

  MEDIAN ACROSS DAYS  — the typical day in the observation period. This is the
      main table. Computed within each simulation first, then the median taken
      across simulations, the same order discipline the smoothing uses.

  AT THE FINAL DAY    — evaluated once, on day 15,649. For W = 3,650 this is
      the exact thing MK asked for: the trailing 3,650-day window on the last
      day covers days 12,000-15,649 and nothing else, so degree 0 there is
      "held no partnership at any point in the ten-year observation period".
      For smaller W it is just one day's value and is reported only so the
      3,650 row is not a lone special case.

THE 2% IS A DIFFERENT NUMBER AGAIN — read this before quoting it
-----------------------------------------------------------------
The 2.17% measured on 2026-11-24 is the share of nodes holding no partnership
anywhere in the FULL 13,650-day run, which is 37.4 years, not 10. Over a
10-year window more nodes are idle, simply because it is a quarter of the time.
This script prints both so they cannot be confused: the W = 3,650 degree-0
cell, and the full-span figure beside it.

CONVENTION
----------
Episodes, per MK's decision of 2026-11-24: partnering twice with the same
person inside the window counts as two. `rolling_concurrency_tables.COUNT_DISTINCT`
is False and this script asserts that rather than assuming it.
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

import concurrency_tables as ct
import rolling_concurrency_tables as rc
import partnership_tables as pt
from sim_io import sim_input, sha256

# The observation period. Taken from concurrency_tables rather than retyped,
# so it cannot drift from the rest of the pipeline.
OBS_START = ct.OBSERVATION_START      # 12000
OBS_END = ct.OBSERVATION_END          # 15649

YEAR = 365
WINDOWS = [1, 7, 28, 90, 365, 5 * YEAR, 10 * YEAR]   # ..., 1825, 3650
DEGREES = [0, 1, 2, 3, 4]             # 4 means "4 or more"
DEG_LABEL = {0: "0", 1: "1", 2: "2", 3: "3", 4: "4 or more"}


# Hashes CONTENT, decompressing .gz, so an input's recorded hash is the
# same whether it sits on disk as .csv or .csv.gz. One definition, in
# sim_io, shared with the rest of the pipeline.


def per_simulation_table(E, nodes, W):
    """day x degree -> % of nodes, over the observation period, for one sim.

    The window is the OBSERVATION period and `lookback_before_window` is left
    at its default True, so every day in it gets a full W-day lookback even
    where that reaches back before day 12,000. Turning it off instead would
    make the first W-1 days systematically low — the fault C7 recorded.
    """
    iv = rc.build_rolling_interval_table(
        E, W=W, window_start=OBS_START, window_end=OBS_END)
    dd = rc.build_rolling_day_distribution(
        iv, nodes, window_start=OBS_START, window_end=OBS_END)
    dd["degree"] = dd["n_partnerships"].clip(upper=4)
    g = dd.groupby(["day", "degree"])["n_nodes"].sum().reset_index()
    g["share"] = 100 * g["n_nodes"] / len(nodes)

    # every (day, degree) cell must exist, including the empty ones, or a
    # median across days would silently skip the days a degree was absent
    full = pd.MultiIndex.from_product(
        [np.arange(OBS_START, OBS_END + 1), DEGREES], names=["day", "degree"])
    g = (g.set_index(["day", "degree"])["share"]
           .reindex(full, fill_value=0.0).reset_index(name="share"))
    return g


def compute(sims, progress=True):
    """The whole computation. Returns (A_MED, A_LAST, never_full, inputs).

    Reads edge_df and nodes_df itself rather than taking frames from the
    caller, so it behaves identically called from `run_summary_figures.py` and
    from the command line. That re-reads files the driver has already read,
    which costs a few seconds and buys one way of being wrong instead of two.
    """
    assert rc.COUNT_DISTINCT is False, (
        "COUNT_DISTINCT is True — this table would be distinct partners, not "
        "partnerships. Change it back or relabel the output.")

    n_days = OBS_END - OBS_START + 1
    years = n_days / YEAR
    if progress:
        print(f"   observation period: days {OBS_START:,}-{OBS_END:,}  "
              f"({n_days:,} days = {years:.4f} years)")
        print(f"   windows: {WINDOWS}")

    t0 = time.time()
    rows_med, rows_last, never_full = [], [], {}
    inputs = {}

    for s in sims:
        E = pd.read_csv(sim_input(s, "edge_df"))
        N = pd.read_csv(sim_input(s, "nodes_df"))
        nodes = sorted(N[N.columns[0]].astype(int).tolist())
        # Label without the extension: the file may be .csv or .csv.gz and
        # the hash is of the content either way, so naming one of them in
        # the label would be misleading half the time.
        inputs[f"{s}/edge_df"] = sim_input(s, "edge_df")
        inputs[f"{s}/nodes_df"] = sim_input(s, "nodes_df")

        # the full-span never-partnered count, for the comparison note
        iv_full = rc.build_rolling_interval_table(E, W=1)
        ns_full = rc.build_rolling_node_summary(iv_full, nodes)
        part = ns_full[ns_full.n_partnerships > 0]["node_id"].nunique()
        never_full[s] = 100 * (len(nodes) - part) / len(nodes)

        for W in WINDOWS:
            g = per_simulation_table(E, nodes, W)
            med = g.groupby("degree")["share"].median()
            last = g[g.day == OBS_END].set_index("degree")["share"]
            for d in DEGREES:
                rows_med.append({"sim_id": s, "window_days": W, "degree": d,
                                 "share": float(med[d])})
                rows_last.append({"sim_id": s, "window_days": W, "degree": d,
                                  "share": float(last[d])})
            if progress:
                print(f"   {s}  W={W:<5} done  ({time.time()-t0:.0f}s)",
                      flush=True)

    MED = pd.DataFrame(rows_med)
    LAST = pd.DataFrame(rows_last)
    A_MED, A_LAST = _across(MED), _across(LAST)
    return A_MED, A_LAST, never_full, inputs, MED


def _across(df):
    return (df.groupby(["window_days", "degree"])["share"]
              .agg(median="median", q25=lambda x: x.quantile(.25),
                   q75=lambda x: x.quantile(.75), n_sims="count")
              .reset_index())


def render_report(A_MED, A_LAST, never_full, n_sims):
    """The readable text block. Returns one string; writes nothing."""
    n_days = OBS_END - OBS_START + 1

    def render(a, title, note):
        # The label column is 15 wide, not 10: "3,650 d (10 y)" is 14
        # characters and was overflowing, which shifted every cell on the two
        # longest rows out of alignment. Caught 2026-11-24.
        W_LAB = 15
        out = [f"\n{title}", "=" * len(title), note, ""]
        head = f"   {'window':>{W_LAB}}  " + "  ".join(
            f"{DEG_LABEL[d]:>10}" for d in DEGREES) + f"  {'sum':>8}"
        out += [head, "   " + "-" * (len(head) - 3)]
        for W in WINDOWS:
            r = a[a.window_days == W].set_index("degree")["median"]
            cells = "  ".join(f"{r[d]:10.2f}" for d in DEGREES)
            tot = sum(r[d] for d in DEGREES)
            lab = f"{W:,} d"
            if W % YEAR == 0 and W >= YEAR:
                lab = f"{W:,} d ({W // YEAR} y)"
            assert len(lab) <= W_LAB, f"label {lab!r} overflows the column"
            out.append(f"   {lab:>{W_LAB}}  {cells}  {tot:8.2f}")
        return "\n".join(out)

    txt = []
    txt.append(render(
        A_MED,
        "MEDIAN ACROSS DAYS of the observation period, % of nodes",
        f"   median within each simulation across all {n_days:,} days, then "
        f"median across the {n_sims} simulations"))
    txt.append(render(
        A_LAST,
        f"AT DAY {OBS_END:,} — the last day, % of nodes",
        "   for the 3,650-day window this is EXACTLY the ten-year count: the\n"
        "   trailing window on the last day covers days 12,000-15,649 and\n"
        "   nothing else"))

    ten = A_LAST[(A_LAST.window_days == 10 * YEAR) & (A_LAST.degree == 0)]
    ten_pc = float(ten["median"].iloc[0])
    full_pc = float(np.median(list(never_full.values())))
    txt.append(f"""
THE TWO "UNPARTNERED" NUMBERS, SO THEY ARE NOT CONFUSED
=======================================================
   held no partnership in the 10-year observation period   : {ten_pc:6.2f}%
     (degree 0, W = 3,650, evaluated at day {OBS_END:,})

   held no partnership anywhere in the full 37.4-year run  : {full_pc:6.2f}%
     (the figure measured on 2026-11-24; the run is {13650/YEAR:.1f} years)

   The second is smaller because it is a longer period: a node idle for ten
   years may still partner somewhere in the other twenty-seven.
""")

    return "\n".join(txt)


def compute_and_write(sims, out_dir, progress=True, manifest_dir=None):
    """Compute the table and write every file. The one entry point.

    `run_summary_figures.py` calls this with its own tables directory, and the
    command line below calls it with --out. There is no second code path, so
    the table produced by the pipeline and the table produced by hand cannot
    differ.

    Returns a dict: the aggregate frames, the written paths, and the two
    headline numbers for the caller's manifest.
    """
    t0 = time.time()
    # manifest_dir left unset keeps the manifest beside the tables, which is
    # what a standalone --out run wants. The pipeline passes provenance/, so
    # every manifest in the repository sits in one place.
    man_dir = manifest_dir or out_dir
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(man_dir, exist_ok=True)
    A_MED, A_LAST, never_full, inputs, MED = compute(sims, progress=progress)
    report = render_report(A_MED, A_LAST, never_full, len(sims))
    if progress:
        print(report)

    n_days = OBS_END - OBS_START + 1
    years = n_days / YEAR
    written = {}
    for name, df in (("S6_degree_table_median_across_days", A_MED),
                     ("S6_degree_table_final_day", A_LAST),
                     ("S6_degree_table_per_simulation", MED)):
        p = os.path.join(out_dir, f"{name}.csv")
        df.to_csv(p, index=False)
        written[name] = p
    p = os.path.join(out_dir, "S6_degree_table.txt")
    with open(p, "w") as fh:
        fh.write(report + "\n")
    written["S6_degree_table_txt"] = p

    ten_pc = float(A_LAST[(A_LAST.window_days == 10 * YEAR)
                          & (A_LAST.degree == 0)]["median"].iloc[0])
    full_pc = float(np.median(list(never_full.values())))

    man = os.path.join(man_dir, "S6_DEGREE_TABLE_MANIFEST.txt")
    with open(man, "w") as fh:
        fh.write("=" * 70 + "\nS6 DEGREE TABLE — PROVENANCE\n" + "=" * 70 + "\n")
        fh.write(f"written      : {datetime.now().astimezone():%Y-%m-%d %H:%M:%S %Z}\n")
        fh.write(f"simulations  : {', '.join(sims)}  (n = {len(sims)})\n")
        fh.write(f"elapsed      : {time.time()-t0:.1f}s\n\nCODE\n")
        for m in (ct, rc, pt, sys.modules[__name__]):
            p = os.path.abspath(m.__file__)
            fh.write(f"  {os.path.basename(p):<34} {sha256(p)}\n")
        fh.write("\nPARAMETERS\n")
        fh.write(f"  measurement period : days {OBS_START:,}-{OBS_END:,} "
                 f"({n_days:,} days = {years:.4f} years)\n")
        fh.write(f"  windows            : {WINDOWS}\n")
        fh.write(f"  degree cap         : 4 (so '4' means 4 or more)\n")
        fh.write(f"  convention         : "
                 f"{'distinct partners' if rc.COUNT_DISTINCT else 'PARTNERSHIPS (repeats count separately)'}\n")
        fh.write("  lookback across the period start : ALLOWED (default)\n")
        fh.write("  order              : median across days WITHIN each\n")
        fh.write("                       simulation, then median ACROSS\n")
        fh.write("\nINPUTS\n")
        for k, p in inputs.items():
            fh.write(f"  {k}\n    sha256 : {sha256(p)}\n")
        fh.write("\nCHECKS\n")
        for W in WINDOWS:
            r = A_MED[A_MED.window_days == W]["median"].sum()
            fh.write(f"  W={W:<5} median row sums to {r:.4f} "
                     f"(medians need not sum to exactly 100)\n")
        fh.write("\nENVIRONMENT\n")
        fh.write(f"  python {sys.version.split()[0]}  pandas {pd.__version__}  "
                 f"numpy {np.__version__}\n"
                 f"  platform {platform.system()} {platform.machine()}\n")

    written["manifest"] = man
    if progress:
        print(f"\n   wrote {len(written)} files to {out_dir}/  "
              f"in {time.time()-t0:.1f}s")

    return {
        "median_across_days": A_MED,
        "final_day": A_LAST,
        "per_simulation": MED,
        "written": written,
        "report": report,
        "degree0_ten_year_pct": ten_pc,
        "degree0_full_run_pct": full_pc,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sims", nargs="+", required=True)
    ap.add_argument("--out", default="s6_table_output")
    args = ap.parse_args()
    print(f"Convention: episodes (COUNT_DISTINCT = {rc.COUNT_DISTINCT})\n")
    compute_and_write(args.sims, args.out)


if __name__ == "__main__":
    main()
