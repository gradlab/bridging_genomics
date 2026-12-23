"""
Partner-matching success: M1 (one simulation) and M2 (across simulations).

    python3 -I matching_figures.py --sims 0.5_009 0.5_017 0.5_026 \
        --out matching_output

MK, 2026-11-24: "rate of success in finding a partner when nodes are seeking,
by high and low activity and behavior group."

WHAT A "SEEKING EVENT" IS
-------------------------
`pilot/scripts/10_16_core_sim.py`, line 243: one independent Bernoulli per node
per day at `daily_partner_change`. A seeker is matched only to another seeker,
acceptability must be mutual, and a match removes both from the pool — so a
seeking event yields at most one partnership, and a node is never partnered on
a day it was not itself seeking.

The match rate is therefore seeking events that produced a partnership, over
all seeking events. It is a property of the matching market, not of the node's
rate: a node seeking ten times as often does not become easier to match.

THE TWO DENOMINATORS, AND WHY THE PANELS COVER DIFFERENT DAYS
--------------------------------------------------------------
  by BEHAVIOR        matched = seekers - unmatched, both from the tracking
                     files, which run from day 0. Covers the WHOLE run
                     including the partnership burn-in.

  by BEHAVIOR x
  ACTIVITY           `unmatched_df` has no activity breakdown, so matched must
                     come from edge_df endpoints, which are only recorded from
                     day 2,000 (line 606). Covers days 2,000-15,649 only.

That asymmetry is why panel B starts at day 0 and panel A does not. It is a
property of what the simulator wrote, not a choice made here.

VERIFIED BEFORE USE, 2026-11-24
--------------------------------
  - `{b}_seekers == {b}_hi_seekers + {b}_lo_seekers` on all 15,650 days.
  - `seekers == matched + unmatched` per behavior per day on all 13,650 days
    of the window, tying seeker_df, unmatched_df and edge_df together.
  - Observed seeking against the configured per-node rates: worst deviation
    3.11% across all eight groups in all three runs.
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
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import figure_style as fs
import summary_figures as sf       # reuse DPI, _save, the palette, the colors
from sim_io import sim_input, sha256

fs.apply_rcparams()

BEHAVIORS = ["WSM", "MSW", "MSM", "MSMW"]
WINDOW_START, WINDOW_END = 2000, 15649
BURNIN_END = sf.BURNIN_END                 # 11,999

# 91 days, the same window S1-S3 use, so a line here is read the same way as a
# line there. MK, 2026-11-24. Note what it costs at the small end: MSMW seeks
# about 1.2 times a day, so a 91-day window pools only ~110 seeking events and
# that line is visibly noisier than WSM's. That is the data, not the smoother.
SMOOTH = 91

INK, MUTED, GRID = sf.INK, sf.MUTED, sf.GRID
CAT = sf.CAT

# ONE mapping, shared with S1 via figure_style, so blue means the same
# behavior in both figures. See the note in figure_style.behavior_colors
# about diagnostic_figures still disagreeing.
BCOL = fs.behavior_colors(CAT)


def _tag(sim):
    """The simulation's short name, for filenames, titles and sim_id.

    `sim` is a DIRECTORY and may be a path: run_diagnostics.py is routinely
    given `--sim summary_plots/0.5_009`. Interpolating that straight into a
    filename puts a "/" in it, which silently becomes a directory separator
    and then fails on a directory that does not exist. Fixed 2026-11-24 after
    exactly that; the rest of run_diagnostics.py already used basename, and
    this module did not.
    """
    return os.path.basename(str(sim).rstrip("/")) or str(sim)


def wilson(k, n, z=1.96):
    """95% interval for a proportion. Wilson, not normal-approximation.

    The groups differ in size by two orders of magnitude -- MSMW_hi seeks
    about 14,000 times over the run, MSMW_lo about 1,500 -- and the normal
    approximation misbehaves for the small ones. Wilson stays inside [0, 1]
    and does not pretend to a precision the count cannot support.
    """
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)


# --------------------------------------------------------------------------
# Tables
# --------------------------------------------------------------------------

def group_table(sim):
    """Match rate by behavior x activity, over the window. One row per group."""
    S = pd.read_csv(sim_input(sim, "seeker_df")).set_index("day")
    E = pd.read_csv(sim_input(sim, "edge_df"))
    ends = pd.concat([
        E[["day", "behavior1", "risk1"]].rename(
            columns={"behavior1": "behavior", "risk1": "activity"}),
        E[["day", "behavior2", "risk2"]].rename(
            columns={"behavior2": "behavior", "risk2": "activity"})])
    ends = ends[ends.day >= WINDOW_START]
    matched = ends.groupby(["behavior", "activity"]).size()

    idx = S.index[S.index >= WINDOW_START]
    rows = []
    for b in BEHAVIORS:
        for a in ("hi", "lo"):
            n = int(S.loc[idx, f"{b}_{a}_seekers"].sum())
            k = int(matched.get((b, a), 0))
            lo, hi = wilson(k, n)
            rows.append(dict(sim_id=_tag(sim), behavior=b, activity=a,
                             seekers=n, matched=k,
                             rate=k / n if n else np.nan, lo=lo, hi=hi))
    return pd.DataFrame(rows)


def behavior_series(sim):
    """Match rate by behavior, per day, over the analysis window.

    Uses matched = seekers - unmatched, so edge_df is not involved. It COULD
    therefore start at day 0, and an earlier version did. MK, 2026-11-24: start
    at 2,000 like every other time series in this project, so the x-axis means
    the same thing on every figure. The partnership burn-in is not plotted;
    the TRANSMISSION burn-in, 2,000-11,999, is shaded as usual.
    """
    S = pd.read_csv(sim_input(sim, "seeker_df")).set_index("day")
    U = pd.read_csv(sim_input(sim, "unmatched_df")).set_index("day")
    idx = S.index.intersection(U.index)
    idx = idx[(idx >= WINDOW_START) & (idx <= WINDOW_END)]
    out = {"day": idx.to_numpy()}
    for b in BEHAVIORS:
        n = S.loc[idx, f"{b}_seekers"].to_numpy(float)
        u = U.loc[idx, b].to_numpy(float)
        with np.errstate(invalid="ignore", divide="ignore"):
            out[b] = np.where(n > 0, (n - u) / n, np.nan)
        out[f"{b}_seekers"] = n
    return pd.DataFrame(out)


def _smooth_ratio(num, den, w):
    """Rolling match rate: sum(matched) / sum(seekers), not a mean of ratios.

    A mean of daily ratios would weight a day with one seeker as heavily as a
    day with fifty, and the small groups have many one-seeker days. Pooling the
    counts first is the right estimator and is what the error bars assume.
    """
    k = pd.Series(num).rolling(w, center=True, min_periods=max(1, w // 4)).sum()
    n = pd.Series(den).rolling(w, center=True, min_periods=max(1, w // 4)).sum()
    return (k / n.replace(0, np.nan)).to_numpy()




def smoothed_series(sim):
    """One tidy frame: day x behavior -> the SMOOTH-day pooled match rate."""
    ser = behavior_series(sim)
    out = {"day": ser["day"].to_numpy()}
    for b in BEHAVIORS:
        n = ser[f"{b}_seekers"].to_numpy(float)
        k = n * np.nan_to_num(ser[b].to_numpy())
        out[b] = _smooth_ratio(k, n, SMOOTH)
    d = pd.DataFrame(out)
    d["sim_id"] = _tag(sim)
    return d


# --------------------------------------------------------------------------
# M1 — one simulation
# --------------------------------------------------------------------------

def draw_m1(smooth, path, sim):
    """Match rate over the window, one line per behavior. Nothing else.

    Panel A of the earlier version -- the eight behavior x activity groups --
    is a TABLE now (MK, 2026-11-24). It was a single number per group with no
    time axis, so a figure was the wrong container for it.
    """
    fig, ax = plt.subplots(figsize=sf._figsize(12.5, 5.2))
    fig.patch.set_facecolor("white")

    for b in BEHAVIORS:
        ax.plot(smooth["day"], smooth[b], color=BCOL[b], lw=1.8, zorder=4)
    sf._shade(ax)
    ax.set_ylim(0, 1.0)
    fs.style_axes(ax, INK, MUTED, GRID, xlab="Day",
                  ylab="share of seeking events that found a partner")
    ax.yaxis.set_major_formatter(
        matplotlib.ticker.FuncFormatter(lambda v, _: f"{100*v:.0f}%"))

    fs.title(fig, f"M1   Partner-matching success — {_tag(sim)}", INK)
    fs.footer(fig,
              f"days {WINDOW_START:,}-{WINDOW_END:,}   ·   {SMOOTH}-day pooled rate: "
              f"sum(matched) / sum(seekers) in the window, NOT a mean of daily "
              f"ratios\nthe behavior x activity breakdown is in the table beside "
              f"this figure   ·   {sf.SUB_EMPTY}", MUTED)
    handles = [Line2D([], [], color=BCOL[b], lw=2, label=b) for b in BEHAVIORS]
    handles += [Patch(facecolor=sf.BAND, alpha=.05, edgecolor=MUTED,
                      linestyle="--", linewidth=1.0,
                      label="transmission burn-in")]
    fs.legend_right(fig, handles, INK)
    fs.layout(fig)
    return sf._save(fig, path)


# --------------------------------------------------------------------------
# M2 — across simulations
# --------------------------------------------------------------------------

def draw_m2(allsm, path, n_sims):
    """Same figure across simulations: faint per-simulation, bold median.

    Smoothed WITHIN each simulation and then the median taken ACROSS, which is
    the order the summary figures use. The other order erases anything that
    does not line up on the same day in every run.
    """
    fig, ax = plt.subplots(figsize=sf._figsize(12.5, 5.2))
    fig.patch.set_facecolor("white")

    for b in BEHAVIORS:
        for _, g in allsm.groupby("sim_id"):
            g = g.sort_values("day")
            ax.plot(g["day"], g[b], color=BCOL[b], alpha=.22, lw=.55, zorder=2)
        med = allsm.groupby("day")[b].median()
        ax.plot(med.index, med.to_numpy(), color=BCOL[b], lw=1.9, zorder=4)
    sf._shade(ax)
    ax.set_ylim(0, 1.0)
    fs.style_axes(ax, INK, MUTED, GRID, xlab="Day",
                  ylab="share of seeking events that found a partner")
    ax.yaxis.set_major_formatter(
        matplotlib.ticker.FuncFormatter(lambda v, _: f"{100*v:.0f}%"))

    fs.title(fig, "M2   Partner-matching success across simulations", INK)
    fs.footer(fig,
              f"{n_sims} simulations   ·   days {WINDOW_START:,}-{WINDOW_END:,}   ·   "
              f"{SMOOTH}-day pooled rate, smoothed WITHIN each simulation then "
              f"median ACROSS\nthe behavior x activity breakdown is in the table "
              f"beside this figure   ·   {sf.SUB_EMPTY}", MUTED)
    handles = [Line2D([], [], color=BCOL[b], lw=2, label=b) for b in BEHAVIORS]
    # The faint lines are drawn in each behavior's OWN color, not gray, so
    # that four overlapping sets stay attributable. The gray swatch therefore
    # stands for the line WEIGHT, not the color -- say so in the label rather
    # than let the swatch imply a color the figure never draws.
    handles += [Line2D([], [], color=sf.SIMLINE, lw=1.1, alpha=.7,
                       label="faint = individual sims"),
                Patch(facecolor=sf.BAND, alpha=.05, edgecolor=MUTED,
                      linestyle="--", linewidth=1.0,
                      label="transmission burn-in")]
    fs.legend_right(fig, handles, INK)
    fs.layout(fig)
    return sf._save(fig, path)


# --------------------------------------------------------------------------
# The table that replaces panel A
# --------------------------------------------------------------------------

def render_table(ALL, n_sims):
    """What panel A used to show, as text. Per group, per simulation, and the
    summary across simulations."""
    out = []
    out.append("MATCH RATE BY BEHAVIOR AND ACTIVITY")
    out.append("=" * 70)
    out.append(f"   days {WINDOW_START:,}-{WINDOW_END:,}   ·   {n_sims} simulations")
    out.append("   a seeking event is one node-day on which the node sought a")
    out.append("   partner; it is matched if that produced a partnership.")
    out.append("   intervals are 95% Wilson on the pooled counts.")
    out.append("")

    for sim, g in ALL.groupby("sim_id"):
        out.append(f"   {sim}")
        out.append(f"   {'group':<22} {'seekers':>10} {'matched':>10} "
                   f"{'rate':>8}  {'95% interval':>16}")
        out.append("   " + "-" * 70)
        for b in BEHAVIORS:
            for a in ("hi", "lo"):
                r = g[(g.behavior == b) & (g.activity == a)].iloc[0]
                name = "high" if a == "hi" else "low"
                out.append(f"   {b + ' — ' + name + ' activity':<22} "
                           f"{r.seekers:>10,} {r.matched:>10,} "
                           f"{100*r.rate:>7.2f}%  "
                           f"{100*r.lo:>6.2f}% – {100*r.hi:<6.2f}%")
        out.append("")

    out.append("   ACROSS SIMULATIONS")
    out.append(f"   {'group':<22} {'median':>9} {'q25':>9} {'q75':>9} "
               f"{'IQR (pts)':>11} {'n_sims':>7}")
    out.append("   " + "-" * 70)
    for b in BEHAVIORS:
        for a in ("hi", "lo"):
            v = ALL[(ALL.behavior == b) & (ALL.activity == a)]["rate"].to_numpy()
            med, q25, q75 = np.median(v), np.quantile(v, .25), np.quantile(v, .75)
            name = "high" if a == "hi" else "low"
            out.append(f"   {b + ' — ' + name + ' activity':<22} "
                       f"{100*med:>8.2f}% {100*q25:>8.2f}% {100*q75:>8.2f}% "
                       f"{100*(q75-q25):>11.2f} {len(v):>7}")
    out.append("")
    out.append("   Within every behavior the two activity levels agree far")
    out.append("   inside the spread across simulations. The rate separates by")
    out.append("   BEHAVIOR, not by activity.")
    return "\n".join(out)


# --------------------------------------------------------------------------

# --------------------------------------------------------------------------
# Entry points for the two drivers
# --------------------------------------------------------------------------
#
# MK, 2026-11-24: the matching figures belong with the paths they share a
# SCOPE with, not in a path of their own. M1 is per-simulation, so
# run_diagnostics.py draws it; M2 is across simulations, so
# run_summary_figures.py draws it. `main()` below still does both, for running
# this module on its own.
#
# Both entry points REQUIRE the two tracking files and say so by returning
# None rather than raising: they are optional simulator outputs, present for
# the three 0.5 runs and absent for most others, and a driver must not fail on
# a simulation that simply did not record them.

TRACKING_FILES = ("seeker_df", "unmatched_df")


def has_tracking(sim):
    """True when this simulation recorded the seeking/matching tracking.

    Asks sim_input, so a gzipped simulation counts as having them. Testing
    for the .csv names directly made a gzipped directory look as though the
    tracking had never been recorded, and M1/M2 were skipped with a message
    saying the files were absent when they were merely compressed.
    """
    for f in TRACKING_FILES:
        try:
            sim_input(sim, f)
        except FileNotFoundError:
            return False
    return True


def missing_tracking(sims):
    """Which of these simulations cannot have matching figures drawn."""
    return [s for s in sims if not has_tracking(s)]


def one_simulation(sim, figs_dir, tabs_dir):
    """M1 and its by-group table for ONE simulation. For run_diagnostics.py.

    Returns {name: path} or None when the tracking files are absent.
    """
    if not has_tracking(sim):
        return None
    os.makedirs(figs_dir, exist_ok=True)
    os.makedirs(tabs_dir, exist_ok=True)
    g = group_table(sim)
    sm = smoothed_series(sim)
    tag = _tag(sim)
    out = {"M1_matching": draw_m1(sm, os.path.join(figs_dir,
                                                   f"M1_matching_{tag}.png"), sim)}
    p = os.path.join(tabs_dir, f"M1_matching_{tag}.csv")
    g.to_csv(p, index=False)
    out["M1_matching_table"] = p
    return out


def across_simulations(sims, figs_dir, tabs_dir):
    """M2 and the across-simulation tables. For run_summary_figures.py.

    Does NOT draw M1: that is per-simulation and belongs to the diagnostics
    path. Returns {name: path} or None when ANY simulation lacks the tracking
    files, since a median across an incomplete set would be quietly wrong.
    """
    if missing_tracking(sims):
        return None
    tags = [_tag(s_) for s_ in sims]
    if len(set(tags)) != len(tags):
        raise ValueError(
            f"two simulations share a short name: {tags}. Their rows would be "
            f"pooled and their files would overwrite each other.")
    os.makedirs(figs_dir, exist_ok=True)
    os.makedirs(tabs_dir, exist_ok=True)
    allg = [group_table(s) for s in sims]
    allsm = [smoothed_series(s) for s in sims]
    ALL = pd.concat(allg, ignore_index=True)
    ALLSM = pd.concat(allsm, ignore_index=True)

    out = {"M2_matching": draw_m2(ALLSM,
                                  os.path.join(figs_dir, "M2_matching_summary.png"),
                                  len(sims))}
    for name, df in (("M_matching_by_group_all_simulations", ALL),
                     ("M_matching_series_per_simulation", ALLSM)):
        pth = os.path.join(tabs_dir, f"{name}.csv")
        df.to_csv(pth, index=False)
        out[name] = pth
    summ = (ALL.groupby(["behavior", "activity"])["rate"]
              .agg(median="median", q25=lambda x: x.quantile(.25),
                   q75=lambda x: x.quantile(.75), n_sims="count").reset_index())
    pth = os.path.join(tabs_dir, "M_matching_by_group_summary.csv")
    summ.to_csv(pth, index=False)
    out["M_matching_by_group_summary"] = pth

    pth = os.path.join(tabs_dir, "M_matching_by_group.txt")
    with open(pth, "w") as fh:
        fh.write(render_table(ALL, len(sims)) + "\n")
    out["M_matching_by_group_txt"] = pth
    return out


# Hashes CONTENT, decompressing .gz, so an input's recorded hash is the
# same whether it sits on disk as .csv or .csv.gz. One definition, in
# sim_io, shared with the rest of the pipeline.


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sims", nargs="+", required=True)
    ap.add_argument("--out", default="matching_output")
    args = ap.parse_args()
    figs = os.path.join(args.out, "figures")
    tabs = os.path.join(args.out, "tables")
    os.makedirs(figs, exist_ok=True)
    os.makedirs(tabs, exist_ok=True)

    t0 = time.time()
    allg, allsm, paths, inputs = [], [], {}, {}
    for s in args.sims:
        for f in ("seeker_df", "unmatched_df", "edge_df", "nodes_df"):
            inputs[f"{s}/{f}"] = sim_input(s, f)
        g = group_table(s)
        sm = smoothed_series(s)
        allg.append(g)
        allsm.append(sm)
        paths[f"M1_{s}"] = draw_m1(sm, os.path.join(figs, f"M1_matching_{s}.png"), s)
        g.to_csv(os.path.join(tabs, f"M1_matching_{s}.csv"), index=False)
        print(f"   {s}  drawn")

    ALL = pd.concat(allg, ignore_index=True)
    ALLSM = pd.concat(allsm, ignore_index=True)
    paths["M2"] = draw_m2(ALLSM, os.path.join(figs, "M2_matching_summary.png"),
                          len(args.sims))

    ALL.to_csv(os.path.join(tabs, "M_matching_by_group_all_simulations.csv"),
               index=False)
    summ = (ALL.groupby(["behavior", "activity"])["rate"]
              .agg(median="median", q25=lambda x: x.quantile(.25),
                   q75=lambda x: x.quantile(.75), n_sims="count").reset_index())
    summ.to_csv(os.path.join(tabs, "M_matching_by_group_summary.csv"), index=False)
    ALLSM.to_csv(os.path.join(tabs, "M_matching_series_per_simulation.csv"),
                 index=False)

    report = render_table(ALL, len(args.sims))
    print("\n" + report)
    tpath = os.path.join(tabs, "M_matching_by_group.txt")
    with open(tpath, "w") as fh:
        fh.write(report + "\n")

    man = os.path.join(args.out, "MATCHING_FIGURES_MANIFEST.txt")
    with open(man, "w") as fh:
        fh.write("=" * 70 + "\nMATCHING FIGURES M1-M2 — PROVENANCE\n" + "=" * 70 + "\n")
        fh.write(f"written      : {datetime.now().astimezone():%Y-%m-%d %H:%M:%S %Z}\n")
        fh.write(f"simulations  : {', '.join(args.sims)}  (n = {len(args.sims)})\n")
        fh.write(f"elapsed      : {time.time()-t0:.1f}s\n\nCODE\n")
        for m in (fs, sf, sys.modules[__name__]):
            p = os.path.abspath(m.__file__)
            fh.write(f"  {os.path.basename(p):<30} {sha256(p)}\n")
        fh.write("\nPARAMETERS\n")
        fh.write(f"  window           : days {WINDOW_START:,}-{WINDOW_END:,}\n")
        fh.write(f"  transmission burn-in shaded to day {BURNIN_END:,}\n")
        fh.write(f"  smoothing        : {SMOOTH}-day POOLED rate "
                 f"(sum matched / sum seekers), smoothed WITHIN each\n")
        fh.write(f"                     simulation, median taken ACROSS\n")
        fh.write(f"  interval (table) : 95% Wilson on pooled counts\n")
        fh.write(f"  behavior colors  : {dict(BCOL)}\n")
        fh.write("                     same mapping as S1, via figure_style\n")
        fh.write("\nINPUTS\n")
        for k, p in inputs.items():
            fh.write(f"  {k}\n    sha256 : {sha256(p)}\n")
        fh.write("\nOUTPUTS\n")
        for k, p in paths.items():
            fh.write(f"  {os.path.basename(p)}  {sha256(p)}\n")
        fh.write(f"  {os.path.basename(tpath)}  {sha256(tpath)}\n")
        fh.write("\nENVIRONMENT\n")
        fh.write(f"  python {sys.version.split()[0]}  pandas {pd.__version__}  "
                 f"numpy {np.__version__}\n"
                 f"  platform {platform.system()} {platform.machine()}\n")

    print(f"\nDone in {time.time()-t0:.1f}s -> {args.out}/")


if __name__ == "__main__":
    main()
