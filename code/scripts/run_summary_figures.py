"""
Driver: per-simulation tables -> aggregation -> S1-S6, with a manifest.

    python3 -I run_summary_figures.py --sims 0.5_009 0.5_017 0.5_026 \
        --out summary_output

Every statistic is computed by the tested table and aggregation layers; this
script only orchestrates and renders.
"""
from __future__ import annotations

import argparse
import gzip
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
import rolling_concurrency_tables as rc
import aggregate_across_simulations as agg
import figure_style as fstyle
import matching_figures as mf
import s6_degree_table as s6t
import summary_figures as sf

S6_WINDOWS = [1, 7, 28, 90, 180, 365, 1825]
# What the FIGURE draws. W = 180 is computed and tabulated but not plotted
# (MK, 2026-11-23): 90 and 365 bracket it and six lines per panel was too many.
#
# W = 1825 (five years) was previewed and left out on 2026-11-24, then added
# back the same day. Two things to know about it, both recorded because they
# are properties of the data and will not go away:
#   - It rescales degrees 2, 3 and 4+. Those panels have free y-axes, so the
#     five shorter windows compress toward the bottom. That is the cost.
#   - Its first 1,825 days are the window FILLING, not the network changing:
#     no partnership starts before day 2,000, so a trailing 1,825-day window
#     is not full until day 3,824 -- 13.4% of the x-axis. The steep early
#     climb is that, and is not a trend.
S6_FIGURE_WINDOWS = [1, 7, 28, 90, 365, 1825]

# Smoothing for the SUMMARY time series (S1-S3). The per-simulation diagnostics
# keep the 7-day window -- MK likes the day-to-day variation there -- but at a
# 13,650-day x-axis a 7-day mean is a wall of ink and the median line is lost
# inside it. Tested at 7 / 29 / 91 / 365 on the same data; 91 is where the
# median, the band and the per-simulation lines become separable.
#
# 91, not 90: 91 = 13 weeks exactly and is ODD, so the window has a true center
# and needs no half-weight endpoints. An even window has no middle day.
SUMMARY_SMOOTH = 91
S4_CASUAL_WIDTH = 1
S4_STEADY_WIDTH = 250
S6_STRIDE = 30          # evaluate the degree time series every Nth day


# sha256 hashes CONTENT, so an input's recorded hash is the same whether it
# sits on disk as .csv or .csv.gz, and stays comparable with the manifest of
# the run that produced the published figures.
from sim_io import sim_input, sha256  # noqa: E402


def tag(df, sim):
    df = df.copy()
    df["sim_id"] = sim
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sims", nargs="+", required=True)
    ap.add_argument("--out", default="summary_output")
    # Optional overrides. Left unset, everything lands under --out exactly as
    # before, which is what an ad-hoc run wants. Set, they let a run write
    # into a tree that keeps figures, tables and manifests in separate places
    # -- the repository's layout, where a tables/ directory inside figures/
    # would be a mislabel.
    ap.add_argument("--fig-dir", default=None,
                    help="where the figures go (default: <out>/figures)")
    ap.add_argument("--tab-dir", default=None,
                    help="where the tables go (default: <out>/tables)")
    ap.add_argument("--manifest-dir", default=None,
                    help="where the manifest goes (default: <out>)")
    args = ap.parse_args()

    figs_dir = args.fig_dir or os.path.join(args.out, "figures")
    tabs_dir = args.tab_dir or os.path.join(args.out, "tables")
    man_dir = args.manifest_dir or args.out
    for d in (figs_dir, tabs_dir, man_dir):
        os.makedirs(d, exist_ok=True)

    t_start = time.time()
    print(f"Simulations: {', '.join(args.sims)}\n")

    inc_t, inc_g, prev_t, prev_s = [], [], [], []
    act, dur, pc, s6 = [], [], [], []
    inputs = {}

    for s in args.sims:
        t0 = time.time()
        p_edge = sim_input(s, "edge_df")
        p_trans = sim_input(s, "transmission_df")
        p_nodes = sim_input(s, "nodes_df")
        E = pd.read_csv(p_edge)
        T = pd.read_csv(p_trans)
        N = pd.read_csv(p_nodes)
        nodes = sorted(N[N.columns[0]].astype(int).tolist())
        for lbl, p in (("edge_df", p_edge),
                       ("transmission_df", p_trans),
                       ("nodes_df", p_nodes)):
            inputs[f"{s}/{lbl}"] = p

        inc_t.append(tag(ep.build_incidence(T, N, "total"), s))
        inc_g.append(tag(ep.build_incidence(T, N, "behavior_activity"), s))
        prev_t.append(tag(ep.build_prevalence(T, N, "total"), s))
        prev_s.append(tag(ep.build_prevalence(T, N, "symptom"), s))
        act.append(tag(pt.build_active_partnerships(E), s))
        dur.append(tag(pt.build_durations(E), s))
        pc.append(tag(pt.build_partner_counts(E, N), s))

        days = np.arange(ep.WINDOW_START, ep.WINDOW_END + 1, S6_STRIDE)
        for W in S6_WINDOWS:
            iv = rc.build_rolling_interval_table(E, W=W)
            dd = rc.build_rolling_day_distribution(iv, nodes)
            dd = dd[dd.day.isin(days)].copy()
            # Multigraph degree: rolling PARTNERSHIP count, so a repeat with
            # the same person counts twice (MK, 2026-11-24). The column was
            # renamed from n_partners when the definition changed, so a stale
            # caller fails loudly here instead of reading the wrong number.
            dd["degree"] = dd["n_partnerships"].clip(upper=4)
            grp = (dd.groupby(["day", "degree"])["n_nodes"].sum()
                     .reset_index())
            grp["share"] = 100 * grp["n_nodes"] / len(nodes)
            grp["window_days"] = W
            s6.append(tag(grp, s))
        print(f"  {s}: tables built in {time.time()-t0:.1f}s")

    INC_T = pd.concat(inc_t, ignore_index=True)
    INC_G = pd.concat(inc_g, ignore_index=True)
    PREV_T = pd.concat(prev_t, ignore_index=True)
    PREV_S = pd.concat(prev_s, ignore_index=True)
    ACT = pd.concat(act, ignore_index=True)
    DUR = pd.concat(dur, ignore_index=True)
    PC = pd.concat(pc, ignore_index=True)
    S6 = pd.concat(s6, ignore_index=True)

    print("\nAggregating across simulations...")
    a_inc_t, p_inc_t = agg.aggregate_time_series(INC_T, "rate_per_person", ["day"],
                                               window=SUMMARY_SMOOTH)
    a_inc_g, p_inc_g = agg.aggregate_time_series(INC_G, "rate_per_person",
                                                 ["level", "day"], window=SUMMARY_SMOOTH)
    a_prv_t, p_prv_t = agg.aggregate_time_series(PREV_T, "prevalence", ["day"],
                                               window=SUMMARY_SMOOTH)
    a_prv_s, p_prv_s = agg.aggregate_time_series(PREV_S, "prevalence",
                                                 ["level", "day"], window=SUMMARY_SMOOTH)
    a_act, p_act = agg.aggregate_time_series(
        ACT, "n_partnerships", ["edge_type", "partnership_type", "day"],
        window=SUMMARY_SMOOTH)

    d_iw = DUR[DUR.duration_sense == "duration_in_window"].copy()
    a_dur = {}
    for ptype, width in (("casual", S4_CASUAL_WIDTH), ("steady", S4_STEADY_WIDTH)):
        g = d_iw[d_iw.partnership_type == ptype].copy()
        g["bin"] = (g["duration"] // width) * width
        gb = (g.groupby(["sim_id", "partnership_type", "bin"])["n_partnerships"]
                .sum().reset_index())
        a_dur[ptype] = agg.aggregate_shares(gb, ["partnership_type", "bin"],
                                            "n_partnerships", ["partnership_type"])

    ever = PC[PC.ever_partnered].copy()
    ever["group"] = ever.behavior + "_" + ever.activity
    a_ecdf, p_ecdf = agg.aggregate_ecdf(ever, "episodes_per_year",
                                        group_cols=["group"], n_points=160)

    # node counts per group, as a range across simulations, for the panel titles
    _gs = ever.groupby(["group", "sim_id"]).size().groupby("group")
    group_sizes = {g: (int(v.min()), int(v.max())) for g, v in _gs}

    a_s6 = (S6.groupby(["window_days", "degree", "day"])["share"]
              .agg(median="median", q25=lambda x: x.quantile(.25),
                   q75=lambda x: x.quantile(.75), n_sims="count").reset_index())

    # invariants, recorded in the manifest rather than merely checked
    checks = {
        "S1 band contains median": agg.check_band_contains_median(a_inc_g)["ok"],
        "S2 band contains median": agg.check_band_contains_median(a_prv_s)["ok"],
        "S3 band contains median": agg.check_band_contains_median(a_act)["ok"],
        "S4 casual shares sum": round(float(a_dur["casual"]["median"].sum()), 4),
        "S4 steady shares sum": round(float(a_dur["steady"]["median"].sum()), 4),
        "S5 band contains median": agg.check_band_contains_median(a_ecdf)["ok"],
        "S6 band contains median": agg.check_band_contains_median(a_s6)["ok"],
        "n_sims (interior)": int(a_inc_g[a_inc_g["median"].notna()]["n_sims"].min()),
    }
    for k, v in checks.items():
        print(f"   {k}: {v}")

    print("\nDrawing...")
    top5 = (ACT[ACT.edge_type != "ALL"]
            .groupby("edge_type")["n_partnerships"].sum()
            .nlargest(5).index.tolist())

    paths = {
        "S1_incidence": sf.draw_s1(a_inc_t, p_inc_t, a_inc_g, p_inc_g,
                                   os.path.join(figs_dir, "S1_incidence.png"),
                                   n_sims=len(args.sims)),
        "S2_prevalence": sf.draw_s2(a_prv_t, p_prv_t, a_prv_s, p_prv_s,
                                    os.path.join(figs_dir, "S2_prevalence.png"),
                                    n_sims=len(args.sims)),
        "S3_partnerships": sf.draw_s3(a_act, p_act, top5,
                                      os.path.join(figs_dir, "S3_partnerships.png"),
                                      n_sims=len(args.sims)),
        "S4_durations": sf.draw_s4(a_dur["casual"], a_dur["steady"],
                                   os.path.join(figs_dir, "S4_durations.png"),
                                   n_sims=len(args.sims),
                                   casual_width=S4_CASUAL_WIDTH,
                                   steady_width=S4_STEADY_WIDTH),
        "S5_partner_counts": sf.draw_s5(a_ecdf, p_ecdf,
                                        os.path.join(figs_dir, "S5_partner_counts.png"),
                                        n_sims=len(args.sims),
                                        group_sizes=group_sizes),
        "S6_degree": sf.draw_s6(a_s6, os.path.join(figs_dir, "S6_degree.png"),
                                S6_FIGURE_WINDOWS, n_sims=len(args.sims),
                                per_sim=S6),
    }
    for k, p in paths.items():
        print(f"   {os.path.basename(p)}")

    tables = {
        "S1_incidence_overall": a_inc_t, "S1_incidence_by_group": a_inc_g,
        "S2_prevalence_overall": a_prv_t, "S2_prevalence_by_symptom": a_prv_s,
        "S3_active_partnerships": a_act,
        "S4_durations_casual": a_dur["casual"], "S4_durations_steady": a_dur["steady"],
        "S5_partner_count_ecdf": a_ecdf, "S6_degree_distribution": a_s6,
    }
    for name, df in tables.items():
        df.to_csv(os.path.join(tabs_dir, f"{name}.csv"), index=False)

    # The table that accompanies S6 (MK, 2026-11-24). It is NOT a summary of
    # the figure: the figure spans the full run with the burn-in shaded, while
    # this is the OBSERVATION period only, days 12,000-15,649, which is exactly
    # ten years. Different question, so the two will not agree, and the table's
    # own manifest records its period so the numbers travel with it.
    #
    # It recomputes from edge_df rather than reusing S6 above, because S6 uses
    # a 30-day stride over the full span and this needs every day of a
    # different window. A few seconds, and one code path shared with the
    # command-line version instead of two that could drift.
    # M2 — matching success across these simulations (MK, 2026-11-24). An
    # across-simulations figure, so it belongs to this driver rather than to a
    # path of its own. It needs seeker_df.csv and unmatched_df.csv for EVERY
    # simulation: a median across an incomplete set would be quietly wrong, so
    # the whole figure is skipped if any one of them lacks the files.
    print("\nMatching figures...")
    m2 = mf.across_simulations(args.sims, figs_dir, tabs_dir)
    if m2:
        for k, p_ in m2.items():
            print(f"   {os.path.basename(p_)}")
        checks["M2 matching: drawn"] = True
        # M2 reads two tables per simulation that the loop above never
        # touches. Without this the manifest accounted for S1-S6 and left
        # M2's inputs unrecorded -- half the provenance for a figure the
        # same manifest lists under OUTPUTS.
        for s in args.sims:
            for lbl in mf.TRACKING_FILES:
                inputs[f"{s}/{lbl}"] = sim_input(s, lbl)
    else:
        lacking = mf.missing_tracking(args.sims)
        print(f"   skipped: no {' / '.join(mf.TRACKING_FILES)} for "
              f"{', '.join(lacking)}")
        checks["M2 matching: drawn"] = f"no, {len(lacking)} sim(s) lack tracking files"

    print("\nDegree table over the observation period...")
    s6_table = s6t.compute_and_write(args.sims, tabs_dir, progress=False,
                                     manifest_dir=man_dir)
    for k, p in s6_table["written"].items():
        print(f"   {os.path.basename(p)}")
    checks["S6 table: degree 0 over the 10-year period"] = \
        f"{s6_table['degree0_ten_year_pct']:.2f}%"
    checks["S6 table: degree 0 over the full 37.4-year run"] = \
        f"{s6_table['degree0_full_run_pct']:.2f}%"

    man = os.path.join(man_dir, "SUMMARY_FIGURES_MANIFEST.txt")
    with open(man, "w") as fh:
        fh.write("=" * 70 + "\nSUMMARY FIGURES S1-S6 — PROVENANCE\n" + "=" * 70 + "\n")
        fh.write(f"written      : {datetime.now().astimezone():%Y-%m-%d %H:%M:%S %Z}\n")
        fh.write(f"simulations  : {', '.join(args.sims)}  (n = {len(args.sims)})\n")
        fh.write(f"elapsed      : {time.time()-t_start:.1f}s\n\n")
        fh.write("CODE\n")
        for m in (ep, pt, ct, rc, agg, fstyle, mf, s6t, sf, sys.modules[__name__]):
            p = os.path.abspath(m.__file__)
            fh.write(f"  {os.path.basename(p):<36} {sha256(p)}\n")
        fh.write("\nWINDOW\n")
        fh.write(f"  days {ep.WINDOW_START}-{ep.WINDOW_END} "
                 f"({ep.WINDOW_END-ep.WINDOW_START+1} days, "
                 f"{pt.window_years():.4f} years)\n")
        fh.write("  full run, burn-in shaded: the x-axis shows the window.\n\n")
        fh.write("PARAMETERS\n")
        _fname, _fpath = fstyle.font_in_use()
        fh.write(f"  font             : {_fname}\n")
        fh.write(f"                     {_fpath}\n")
        fh.write(f"  type scale       : {fstyle.SCALE}\n")
        fh.write(f"  S6 counts        : "
                 f"{'distinct partners' if rc.COUNT_DISTINCT else 'PARTNERSHIPS (a repeat with the same person counts twice)'}\n")
        fh.write(f"  smoothing (S1-S3): {SUMMARY_SMOOTH}-day centered moving average\n")
        fh.write(f"                     (13 weeks; odd, so it has a true center)\n")
        fh.write("  smoothing order  : WITHIN simulation, then median across\n")
        fh.write(f"  S4 casual bins   : {S4_CASUAL_WIDTH} day\n")
        fh.write(f"  S4 steady bins   : {S4_STEADY_WIDTH} days\n")
        fh.write(f"  S6 windows (table) : {S6_WINDOWS}\n")
        fh.write(f"  S6 windows (figure): {S6_FIGURE_WINDOWS}\n")
        fh.write(f"  S6 day stride    : {S6_STRIDE}\n")
        fh.write(f"  S6 TABLE period  : days {s6t.OBS_START:,}-{s6t.OBS_END:,} "
                 f"({s6t.OBS_END - s6t.OBS_START + 1:,} days = "
                 f"{(s6t.OBS_END - s6t.OBS_START + 1) / 365:.4f} years)\n")
        fh.write(f"  S6 TABLE windows : {s6t.WINDOWS}\n")
        fh.write("  the S6 FIGURE spans the full run; the S6 TABLE is the\n")
        fh.write("  observation period only. They answer different questions\n")
        fh.write("  and are not expected to agree.\n\n")
        fh.write("INPUTS\n")
        for k, p in inputs.items():
            fh.write(f"  {k}\n    sha256 : {sha256(p)}\n")
        fh.write("\nCHECKS\n")
        for k, v in checks.items():
            fh.write(f"  {k} : {v}\n")
        fh.write("\nOUTPUTS\n")
        for k, p in paths.items():
            fh.write(f"  {os.path.basename(p)}  {sha256(p)}\n")
        for name in tables:
            p = os.path.join(tabs_dir, f"{name}.csv")
            fh.write(f"  {name}.csv  {sha256(p)}\n")
        for p in s6_table["written"].values():
            fh.write(f"  {os.path.basename(p)}  {sha256(p)}\n")
        if m2:
            for p in m2.values():
                fh.write(f"  {os.path.basename(p)}  {sha256(p)}\n")
        fh.write("\nENVIRONMENT\n")
        fh.write(f"  python {sys.version.split()[0]}  pandas {pd.__version__}  "
                 f"numpy {np.__version__}\n"
                 f"  platform {platform.system()} {platform.machine()}\n")
        fh.write("\nLIMIT\n  Hashes record what was read at read time. Nothing\n"
                 "  here detects a correct input replaced after it was read.\n")

    print(f"\nDone in {time.time()-t_start:.1f}s")
    print(f"  figures  : {figs_dir}")
    print(f"  tables   : {tabs_dir}")
    print(f"  manifest : {man}")


if __name__ == "__main__":
    main()
