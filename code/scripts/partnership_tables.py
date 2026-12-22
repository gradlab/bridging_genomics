"""
Partnership tables — Family 2 of the table layer.

Pure functions. Nothing here plots. `write_tables` is the only impure function.

THE WINDOW
----------
Default is the FULL span, days 2,000-15,649 (13,650 days), matching the
diagnostics decision. Both ends are CLIPS, not filters: a partnership open
across a boundary belongs in the window for the days it overlaps. Filtering on
start day instead would, at a 12,000 boundary, have dropped 1,526 of 29,213
partnerships silently -- 5.22%.

THE ANNUALIZING DIVISOR MUST MATCH THE WINDOW
----------------------------------------------
`n_years` is a COLUMN, derived from the window actually used:

    n_years = (window_end - window_start + 1) / 365

13,650/365 = 37.397 for the full span, 3,650/365 = 10.0 for the observation
window. The old script hard-wired one divisor built from a PARAMETER while a
sibling figure built its year from the DATA, so "per year" meant two different
years in two figures and nothing said so. Carrying it as a column makes that
impossible.

EPISODES, NOT DISTINCT PARTNERS
-------------------------------
`n_episodes` counts partnership records. A partnership lasting three years
counts once; two separate partnerships with the same person count twice.

This is deliberate. Nodes are exchangeable and nothing about them changes over
time, so a second partnership with the same node is the same kind of event as a
first with an equivalent node -- and because the model has NO IMMUNITY and
median infection duration is ~14 days, both parties are susceptible again long
before a pair re-partners, so it is a genuine fresh transmission opportunity.
Ground-truth bridging is computed from these partnerships.

`n_distinct_partners` is carried alongside anyway, because the two differ a lot
in the high-activity groups (median 413 episodes against 104 distinct partners
for MSM high activity) and a figure labeled "partner count" must be able to say
which it shows.

THE UNIT FOR PARTNER COUNTS IS THE PERSON
------------------------------------------
Each partnership contributes to BOTH partners' counts. That gives a free
invariant: summing `n_episodes` across nodes equals exactly twice the number of
partnerships in the window.

DURATION IS AMBIGUOUS AT THE BOUNDARY, SO BOTH ARE STORED
----------------------------------------------------------
A partnership running past the window end has a true duration and a clipped
one. `duration_true` and `duration_in_window` are both columns; the choice is
made at plot time and is visible in the file.
"""

from __future__ import annotations

import hashlib
import os
import platform
import sys
from collections import defaultdict
from datetime import datetime

import numpy as np
import pandas as pd

WINDOW_START = 2000
WINDOW_END = 15649

OBSERVATION_START = 12000
OBSERVATION_END = 15649


def window_years(window_start=WINDOW_START, window_end=WINDOW_END):
    """The annualizing divisor for THIS window. Never hard-wire it."""
    return (window_end - window_start + 1) / 365.0


def _clipped(edge_df, window_start, window_end):
    """Partnerships overlapping the window, with clipped and true spans."""
    d = edge_df
    start = d["day"].to_numpy(dtype=np.int64)
    end = start + d["duration"].to_numpy(dtype=np.int64) - 1
    cs = np.maximum(start, window_start)
    ce = np.minimum(end, window_end)
    keep = cs <= ce
    out = pd.DataFrame({
        "node1": d["node1"].to_numpy(dtype=np.int64)[keep],
        "node2": d["node2"].to_numpy(dtype=np.int64)[keep],
        "casual": d["casual"].to_numpy(dtype=np.int64)[keep],
        "start_true": start[keep], "end_true": end[keep],
        "start_in_window": cs[keep], "end_in_window": ce[keep],
    })
    if "edge_type" in d.columns:
        out["edge_type"] = d["edge_type"].to_numpy()[keep]
    out["partnership_type"] = np.where(out["casual"] == 1, "casual", "steady")
    out["duration_true"] = out["end_true"] - out["start_true"] + 1
    out["duration_in_window"] = out["end_in_window"] - out["start_in_window"] + 1
    out["clipped_left"] = out["start_true"] < window_start
    out["clipped_right"] = out["end_true"] > window_end
    return out


# --------------------------------------------------------------------------
# T2a — active partnerships per day
# --------------------------------------------------------------------------

def build_active_partnerships(edge_df, window_start=WINDOW_START,
                              window_end=WINDOW_END, by_edge_type=True):
    """day x edge_type x partnership_type -> n_partnerships.

    Every day in the window appears for every combination, so days with none
    are zero rather than absent. `edge_type` includes an "ALL" level so the
    total panel comes from the same table as the per-type panels.
    """
    cl = _clipped(edge_df, window_start, window_end)
    n_days = window_end - window_start + 1
    days = np.arange(window_start, window_end + 1, dtype=np.int64)

    types = ["ALL"]
    if by_edge_type and "edge_type" in cl.columns:
        types += sorted(cl["edge_type"].dropna().unique().tolist())

    frames = []
    for et in types:
        sub = cl if et == "ALL" else cl[cl["edge_type"] == et]
        for pt in ("casual", "steady"):
            s2 = sub[sub["partnership_type"] == pt]
            diff = np.zeros(n_days + 1, dtype=np.int64)
            for a, b in zip(s2["start_in_window"], s2["end_in_window"]):
                diff[int(a) - window_start] += 1
                diff[int(b) - window_start + 1] -= 1
            frames.append(pd.DataFrame({
                "day": days, "edge_type": et, "partnership_type": pt,
                "n_partnerships": np.cumsum(diff[:-1]),
            }))
    out = pd.concat(frames, ignore_index=True)
    return out.sort_values(["edge_type", "partnership_type", "day"]).reset_index(drop=True)


# --------------------------------------------------------------------------
# T2b — partnership durations
# --------------------------------------------------------------------------

def build_durations(edge_df, window_start=WINDOW_START, window_end=WINDOW_END):
    """partnership_type x duration -> n_partnerships, for both duration senses.

    Compact and exact: one row per (type, duration) rather than one per
    partnership. Binning is a plot-time choice and derives from this.
    """
    cl = _clipped(edge_df, window_start, window_end)
    frames = []
    for sense in ("duration_true", "duration_in_window"):
        g = (cl.groupby(["partnership_type", sense])
               .size().rename("n_partnerships").reset_index()
               .rename(columns={sense: "duration"}))
        g["duration_sense"] = sense
        frames.append(g)
    out = pd.concat(frames, ignore_index=True)
    return out[["duration_sense", "partnership_type", "duration",
                "n_partnerships"]].sort_values(
        ["duration_sense", "partnership_type", "duration"]).reset_index(drop=True)


# --------------------------------------------------------------------------
# T2c — partner counts per node
# --------------------------------------------------------------------------

def build_partner_counts(edge_df, nodes_df, window_start=WINDOW_START,
                         window_end=WINDOW_END, behavior_col="behavior",
                         hi_risk_col="hi_risk"):
    """node_id -> episodes, distinct partners, and both as yearly rates.

    EVERY node is present, including those that never partner, so the figure's
    population is a filter on the table rather than a property of it. The old
    structure was a defaultdict populated from edge_df, so 217 of 10,000 nodes
    were invisible.
    """
    cl = _clipped(edge_df, window_start, window_end)
    episodes = defaultdict(int)
    partners = defaultdict(set)
    for a, b in zip(cl["node1"], cl["node2"]):
        a, b = int(a), int(b)
        episodes[a] += 1
        episodes[b] += 1
        partners[a].add(b)
        partners[b].add(a)

    n = nodes_df.copy()
    n["activity"] = np.where(n[hi_risk_col].astype(bool), "hi", "lo")
    node_col = n.columns[0]
    ids = n[node_col].astype(int).to_numpy()

    yrs = window_years(window_start, window_end)
    out = pd.DataFrame({
        "node_id": ids,
        "behavior": n[behavior_col].to_numpy(),
        "activity": n["activity"].to_numpy(),
        "n_episodes": [episodes.get(i, 0) for i in ids],
        "n_distinct_partners": [len(partners.get(i, ())) for i in ids],
    })
    out["n_years"] = yrs
    out["episodes_per_year"] = out["n_episodes"] / yrs
    out["distinct_partners_per_year"] = out["n_distinct_partners"] / yrs
    out["ever_partnered"] = out["n_episodes"] > 0
    return out


# --------------------------------------------------------------------------
# Invariants
# --------------------------------------------------------------------------

def check_partnership_identity(partner_counts, edge_df,
                               window_start=WINDOW_START, window_end=WINDOW_END):
    """sum(n_episodes) == 2 * partnerships in the window. Each has two partners."""
    cl = _clipped(edge_df, window_start, window_end)
    got = int(partner_counts["n_episodes"].sum())
    expected = 2 * len(cl)
    return {"sum_episodes": got, "expected": expected, "ok": got == expected,
            "n_partnerships_in_window": len(cl)}


def check_active_vs_durations(active, edge_df,
                              window_start=WINDOW_START, window_end=WINDOW_END):
    """Partnership-days from the daily table == summed in-window durations."""
    cl = _clipped(edge_df, window_start, window_end)
    expected = int(cl["duration_in_window"].sum())
    got = int(active.loc[active.edge_type == "ALL", "n_partnerships"].sum())
    return {"partnership_days": got, "expected": expected, "ok": got == expected}


def check_durations_complete(dur, edge_df,
                             window_start=WINDOW_START, window_end=WINDOW_END):
    """Each duration sense must account for every partnership in the window."""
    cl = _clipped(edge_df, window_start, window_end)
    res = {}
    for sense in ("duration_true", "duration_in_window"):
        got = int(dur.loc[dur.duration_sense == sense, "n_partnerships"].sum())
        res[sense] = {"got": got, "expected": len(cl), "ok": got == len(cl)}
    res["ok"] = all(v["ok"] for k, v in res.items() if isinstance(v, dict))
    return res


# --------------------------------------------------------------------------
# The only impure function
# --------------------------------------------------------------------------

def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tables(out_dir, tag, tables, inputs,
                 window_start=WINDOW_START, window_end=WINDOW_END, checks=None):
    os.makedirs(out_dir, exist_ok=True)
    written = {}
    for name, df in tables.items():
        p = os.path.join(out_dir, f"{tag}__{name}.csv")
        df.to_csv(p, index=False)
        written[name] = p

    manifest = os.path.join(out_dir, f"{tag}__partnership_MANIFEST.txt")
    with open(manifest, "w") as fh:
        fh.write("=" * 70 + "\n")
        fh.write("PARTNERSHIP TABLES — PROVENANCE\n")
        fh.write("=" * 70 + "\n")
        fh.write(f"written      : {datetime.now().astimezone():%Y-%m-%d %H:%M:%S %Z}\n")
        fh.write(f"tag          : {tag}\n\n")
        me = os.path.abspath(__file__)
        fh.write(f"CODE\n  builder  : {me}\n    sha256 : {_sha256(me)}\n\n")
        fh.write("WINDOW\n")
        fh.write(f"  start   : {window_start}\n  end     : {window_end}\n")
        fh.write(f"  days    : {window_end - window_start + 1}\n")
        fh.write(f"  n_years : {window_years(window_start, window_end):.4f}"
                 "   <- the annualizing divisor, derived from THIS window\n")
        fh.write("  both ends are CLIPS, not filters.\n\n")
        fh.write("UNITS\n")
        fh.write("  partner counts : EPISODES per node (partnership records),\n")
        fh.write("                   not distinct partners. Both are columns.\n")
        fh.write("                   Each partnership counts for BOTH partners.\n")
        fh.write("  durations      : duration_true and duration_in_window both\n")
        fh.write("                   stored; the boundary choice is at plot time.\n\n")
        fh.write("INPUTS\n")
        for label, path in inputs.items():
            fh.write(f"  {label} : {path}\n")
            fh.write(f"    sha256 : {_sha256(path) if os.path.exists(path) else 'MISSING'}\n")
        fh.write("\nOUTPUTS\n")
        for name, p in written.items():
            fh.write(f"  {name} : {os.path.basename(p)}  ({_sha256(p)})\n")
        if checks:
            fh.write("\nCHECKS\n")
            for k, v in checks.items():
                fh.write(f"  {k} : {v}\n")
        fh.write("\nENVIRONMENT\n")
        fh.write(f"  python   : {sys.version.split()[0]}\n")
        fh.write(f"  pandas   : {pd.__version__}\n")
        fh.write(f"  numpy    : {np.__version__}\n")
        fh.write(f"  host     : {platform.node()}\n")
        fh.write(f"  platform : {platform.platform()}\n")
        fh.write("\nLIMIT OF THIS MANIFEST\n")
        fh.write("  Hashes record what was read at read time. Nothing here can\n")
        fh.write("  detect a correct input replaced after it was read correctly.\n")
    written["manifest"] = manifest
    return written
