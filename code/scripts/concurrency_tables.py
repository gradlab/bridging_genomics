"""
Same-day concurrency tables — the table layer.

Pure functions. Nothing here plots, and nothing here reads or writes a file
except `write_tables`, which is the only impure function and is kept separate
deliberately so the computation can be tested without touching disk.

THE WINDOW
----------
Decided 2026-11-23: the FULL partnership span, days 2,000-15,649 (13,650 days).
Concurrency describes the network, like the partnership figures, and those run
from the first partnership to the end of the simulation.

An earlier decision scoped this to the observation period (12,000-15,649). The
reason given was that transmission is what matters -- but transmission begins at
day 2,000, so that did not actually single out 12,000. Changed for consistency
rather than left different by accident. Pass OBSERVATION_START/END to any
function to get the narrower window instead.

Both ends are CLIPS, not filters, and that matters at either boundary. A
partnership open across the window start belongs in the window for the days it
overlaps. Measured on barometer_0.5_009 at the 12,000 boundary, filtering
`edge_df.day >= 12000` instead of clipping dropped 1,526 of 29,213
partnerships -- 5.22% of the correct set, silently. At a 2,000 start nothing
straddles, because no partnership begins earlier; the clip logic is still what
makes the END correct, where 1,497 partnerships run past 15,649.
The straddle tests use synthetic windows so they keep testing this regardless
of what the default window is.

THE UNIT
--------
Node-days. A partnership appears in BOTH partners' counts, because concurrency
is a property of a person, not of a partnership. If A is partnered with B and C
at once, A contributes a node-day at 2 partners; B and C each contribute one at
1 partner. This gives a free invariant, checked by `check_partnership_identity`:
for any day, sum(n_partners * n_nodes) == 2 * active partnerships that day.

WHAT IS STORED AND WHAT IS DERIVED
----------------------------------
Stored: the full joint (n_steady, n_casual). Only 21 states are ever realized.
Derived: n_partners = n_steady + n_casual, and the steady/casual/mixed labels.
Nothing classifies at write time, so no classification has to be unpicked later.
"""

from __future__ import annotations

import hashlib
import json
import os
import platform
import sys
from collections import defaultdict
from datetime import datetime

import numpy as np
import pandas as pd

# The analysis window. Decided 2026-11-23: the FULL partnership span.
#
# Concurrency is a description of the network, like the partnership figures,
# and those run from the first partnership to the end of the simulation. An
# earlier decision scoped this to the observation period (12,000-15,649) on the
# grounds that transmission is what matters -- but transmission begins at day
# 2,000, not 12,000, so that reasoning did not actually single out 12,000.
# Made consistent rather than left different by accident.
#
# Both ends are CLIPS, not filters, and every function takes the window as an
# argument, so OBSERVATION_START/END below are available whenever the narrower
# window is wanted.
WINDOW_START = 2000
WINDOW_END = 15649

# The observation period: when the bridging analysis measures. Pass these
# explicitly to scope a table to it. Note the phylodynamic pipeline filters on
# day_of_transmission >= 12000 in all seven places it builds its inputs; that
# is separate from, and unaffected by, any figure window chosen here.
OBSERVATION_START = 12000
OBSERVATION_END = 15649


# --------------------------------------------------------------------------
# The one thing computed
# --------------------------------------------------------------------------

def build_interval_table(edge_df, window_start=WINDOW_START, window_end=WINDOW_END):
    """One row per run of days over which a node's (n_steady, n_casual) is constant.

    Only runs with at least one partner are emitted; the zero state is supplied
    by the derived tables, which know the full node roster. Partnerships are
    CLIPPED to the window, never filtered by start day.

    Returns columns: node_id, start_day, end_day, n_steady, n_casual
    """
    if len(edge_df) == 0:
        return pd.DataFrame(
            columns=["node_id", "start_day", "end_day", "n_steady", "n_casual"]
        )

    day = edge_df["day"].to_numpy(dtype=np.int64)
    dur = edge_df["duration"].to_numpy(dtype=np.int64)
    cas = edge_df["casual"].to_numpy(dtype=np.int64)
    n1 = edge_df["node1"].to_numpy(dtype=np.int64)
    n2 = edge_df["node2"].to_numpy(dtype=np.int64)

    start = np.maximum(day, window_start)
    end = np.minimum(day + dur - 1, window_end)
    keep = start <= end                      # overlaps the window at all

    events = defaultdict(list)               # node -> [(day, delta, is_casual)]
    for s, e, c, a, b in zip(start[keep], end[keep], cas[keep], n1[keep], n2[keep]):
        for node in (int(a), int(b)):
            events[node].append((int(s), 1, int(c)))
            events[node].append((int(e) + 1, -1, int(c)))

    rows = []
    for node, evs in events.items():
        evs.sort()
        n_steady = n_casual = 0
        prev = None
        for d, delta, is_casual in evs:
            if prev is not None and d > prev and (n_steady or n_casual):
                rows.append((node, prev, d - 1, n_steady, n_casual))
            if is_casual:
                n_casual += delta
            else:
                n_steady += delta
            prev = d

    out = pd.DataFrame(
        rows, columns=["node_id", "start_day", "end_day", "n_steady", "n_casual"]
    )
    return out.sort_values(["node_id", "start_day"]).reset_index(drop=True)


# --------------------------------------------------------------------------
# Derived tables
# --------------------------------------------------------------------------

def build_day_distribution(intervals, all_node_ids,
                           window_start=WINDOW_START, window_end=WINDOW_END):
    """day x (n_steady, n_casual) -> n_nodes, INCLUDING the (0, 0) state.

    n_nodes sums to len(all_node_ids) for every day in the window. That is the
    property that makes any proportion built on this table have an explicit
    denominator.
    """
    n_days = window_end - window_start + 1
    n_total = len(all_node_ids)

    states = {}                              # (ns, nc) -> diff array
    for ns, nc, s, e in zip(intervals["n_steady"], intervals["n_casual"],
                            intervals["start_day"], intervals["end_day"]):
        key = (int(ns), int(nc))
        arr = states.get(key)
        if arr is None:
            arr = states[key] = np.zeros(n_days + 1, dtype=np.int64)
        arr[int(s) - window_start] += 1
        arr[int(e) - window_start + 1] -= 1

    days = np.arange(window_start, window_end + 1, dtype=np.int64)
    frames = []
    partnered_per_day = np.zeros(n_days, dtype=np.int64)

    for (ns, nc), arr in states.items():
        counts = np.cumsum(arr[:-1])
        partnered_per_day += counts
        nz = counts > 0
        if nz.any():
            frames.append(pd.DataFrame({
                "day": days[nz],
                "n_steady": ns,
                "n_casual": nc,
                "n_nodes": counts[nz],
            }))

    zero = n_total - partnered_per_day
    if (zero < 0).any():
        raise ValueError(
            "more partnered nodes than nodes on at least one day — "
            "all_node_ids does not cover every node in edge_df"
        )
    frames.append(pd.DataFrame({
        "day": days, "n_steady": 0, "n_casual": 0, "n_nodes": zero
    }))

    out = pd.concat(frames, ignore_index=True)
    return out.sort_values(["day", "n_steady", "n_casual"]).reset_index(drop=True)


def build_node_summary(intervals, all_node_ids,
                       window_start=WINDOW_START, window_end=WINDOW_END):
    """node_id x (n_steady, n_casual) -> n_days, including every node's zero days.

    n_days sums to the full window length for EVERY node, including the nodes
    that never hold a partnership at all.
    """
    n_days = window_end - window_start + 1

    if len(intervals):
        iv = intervals.copy()
        iv["n_days"] = iv["end_day"] - iv["start_day"] + 1
        grouped = (iv.groupby(["node_id", "n_steady", "n_casual"], as_index=False)
                     ["n_days"].sum())
    else:
        grouped = pd.DataFrame(
            columns=["node_id", "n_steady", "n_casual", "n_days"]
        )

    partnered_days = grouped.groupby("node_id")["n_days"].sum()
    zero_days = pd.Series(n_days, index=pd.Index(all_node_ids, name="node_id"),
                          dtype=np.int64)
    zero_days = zero_days.sub(
        partnered_days.reindex(zero_days.index).fillna(0).astype(np.int64)
    )
    if (zero_days < 0).any():
        bad = zero_days[zero_days < 0].index.tolist()[:5]
        raise ValueError(f"node(s) partnered more days than the window: {bad}")

    zeros = pd.DataFrame({
        "node_id": zero_days.index, "n_steady": 0, "n_casual": 0,
        "n_days": zero_days.to_numpy(),
    })
    zeros = zeros[zeros["n_days"] > 0]

    out = pd.concat([grouped, zeros], ignore_index=True)
    return out.sort_values(["node_id", "n_steady", "n_casual"]).reset_index(drop=True)


# --------------------------------------------------------------------------
# Derivations — never stored
# --------------------------------------------------------------------------

def add_derived(df):
    """n_partners and the mix label, computed on demand."""
    out = df.copy()
    out["n_partners"] = out["n_steady"] + out["n_casual"]
    mix = np.full(len(out), "none", dtype=object)
    s, c = out["n_steady"].to_numpy(), out["n_casual"].to_numpy()
    mix[(s + c) == 1] = "single"
    mix[((s + c) >= 2) & (c == 0)] = "steady_steady"
    mix[((s + c) >= 2) & (s == 0)] = "casual_casual"
    mix[((s + c) >= 2) & (s > 0) & (c > 0)] = "mixed"
    out["mix"] = mix
    return out


# --------------------------------------------------------------------------
# Invariants
# --------------------------------------------------------------------------

def check_partnership_identity(day_dist, edge_df,
                               window_start=WINDOW_START, window_end=WINDOW_END):
    """sum(n_partners * n_nodes) on a day == 2 * active partnerships that day.

    Returns a DataFrame with one row per day and an `ok` column. Each
    partnership contributes to both partners, hence the factor of two.
    """
    d = add_derived(day_dist)
    lhs = (d.assign(prod=d["n_partners"] * d["n_nodes"])
             .groupby("day")["prod"].sum())

    n_days = window_end - window_start + 1
    diff = np.zeros(n_days + 1, dtype=np.int64)
    day = edge_df["day"].to_numpy(dtype=np.int64)
    end = day + edge_df["duration"].to_numpy(dtype=np.int64) - 1
    s = np.maximum(day, window_start)
    e = np.minimum(end, window_end)
    for a, b in zip(s[s <= e], e[s <= e]):
        diff[a - window_start] += 1
        diff[b - window_start + 1] -= 1
    active = np.cumsum(diff[:-1])

    res = pd.DataFrame({
        "day": np.arange(window_start, window_end + 1),
        "sum_partners": lhs.reindex(
            np.arange(window_start, window_end + 1)).fillna(0).astype(np.int64).to_numpy(),
        "active_partnerships": active,
    })
    res["expected"] = 2 * res["active_partnerships"]
    res["ok"] = res["sum_partners"] == res["expected"]
    return res


def check_totals(day_dist, node_summary, all_node_ids,
                 window_start=WINDOW_START, window_end=WINDOW_END):
    """Both tables must account for every node on every day."""
    n_days = window_end - window_start + 1
    n_total = len(all_node_ids)

    per_day = day_dist.groupby("day")["n_nodes"].sum()
    per_node = node_summary.groupby("node_id")["n_days"].sum()

    return {
        "days_present": int(per_day.shape[0]),
        "days_expected": n_days,
        "all_days_sum_to_N": bool((per_day == n_total).all()),
        "nodes_present": int(per_node.shape[0]),
        "nodes_expected": n_total,
        "all_nodes_sum_to_window": bool((per_node == n_days).all()),
    }


# --------------------------------------------------------------------------
# The only impure function
# --------------------------------------------------------------------------

def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tables(out_dir, tag, intervals, day_dist, node_summary,
                 inputs, window_start=WINDOW_START, window_end=WINDOW_END,
                 checks=None):
    """Write the three tables plus a provenance manifest beside them."""
    os.makedirs(out_dir, exist_ok=True)
    written = {}
    for name, df in (("interval_source", intervals),
                     ("day_distribution", day_dist),
                     ("node_summary", node_summary)):
        p = os.path.join(out_dir, f"{tag}__concurrency_{name}.csv")
        df.to_csv(p, index=False)
        written[name] = p

    manifest = os.path.join(out_dir, f"{tag}__concurrency_MANIFEST.txt")
    with open(manifest, "w") as fh:
        fh.write("=" * 70 + "\n")
        fh.write("SAME-DAY CONCURRENCY TABLES — PROVENANCE\n")
        fh.write("=" * 70 + "\n")
        fh.write(f"written      : {datetime.now().astimezone():%Y-%m-%d %H:%M:%S %Z}\n")
        fh.write(f"tag          : {tag}\n\n")
        fh.write("CODE\n")
        me = os.path.abspath(__file__)
        fh.write(f"  builder  : {me}\n    sha256 : {_sha256(me)}\n\n")
        fh.write("WINDOW\n")
        fh.write(f"  start : {window_start}\n  end   : {window_end}\n")
        fh.write(f"  days  : {window_end - window_start + 1}\n")
        fh.write("  both ends are CLIPS, not filters: a partnership open across a\n")
        fh.write("  boundary is counted for the days it overlaps the window.\n\n")
        fh.write("INPUTS\n")
        for label, path in inputs.items():
            fh.write(f"  {label} : {path}\n")
            if os.path.exists(path):
                fh.write(f"    sha256 : {_sha256(path)}\n")
            else:
                fh.write("    sha256 : MISSING AT WRITE TIME\n")
        fh.write("\nOUTPUTS\n")
        for name, p in written.items():
            fh.write(f"  {name} : {os.path.basename(p)}  ({_sha256(p)})\n")
        if checks is not None:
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
        fh.write("  Separate per-analysis input directories are the defence.\n")
    written["manifest"] = manifest
    return written
