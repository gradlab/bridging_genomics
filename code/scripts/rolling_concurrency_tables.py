"""
Rolling-window concurrency tables — the interval sweep.

ROLLING WINDOW vs SAME DAY
--------------------------
Same-day concurrency (concurrency_tables.py) counts partnerships whose day
ranges actually overlap. This counts PARTNERSHIPS in a trailing W-day window,
whether or not they overlapped. Two one-day partnerships two days apart are
concurrent by this measure and not by that one.

WHY AN INTERVAL SWEEP
---------------------
The existing implementation materializes a per-day set of partners for every
node (`build_daily_partner_sets`), about 11 GB on a 10,000-node simulation, then
re-unions W of those sets for every node on every day. This instead works from
partnership intervals directly:

  a partnership (n, p) active on day x puts p in n's window on days x .. x+W-1

so each partnership contributes ONE interval of output days per partner, and a
node's distinct-partner count is piecewise constant between interval endpoints.
Exact — not a sample, not an approximation.

EPISODES, NOT DISTINCT PARTNERS — decided by MK, 2026-11-24
-----------------------------------------------------------
Partnering twice with the same person inside the window counts as TWO. This is
the convention `partnership_tables.py` already uses for the partner counts, and
the convention `concurrency_tables.py` has always used for same-day concurrency
(it emits one +1/-1 per partnership per node and never asks who the partner
was). Until 2026-11-24 this module was the only one that deduplicated, so the
three now agree.

The reason to count this way is that the quantity of interest is partnering
activity, and in this model a repeat partnership is a fresh transmission
opportunity — there is no immunity and nodes are exchangeable, so the second
partnership with the same person is worth exactly as much as a first
partnership with a new one. The contrary reading, that a degree is a count of
neighbours, is the reason the module originally deduplicated; it is recorded
here so the choice stays visible rather than looking like an oversight.

How much it moves: measured 2026-11-24 on barometer_0.5_009, computing the
whole distribution both ways. Share at 2 or more, episodes vs distinct:

    W=1  1.80 / 1.80    W=7  2.09 / 2.09    W=28  3.05 / 3.05
    W=90 5.02 / 5.02    W=365 10.05 / 10.05

Largest single difference anywhere in the table: 0.01 percentage points. For
the two to diverge a node needs TWO partnerships with the SAME partner both
inside one window, which almost never co-occurs — 16.2% of pairs do repeat, but
their repeats are far apart (median gap 1,743 days). So this is a change of
DEFINITION, made for consistency, not a change that moves the numbers.

`COUNT_DISTINCT` below flips it back, and `_union` is kept for that path:
counting distinct partners means a pair's overlapping extended intervals have
to be UNIONED rather than summed, which is only correct per (node, partner)
pair and only matters for repeat pairs.

THE LOOKBACK AT THE WINDOW START
--------------------------------
Settles C7. On the first day of the window the trailing W-day lookback reaches
back before the window opens. Where partnership data exists there, the lookback
is by default ALLOWED to cross the boundary, so every day in the window gets a
full W-day lookback. Truncating instead makes the first W-1 days systematically
low, which is the fault C7 recorded in the old implementation.

With the window now starting at day 2,000 this is moot in practice -- no
partnership begins before 2,000, so there is nothing earlier to look back at,
and the first days are genuinely empty rather than truncated. It still matters
whenever a narrower window is passed: measured at a 12,000 start, 18 (W=3) to
39 (W=5) partnerships were visible only through the pre-window lookback.

Set `lookback_before_window=False` to reproduce the truncating behavior.
"""

from __future__ import annotations

from collections import defaultdict

import numpy as np
import pandas as pd

from concurrency_tables import WINDOW_START, WINDOW_END

# MK, 2026-11-24: FALSE. Partnering twice with the same person inside the
# window counts as two partnerships, matching the partner counts and same-day
# concurrency. See the module docstring for the reasoning and for how little
# the numbers move. Setting this True restores the distinct-partner count; the
# tests cover both paths against separate brute-force references.
COUNT_DISTINCT = False


def _union(intervals):
    """Merge overlapping/adjacent [start, end] pairs. Input need not be sorted."""
    if not intervals:
        return []
    intervals = sorted(intervals)
    out = [list(intervals[0])]
    for s, e in intervals[1:]:
        if s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [(s, e) for s, e in out]


def build_rolling_interval_table(edge_df, W, window_start=WINDOW_START,
                                 window_end=WINDOW_END, lookback_before_window=True,
                                 distinct=COUNT_DISTINCT):
    """Runs of constant partnership count, for a trailing W-day window.

    Returns: node_id, start_day, end_day, n_partnerships  (>= 1 only; the zero
    state is supplied by the derived tables, which know the full roster).

    `distinct=False` (the default) counts PARTNERSHIPS, so the same partner
    twice inside the window counts twice. `distinct=True` counts neighbours.
    """
    if W < 1:
        raise ValueError("W must be >= 1")
    if len(edge_df) == 0:
        return pd.DataFrame(
            columns=["node_id", "start_day", "end_day", "n_partnerships"])

    # Earliest partnership day that can influence an output day in the window.
    lb = window_start - W + 1 if lookback_before_window else window_start

    day = edge_df["day"].to_numpy(dtype=np.int64)
    end = day + edge_df["duration"].to_numpy(dtype=np.int64) - 1
    n1 = edge_df["node1"].to_numpy(dtype=np.int64)
    n2 = edge_df["node2"].to_numpy(dtype=np.int64)

    act_s = np.maximum(day, lb)              # active days that matter
    act_e = np.minimum(end, window_end)
    keep = act_s <= act_e

    # Output days this partnership puts the partner into the node's window.
    out_s = np.maximum(act_s, window_start)
    out_e = np.minimum(act_e + W - 1, window_end)

    events = defaultdict(list)               # node -> [(day, delta), ...]

    if distinct:
        # Union per (node, partner) pair FIRST, so a partner seen twice inside
        # one window is one neighbour, then one +1/-1 per merged run.
        pair = defaultdict(list)             # (node, partner) -> [(s, e), ...]
        for s, e, a, b in zip(out_s[keep], out_e[keep], n1[keep], n2[keep]):
            if s > e:
                continue
            a, b, s, e = int(a), int(b), int(s), int(e)
            pair[(a, b)].append((s, e))
            pair[(b, a)].append((s, e))
        for (node, _partner), ivs in pair.items():
            for s, e in _union(ivs):
                events[node].append((s, 1))
                events[node].append((e + 1, -1))
    else:
        # One +1/-1 per PARTNERSHIP per endpoint node. No pairing step at all:
        # who the partner was never enters the count, which is what makes a
        # repeat with the same person count twice.
        for s, e, a, b in zip(out_s[keep], out_e[keep], n1[keep], n2[keep]):
            if s > e:
                continue
            s, e = int(s), int(e)
            for node in (int(a), int(b)):
                events[node].append((s, 1))
                events[node].append((e + 1, -1))

    rows = []
    for node, evs in events.items():
        evs.sort()
        count = 0
        prev = None
        for d, delta in evs:
            if prev is not None and d > prev and count > 0:
                rows.append((node, prev, d - 1, count))
            count += delta
            prev = d

    out = pd.DataFrame(rows,
                       columns=["node_id", "start_day", "end_day", "n_partnerships"])
    return out.sort_values(["node_id", "start_day"]).reset_index(drop=True)


def build_rolling_day_distribution(intervals, all_node_ids,
                                   window_start=WINDOW_START, window_end=WINDOW_END):
    """day x n_partnerships -> n_nodes, including the zero bin."""
    n_days = window_end - window_start + 1
    n_total = len(all_node_ids)

    levels = {}
    for k, s, e in zip(intervals["n_partnerships"], intervals["start_day"],
                       intervals["end_day"]):
        arr = levels.get(int(k))
        if arr is None:
            arr = levels[int(k)] = np.zeros(n_days + 1, dtype=np.int64)
        arr[int(s) - window_start] += 1
        arr[int(e) - window_start + 1] -= 1

    days = np.arange(window_start, window_end + 1, dtype=np.int64)
    frames = []
    nonzero_per_day = np.zeros(n_days, dtype=np.int64)
    for k, arr in levels.items():
        counts = np.cumsum(arr[:-1])
        nonzero_per_day += counts
        nz = counts > 0
        if nz.any():
            frames.append(pd.DataFrame(
                {"day": days[nz], "n_partnerships": k, "n_nodes": counts[nz]}))

    zero = n_total - nonzero_per_day
    if (zero < 0).any():
        raise ValueError("more partnered nodes than nodes on some day")
    frames.append(pd.DataFrame(
        {"day": days, "n_partnerships": 0, "n_nodes": zero}))

    out = pd.concat(frames, ignore_index=True)
    return out.sort_values(["day", "n_partnerships"]).reset_index(drop=True)


def build_rolling_node_summary(intervals, all_node_ids,
                               window_start=WINDOW_START, window_end=WINDOW_END):
    """node_id x n_partnerships -> n_days, every node, summing to the window."""
    n_days = window_end - window_start + 1

    if len(intervals):
        iv = intervals.copy()
        iv["n_days"] = iv["end_day"] - iv["start_day"] + 1
        grouped = (iv.groupby(["node_id", "n_partnerships"], as_index=False)
                     ["n_days"].sum())
    else:
        grouped = pd.DataFrame(columns=["node_id", "n_partnerships", "n_days"])

    partnered = grouped.groupby("node_id")["n_days"].sum()
    zero_days = pd.Series(n_days, index=pd.Index(all_node_ids, name="node_id"),
                          dtype=np.int64)
    zero_days = zero_days.sub(
        partnered.reindex(zero_days.index).fillna(0).astype(np.int64))
    if (zero_days < 0).any():
        raise ValueError("a node exceeds the window length")

    zeros = pd.DataFrame({"node_id": zero_days.index, "n_partnerships": 0,
                          "n_days": zero_days.to_numpy()})
    zeros = zeros[zeros["n_days"] > 0]

    out = pd.concat([grouped, zeros], ignore_index=True)
    return out.sort_values(["node_id", "n_partnerships"]).reset_index(drop=True)


# --------------------------------------------------------------------------
# The reference implementation — deliberately naive, for checking only
# --------------------------------------------------------------------------

def naive_rolling_counts(edge_df, W, days, all_node_ids,
                         window_start=WINDOW_START, window_end=WINDOW_END,
                         lookback_before_window=True, distinct=COUNT_DISTINCT):
    """Brute force: build daily sets per node, union W of them per node per day.

    This is the structure the original script uses. It is slow and obviously
    correct, which is the point — it exists to check the sweep, not to be run.

    The ONLY difference between the two definitions is what goes in the set:

      distinct=False  the partnership's ROW INDEX, so two partnerships with the
                      same person are two members and count twice
      distinct=True   the PARTNER's node id, so they collapse to one

    Either way a partnership active on several days of the window contributes
    one member, not one per day, because it is the same key each time.

    `days` is the list of output days to evaluate, so a slice can be checked
    without materialising the whole run.

    Returns {day: {node_id: count}}, zeros included.
    """
    lb = window_start - W + 1 if lookback_before_window else window_start
    need_lo = min(days) - W + 1
    need_lo = max(need_lo, lb)
    need_hi = max(days)

    daily = defaultdict(lambda: defaultdict(set))
    for i, (d, dur, a, b) in enumerate(zip(edge_df["day"], edge_df["duration"],
                                           edge_df["node1"], edge_df["node2"])):
        s, e = int(d), int(d) + int(dur) - 1
        s = max(s, need_lo)
        e = min(e, need_hi, window_end)
        for x in range(s, e + 1):
            daily[x][int(a)].add(int(b) if distinct else i)
            daily[x][int(b)].add(int(a) if distinct else i)

    out = {}
    for day in days:
        per_node = {n: 0 for n in all_node_ids}
        acc = defaultdict(set)
        for x in range(max(day - W + 1, lb), day + 1):
            for node, keys in daily.get(x, {}).items():
                acc[node].update(keys)
        for node, keys in acc.items():
            per_node[node] = len(keys)
        out[day] = per_node
    return out


def sweep_counts_for_days(intervals, days, all_node_ids):
    """Same shape as naive_rolling_counts, read off the interval table."""
    out = {d: {n: 0 for n in all_node_ids} for d in days}
    dayset = set(days)
    for node, s, e, k in zip(intervals["node_id"], intervals["start_day"],
                             intervals["end_day"], intervals["n_partnerships"]):
        for d in range(int(s), int(e) + 1):
            if d in dayset:
                out[d][int(node)] = int(k)
    return out
