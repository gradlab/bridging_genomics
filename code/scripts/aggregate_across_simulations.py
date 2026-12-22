"""
Aggregation across simulations — the layer that turns per-simulation tables
into the summary figures S1-S6.

Pure functions. Nothing here plots and nothing reads or writes a file.

THE ORDER OF OPERATIONS IS THE WHOLE POINT
-------------------------------------------
Two rules, both decided deliberately, both easy to get backwards:

1. **Rate within each simulation FIRST, then aggregate.** Group sizes vary
   slightly between seeds, so pooling counts and dividing once would weight
   simulations by their group composition. The per-simulation tables already
   carry `n_nodes` and a rate column for this reason.

2. **Smooth each simulation FIRST, then take the median across simulations.**
   A median of smoothed series is NOT the smoothing of a median. Doing it this
   way means the band describes exactly the faint lines it is drawn over. Doing
   it the other way would make the band partly a function of the smoother.

Both orders produce plausible-looking figures. Only one of them produces a band
that means what the caption says.

THE SMOOTHER
------------
7-day CENTERED moving average, equal weights:

    C(d) = (1/7) * sum x(d+k)  for k = -3..+3

Centered, not trailing: a trailing mean lags the signal by (w-1)/2 = 3 days, so
a change on day X appears around day X+3. These are finished simulations, so
the real-time constraint that motivates trailing means does not apply. Cost is
3 missing days at EACH end rather than 6 at the start.

`edge="nan"` (default) leaves those days empty, which is honest. `edge="partial"`
averages over whatever part of the window exists, which fills the ends at the
price of a different effective window there. The figure should say which.

WHAT `n_sims` IS FOR
--------------------
Every aggregated point carries the number of simulations that contributed to
it. A level absent from one simulation -- a behavior group with no infections,
say -- produces a point from fewer simulations, and that should be visible in
the file rather than silently folded into the median.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

SMOOTH_WINDOW = 7


# --------------------------------------------------------------------------
# The smoother
# --------------------------------------------------------------------------

def centered_moving_average(values, window=SMOOTH_WINDOW, edge="nan"):
    """Equal-weight centered moving average. `window` must be odd.

    edge="nan"     : the first and last (window-1)/2 points are NaN
    edge="partial" : they average over the part of the window that exists
    """
    if window % 2 == 0:
        raise ValueError("window must be odd so the average has a true center")
    v = pd.Series(np.asarray(values, dtype=float))
    minp = 1 if edge == "partial" else window
    return v.rolling(window, center=True, min_periods=minp).mean().to_numpy()


def smooth_per_simulation(df, value_col, index_cols, sim_col="sim_id",
                          window=SMOOTH_WINDOW, edge="nan", out_col=None):
    """Apply the centered mean WITHIN each simulation and each level.

    `index_cols` is ordered: the LAST one is the axis smoothed along (day),
    the others identify the series (level, edge_type, ...).
    """
    out_col = out_col or f"{value_col}_smooth"
    axis = index_cols[-1]
    group = [sim_col] + list(index_cols[:-1])
    d = df.sort_values(group + [axis]).copy()
    if group:
        d[out_col] = (d.groupby(group, sort=False)[value_col]
                       .transform(lambda s: centered_moving_average(s, window, edge)))
    else:
        d[out_col] = centered_moving_average(d[value_col], window, edge)
    return d


# --------------------------------------------------------------------------
# Time series: S1, S2, S3, S6
# --------------------------------------------------------------------------

def aggregate_time_series(per_sim, value_col, index_cols, sim_col="sim_id",
                          window=SMOOTH_WINDOW, edge="nan", smooth=True):
    """Smooth within simulation, then median + IQR ACROSS simulations.

    Returns index_cols + median, q25, q75, n_sims, plus the per-simulation
    smoothed column so the faint lines and the band come from one object.
    """
    col = value_col
    if smooth:
        per_sim = smooth_per_simulation(per_sim, value_col, index_cols,
                                        sim_col, window, edge)
        col = f"{value_col}_smooth"

    g = per_sim.groupby(list(index_cols), sort=True)[col]
    agg = pd.DataFrame({
        "median": g.median(),
        "q25": g.quantile(0.25),
        "q75": g.quantile(0.75),
        "n_sims": g.count(),
    }).reset_index()
    agg["value_col"] = col
    return agg, per_sim


# --------------------------------------------------------------------------
# Binned distributions: S4
# --------------------------------------------------------------------------

def shares_within_simulation(per_sim, count_col, within_cols, sim_col="sim_id"):
    """Convert counts to a SHARE within each simulation and each group.

    `within_cols` are the columns the share is taken within -- e.g.
    ["partnership_type"], so casual and steady each sum to 1 per simulation.
    """
    d = per_sim.copy()
    tot = d.groupby([sim_col] + list(within_cols), sort=False)[count_col].transform("sum")
    d["share"] = np.where(tot > 0, d[count_col] / tot, np.nan)
    return d


def aggregate_shares(per_sim, bin_cols, count_col, within_cols,
                     sim_col="sim_id"):
    """Share within each simulation, then median + IQR across simulations.

    Bins absent from a simulation are treated as a share of ZERO, not as
    missing -- a bin no partnership fell into is a real zero, and dropping it
    would bias the median upward.

    THE MEDIAN SHARES DO NOT SUM TO EXACTLY 1, AND THAT IS EXPECTED. The median
    is taken independently per bin, so nothing constrains the total. Measured
    on three real simulations with the agreed binning: 0.9991 for casual
    durations, 1.0031 for steady. A few tenths of a percent is normal.

    A LARGE shortfall means the bins are too fine for the number of
    simulations. With raw integer durations across three simulations, 1,458 of
    5,129 steady durations occurred in only ONE simulation, so their shares
    were (x, 0, 0) and every per-bin median was 0 -- the totals came to 0.900.
    Rebinning to the agreed ~250-day width brought it to 1.0031. Check the sum;
    if it is far from 1, widen the bins rather than explaining the gap.
    """
    d = shares_within_simulation(per_sim, count_col, within_cols, sim_col)

    sims = d[sim_col].unique()
    full = (d[list(bin_cols)].drop_duplicates()
              .merge(pd.DataFrame({sim_col: sims}), how="cross"))
    d = full.merge(d, on=list(bin_cols) + [sim_col], how="left")
    d["share"] = d["share"].fillna(0.0)

    g = d.groupby(list(bin_cols), sort=True)["share"]
    return pd.DataFrame({
        "median": g.median(), "q25": g.quantile(0.25),
        "q75": g.quantile(0.75), "n_sims": g.count(),
    }).reset_index()


# --------------------------------------------------------------------------
# ECDFs: S5
# --------------------------------------------------------------------------

def ecdf_on_grid(values, grid):
    """Share of `values` at or below each point of `grid`. Exact, no binning."""
    v = np.sort(np.asarray(values, dtype=float))
    if len(v) == 0:
        return np.full(len(grid), np.nan)
    return np.searchsorted(v, np.asarray(grid, dtype=float), side="right") / len(v)


def common_grid(per_sim, value_col, n_points=200, group_cols=(), sim_col="sim_id"):
    """A shared x grid per group, spanning the pooled range across simulations.

    A common grid is what makes "median across simulations at each x" defined
    at all.
    """
    out = {}
    if group_cols:
        it = per_sim.groupby(list(group_cols), sort=True)
    else:
        it = [((), per_sim)]
    for key, g in it:
        # pandas returns a tuple for a list-groupby and a scalar for a single
        # column passed bare; normalize so the lookup in aggregate_ecdf cannot
        # miss. A silent miss here returns an empty grid and drops the group.
        key = key if isinstance(key, tuple) else (key,)
        v = g[value_col].to_numpy(dtype=float)
        v = v[np.isfinite(v)]
        if len(v) == 0:
            out[key] = np.array([])
            continue
        lo, hi = v.min(), v.max()
        out[key] = (np.linspace(lo, hi, n_points) if hi > lo
                    else np.array([lo]))
    return out


def aggregate_ecdf(per_sim, value_col, group_cols=(), sim_col="sim_id",
                   n_points=200, weight_col=None):
    """Per-simulation ECDF on a shared grid, then median + IQR across sims.

    `weight_col` lets a table that stores counts rather than one row per
    observation be expanded -- e.g. duration x n_partnerships.
    """
    grids = common_grid(per_sim, value_col, n_points, group_cols, sim_col)
    rows = []
    gcols = list(group_cols)
    it = per_sim.groupby(gcols + [sim_col], sort=True) if gcols else \
         per_sim.groupby([sim_col], sort=True)
    for key, g in it:
        key = key if isinstance(key, tuple) else (key,)
        gkey = tuple(key[:len(gcols)])          # () when there are no groups
        if gkey not in grids:
            raise KeyError(
                f"no grid for group {gkey}; common_grid and aggregate_ecdf "
                "disagree about the group key"
            )
        grid = grids[gkey]
        if len(grid) == 0:
            continue
        vals = g[value_col].to_numpy(dtype=float)
        if weight_col is not None:
            vals = np.repeat(vals, g[weight_col].to_numpy(dtype=int))
        y = ecdf_on_grid(vals, grid)
        rec = pd.DataFrame({"x": grid, "ecdf": y, sim_col: key[-1]})
        for c, v in zip(gcols, gkey):
            rec[c] = v
        rows.append(rec)

    if not rows:
        return pd.DataFrame(), pd.DataFrame()
    per_sim_ecdf = pd.concat(rows, ignore_index=True)
    g = per_sim_ecdf.groupby(gcols + ["x"], sort=True)["ecdf"]
    agg = pd.DataFrame({
        "median": g.median(), "q25": g.quantile(0.25),
        "q75": g.quantile(0.75), "n_sims": g.count(),
    }).reset_index()
    return agg, per_sim_ecdf


# --------------------------------------------------------------------------
# Invariants
# --------------------------------------------------------------------------

def check_band_contains_median(agg):
    """q25 <= median <= q75 everywhere it is defined."""
    d = agg.dropna(subset=["median", "q25", "q75"])
    bad = int(((d["q25"] > d["median"]) | (d["median"] > d["q75"])).sum())
    return {"violations": bad, "ok": bad == 0, "points": len(d)}


def check_n_sims(agg, expected):
    """Every point should come from every simulation, or the file should say so."""
    short = agg[agg["n_sims"] < expected]
    return {"expected": expected, "points_short": len(short),
            "ok": len(short) == 0,
            "min_n_sims": int(agg["n_sims"].min()) if len(agg) else 0}
