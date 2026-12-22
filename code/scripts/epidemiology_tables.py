"""
Epidemiology tables — Family 1 of the table layer.

Pure functions. Nothing here plots. The only impure function is `write_tables`,
kept separate so the computation is testable without touching disk.

WHAT A REAL INFECTION IS
------------------------
One rule, stated once, applied everywhere:

    superseded_simultaneous == False

Rows with `superseded_simultaneous == True` are superseded simultaneous
transmissions, not infections. Verified on 174,916 rows of
`pilot/screen_output/0.15/rep_001`: the 3,829 such rows are EXACTLY the rows
with a null `day_of_sampling`, and they also have null `duration_source` and
null `infection_symptom_status`.

This matters because the old plotting script applied the rule four different
ways: incidence not at all, prevalence implicitly through `day_of_sampling`
being null, the bridging denominator not at all, and only the repeat-infection
family explicitly. Incidence was therefore inflated by ~2.2%.

Sampling is NOT a filter here. In this model sampling happens for every
infection -- it is how the all-sequences dataset is built, and sampling is
clearance. A null `day_of_sampling` means the row is not an infection, which is
why filtering on it worked by accident.

THE WINDOW
----------
These are diagnostics, so the default is the FULL span, days 2,000-15,649,
with the burn-in visible. See `figure-triage.md`: if the x-axis is time, the
window is on the figure and nothing is hidden by showing all of it. Both ends
are clips; every function takes the window as an argument.

DENOMINATORS ARE COLUMNS, NOT PLOTTING CODE
-------------------------------------------
The old script wrote counts to CSV and then divided by population size inside
the plotting function, so the file and the figure disagreed about what they
held and neither said so. Here every table carries its own denominator as a
column, so a rate can be recomputed from the file and cannot drift from it.
"""

from __future__ import annotations

import hashlib
import os
import platform
import sys
from datetime import datetime

import numpy as np
import pandas as pd

WINDOW_START = 2000
WINDOW_END = 15649

BEHAVIORS = ["WSM", "MSW", "MSM", "MSMW"]
ACTIVITY = ["hi", "lo"]


# --------------------------------------------------------------------------
# The one filter
# --------------------------------------------------------------------------

def real_infections(transmission_df, window_start=WINDOW_START,
                    window_end=WINDOW_END):
    """Rows that are actual infections, clipped to the window by transmission day.

    This is the single definition. Everything else in this module calls it.
    """
    if "superseded_simultaneous" not in transmission_df.columns:
        raise KeyError(
            "transmission_df has no 'superseded_simultaneous' column; refusing "
            "to guess which rows are infections"
        )
    d = transmission_df
    keep = (~d["superseded_simultaneous"].astype(bool)) & \
           (d["day_of_transmission"] >= window_start) & \
           (d["day_of_transmission"] <= window_end)
    return d.loc[keep].copy()


def population_denominators(nodes_df, behavior_col="behavior",
                            hi_risk_col="hi_risk"):
    """Group sizes. Returns a tidy frame plus the total.

    `hi_risk` is the column name in the simulation output; the LABEL everywhere
    a reader sees is activity, not risk.
    """
    n = nodes_df.copy()
    n["activity"] = np.where(n[hi_risk_col].astype(bool), "hi", "lo")
    rows = [{"stratum": "total", "level": "all", "n_nodes": len(n)}]
    for b, c in n[behavior_col].value_counts().items():
        rows.append({"stratum": "behavior", "level": b, "n_nodes": int(c)})
    for a, c in n["activity"].value_counts().items():
        rows.append({"stratum": "activity", "level": a, "n_nodes": int(c)})
    for (b, a), c in n.groupby([behavior_col, "activity"]).size().items():
        rows.append({"stratum": "behavior_activity", "level": f"{b}_{a}",
                     "n_nodes": int(c)})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------
# Incidence
# --------------------------------------------------------------------------

def build_incidence(transmission_df, nodes_df, stratum="behavior",
                    window_start=WINDOW_START, window_end=WINDOW_END,
                    behavior_col="behavior", hi_risk_col="hi_risk"):
    """day x level -> n_infections, n_nodes, rate_per_person.

    Every day in the window appears for every level, so days with no infection
    are ZERO rather than absent. The old script's groupby dropped them, which
    made any mean-per-day a mean over days-with-events.

    `stratum` is one of: total, behavior, activity, behavior_activity, symptom.
    """
    inf = real_infections(transmission_df, window_start, window_end)
    denom = population_denominators(nodes_df, behavior_col, hi_risk_col)

    n = nodes_df.copy()
    n["activity"] = np.where(n[hi_risk_col].astype(bool), "hi", "lo")
    node_col = n.columns[0]
    attr = {
        "total": lambda s: pd.Series("all", index=s.index),
        "behavior": lambda s: s.map(dict(zip(n[node_col].astype(int), n[behavior_col]))),
        "activity": lambda s: s.map(dict(zip(n[node_col].astype(int), n["activity"]))),
        "behavior_activity": lambda s: s.map(dict(zip(
            n[node_col].astype(int), n[behavior_col] + "_" + n["activity"]))),
    }

    if stratum == "symptom":
        # Symptom status is a property of the INFECTION, not of a person, so
        # there is no group of people to divide by. The only coherent
        # denominator is the whole population -- see Flag 1a-ii.
        inf = inf[inf["infection_symptom_status"].notna()]
        levels = ["symptomatic", "asymptomatic"]
        lvl = inf["infection_symptom_status"]
        sizes = {k: int(denom.loc[denom.stratum == "total", "n_nodes"].iloc[0])
                 for k in levels}
    elif stratum in attr:
        lvl = attr[stratum](inf["infectee_node"].astype(int))
        if stratum == "total":
            levels = ["all"]
        elif stratum == "behavior":
            levels = [b for b in BEHAVIORS if b in set(n[behavior_col])]
        elif stratum == "activity":
            levels = ACTIVITY
        else:
            levels = sorted(set(n[behavior_col] + "_" + n["activity"]))
        key = {"total": "total", "behavior": "behavior", "activity": "activity",
               "behavior_activity": "behavior_activity"}[stratum]
        sizes = dict(zip(denom.loc[denom.stratum == key, "level"],
                         denom.loc[denom.stratum == key, "n_nodes"]))
    else:
        raise ValueError(f"unknown stratum: {stratum}")

    days = np.arange(window_start, window_end + 1, dtype=np.int64)
    counted = (pd.DataFrame({"day": inf["day_of_transmission"].to_numpy(dtype=np.int64),
                             "level": np.asarray(lvl)})
               .value_counts().rename("n_infections").reset_index())

    full = pd.MultiIndex.from_product([days, levels], names=["day", "level"])
    out = (counted.set_index(["day", "level"])
                  .reindex(full, fill_value=0)
                  .reset_index())
    out["n_nodes"] = out["level"].map(sizes).astype("int64")
    out["rate_per_person"] = out["n_infections"] / out["n_nodes"]
    out["stratum"] = stratum
    return out[["stratum", "day", "level", "n_infections", "n_nodes",
                "rate_per_person"]]


# --------------------------------------------------------------------------
# Prevalence
# --------------------------------------------------------------------------

def build_prevalence(transmission_df, nodes_df, stratum="behavior",
                     window_start=WINDOW_START, window_end=WINDOW_END,
                     behavior_col="behavior", hi_risk_col="hi_risk",
                     clip_sampling=True):
    """day x level -> n_infected, n_nodes, prevalence.

    Active on day d means transmitted on or before d and sampled after d.
    Sampling IS clearance in this model.

    `clip_sampling` clips `day_of_sampling` at `window_end`. 400 of 171,087
    rows in the pilot simulation sample AFTER day 15,649, which would otherwise
    let prevalence stay non-zero past the end of the run -- the same class of
    overrun as C3. Set False to keep the raw sampling days.
    """
    inf = real_infections(transmission_df, window_start, window_end)
    inf = inf[inf["day_of_sampling"].notna()].copy()
    if clip_sampling:
        inf["day_of_sampling"] = inf["day_of_sampling"].clip(upper=window_end + 1)

    denom = population_denominators(nodes_df, behavior_col, hi_risk_col)
    n = nodes_df.copy()
    n["activity"] = np.where(n[hi_risk_col].astype(bool), "hi", "lo")
    node_col = n.columns[0]

    if stratum == "symptom":
        inf = inf[inf["infection_symptom_status"].notna()]
        lvl = inf["infection_symptom_status"].to_numpy()
        levels = ["symptomatic", "asymptomatic"]
        tot = int(denom.loc[denom.stratum == "total", "n_nodes"].iloc[0])
        sizes = {k: tot for k in levels}
    else:
        maps = {
            "total": None,
            "behavior": dict(zip(n[node_col].astype(int), n[behavior_col])),
            "activity": dict(zip(n[node_col].astype(int), n["activity"])),
            "behavior_activity": dict(zip(n[node_col].astype(int),
                                          n[behavior_col] + "_" + n["activity"])),
        }
        if stratum not in maps:
            raise ValueError(f"unknown stratum: {stratum}")
        if stratum == "total":
            lvl = np.full(len(inf), "all", dtype=object)
            levels = ["all"]
        else:
            lvl = inf["infectee_node"].astype(int).map(maps[stratum]).to_numpy()
            levels = (["hi", "lo"] if stratum == "activity"
                      else [b for b in BEHAVIORS if b in set(n[behavior_col])]
                      if stratum == "behavior"
                      else sorted(set(n[behavior_col] + "_" + n["activity"])))
        key = stratum
        sizes = dict(zip(denom.loc[denom.stratum == key, "level"],
                         denom.loc[denom.stratum == key, "n_nodes"]))

    # Difference array per level: +1 at transmission, -1 at sampling.
    n_days = window_end - window_start + 1
    diffs = {k: np.zeros(n_days + 1, dtype=np.int64) for k in levels}
    s = inf["day_of_transmission"].to_numpy(dtype=np.int64)
    e = inf["day_of_sampling"].to_numpy(dtype=np.int64)   # exclusive
    for a, b, k in zip(s, e, lvl):
        if k not in diffs:
            continue
        lo = max(int(a), window_start) - window_start
        hi = min(int(b), window_end + 1) - window_start
        if hi <= lo:
            continue
        diffs[k][lo] += 1
        diffs[k][hi] -= 1

    days = np.arange(window_start, window_end + 1, dtype=np.int64)
    frames = []
    for k in levels:
        counts = np.cumsum(diffs[k][:-1])
        frames.append(pd.DataFrame({
            "stratum": stratum, "day": days, "level": k,
            "n_infected": counts, "n_nodes": sizes[k],
        }))
    out = pd.concat(frames, ignore_index=True)
    out["prevalence"] = out["n_infected"] / out["n_nodes"]
    return out.sort_values(["day", "level"]).reset_index(drop=True)


# --------------------------------------------------------------------------
# Invariants
# --------------------------------------------------------------------------

def check_incidence_totals(inc, transmission_df,
                           window_start=WINDOW_START, window_end=WINDOW_END):
    """Infections in the table must equal real infections in the window."""
    expected = len(real_infections(transmission_df, window_start, window_end))
    if inc["stratum"].iloc[0] == "symptom":
        expected = int(real_infections(transmission_df, window_start, window_end)
                       ["infection_symptom_status"].notna().sum())
    got = int(inc["n_infections"].sum())
    return {"expected": expected, "got": got, "ok": got == expected}


def check_prevalence_nonneg(prev):
    """Prevalence is a count of live infections; it cannot go negative."""
    bad = int((prev["n_infected"] < 0).sum())
    return {"negative_days": bad, "ok": bad == 0,
            "max_prevalence": float(prev["prevalence"].max())}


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
    """Write each table plus a provenance manifest beside them."""
    os.makedirs(out_dir, exist_ok=True)
    written = {}
    for name, df in tables.items():
        p = os.path.join(out_dir, f"{tag}__{name}.csv")
        df.to_csv(p, index=False)
        written[name] = p

    manifest = os.path.join(out_dir, f"{tag}__epidemiology_MANIFEST.txt")
    with open(manifest, "w") as fh:
        fh.write("=" * 70 + "\n")
        fh.write("EPIDEMIOLOGY TABLES — PROVENANCE\n")
        fh.write("=" * 70 + "\n")
        fh.write(f"written      : {datetime.now().astimezone():%Y-%m-%d %H:%M:%S %Z}\n")
        fh.write(f"tag          : {tag}\n\n")
        me = os.path.abspath(__file__)
        fh.write(f"CODE\n  builder  : {me}\n    sha256 : {_sha256(me)}\n\n")
        fh.write("WINDOW\n")
        fh.write(f"  start : {window_start}\n  end   : {window_end}\n")
        fh.write(f"  days  : {window_end - window_start + 1}\n")
        fh.write("  both ends are CLIPS, not filters.\n\n")
        fh.write("INFECTION DEFINITION\n")
        fh.write("  superseded_simultaneous == False, clipped by day_of_transmission.\n")
        fh.write("  Sampling is clearance in this model and is NOT a filter.\n\n")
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
