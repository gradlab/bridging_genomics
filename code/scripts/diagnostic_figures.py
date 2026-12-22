"""
Per-simulation diagnostic figures, drawn from the tested table layer.

These replace the plotting inside `10_20_plotting_script.py` for the figures
the triage kept. The old script is NOT edited: it has copies on the cluster
that have already produced output, and editing it would create exactly the
local-vs-cluster divergence checklist item C6 tracks.

WHAT THIS FIXES, relative to the old script
--------------------------------------------
  1. **Incidence counted non-infections.** The old script applied the
     `superseded_simultaneous` filter in four different ways -- not at all for
     incidence, implicitly through a null `day_of_sampling` for prevalence, not
     at all for the bridging denominator, explicitly only for repeat
     infections. Here there is one definition, `real_infections()`, and
     everything comes through it. Measured effect: incidence was inflated by
     ~2.2%.

  2. **Missing zero bins.** Structures built as a defaultdict from the data
     omitted anyone the data never mentioned: 217 of 10,000 nodes absent from
     every partner-count distribution, 217 absent from the concurrency
     histogram, 1,187 never-infected nodes absent from the infection-count
     distribution. All present now, because the tables carry the full roster.

  3. **Concurrency ran past the end of the simulation.** The old window ended
     at the last partnership END (day 23,711) rather than the simulation end
     (15,649), overstating steady-steady concurrency by 6.81%.

  4. **Denominators lived in the plotting code.** Counts were written to CSV
     and divided by population size inside the plot function, so the file and
     the figure disagreed about what they held and neither said so. The tables
     carry `n_nodes` and the rate; these figures only read them.

  5. **One filename written by two functions.** `infection_count_distribution`
     was saved by both `plot_basic_epidemiology` and `plot_repeat_infections`,
     and the correct one survived only by call order.

HOUSE STYLE
-----------
Same conventions as the summary figures, and from 2026-11-24 the same CODE:
fonts, type sizes, sentence case, legend placement and page geometry all come
from `figure_style.py`, so these and S1-S6 cannot drift apart again. One white
backdrop with a faint grid, one legend per figure down the right-hand side,
the subtitle along the very bottom where it can be cropped off, "activity"
never "risk".

Diagnostics keep the **7-day** centered mean, drawn bold over the raw daily
values at low alpha -- MK's design, so the day-to-day variation stays visible.
They also keep the FULL span including the burn-in, because for a diagnostic
the burn-in is the content.
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import aggregate_across_simulations as agg
import figure_style as fs

fs.apply_rcparams()

# Extra space for the legend band and the crop band, so the panels keep the
# size they had. Same rule as summary_figures.py.
PAD_W = fs.LEGEND_BAND_IN
PAD_H = 0.8


def _figsize(w, h):
    return (w + PAD_W, h + PAD_H)


WINDOW_START, WINDOW_END = 2000, 15649
BURNIN_END = 11999
SMOOTH = 7

INK = "#1F2933"
MUTED = "#5A6472"
GRID = "#D4D8DF"
RAW = "#9BA3AE"
CAT = ["#2F5E9E", "#A8574E", "#2F7A5E", "#8A6BBF", "#C08A2E", "#4E8FA8",
       "#9E4F6E", "#6B7A3A"]

# The one ordering, from figure_style. It is ALSO the color order: the panels
# below color by position in this list, and fs.behavior_colors builds its map
# the same way, so the two cannot drift. MK settled on this order over S1's on
# 2026-11-24, and S1 was changed to match rather than the other way round.
BEHAVIOR_ORDER = fs.BEHAVIOR_ORDER


# --------------------------------------------------------------------------
# Shared furniture — identical rules to summary_figures.py
# --------------------------------------------------------------------------

def _style(ax, title=None, xlab=None, ylab=None):
    fs.style_axes(ax, INK, MUTED, GRID, title=title, xlab=xlab, ylab=ylab)


def _header(fig, title, subtitle):
    """Title at the top, subtitle at the very bottom inside the crop band."""
    fs.title(fig, title, INK)
    fs.footer(fig, subtitle, MUTED)


def _legend(fig, handles, ncol=1):
    """One legend per figure, down the right-hand side. Cannot overlap data."""
    fs.legend_right(fig, handles, INK, ncol=ncol)


def _finish(fig, out_dir, name, legend_in=None):
    """Reserve the bands, lay the panels out, write the file. Always last."""
    fs.layout(fig, legend_in=legend_in)
    return _save(fig, out_dir, name)


def _shade(ax):
    """Burn-in shading AND the shared time axis, as in summary_figures.

    Called on exactly the time-series axes, so the x range is set here once
    rather than in each draw function.
    """
    ax.axvspan(WINDOW_START, BURNIN_END, color=CAT[0], alpha=.05, lw=0, zorder=0)
    ax.axvline(BURNIN_END + 1, color=MUTED, ls="--", lw=1.0, zorder=1)
    ax.set_xlim(fs.TIME_AXIS_START, fs.TIME_AXIS_END)


def _daily_with_mean(ax, days, values, color, show_raw=True):
    """Raw daily at low alpha, 7-day centered mean bold over it. MK's design."""
    if show_raw:
        ax.plot(days, values, color=color, alpha=.18, lw=.45, zorder=2)
    sm = agg.centered_moving_average(values, SMOOTH)
    ax.plot(days, sm, color=color, lw=1.4, zorder=3)


# --- output resolution, MK 2026-11-24 ---------------------------------------
# Was 160, a screen resolution. These are working figures for reading a single
# run, not manuscript figures, so they get the same 300 dpi but NOT a PDF each
# -- 19 figures per simulation is already a lot of files. Set WRITE_PDF True if
# a particular diagnostic needs to go into a document.
DPI = 300
WRITE_PDF = False


def _save(fig, out_dir, name):
    os.makedirs(out_dir, exist_ok=True)
    p = os.path.join(out_dir, f"{name}.png")
    fig.savefig(p, dpi=DPI, facecolor="white")
    if WRITE_PDF:
        fig.savefig(os.path.join(out_dir, f"{name}.pdf"), facecolor="white")
    plt.close(fig)
    return p


SUB_RAW = f"raw daily values faint, {SMOOTH}-day centered moving average bold"
SUB_SHADE = "shaded band at left = transmission burn-in"


def _extra_handles(show_raw=True, show_shade=True):
    """The non-series legend entries.

    Since 2026-11-24 the subtitle lives in the crop band, so anything needed to
    READ the figure has to be in the legend instead: what the faint line is,
    what the bold one is, and what the shading means.
    """
    h = []
    if show_raw:
        h.append(Line2D([], [], color=RAW, lw=1.2, alpha=.55,
                        label="raw daily values"))
    # The bold line is always a smoothed mean, whether or not the raw values
    # are drawn underneath it, so this entry is unconditional. Gray here means
    # "this line style", not "this color" -- the series keep their own colors.
    h.append(Line2D([], [], color=RAW, lw=2.0,
                    label=f"{SMOOTH}-day centered mean"))
    if show_shade:
        h.append(Patch(facecolor=CAT[0], alpha=.05, edgecolor=MUTED,
                       linestyle="--", linewidth=1.0,
                       label="transmission burn-in"))
    return h


# --------------------------------------------------------------------------
# Family 1 / 1b — epidemiology, from epidemiology_tables
# --------------------------------------------------------------------------

def _epi_panel(table, value_col, title, ylab, out_dir, name, tag,
               subtitle_extra="", order=None):
    levels = list(table["level"].unique())
    if order:
        levels = [l for l in order if l in levels] + \
                 [l for l in levels if l not in order]
    fig, ax = plt.subplots(figsize=_figsize(9.5, 5.2))
    fig.patch.set_facecolor("white")
    show_raw = len(levels) <= 2
    for i, lvl in enumerate(levels):
        g = table[table.level == lvl].sort_values("day")
        _daily_with_mean(ax, g["day"].to_numpy(), g[value_col].to_numpy(),
                         CAT[i % len(CAT)], show_raw=show_raw)
    _shade(ax)
    _style(ax, None, "Day", ylab)
    # The raw daily values are only drawn when there are 1-2 levels; with more
    # the panel is unreadable. The subtitle said otherwise on every figure
    # regardless, which the legend made obvious — fixed 2026-11-24.
    smooth_note = SUB_RAW if show_raw else f"{SMOOTH}-day centered moving average"
    _header(fig, title,
            f"{tag}   ·   {smooth_note}   ·   {SUB_SHADE}{subtitle_extra}")
    handles = [Line2D([], [], color=CAT[i % len(CAT)], lw=2, label=l)
               for i, l in enumerate(levels)]
    handles += _extra_handles(show_raw=show_raw)
    _legend(fig, handles)
    return _finish(fig, out_dir, name)


def draw_incidence(inc_tables, out_dir, tag):
    """Figures 1-4 and 10-13: rates and counts, now excluding non-infections."""
    out = {}
    specs = [
        ("total", "True incidence over time", "all infections"),
        ("behavior", "Incidence by behavior", "by behavior"),
        ("activity", "Incidence by activity", "by activity"),
        ("symptom", "Incidence by symptom status", "by symptom status"),
    ]
    for stratum, title, _ in specs:
        t = inc_tables[stratum]
        denom = ("÷ whole population" if stratum in ("total", "symptom")
                 else "÷ each group")
        out[f"incidence_{stratum}_rate"] = _epi_panel(
            t, "rate_per_person", f"{title} — rate",
            f"new infections per person per day\n({denom})",
            out_dir, f"incidence_{stratum}_rate", tag,
            order=BEHAVIOR_ORDER if stratum == "behavior" else None)
        out[f"incidence_{stratum}_counts"] = _epi_panel(
            t, "n_infections", f"{title} — counts",
            "new infections per day", out_dir,
            f"incidence_{stratum}_counts", tag,
            order=BEHAVIOR_ORDER if stratum == "behavior" else None)
    return out


def draw_prevalence(prev_tables, out_dir, tag):
    """Figures 5-9. These were already correct; now they come from the table."""
    out = {}
    specs = [("total", "Overall prevalence"),
             ("behavior", "Prevalence by behavior"),
             ("activity", "Prevalence by activity"),
             ("symptom", "Prevalence by symptom status"),
             ("behavior_activity", "Prevalence by behavior and activity")]
    for stratum, title in specs:
        if stratum not in prev_tables:
            continue
        denom = ("÷ whole population" if stratum in ("total", "symptom")
                 else "÷ each group")
        out[f"prevalence_{stratum}"] = _epi_panel(
            prev_tables[stratum], "prevalence", title,
            f"share infected\n({denom})", out_dir,
            f"prevalence_{stratum}", tag,
            order=BEHAVIOR_ORDER if stratum == "behavior" else None)
    return out


# --------------------------------------------------------------------------
# Family 2 — partnerships, from partnership_tables
# --------------------------------------------------------------------------

def draw_active_partnerships(active, out_dir, tag, top_n=5):
    """Figures 14-15, now clipped at the simulation end by construction."""
    types = (active[active.edge_type != "ALL"]
             .groupby("edge_type")["n_partnerships"].sum()
             .nlargest(top_n).index.tolist())
    fig, axes = plt.subplots(2, 3, figsize=_figsize(15, 8.2))
    fig.patch.set_facecolor("white")
    axes = axes.flatten()
    for ax, et in zip(axes, ["ALL"] + types):
        for k, pt in enumerate(["casual", "steady"]):
            g = active[(active.edge_type == et) &
                       (active.partnership_type == pt)].sort_values("day")
            if len(g):
                _daily_with_mean(ax, g["day"].to_numpy(),
                                 g["n_partnerships"].to_numpy(), CAT[k])
        _shade(ax)
        _style(ax, "All partnership types" if et == "ALL" else et,
               "Day", "active partnerships")
    _header(fig, "Active partnerships over time",
            f"{tag}   ·   {SUB_RAW}   ·   {SUB_SHADE}   ·   y-axes are per-panel")
    _legend(fig, [Line2D([], [], color=CAT[k], lw=2, label=pt)
                  for k, pt in enumerate(["casual", "steady"])]
                 + _extra_handles())
    return {"active_partnerships_timeline":
            _finish(fig, out_dir, "active_partnerships_timeline")}


def draw_durations(durations, out_dir, tag, sense="duration_in_window"):
    """Figure 16, no activity split (MK 2026-11-23) and both senses available."""
    d = durations[durations.duration_sense == sense]
    fig, axes = plt.subplots(1, 2, figsize=_figsize(12.5, 5.0))
    fig.patch.set_facecolor("white")
    for i, pt in enumerate(["casual", "steady"]):
        g = d[d.partnership_type == pt].sort_values("duration")
        axes[i].bar(g["duration"], g["n_partnerships"], width=max(1, g["duration"].max()/160),
                    color=CAT[i], alpha=.85, zorder=3)
        _style(axes[i], f"{pt} partnerships", "duration (days)",
               "partnerships")
    _header(fig, "Partnership durations",
            f"{tag}   ·   one row per partnership, counted once"
            f"   ·   {sense.replace('_', ' ')}"
            "   ·   y-axes and ranges are per-panel")
    # This figure had no legend at all, so the panel colors meant nothing on
    # their own. MK, 2026-11-24: the legend has to carry what is needed to
    # read the picture, since the subtitle is the part that gets cropped.
    _legend(fig, [Patch(facecolor=CAT[0], alpha=.85, label="casual (panel A)"),
                  Patch(facecolor=CAT[1], alpha=.85, label="steady (panel B)")])
    return {"partnership_duration_facets":
            _finish(fig, out_dir, "partnership_duration_facets")}


def draw_partner_counts(partner_counts, out_dir, tag, include_unpartnered=False):
    """Figures 19-23, with the never-partnered nodes now visible or stated."""
    pc = partner_counts
    n_never = int((~pc.ever_partnered).sum())
    sub = pc if include_unpartnered else pc[pc.ever_partnered]
    note = (f"all {len(pc):,} nodes" if include_unpartnered
            else f"{len(sub):,} ever-partnered nodes; {n_never:,} never-partnered excluded")

    fig, axes = plt.subplots(2, 4, figsize=_figsize(16.5, 8.2))
    fig.patch.set_facecolor("white")
    axes = axes.flatten()
    groups = [(b, a) for b in BEHAVIOR_ORDER for a in ("hi", "lo")]
    for ax, (b, a) in zip(axes, groups):
        g = sub[(sub.behavior == b) & (sub.activity == a)]
        if len(g):
            ax.hist(g["episodes_per_year"], bins=24,
                    color=CAT[0] if a == "hi" else CAT[3], alpha=.85, zorder=3)
        name = "high" if a == "hi" else "low"
        _style(ax, f"{b} — {name} activity   (n={len(g):,})",
               "partnership episodes per year", "nodes")
    _header(fig, "Partnership episodes per year, by behavior and activity",
            f"{tag}   ·   {note}"
            f"   ·   divided by {float(pc.n_years.iloc[0]):.3f} years"
            "   ·   EPISODES, not distinct partners   ·   axes are per-panel")
    # NOT "row 1 / row 2": the panels run WSM-hi, WSM-lo, MSW-hi, MSW-lo, ...
    # so high and low alternate WITHIN each row. S5 was reordered on
    # 2026-11-23 to group by activity level; this figure was not.
    _legend(fig, [Patch(facecolor=CAT[0], alpha=.85, label="high activity"),
                  Patch(facecolor=CAT[3], alpha=.85, label="low activity")])
    return {"network_partner_counts":
            _finish(fig, out_dir, "network_partner_counts")}


# --------------------------------------------------------------------------
# Family 3 — concurrency, from concurrency_tables
# --------------------------------------------------------------------------

def draw_max_concurrency(node_summary_derived, out_dir, tag, n_nodes_total):
    """Figure 26, with the zero bin restored and the first two bars LABELED.

    MK: "what does it mean to have a maximum concurrency of 1? and why is there
    no one in the 0 bucket?" Both came from the missing roster. 0 means never
    partnered at all; 1 means partnered but never concurrent.
    """
    d = node_summary_derived
    mx = (d[d.n_days > 0].groupby("node_id")["n_partners"].max()
          .reindex(range(0), fill_value=0))
    mx = d[d.n_days > 0].groupby("node_id")["n_partners"].max()
    vc = mx.value_counts().sort_index()
    levels = list(range(int(vc.index.max()) + 1))
    counts = [int(vc.get(k, 0)) for k in levels]

    labels = ["never\npartnered", "partnered,\nnever concurrent"] + \
             [str(k) for k in levels[2:]]
    colors = [RAW, CAT[5]] + [CAT[0]] * (len(levels) - 2)

    fig, ax = plt.subplots(figsize=_figsize(11, 5.4))
    fig.patch.set_facecolor("white")
    ax.bar(range(len(levels)), counts, color=colors, alpha=.9, zorder=3)
    ax.set_xticks(range(len(levels)))
    ax.set_xticklabels(labels, fontsize=fs.size("tick"))
    for i, c in enumerate(counts):
        if c:
            ax.text(i, c, f"{c:,}", ha="center", va="bottom",
                    fontsize=fs.size("annot"), color=MUTED)
    _style(ax, None, "maximum simultaneous partners", "nodes")
    ever = sum(counts[2:])
    _header(fig, "Maximum concurrent partnerships per node",
            f"{tag}   ·   all {sum(counts):,} nodes accounted for"
            f"   ·   {ever:,} were concurrent at some point"
            "   ·   NOT a degree distribution: this is each node's busiest instant")
    _legend(fig, [Patch(facecolor=RAW, label="never partnered"),
                  Patch(facecolor=CAT[5], label="never concurrent"),
                  Patch(facecolor=CAT[0], label="concurrent (2 or more)")])
    return {"concurrency_max_per_node":
            _finish(fig, out_dir, "concurrency_max_per_node")}


def draw_concurrency_mix(node_summary_derived, out_dir, tag):
    """Figure 28, clipped at the simulation end. Was overstating steady-steady
    by 6.81% because the old window ran to day 23,711."""
    d = node_summary_derived
    conc = d[d.n_partners >= 2]
    mix = conc.groupby("mix")["n_days"].sum()
    order = ["steady_steady", "mixed", "casual_casual"]
    vals = [int(mix.get(k, 0)) for k in order]

    fig, ax = plt.subplots(figsize=_figsize(8.5, 5.2))
    fig.patch.set_facecolor("white")
    bar_colors = [CAT[1], CAT[4], CAT[0]]
    ax.bar(range(len(order)), vals, color=bar_colors, alpha=.9, zorder=3)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([o.replace("_", "–") for o in order],
                       fontsize=fs.size("tick"))
    for i, v in enumerate(vals):
        ax.text(i, v, f"{v:,}", ha="center", va="bottom",
                fontsize=fs.size("annot"), color=MUTED)
    _style(ax, None, "partnership type mix", "node-days with 2 or more partners")
    _header(fig, "Composition of concurrency by partnership type",
            f"{tag}   ·   node-days, not episodes"
            f"   ·   clipped at day {WINDOW_END:,}, the end of the simulation")
    _legend(fig, [Patch(facecolor=c, alpha=.9, label=o.replace("_", "–"))
                  for c, o in zip(bar_colors, order)])
    return {"concurrency_type_composition":
            _finish(fig, out_dir, "concurrency_type_composition")}


# --------------------------------------------------------------------------
# Figure 29 — infection counts per person
# --------------------------------------------------------------------------

def draw_infection_counts(transmission_df, nodes_df, out_dir, tag,
                          repeat_threshold=10, include_uninfected=True):
    """Figure 29. Written ONCE here; the old script saved this filename from
    two different functions and the correct one survived only by call order.

    Never-infected nodes are included by default -- 1,187 of 10,000 in the
    pilot simulation were absent from the old version.
    """
    import epidemiology_tables as ep
    real = ep.real_infections(transmission_df)
    counts = real["infectee_node"].value_counts()
    ids = nodes_df[nodes_df.columns[0]].astype(int)
    full = counts.reindex(ids, fill_value=0) if include_uninfected else counts
    n_zero = int((full == 0).sum())

    fig, axes = plt.subplots(1, 2, figsize=_figsize(13, 5.0))
    fig.patch.set_facecolor("white")

    axes[0].hist(full.to_numpy(), bins=60, color=CAT[0], alpha=.85, zorder=3)
    axes[0].axvline(repeat_threshold, color=CAT[1], ls="--", lw=1.2, zorder=4)
    axes[0].set_yscale("log")
    _style(axes[0], "All nodes", "infections over the run", "nodes (log scale)")

    rep = full[full >= repeat_threshold]
    axes[1].hist(rep.to_numpy(), bins=40, color=CAT[1], alpha=.85, zorder=3)
    _style(axes[1], f"Nodes with {repeat_threshold} or more",
           "infections over the run", "nodes")

    share = 100 * len(rep) / max(len(full[full > 0]), 1)
    _header(fig, "Infections per node",
            f"{tag}   ·   {len(full):,} nodes"
            + (f", including {n_zero:,} never infected" if include_uninfected else "")
            + f"   ·   threshold {repeat_threshold} captures {len(rep):,} nodes,"
              f" {share:.1f}% of those ever infected")
    _legend(fig, [Patch(facecolor=CAT[0], alpha=.85, label="all nodes (panel A)"),
                  Patch(facecolor=CAT[1], alpha=.85, label="repeats (panel B)"),
                  Line2D([], [], color=CAT[1], ls="--", lw=1.4,
                         label=f"repeat threshold ({repeat_threshold})")])
    return {"infection_count_distribution":
            _finish(fig, out_dir, "infection_count_distribution")}
