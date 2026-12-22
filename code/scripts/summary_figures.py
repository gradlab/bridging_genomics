"""
Summary figures S1-S6 — thin renderers over the aggregated tables.

Every number these draw is computed elsewhere and verified by a test suite.
Nothing here computes a statistic; if a figure needs a number that is not in
its table, the table is wrong, not the figure.

HOUSE STYLE — MK's standing conventions
----------------------------------------
Fonts, type sizes, sentence case, legend placement and the page geometry all
live in `figure_style.py` now, so this module and `diagnostic_figures.py`
cannot drift apart again the way 170 and 160 dpi did. The rules themselves:

1. **One backdrop everywhere.** White, with the same faint grid on every panel
   of every figure. Not grid-on-some-panels, not a different alpha per figure.

2. **Legends never cover content.** One legend per figure, down the RIGHT-hand
   side, stacked vertically, in a band of its own (MK, 2026-11-24 — ggplot's
   default place). A per-axes legend can always end up on top of a curve as the
   data changes; a figure-level legend outside the panels cannot.

3. **The subtitle sits at the very bottom, to be cropped off.** MK, 2026-11-24:
   it is working text — how many simulations, what the smoothing was — that
   helps when looking through a folder of images and is not wanted in a
   published figure. A straight crop along the bottom removes it. So anything
   needed to PARSE the picture goes in the legend, which survives the crop.

4. **Simulations and the band are distinguished by HUE, not alpha.** Individual
   simulations are faint neutral gray; the median and its IQR band carry the
   color. At three simulations the IQR is nearly redundant with the lines
   themselves -- the quartiles of three points sit between the lowest and
   highest -- so `show_band` can turn it off.

OTHER CONVENTIONS, from figure-triage.md
-----------------------------------------
  - Smoothing is a CENTERED moving average applied WITHIN each simulation
    before aggregating. Summary time series use 91 days (13 weeks); the
    per-simulation diagnostics keep 7. 91 is odd, so it has a true center.
  - Time-series figures span the full run, days 2,000-15,649, burn-in shaded.
  - "activity", never "risk", in every label a reader sees.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import figure_style as fs

fs.apply_rcparams()

# Added to every figsize below, so the legend band and the crop band are EXTRA
# space rather than space taken away from the panels. A figure that was
# (16, 5) becomes (19, 5.8) and its panels stay the size they were.
PAD_W = fs.LEGEND_BAND_IN
PAD_H = 0.8


def _figsize(w, h):
    return (w + PAD_W, h + PAD_H)


WINDOW_START, WINDOW_END = 2000, 15649
BURNIN_END = 11999

# --- output resolution, MK 2026-11-24 ---------------------------------------
# Was 170, which is a screen resolution. 300 is the floor most journals ask for
# and what a figure needs to survive being placed in a document at full width.
# A figure declared figsize=(16, 5) therefore lands at 4800 x 1500 pixels.
DPI = 300
# A PDF is written beside every PNG. It is VECTOR -- text stays text and the
# lines have no resolution at all, so it can be enlarged without limit and is
# what to submit or drop into Illustrator. The PNG is for looking at quickly.
# Set False to stop writing them.
WRITE_PDF = True


def _save(fig, path):
    """Write one figure. PNG at DPI, and the vector PDF beside it.

    `path` is the PNG path the caller chose; the PDF takes the same name with a
    .pdf suffix, so the two never collide and neither overwrites anything else.
    """
    fig.savefig(path, dpi=DPI, facecolor="white")
    if WRITE_PDF:
        pdf = path[:-4] + ".pdf" if path.lower().endswith(".png") else path + ".pdf"
        fig.savefig(pdf, facecolor="white")
    plt.close(fig)
    return path

INK = "#1F2933"
MUTED = "#5A6472"
GRID = "#D4D8DF"
SIMLINE = "#9BA3AE"          # neutral gray: individual simulations
BAND = "#2F5E9E"

CAT = ["#2F5E9E", "#A8574E", "#2F7A5E", "#8A6BBF", "#C08A2E", "#4E8FA8"]


# --------------------------------------------------------------------------
# Shared furniture
# --------------------------------------------------------------------------

def _style(ax, title=None, xlab=None, ylab=None, floor_zero=True):
    """The one backdrop. `floor_zero` only ever WIDENS the axis, never clips."""
    fs.style_axes(ax, INK, MUTED, GRID, title=title, xlab=xlab, ylab=ylab,
                  floor_zero=floor_zero)


def _header(fig, title, subtitle):
    """Title at the top, subtitle at the very bottom inside the crop band."""
    fs.title(fig, title, INK)
    fs.footer(fig, subtitle, MUTED)


def _legend(fig, handles, ncol=1):
    """One legend per figure, down the right-hand side. Cannot overlap data."""
    fs.legend_right(fig, handles, INK, ncol=ncol)


def _finish(fig, path, legend_in=None):
    """Reserve the bands, lay the panels out, write the files. Always last."""
    fs.layout(fig, legend_in=legend_in)
    return _save(fig, path)


def _shade(ax, label_once=False):
    """Burn-in shading AND the shared time axis. Called on every time series.

    The x range is set here rather than in each draw function because this is
    called on exactly the time-series axes and nowhere else -- S4 and S5 are
    distributions and do not call it. One place, so the axes cannot drift.
    """
    ax.axvspan(WINDOW_START, BURNIN_END, color=BAND, alpha=.05, lw=0, zorder=0)
    ax.axvline(BURNIN_END + 1, color=MUTED, ls="--", lw=1.0, zorder=1)
    ax.set_xlim(fs.TIME_AXIS_START, fs.TIME_AXIS_END)


def _series_panel(ax, agg, per_sim, value_col, level=None, level_col="level",
                  color=BAND, show_sims=True, show_band=False, lw=1.7,
                  sim_alpha=.30):
    """Per-simulation lines in a faint version of the series color; bold median.

    The per-simulation lines take the SERIES color rather than neutral gray.
    Gray works when a panel holds one series; with four behaviors on one panel
    it would be impossible to tell which behavior a gray line belonged to.

    `show_band` defaults to OFF. MK, 2026-11-23: the IQR shading and the
    burn-in shading were two overlapping things to parse at once, and with the
    band gone the burn-in is the only shading on the figure. The quantiles are
    not lost -- `median`, `q25`, `q75` and `n_sims` are columns in the table
    written beside every figure.
    """
    a = (agg if level is None else agg[agg[level_col] == level]).sort_values("day")
    if show_sims and per_sim is not None:
        p = per_sim if level is None else per_sim[per_sim[level_col] == level]
        for _, g in p.groupby("sim_id"):
            g = g.sort_values("day")
            ax.plot(g["day"], g[value_col], color=color, alpha=sim_alpha,
                    lw=.55, zorder=2)
    if show_band:
        ax.fill_between(a["day"], a["q25"], a["q75"], color=color, alpha=.20,
                        lw=0, zorder=3)
    ax.plot(a["day"], a["median"], color=color, lw=lw, zorder=4)


def _extra_handles(show_sims=True, show_shade=True, show_band=False,
                   band_color=BAND, sim_color=SIMLINE):
    """The non-series legend entries.

    MK, 2026-11-23, and more so since the subtitle moved to the crop band on
    2026-11-24: everything needed to PARSE the image visually belongs in the
    legend, because the subtitle is the part that gets cropped off. So the
    faint per-simulation lines and the burn-in shading get real swatches.

    The subtitle then carries only what is not visual: how many simulations,
    and the smoothing window.

    Labels are kept short enough to fit the legend band without wrapping.
    """
    h = []
    if show_sims:
        h.append(Line2D([], [], color=sim_color, lw=1.1, alpha=.55,
                        label="individual simulations"))
    if show_band:
        h.append(Patch(facecolor=band_color, alpha=.20,
                       label="IQR across simulations"))
    if show_shade:
        h.append(Patch(facecolor=BAND, alpha=.05, edgecolor=MUTED,
                       linestyle="--", linewidth=1.0,
                       label="transmission burn-in"))
    return h


SUB_SMOOTH = "91-day (13-week) centered moving average, applied within each simulation"
# Every time-series figure now spans days 0-15,649 and is empty before 2,000.
# Said once here so each figure's footer can carry it without retyping, and so
# the blank strip reads as a fact about the data rather than a missing line.
SUB_EMPTY = ("x-axis spans the whole run; nothing is recorded before day 2,000, "
             "the end of the partnership burn-in")
SUB_SIMS = "faint lines are the individual simulations, in their series color"
SUB_SHADE = "shaded band at left = transmission burn-in"


# --------------------------------------------------------------------------
# S1 — incidence, 3 panels
# --------------------------------------------------------------------------

def draw_s1(agg_total, per_total, agg_group, per_group, path, n_sims=None,
            value_col="rate_per_person_smooth", show_band=False):
    fig, axes = plt.subplots(1, 3, figsize=_figsize(16, 5.0))
    fig.patch.set_facecolor("white")

    # INK, not CAT[0]: panel A is ALL infections, and CAT[0] means MSM in the
    # legend. The same color cannot mean two things in one figure.
    _series_panel(axes[0], agg_total, per_total, value_col, color=INK,
                  show_band=show_band)
    _shade(axes[0])
    _style(axes[0], "A   Overall incidence", "Day",
           "new infections per person per day\n(÷ whole population)")

    # Behavior colors and ordering come from figure_style, which is what
    # matching_figures and diagnostic_figures read too, so blue means the same
    # behavior everywhere. MK, 2026-11-24: this CHANGED S1 -- it used to take
    # its order from sorted(), which put MSM in blue. The diagnostics' order
    # won, so WSM is blue now. An S1 made before that date will not match.
    bcol = fs.behavior_colors(CAT)
    present = {l.rsplit("_", 1)[0] for l in agg_group["level"].unique()}
    behaviors = [b for b in fs.BEHAVIOR_ORDER if b in present] + \
                sorted(present - set(fs.BEHAVIOR_ORDER))
    for k, act in enumerate(["hi", "lo"]):
        ax = axes[k + 1]
        for b in behaviors:
            lvl = f"{b}_{act}"
            if lvl in set(agg_group["level"]):
                _series_panel(ax, agg_group, per_group, value_col, level=lvl,
                              color=bcol[b], show_sims=True, show_band=show_band)
        _shade(ax)
        name = "high" if act == "hi" else "low"
        _style(ax, f"{'BC'[k]}   Incidence by behavior — {name} activity", "Day",
               "new infections per person per day\n(÷ each behavior × activity group)")

    _header(fig, "S1   Incidence across simulations",
            f"{n_sims or '?'} simulations   ·   {SUB_SMOOTH}\n{SUB_EMPTY}")
    handles = [Line2D([], [], color=INK, lw=2, label="all infections (panel A)")] + \
        [Line2D([], [], color=bcol[b], lw=2, label=b)
         for b in behaviors] + _extra_handles()
    _legend(fig, handles)
    return _finish(fig, path)


# --------------------------------------------------------------------------
# S2 — prevalence, 2 panels, shared y
# --------------------------------------------------------------------------

def draw_s2(agg_total, per_total, agg_sym, per_sym, path, n_sims=None,
            value_col="prevalence_smooth", show_band=False):
    fig, axes = plt.subplots(1, 2, figsize=_figsize(12.5, 5.0), sharey=True)
    fig.patch.set_facecolor("white")

    # INK for the same reason as S1 panel A: "overall" is not one of the
    # symptom categories the legend colors.
    _series_panel(axes[0], agg_total, per_total, value_col, color=INK,
                  show_band=show_band)
    _shade(axes[0])
    _style(axes[0], "A   Overall prevalence", "Day",
           "share of population infected\n(÷ whole population)")

    syms = ["symptomatic", "asymptomatic"]
    for i, lvl in enumerate(syms):
        _series_panel(axes[1], agg_sym, per_sym, value_col, level=lvl,
                      color=CAT[i], show_sims=True, show_band=show_band)
    _shade(axes[1])
    _style(axes[1], "B   Prevalence by symptom status", "Day", None)

    _header(fig, "S2   Prevalence across simulations",
            f"{n_sims or '?'} simulations   ·   {SUB_SMOOTH}"
            "   ·   both panels ÷ whole population, so the y-axis is shared\n" + SUB_EMPTY)
    handles = [Line2D([], [], color=INK, lw=2, label="overall (panel A)")] + \
        [Line2D([], [], color=CAT[i], lw=2, label=s)
         for i, s in enumerate(syms)] + _extra_handles(show_band=show_band)
    _legend(fig, handles)
    return _finish(fig, path)


# --------------------------------------------------------------------------
# S3 — active partnerships, 6 panels
# --------------------------------------------------------------------------

def draw_s3(agg, per_sim, top_types, path, n_sims=None,
            value_col="n_partnerships_smooth", show_band=False):
    fig, axes = plt.subplots(2, 3, figsize=_figsize(16, 8.6))
    fig.patch.set_facecolor("white")
    axes = axes.flatten()
    ptypes = ["casual", "steady"]

    panels = [("ALL", "A   All partnership types")] + \
             [(et, f"{'BCDEF'[i]}   {et}") for i, et in enumerate(top_types)]

    for ax, (et, title) in zip(axes, panels):
        for k, pt in enumerate(ptypes):
            sub = agg[(agg.edge_type == et) & (agg.partnership_type == pt)]
            psub = per_sim[(per_sim.edge_type == et) &
                           (per_sim.partnership_type == pt)]
            if len(sub):
                _series_panel(ax, sub, psub, value_col, color=CAT[k],
                              show_sims=True, show_band=show_band)
        _shade(ax)
        _style(ax, title, "Day", "active partnerships")

    _header(fig, "S3   Active partnerships across simulations",
            f"{n_sims or '?'} simulations   ·   {SUB_SMOOTH}"
            "   ·   partnerships active on each day; y-axes are per-panel\n" + SUB_EMPTY)
    handles = [Line2D([], [], color=CAT[k], lw=2, label=pt)
               for k, pt in enumerate(ptypes)] + _extra_handles(show_band=show_band)
    _legend(fig, handles)
    return _finish(fig, path)


# --------------------------------------------------------------------------
# S4 — durations, 2 panels, empirical bins, NO smoothing
# --------------------------------------------------------------------------

def draw_s4(agg_casual, agg_steady, path, n_sims=None,
            casual_width=1, steady_width=250):
    fig, axes = plt.subplots(1, 2, figsize=_figsize(13, 5.0))
    fig.patch.set_facecolor("white")

    for i, (ax, a, name, width) in enumerate((
            (axes[0], agg_casual, "Casual", casual_width),
            (axes[1], agg_steady, "Steady", steady_width))):
        a = a.sort_values("bin")
        ax.bar(a["bin"], a["median"], width=width*.9, color=CAT[i], alpha=.85,
               edgecolor="white", lw=.3, zorder=3)
        ax.vlines(a["bin"], a["q25"], a["q75"], color=INK, lw=.9, alpha=.8, zorder=4)
        _style(ax, f"{'AB'[i]}   {name} partnerships",
               f"duration (days, {width}-day bins)", "share of partnerships")

    _header(fig, "S4   Partnership durations across simulations",
            f"{n_sims or '?'} simulations   ·   empirical bins, no smoothing"
            "   ·   y-axes and bin widths are per-panel")
    # One swatch per panel, in that panel's real color. A single gray swatch
    # labelled "median share" was a color the figure never actually used.
    handles = [Patch(facecolor=CAT[0], alpha=.85, label="casual, median share"),
               Patch(facecolor=CAT[1], alpha=.85, label="steady, median share"),
               Line2D([], [], color=INK, lw=1.4, label="IQR across simulations")]
    _legend(fig, handles)
    return _finish(fig, path)


# --------------------------------------------------------------------------
# S5 — partner counts as ECDFs, 8 panels
# --------------------------------------------------------------------------

def draw_s5(agg, per_sim, path, n_sims=None, group_sizes=None,
            behavior_order=("MSMW", "MSM", "MSW", "WSM"), show_band=False,
            share_x_within_row=True):
    """Eight ECDF panels: row 1 all HIGH activity, row 2 all LOW activity.

    MK, 2026-11-23. The previous order paired each behavior's high and low
    panels, which made within-behavior comparison easy and across-behavior
    comparison hard -- and forced a 0-30 panel next to a 0-0.9 panel in the same
    row. Grouping by activity level puts comparable x-ranges in each row, so the
    rows can share an axis, and makes the across-behavior scan readable. That
    scan is the bridging question.

    Dotted crosshairs mark the median: a horizontal line at 0.5 out to the
    curve, and a vertical line from there down to the x-axis, with the value
    printed. It lets the median be read off directly instead of estimated.
    """
    groups = [f"{b}_hi" for b in behavior_order] + \
             [f"{b}_lo" for b in behavior_order]
    groups = [g for g in groups if g in set(agg["group"])]

    fig, axes = plt.subplots(2, 4, figsize=_figsize(17, 8.2))
    fig.patch.set_facecolor("white")
    axes = axes.flatten()

    # one x-range per row, so panels in a row are directly comparable
    row_max = {}
    if share_x_within_row:
        for r in (0, 1):
            gs = groups[r*4:(r+1)*4]
            vals = agg[agg.group.isin(gs)]["x"]
            row_max[r] = float(vals.max()) if len(vals) else 1.0

    for i, g in enumerate(groups):
        ax = axes[i]
        a = agg[agg.group == g].sort_values("x")
        p_ = per_sim[per_sim.group == g]
        for _, sg in p_.groupby("sim_id"):
            sg = sg.sort_values("x")
            ax.step(sg["x"], sg["ecdf"], where="post", color=SIMLINE, alpha=.85,
                    lw=.7, zorder=2)
        if show_band:
            ax.fill_between(a["x"], a["q25"], a["q75"], color=BAND, alpha=.20,
                            step="post", lw=0, zorder=3)
        ax.step(a["x"], a["median"], where="post", color=BAND, lw=1.8, zorder=4)

        # median crosshair: first x where the median ECDF reaches 0.5
        hit = a[a["median"] >= 0.5]
        if len(hit):
            xm = float(hit["x"].iloc[0])
            ax.plot([0, xm], [.5, .5], ls=":", lw=1.1, color=INK, alpha=.75,
                    zorder=5)
            ax.plot([xm, xm], [0, .5], ls=":", lw=1.1, color=INK, alpha=.75,
                    zorder=5)
            ax.annotate(f"{xm:.2f}" if xm < 10 else f"{xm:.1f}",
                        (xm, 0), xytext=(4, 5), textcoords="offset points",
                        fontsize=fs.size("annot"), color=INK, zorder=6)

        behav, act = g.rsplit("_", 1)
        name = "high" if act == "hi" else "low"
        n_note = ""
        if group_sizes and g in group_sizes:
            lo, hi = group_sizes[g]
            n_note = f"   n = {lo:,}" if lo == hi else f"   n = {lo:,}–{hi:,}"
        _style(ax, f"{behav} — {name} activity{n_note}",
               "partnership episodes per year",
               "cumulative share of nodes" if i % 4 == 0 else None)
        ax.set_ylim(0, 1.03)
        if share_x_within_row:
            ax.set_xlim(0, row_max[i // 4] * 1.02)

    _header(fig, "S5   Partnership episodes per year, by behavior and activity",
            f"{n_sims or '?'} simulations   ·   nodes that were ever partnered only"
            "   ·   episodes, not distinct partners\n"
            "x-axis is shared within each row; the two rows differ by more than "
            "an order of magnitude")
    handles = [Line2D([], [], color=BAND, lw=2, label="median ECDF"),
               Line2D([], [], color=SIMLINE, lw=1.1, alpha=.85,
                      label="individual simulations"),
               Line2D([], [], color=INK, ls=":", lw=1.2,
                      label="crosshair at the median")]
    _legend(fig, handles)
    return _finish(fig, path)


# --------------------------------------------------------------------------
# S6 — degree distribution, facet per degree, line per window
# --------------------------------------------------------------------------

def draw_s6(agg, path, windows, n_sims=None, degrees=(0, 1, 2, 3, 4),
            show_band=False, per_sim=None):
    """Degree distribution over time, one panel per degree, one line per window.

    `windows` is what the FIGURE draws. The table written beside it may carry
    more -- W = 180 is computed and tabulated but not plotted (MK, 2026-11-23):
    90 and 365 bracket it, and six lines per panel was too many. Detail belongs
    in the table, legibility in the figure.

    "Degree" is MULTIGRAPH degree from 2026-11-24 on: the number of incident
    partnerships, parallel edges counted separately, so partnering twice with
    the same person inside the window is a degree of 2. The word is still the
    right one -- that is what degree means in a multigraph -- but the subtitle
    says so outright, because the simple-graph reading is the common one.
    """
    # The palette has six colors and the loop below indexes it with j % 6, so
    # a seventh window would silently draw in the same blue as the first.
    # Refuse rather than mislead: this is a figure where two lines sharing a
    # color would look like a result. Added 2026-11-24 when W = 1825 took the
    # sixth and last slot.
    if len(windows) > len(CAT):
        raise ValueError(
            f"{len(windows)} windows but only {len(CAT)} colors in CAT — "
            f"windows {windows[len(CAT):]} would repeat earlier colors. "
            f"Add colors to CAT or draw fewer windows.")

    # Two rows of three, with the legend in the sixth cell. MK, 2026-11-24:
    # five panels in a row was too tight. This is the ONE figure whose legend
    # is not in the right-hand band -- the grid leaves an empty cell, and a
    # legend there is both larger and nearer the panels than the band allows.
    # `layout(legend=False)` below reclaims the band so the panels get the
    # full width.
    ncol = 3
    nrow = -(-len(degrees) // ncol)          # ceiling division
    fig, axgrid = plt.subplots(nrow, ncol,
                               figsize=(17, 4.6 * nrow + PAD_H))
    fig.patch.set_facecolor("white")
    axes = np.atleast_1d(axgrid).flatten()
    labels = {0: "0", 1: "1", 2: "2", 3: "3", 4: "4 or more"}

    for i, deg in enumerate(degrees):
        ax = axes[i]
        for j, W in enumerate(windows):
            c = CAT[j % len(CAT)]
            if per_sim is not None:
                p_ = per_sim[(per_sim.degree == deg) &
                             (per_sim.window_days == W)]
                for _, g in p_.groupby("sim_id"):
                    g = g.sort_values("day")
                    ax.plot(g["day"], g["share"], color=c, alpha=.28, lw=.5,
                            zorder=2)
            a = agg[(agg.degree == deg) & (agg.window_days == W)].sort_values("day")
            if not len(a):
                continue
            if show_band:
                ax.fill_between(a["day"], a["q25"], a["q75"], color=c,
                                alpha=.16, lw=0, zorder=3)
            ax.plot(a["day"], a["median"], color=c, lw=1.4, zorder=4)
        _shade(ax)
        _style(ax, f"degree {labels[deg]}", "Day",
               "% of nodes" if i % ncol == 0 else None)

    _header(fig, "S6   Degree distribution over time, by rolling window",
            f"{n_sims or '?'} simulations   ·   W = 1 is same-day concurrency exactly"
            "   ·   y-axes are free per panel: degrees 0 and 1 hold most node-days\n"
            "degree counts PARTNERSHIPS in the window, so the same partner twice "
            "counts twice   ·   W = 180 is in the table but not drawn, since 90 "
            "and 365 bracket it\n" + SUB_EMPTY)
    handles = [Line2D([], [], color=CAT[j % len(CAT)], lw=2,
                      label=f"W = {W} day" + ("" if W == 1 else "s"))
               for j, W in enumerate(windows)]
    handles += _extra_handles(show_sims=True, show_band=show_band,
                              band_color=CAT[0])

    # Blank any cell past the last panel first, so an unused axis never draws
    # an empty frame, then put the legend in the first of them.
    for k in range(len(degrees), len(axes)):
        axes[k].axis("off")
    if len(degrees) < len(axes):
        axes[len(degrees)].legend(
            handles, [fs.cap(h.get_label()) for h in handles],
            loc="center left", frameon=False, fontsize=fs.size("legend"),
            handlelength=1.8, handletextpad=.7, labelspacing=.9,
            borderaxespad=0, labelcolor=INK)
        return _finish(fig, path, legend_in=0.25)
    _legend(fig, handles)
    return _finish(fig, path)
