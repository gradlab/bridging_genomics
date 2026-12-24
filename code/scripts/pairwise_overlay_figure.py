#!/usr/bin/env python3
"""
Supp Figure 2 collapsed onto the Main Text Figure 4 rho = 0.5 panel.
=====================================================================

MK, 2026-12-17. One panel: the Figure 4 rho = 0.5 points (median + IQR for
ground truth and each sampling population), with the Supp Figure 2 pairwise
Dunn results summarized on top of it as connectors between pairs.

THE COLLAPSE RULE (MK's, verbatim):

    never significant  ->  solid
    always significant ->  dashed
    sometimes          ->  dash-dot   (depends on rho or on coverage)

"Sometimes" is the whole point of the figure: it is the cell where the published
supplement needs eight facets and 45 boxes to say what one line weight says here.

SCOPE, decided by MK 2026-12-17:

  * Collapse over ALL 45 strata = 5 rho values x 9 downsample rates.
    MK: "that's the point of the summary figure and will be clear in the caption."
  * EXCLUDE the `all` population. MK: "there is no downsampling" for it -- it
    exists only in the 5 strata at 100% coverage, so its verdict would rest on a
    ninth of the evidence the other pairs have. Excluding it also matches the
    published Supp Figure 2, whose own viz script drops it with
    `filter(!grepl("^all", ...))`.

    `All Infections` is still PLOTTED as a Figure 4 point. It simply gets no
    connectors. So does ground truth, which was never in the Dunn test at all.

TWO VERSIONS, same ladder, same rule, different glyph -- that is the comparison
MK asked for ("one version where there are ovals ... and one version where they
are brackets instead with the same lineweight rules").

A CAVEAT THAT BELONGS IN THE CAPTION, not in this script's output:
the panel drawn is the 100%-coverage condition, but the connectors pool over all
nine coverage levels. For two pairs those disagree --
  symptomatic_only - symptomatic_men          pooled "sometimes", never at 100%
  symptomatic_men  - high_activity_symp_men   pooled "sometimes", ALWAYS at 100%
-- so a dash-dot line is a statement about the collapse, not about this panel.
The run prints both scopes so the difference is visible, and the manifest
records it.

Writes into a NEW directory. Overwrites nothing.
"""

import csv
import collections
import hashlib
import json
import os
import platform
import sys
from datetime import datetime

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figure_style as fs

# --------------------------------------------------------------------------
# MK, 2026-12-20: why this script overrides the house font stack.
#
# Every `fontweight="bold"` in this file was silently rendering as REGULAR.
# On this Mac the stack's first entry, Helvetica, is a .ttc that registers
# only weight 400 -- there is no Helvetica Bold face for matplotlib to find,
# so `findfont` returns the same regular file for weight "normal", "bold" and
# "heavy" alike, and asks for bold are dropped without a warning. That is why
# the y-axis label looked thin and gray-ish despite being set to bold #000000.
#
# Arial IS registered with a true bold face (`Arial Bold.ttf`, weight 700) and
# is metrically compatible with Helvetica, so putting it first makes bold
# actually render while leaving the regular text visually where it was.
#
# Scope: this is a per-script override, set before any figure is drawn. It
# does NOT touch figure_style.py, so no other figure changes. `fs.font_in_use`
# reads this same list, so the manifest records which font was really used.
#
# NOTE for later: any other figure on this Mac that asks for bold through
# figure_style's stack has the same silent fallback. Not fixed here.
# --------------------------------------------------------------------------
fs.FONT_STACK = ["Arial", "Helvetica", "Helvetica Neue", "Liberation Sans",
                 "Nimbus Sans", "DejaVu Sans"]


# ==========================================================================
# CONFIGURATION
# ==========================================================================

# Paths are resolved from this script's own location, so it runs from
# code/scripts/ like everything else here.
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")

INPUT_DIR = os.path.join(ROOT, "output", "tables", "gt_vs_phylo_downsamples")

DUNN_CSV = os.path.join(INPUT_DIR, "downsampling_dunn_results.csv")
KW_CSV = os.path.join(INPUT_DIR, "downsampling_kw_results.csv")
PLOT_CSV = os.path.join(INPUT_DIR, "downsamples_plot_data.csv")
GT_CSV = os.path.join(INPUT_DIR, "downsamples_gt_data.csv")

# Output goes to the repository's trees, the same split the R drivers use:
# figures with the figures, the table with the tables, the manifest in
# provenance/. A rerun overwrites its own previous output, as every other
# figure script here does.
FIG_DIR = os.path.join(ROOT, "figures", "pairwise_overlay")
TAB_DIR = os.path.join(ROOT, "output", "tables", "pairwise_overlay")
INFO_DIR = os.path.join(ROOT, "provenance")


def rel(path):
    """A path as written in the repository, for printing."""
    return os.path.relpath(os.path.abspath(path), os.path.abspath(ROOT))

PANEL_RHO = "0.5"           # which Figure 4 facet to draw
PANEL_RATE = "100"          # 100 = the complete-population condition = Figure 4

EXCLUDE_POPULATIONS = {"all"}   # MK 2026-12-17; see the docstring

ANNOTATE_SOMETIMES = False  # MK 2026-12-17: no "k/n" labels on the connectors

# MK 2026-12-19: shrink the canvas rather than enlarge the type. Matplotlib
# font sizes are absolute POINTS, so a smaller figure makes every piece of text
# bigger relative to the plot without touching a single font size -- which is
# how MK does this. The two long x labels go to three lines to survive the
# narrower panel, and the legend band narrows to claw back width (the three
# labels here are short, so the default 2.85in band was mostly empty).
FIGSIZE = (11.6, 6.6)
LEGEND_BAND_IN = 2.05

# Left-to-right order and colors, taken verbatim from
# 11_19_gt_vs_phylo_complete_pops.R lines 87-109 so this panel sits beside the
# published Figure 4 without a recoloring in the reader's head.
PANEL_ORDER = [
    ("ground_truth",                   "Ground truth",                    "#D73027"),
    ("all",                            "All\ninfections",                 "#4DDADA"),
    ("detected_only",                  "Detected\nonly",                  "#52B88F"),
    ("symptomatic_only",               "Symptomatic\nonly",               "#3FA27A"),
    ("symptomatic_men",                "Symptomatic\nmen",                "#2C7A78"),
    ("high_activity_symptomatic_men",  "High activity\nsymptomatic\nmen",  "#164B53"),
    ("random_subsample_high_activity", "Random\nsubsample\nhigh activity", "#2c7bb6"),
]

# Dunn's snake_case names -> the Title Case names in the plot-data CSV.
TO_CLEAN = {
    "all":                            "All Infections",
    "detected_only":                  "Detected Only",
    "symptomatic_only":               "Symptomatic Only",
    "symptomatic_men":                "Symptomatic Men",
    "high_activity_symptomatic_men":  "High Activity Symptomatic Men",
    "random_subsample_high_activity": "Random Subsample High Activity",
}

# The hierarchy from 11_19_downsampling_dunn_vis_ordering.R, reused so a pair
# canonicalizes the same way here as it does in the published supplement.
POP_HIERARCHY = ["all", "detected_only", "symptomatic_only", "symptomatic_men",
                 "high_activity_symptomatic_men", "random_subsample_high_activity"]

INK, MUTED, GRID = "#26303B", "#68727F", "#E4E7EC"

# MK 2026-12-19: match Main Text Figure 4's ggplot `theme_classic()` look --
# solid black axis lines, no grid, bold black labels, black text throughout.
TEXT_BLACK = "#000000"

# MK 2026-12-17, in three passes:
#
#  * "always differ" is DOTTED, not dashed -- dashed and dash-dot were the two
#    hardest to tell apart, and "sometimes" carries the most information, so it
#    keeps the more distinctive stroke.
#  * Darkness now RAMPS across the three categories as well: black for "never",
#    mid gray for "sometimes", light gray for "always". Stroke and darkness
#    therefore say the same thing twice, which is what makes the categories
#    separable at a glance and also keeps the figure readable in grayscale or
#    for a red-green colorblind reader.
#  * THICKNESS ramps too, and "never" is thicker and darker still, so the
#    emphasis runs never > sometimes > always on all three channels at once:
#    stroke pattern, darkness, and weight.
#
# On alpha: MK asked on the previous pass to hold it fixed and ramp color
# alone, then on this pass asked for "never" to be darker still. "never" is
# already pure black, so color has nothing left to give -- the only remaining
# lever for darker is opacity. Alpha therefore ramps on this pass, which
# supersedes the hold-it-fixed instruction rather than contradicting it.
# Black at 0.65 alpha on white renders about #595959; at 0.92 it is nearly true
# black, which is the difference being asked for.
STYLE = {
    "never":     dict(linestyle="solid", color="#000000",
                      lw=2.1, alpha=0.92, label="Never differ"),
    "sometimes": dict(linestyle=(0, (7, 2.5, 1.5, 2.5)), color="#46515D",
                      lw=1.3, alpha=0.78, label="Sometimes differ"),
    "always":    dict(linestyle=(0, (1.4, 2.4)), color="#8B939D",
                      lw=0.9, alpha=0.60, label="Always differ"),
}

# The connectors are drawn BELOW the data in z, so a point is never crossed out
# by a line that is only commenting on it. That matters more now that "never"
# is a heavy black stroke.
CONNECTOR_ZORDER = 2        # errorbars are 3, markers are 4

# Bracket ladder geometry, as fractions of the plotted data's own span.
LADDER_START_FRAC = 0.10    # gap between the tallest IQR bar and the first rung
LADDER_STEP_FRAC = 0.082    # vertical distance between rungs
BRACKET_DROP_FRAC = 0.30    # bracket tick length, as a fraction of one step

# Oval geometry, in INCHES.
#
# MK 2026-12-17: "I want them to actually circle the pairs directly like drawing
# an oval around the two points." So the ovals are NOT on a ladder. Each one is
# a tilted ellipse whose long axis runs along the line joining the two medians.
#
# Inches, not data units, because the two axes carry different quantities --
# x is categorical position, y is a bridging metric -- so an ellipse specified
# in data units comes out sheared by whatever the panel's aspect ratio happens
# to be. Inches are isotropic on the page, which is where the reader is.
OVAL_END_PAD_IN = 0.26      # long axis, beyond each of the two points

# MK 2026-12-17: "if they are between two points that are farther away from one
# another, it should be a wider oval so the closer ones sit within the farther
# ones." So the short axis GROWS with the pair's separation: a wide-span oval is
# fat enough for the narrow-span ovals sharing an endpoint to nest inside it,
# instead of all ten being equally thin slivers crossing each other.
OVAL_MINOR_BASE_IN = 0.22   # short axis for a pair with zero separation
OVAL_MINOR_SCALE = 0.175    # added to the short axis per inch of separation


# ==========================================================================
# HELPERS
# ==========================================================================

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def canon(comparison):
    """'b - a' -> ('a','b') in hierarchy order, matching the published script."""
    a, b = [x.strip() for x in comparison.split(" - ")]
    return tuple(sorted((a, b), key=POP_HIERARCHY.index))


def read_rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def classify(flags):
    """MK's three-way rule. `flags` is a list of booleans, one per stratum."""
    if not flags:
        return None
    s, n = sum(flags), len(flags)
    if s == 0:
        return "never", s, n
    if s == n:
        return "always", s, n
    return "sometimes", s, n


def collapse(dunn_rows, keep=lambda r: True):
    """Group the Dunn rows by canonical pair and apply the rule."""
    agg = collections.defaultdict(list)
    for r in dunn_rows:
        pair = canon(r["Population Comparison"])
        if set(pair) & EXCLUDE_POPULATIONS:
            continue
        if not keep(r):
            continue
        agg[pair].append(r["Significant (FDR 0.05)"].strip().upper() == "TRUE")
    return {p: classify(v) for p, v in agg.items()}


# ==========================================================================
# LOAD AND CHECK
# ==========================================================================

def load():
    for p in (DUNN_CSV, KW_CSV, PLOT_CSV, GT_CSV):
        if not os.path.exists(p):
            sys.exit(f"STOP: missing input {p}")

    dunn = read_rows(DUNN_CSV)
    kw = read_rows(KW_CSV)
    plot = read_rows(PLOT_CSV)
    gt = read_rows(GT_CSV)

    # Every Dunn result must sit under a significant omnibus, or it is post-hoc
    # on a null test and the line weight it feeds is not interpretable.
    bad = [(r["Rho"], r["Downsample Rate (%)"]) for r in kw
           if r["Significant (FDR 0.05)"].strip().upper() != "TRUE"
           or r["Test Status"].strip() != "completed"]
    if bad:
        sys.exit(f"STOP: {len(bad)} Kruskal-Wallis strata are not "
                 f"completed+significant: {bad[:5]}")

    strata = {(r["Rho"], r["Downsample Rate (%)"]) for r in dunn}
    print(f"  Dunn rows: {len(dunn)}   strata: {len(strata)}   "
          f"KW rows: {len(kw)}")

    # The published supplement reports 5 rho x 9 rates. Say so out loud rather
    # than assuming it, because a short file would silently narrow the collapse.
    if len(strata) != 45:
        print(f"  NOTE: expected 45 strata, found {len(strata)}. "
              f"The collapse still runs; the caption must say 'over "
              f"{len(strata)} strata', not 45.")

    return dunn, kw, plot, gt


def panel_points(plot_rows, gt_rows):
    """The seven Figure 4 positions for PANEL_RHO at PANEL_RATE."""
    pts = {}
    for r in plot_rows:
        if r["p_msmw_w"] == PANEL_RHO and r["downsample_rate_clean"] == PANEL_RATE:
            pts[r["population_clean"]] = (float(r["median_value"]),
                                          float(r["q25"]), float(r["q75"]))
    for r in gt_rows:
        if r["p_msmw_w"] == PANEL_RHO and r["downsample_rate_clean"] == PANEL_RATE:
            pts["__GT__"] = (float(r["median_value"]),
                             float(r["q25"]), float(r["q75"]))

    out = []
    for key, label, color in PANEL_ORDER:
        clean = "__GT__" if key == "ground_truth" else TO_CLEAN[key]
        if clean not in pts:
            sys.exit(f"STOP: no panel point for {key} at rho={PANEL_RHO}, "
                     f"rate={PANEL_RATE}")
        out.append((key, label, color) + pts[clean])
    return out


# ==========================================================================
# DRAW
# ==========================================================================

def ladder(verdicts, positions):
    """Order the connectors so narrow spans sit low and wide ones ride above.

    Returns [(pair, verdict, k, n, x1, x2, rung_index)].
    """
    items = []
    for pair, (v, k, n) in verdicts.items():
        if pair[0] not in positions or pair[1] not in positions:
            continue
        x1, x2 = sorted((positions[pair[0]], positions[pair[1]]))
        items.append([pair, v, k, n, x1, x2])
    items.sort(key=lambda it: (it[5] - it[4], it[4]))
    return [tuple(it) + (i,) for i, it in enumerate(items)]


def classic_axes(ax, ylab):
    """ggplot2 `theme_classic()`, so this sits beside the published Figure 4.

    MK 2026-12-19: "solid back axes and no grid lines, bold black axis labels,
    black text." This deliberately departs from `figure_style.style_axes`,
    whose house look is a faint gray grid with muted gray furniture -- the
    point here is to match the manuscript figure, not the working-figure
    style, so the grid is off and everything is black.
    """
    ax.set_facecolor("white")
    ax.grid(False)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_visible(True)
        ax.spines[s].set_color(TEXT_BLACK)
        ax.spines[s].set_linewidth(1.0)
    # Bold, and a couple of points up: this is the one label the reader has to
    # parse before anything else on the panel means anything.
    ax.set_ylabel(ylab, fontsize=fs.size("axis_label") + 2.0,
                  fontweight="bold", color=TEXT_BLACK, labelpad=8)
    ax.tick_params(labelsize=fs.size("tick") + 1.0, colors=TEXT_BLACK,
                   length=4.5, width=1.1)
    for lbl in ax.get_yticklabels():
        lbl.set_color(TEXT_BLACK)


def draw(points, rungs, glyph, outstem, n_strata):
    fs.apply_rcparams()
    fig, ax = plt.subplots(figsize=FIGSIZE)

    xs = list(range(len(points)))
    hi = max(p[5] for p in points)
    lo = min(p[4] for p in points)
    span = hi - lo

    for x, (key, label, color, med, q25, q75) in zip(xs, points):
        ax.errorbar(x, med, yerr=[[med - q25], [q75 - med]], fmt="none",
                    ecolor=color, elinewidth=2.5, capsize=7, capthick=2.5,
                    zorder=3)
        # No white halo on the marker. ggplot's geom_point draws no stroke, so
        # the published Figure 4 has the point sitting flush against its error
        # bar; the halo was leaving a visible gap where the bar met the dot.
        ax.plot([x], [med], marker="o", ms=11.0, color=color,
                markeredgewidth=0, zorder=4)

    step = LADDER_STEP_FRAC * span
    base = hi + LADDER_START_FRAC * span

    if glyph == "bracket":
        # The ladder: narrow spans low, wide spans above them.
        for pair, verdict, k, n, x1, x2, i in rungs:
            y = base + i * step
            drop = BRACKET_DROP_FRAC * step
            ax.plot([x1, x1, x2, x2], [y - drop, y, y, y - drop],
                    color=STYLE[verdict]["color"], lw=STYLE[verdict]["lw"],
                    linestyle=STYLE[verdict]["linestyle"],
                    alpha=STYLE[verdict]["alpha"], solid_capstyle="butt",
                    clip_on=False, zorder=CONNECTOR_ZORDER)
            if ANNOTATE_SOMETIMES and verdict == "sometimes":
                ax.text((x1 + x2) / 2.0, y + 0.10 * step, f"{k}/{n}",
                        ha="center", va="bottom",
                        fontsize=fs.size("tick") - 1, color=MUTED, zorder=6)
        top = base + (len(rungs) - 0.3) * step
    else:
        # No ladder. The ovals go round the points themselves, so the panel
        # only needs normal headroom.
        top = hi + 0.12 * span

    ax.set_xlim(-0.65, len(points) - 0.35)
    ax.set_ylim(0, top)

    ax.set_xticks(xs)
    ax.set_xticklabels([p[1] for p in points], fontsize=fs.size("tick") + 1.0,
                       color=TEXT_BLACK)

    # MK, 2026-12-20: "Bridging Value (Product)" -> "Bridging Metric", matching
    # the y label now used on Figures 3 and 4.
    classic_axes(ax, ylab="Bridging Metric")

    # Listed dark -> light, so the key itself shows the ramp in the order the
    # reader is meant to perceive it. lw bumped slightly in the key only: a
    # 1.0pt dotted line at 0.65 alpha is legible across a panel but nearly
    # invisible in an 18pt legend swatch.
    handles = [Line2D([0], [0], color=STYLE[v]["color"],
                      lw=STYLE[v]["lw"] + 0.4,
                      linestyle=STYLE[v]["linestyle"], label=STYLE[v]["label"],
                      alpha=STYLE[v]["alpha"])
               for v in ("never", "sometimes", "always")]
    fs.legend_right(fig, handles, TEXT_BLACK)

    fs.title(fig, f"pairwise differences between sampling schemes, "
                  f"ρ = {PANEL_RHO}", TEXT_BLACK)
    fs.footer(fig,
              f"Points: median and IQR across 10 simulations at "
              f"{PANEL_RATE}% coverage (Main Text Figure 4, ρ = {PANEL_RHO} panel).\n"
              f"Connectors: post-hoc Dunn tests, Benjamini-Hochberg FDR 0.05, "
              f"collapsed over {n_strata} strata (5 ρ values × 9 coverage levels).\n"
              f"Ground truth and all-infections carry no connectors: neither "
              f"enters the across-coverage comparison.",
              TEXT_BLACK)
    # footer_band widened: the subtitle is three lines, and the x labels are
    # now three lines too, so the default band would run them together.
    fs.layout(fig, legend_in=LEGEND_BAND_IN, footer_band=1.12)

    if glyph == "ellipse":
        draw_ovals(fig, ax, points, rungs)

    for ext in ("png", "pdf"):
        path = f"{outstem}.{ext}"
        fig.savefig(path, dpi=300, facecolor="white")
        print(f"  wrote {rel(path)}  sha256={sha256(path)[:16]}")
    plt.close(fig)


def draw_ovals(fig, ax, points, rungs):
    """One tilted ellipse per pair, drawn around the pair's two medians.

    Must run AFTER fs.layout(), because it reads the final data->display
    transform. Everything is computed in inches and attached with
    `fig.dpi_scale_trans`, so the ovals land in the same place whatever dpi the
    figure is later saved at -- a plain display-pixel transform would drift
    between the 300-dpi PNG and the vector PDF.
    """
    import math
    from matplotlib.transforms import Affine2D

    fig.canvas.draw()
    dpi = fig.dpi

    def to_inches(x, y):
        px, py = ax.transData.transform((x, y))
        return px / dpi, py / dpi

    med_by_x = {i: p[3] for i, p in enumerate(points)}

    # Widest first, so the fat long-span ovals go down before the narrow ones
    # that nest inside them and the small ones stay readable on top.
    for pair, verdict, k, n, x1, x2, i in sorted(
            rungs, key=lambda it: it[5] - it[4], reverse=True):
        ax1, ay1 = to_inches(x1, med_by_x[x1])
        ax2, ay2 = to_inches(x2, med_by_x[x2])

        cx, cy = (ax1 + ax2) / 2.0, (ay1 + ay2) / 2.0
        dx, dy = ax2 - ax1, ay2 - ay1
        length = math.hypot(dx, dy)
        angle = math.degrees(math.atan2(dy, dx))

        minor = OVAL_MINOR_BASE_IN + OVAL_MINOR_SCALE * length

        e = Ellipse((0, 0), width=length + 2 * OVAL_END_PAD_IN,
                    height=minor,
                    facecolor="none", edgecolor=STYLE[verdict]["color"],
                    lw=STYLE[verdict]["lw"],
                    linestyle=STYLE[verdict]["linestyle"],
                    alpha=STYLE[verdict]["alpha"],
                    clip_on=False, zorder=CONNECTOR_ZORDER)
        e.set_transform(Affine2D().rotate_deg(angle).translate(cx, cy)
                        + fig.dpi_scale_trans)
        ax.add_patch(e)


# ==========================================================================
# MAIN
# ==========================================================================

def main():
    print(f"\nReading from {rel(INPUT_DIR)}/")
    dunn, kw, plot_rows, gt_rows = load()

    n_strata = len({(r["Rho"], r["Downsample Rate (%)"]) for r in dunn})

    pooled = collapse(dunn)
    panel_only = collapse(dunn, keep=lambda r: r["Rho"] == PANEL_RHO
                          and r["Downsample Rate (%)"] == PANEL_RATE)

    print(f"\n  Pairs after excluding {sorted(EXCLUDE_POPULATIONS)}: {len(pooled)}")
    print(f"\n  {'pair':<62} {'pooled':<16} {'this panel'}")
    print("  " + "-" * 94)
    disagree = []
    for pair in sorted(pooled, key=lambda p: (POP_HIERARCHY.index(p[0]),
                                              POP_HIERARCHY.index(p[1]))):
        v, k, n = pooled[pair]
        pv = panel_only.get(pair)
        pstr = "--" if pv is None else f"{pv[0]} ({pv[1]}/{pv[2]})"
        print(f"  {pair[0] + ' | ' + pair[1]:<62} {v + f' ({k}/{n})':<16} {pstr}")
        if pv and pv[0] != v:
            disagree.append((pair, v, pv[0]))

    if disagree:
        print(f"\n  {len(disagree)} pair(s) differ between the pooled verdict "
              f"and this panel's own stratum:")
        for pair, pooled_v, panel_v in disagree:
            print(f"    {pair[0]} | {pair[1]}: pooled={pooled_v}, "
                  f"panel={panel_v}")
        print("  The figure draws the POOLED verdict, as MK specified. "
              "This belongs in the caption.")

    points = panel_points(plot_rows, gt_rows)
    positions = {key: i for i, (key, _, _, _, _, _) in enumerate(points)}
    rungs = ladder(pooled, positions)
    print(f"\n  Connectors to draw: {len(rungs)}")

    for d in (FIG_DIR, TAB_DIR, INFO_DIR):
        os.makedirs(d, exist_ok=True)
    print(f"\nWriting into {rel(FIG_DIR)}/, {rel(TAB_DIR)}/ and {rel(INFO_DIR)}/")

    draw(points, rungs, "ellipse",
         os.path.join(FIG_DIR, "pairwise_overlay_ovals"), n_strata)
    draw(points, rungs, "bracket",
         os.path.join(FIG_DIR, "pairwise_overlay_brackets"), n_strata)

    # The collapse table, so the figure's line weights are checkable by hand.
    table = os.path.join(TAB_DIR, "pairwise_collapse_table.csv")
    with open(table, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["population_a", "population_b", "verdict_pooled",
                    "n_significant_pooled", "n_strata_pooled",
                    "verdict_this_panel", "n_significant_this_panel",
                    "n_strata_this_panel", "line_style", "line_color"])
        strokes = {"never": "solid", "always": "dotted",
                   "sometimes": "dash-dot"}
        for pair, v, k, n, x1, x2, i in rungs:
            pv = panel_only.get(pair)
            w.writerow([pair[0], pair[1], v, k, n,
                        pv[0] if pv else "", pv[1] if pv else "",
                        pv[2] if pv else "",
                        strokes[v], STYLE[v]["color"]])
    print(f"  wrote {rel(table)}  sha256={sha256(table)[:16]}")

    manifest = {
        "generated": datetime.now().isoformat(timespec="seconds"),
        "script": os.path.basename(__file__),
        "script_sha256": sha256(os.path.abspath(__file__)),
        "figure_style_sha256": sha256(os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "figure_style.py")),
        "inputs": {os.path.basename(p): {"sha256": sha256(p),
                                         "bytes": os.path.getsize(p)}
                   for p in (DUNN_CSV, KW_CSV, PLOT_CSV, GT_CSV)},
        "parameters": {
            "panel_rho": PANEL_RHO,
            "panel_downsample_rate": PANEL_RATE,
            "excluded_populations": sorted(EXCLUDE_POPULATIONS),
            "n_strata_pooled": n_strata,
            "n_pairs_drawn": len(rungs),
            "collapse_rule": {
                "never": {"stroke": "solid", "color": STYLE["never"]["color"]},
                "sometimes": {"stroke": "dash-dot",
                              "color": STYLE["sometimes"]["color"]},
                "always": {"stroke": "dotted",
                           "color": STYLE["always"]["color"]},
            },
            "connector_emphasis_ramp": {
                v: {"stroke_pattern": s,
                    "color": STYLE[v]["color"],
                    "linewidth": STYLE[v]["lw"],
                    "alpha": STYLE[v]["alpha"]}
                for v, s in (("never", "solid"), ("sometimes", "dash-dot"),
                             ("always", "dotted"))
            },
            "significance_column": "Significant (FDR 0.05)",
            "significance_basis": "within-stratum Benjamini-Hochberg, "
                                  "alpha 0.05; the Bonferroni column in the "
                                  "Dunn CSV is computed but unused upstream",
            "annotate_sometimes": ANNOTATE_SOMETIMES,
        },
        "pooled_vs_panel_disagreements": [
            {"pair": list(p), "pooled": pv, "this_panel": qv}
            for p, pv, qv in disagree
        ],
        "provenance_notes": [
            "Panel order and colors copied from "
            "11_19_gt_vs_phylo_complete_pops.R lines 87-109.",
            "Pair canonicalization reuses the hierarchy in "
            "11_19_downsampling_dunn_vis_ordering.R lines 24-25.",
            "The `all` population is excluded per MK 2026-12-17; the published "
            "Supp Figure 2 drops it too, via filter(!grepl('^all', ...)).",
            "Connectors pool across coverage levels; the panel itself is the "
            "100% coverage condition. See pooled_vs_panel_disagreements.",
        ],
        "environment": {
            "python": sys.version.split()[0],
            "matplotlib": matplotlib.__version__,
            "platform": platform.platform(),
            # MK, 2026-12-20: record the font. It is no longer incidental --
            # the stack is overridden at the top of this file precisely so
            # that bold renders, and a rebuild on a machine without Arial
            # would silently lose that again.
            "font_family": fs.font_in_use()[0],
            "font_file": fs.font_in_use()[1],
            "font_stack": list(fs.FONT_STACK),
        },
    }
    mpath = os.path.join(INFO_DIR, "PAIRWISE_OVERLAY_MANIFEST.json")
    with open(mpath, "w") as fh:
        json.dump(manifest, fh, indent=2)
    print(f"  wrote {rel(mpath)}  sha256={sha256(mpath)[:16]}")
    print("\nDone.\n")


if __name__ == "__main__":
    main()
