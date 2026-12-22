"""
The one place figure style is decided — fonts, sizes, geometry, legends.

WHY THIS MODULE EXISTS
----------------------
`summary_figures.py` and `diagnostic_figures.py` each carried their own copy of
`_style`, `_header` and `_legend`. That duplication is exactly how the two
drifted to 170 and 160 dpi without anyone deciding they should differ. Every
shared rule now lives here once; each figure module keeps thin wrappers so its
own call sites do not change.

MK's style decisions, 2026-11-24
---------------------------------
1. **Helvetica.** `FONT_STACK` is tried in order and the first one installed
   wins. On this Mac that is the real system Helvetica. The fallbacks matter on
   the cluster, where Helvetica is usually absent -- a figure built there will
   come out in Arial or DejaVu Sans rather than failing, and `font_in_use()`
   reports which, so the manifest can record it.

2. **Bigger text everywhere.** One `SIZE` table, and `SCALE` multiplies all of
   it at once. Nothing anywhere else sets a fontsize by hand.

3. **Legend outside the panels, stacked vertically** -- ggplot's default place.
   Down the right-hand side, vertically centered, in a band reserved for it, so
   it cannot sit on top of a curve no matter what the data does. With `ncol=2`
   matplotlib fills COLUMN-WISE (first half of the entries down column one, the
   rest down column two), which is the reading order MK asked for.

4. **The subtitle is at the very bottom, with a gap above it**, so a straight
   crop along the bottom edge removes it and leaves the figure intact. It is
   working text -- how many simulations, what the smoothing was -- useful while
   looking through a folder of images, not wanted in a published figure.
   `FOOTER_BAND_IN` is the width of that crop band, in inches.

5. **Sentence case.** The first letter of a title and of a legend label is
   capitalized; nothing else is touched, so "MSMW", "W = 7 days" and
   "casual_casual" keep their own spelling. Applied centrally by `cap()`, so no
   call site has to remember.

6. **Everything needed to READ the figure is in the legend**, not the subtitle,
   because the subtitle is the part that gets cropped off.
"""

from __future__ import annotations

import matplotlib
import matplotlib.font_manager as _fm

# --------------------------------------------------------------------------
# Font
# --------------------------------------------------------------------------

# Tried in order; matplotlib uses the first that is installed. Helvetica is
# MK's choice; Arial is metrically compatible and present on most machines;
# DejaVu Sans ships with matplotlib and is the guaranteed last resort.
FONT_STACK = ["Helvetica", "Helvetica Neue", "Arial", "Liberation Sans",
              "Nimbus Sans", "DejaVu Sans"]


def font_in_use():
    """Which font of the stack this machine will actually draw with.

    Returns (name, path). Worth putting in a manifest: a figure built on the
    cluster and one built here can differ in nothing but this.
    """
    for name in FONT_STACK:
        try:
            p = _fm.findfont(_fm.FontProperties(family=[name]),
                             fallback_to_default=False)
            return name, p
        except Exception:
            continue
    p = _fm.findfont(_fm.FontProperties(family=["sans-serif"]))
    return "sans-serif (fallback)", p


# --------------------------------------------------------------------------
# Type sizes
# --------------------------------------------------------------------------

# One knob for all of it. 1.0 is the size MK settled on 2026-11-24; raise it if
# a figure is going into a talk, lower it if a label starts colliding.
SCALE = 1.0

_BASE = {
    "fig_title":   19.0,    # the figure's name, top left
    "subtitle":    11.0,    # the croppable line along the bottom
    "panel_title": 14.0,    # "A   Overall incidence"
    "axis_label":  13.0,
    "tick":        11.5,
    "legend":      12.5,
    "annot":       10.5,    # numbers written onto the plot itself
}


def size(key):
    return _BASE[key] * SCALE


# --------------------------------------------------------------------------
# Geometry, in INCHES
# --------------------------------------------------------------------------
#
# Inches, not figure fractions, because the figures range from 5.0 to 8.6
# inches tall. A fraction that leaves the right gap on one leaves the wrong gap
# on the other; an inch is an inch on both.

TITLE_BAND_IN  = 0.62   # reserved at the top for the title
FOOTER_BAND_IN = 0.92   # reserved at the bottom: the crop band + the subtitle
LEGEND_BAND_IN = 2.85   # reserved at the right for the legend
LEFT_MARGIN_IN = 0.14   # text left margin, matching across title and subtitle

TITLE_DROP_IN  = 0.16   # title baseline, down from the top edge
SUBTITLE_UP_IN = 0.10   # subtitle baseline, up from the bottom edge


# --------------------------------------------------------------------------
# Behavior colors — one mapping, so a color means one thing
# --------------------------------------------------------------------------
#
# MK, 2026-11-24, settling a conflict raised the same day: THE DIAGNOSTICS'
# ORDER WINS, and S1, M1 and M2 were changed to match it.
#
# There had been two mappings. S1's came from `draw_s1` calling
# `sorted({...})` over the behavior names, which returns MSM, MSMW, MSW, WSM
# -- incidental, not chosen. `diagnostic_figures.BEHAVIOR_ORDER` is
# ["WSM", "MSW", "MSM", "MSMW"], which is a deliberate ordering. Blue
# therefore meant MSM in S1 and WSM in every per-simulation diagnostic.
#
# The deliberate one was kept. S1's colors CHANGED as a result, so any S1
# generated before 2026-11-24 has MSM in blue and the current one does not.
#
# Everything that colors by behavior reads this: summary_figures.draw_s1,
# matching_figures (M1, M2) and diagnostic_figures, which now imports the
# order from here rather than keeping its own copy.
BEHAVIOR_ORDER = ["WSM", "MSW", "MSM", "MSMW"]

# --------------------------------------------------------------------------
# The time axis
# --------------------------------------------------------------------------
#
# MK, 2026-11-24: every time-series figure starts at day 0, not at day 2,000,
# so the x-axis means the same thing on every figure and two of them can be
# put side by side without rescaling one in your head.
#
# Nothing is drawn before day 2,000 and that gap is REAL: no partnership is
# recorded before then (`10_16_core_sim.py` line 606 guards edge recording
# with `t >= partnership_burnin_days`). Partnerships do form during that
# burn-in, they are simply not written out. The empty strip is therefore the
# honest picture of what the data contains, and it is better seen than hidden
# by starting the axis at 2,000.
TIME_AXIS_START = 0
TIME_AXIS_END = 15649


def behavior_colors(palette):
    """{behavior: color} for a given CAT palette. The one mapping."""
    return {b: palette[i % len(palette)]
            for i, b in enumerate(BEHAVIOR_ORDER)}


def apply_rcparams():
    """Set the font and the default sizes. Call once, before any figure."""
    matplotlib.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": FONT_STACK,
        "font.size": size("axis_label"),
        "axes.titlesize": size("panel_title"),
        "axes.labelsize": size("axis_label"),
        "xtick.labelsize": size("tick"),
        "ytick.labelsize": size("tick"),
        "legend.fontsize": size("legend"),
        "figure.titlesize": size("fig_title"),
        # Keep text as text in the PDF rather than outlines, so it stays
        # searchable and editable in Illustrator.
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": False,
    })


# --------------------------------------------------------------------------
# Sentence case
# --------------------------------------------------------------------------

def cap(s):
    """Capitalize the first letter and change nothing else.

    `str.capitalize()` would lowercase the rest, turning "MSMW" into "Msmw" and
    "W = 7 days" into "W = 7 days" only by luck. This touches one character.
    """
    if not s:
        return s
    for i, ch in enumerate(s):
        if ch.isalpha():
            return s[:i] + ch.upper() + s[i + 1:]
        if not ch.isspace() and ch not in "([{\"'":
            return s                      # starts with a digit or symbol
    return s


# --------------------------------------------------------------------------
# The shared furniture
# --------------------------------------------------------------------------

def style_axes(ax, ink, muted, grid, title=None, xlab=None, ylab=None,
               floor_zero=False):
    """One backdrop: white, faint grid, no top/right spines, sentence case.

    `floor_zero` only ever WIDENS the axis, so it cannot hide a point. Called
    after plotting, so the top limit is already correct.
    """
    ax.set_facecolor("white")
    ax.grid(True, color=grid, lw=.6, alpha=.9)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(grid)
    if title:
        ax.set_title(cap(title), fontsize=size("panel_title"),
                     fontweight="bold", color=ink, loc="left", pad=8)
    if xlab is not None:
        ax.set_xlabel(cap(xlab), fontsize=size("axis_label"), color=muted)
    if ylab is not None:
        ax.set_ylabel(cap(ylab), fontsize=size("axis_label"), color=muted)
    ax.tick_params(labelsize=size("tick"), colors=muted, length=3.5)
    if floor_zero:
        ax.set_ylim(bottom=0)


def title(fig, text, ink):
    """The figure title, top left. Nothing else goes up there any more."""
    w, h = fig.get_size_inches()
    fig.text(LEFT_MARGIN_IN / w, 1 - TITLE_DROP_IN / h, cap(text),
             fontsize=size("fig_title"), fontweight="bold", color=ink,
             ha="left", va="top")


def footer(fig, text, muted):
    """The subtitle, along the very bottom, inside the crop band.

    Everything here is working context -- how many simulations, what window,
    what the bins were. Nothing needed to parse the picture belongs here; that
    goes in the legend, which survives the crop.
    """
    if not text:
        return
    w, h = fig.get_size_inches()
    fig.text(LEFT_MARGIN_IN / w, SUBTITLE_UP_IN / h, text,
             fontsize=size("subtitle"), color=muted, ha="left", va="bottom",
             linespacing=1.45)


def legend_right(fig, handles, ink, ncol=1, labels=None):
    """One legend per figure, down the right-hand side, vertically centered.

    Outside the panels by construction, so no amount of data can collide with
    it. With ncol=2 matplotlib fills column-wise: the first half of the entries
    runs down column one, the rest down column two.
    """
    if not handles:
        return None
    w, _ = fig.get_size_inches()
    labs = labels if labels is not None else [h.get_label() for h in handles]
    labs = [cap(l) for l in labs]
    x = 1 - (LEGEND_BAND_IN - 0.18) / w
    leg = fig.legend(handles, labs, loc="center left", bbox_to_anchor=(x, .5),
                     ncol=ncol, frameon=False, fontsize=size("legend"),
                     handlelength=1.8, handletextpad=.7, labelspacing=.85,
                     columnspacing=1.4, borderaxespad=0, labelcolor=ink)
    _warn_if_clipped(fig, leg, labs)
    return leg


def _warn_if_clipped(fig, leg, labs):
    """Shout if a legend label runs off the right-hand edge of the figure.

    Caught S4 on 2026-11-24, where "Casual (panel A), median" was being cut to
    "...media" and the figure still rendered and saved without complaint. A
    clipped label is a silent fault -- the image looks finished -- so it gets
    a warning on stderr rather than being left to be noticed by eye.
    """
    import sys
    try:
        fig.canvas.draw()
        bb = leg.get_window_extent()
        over_in = (bb.x1 - fig.bbox.x1) / fig.dpi
    except Exception:
        return
    if over_in > -0.02:
        print(f"  WARNING: legend overruns the figure edge by "
              f"{over_in:+.2f} in — shorten a label or raise "
              f"figure_style.LEGEND_BAND_IN (currently {LEGEND_BAND_IN}).\n"
              f"           labels: {labs}", file=sys.stderr)


def layout(fig, legend=True, legend_in=None, footer_band=None, top_band=None):
    """Reserve the title, legend and crop bands, then lay the panels out inside.

    Call LAST, after everything is drawn. `legend_in` overrides the right-hand
    band for a figure with unusually short or long labels.
    """
    w, h = fig.get_size_inches()
    right_in = (legend_in if legend_in is not None
                else (LEGEND_BAND_IN if legend else 0.25))
    top_in = TITLE_BAND_IN if top_band is None else top_band
    bot_in = FOOTER_BAND_IN if footer_band is None else footer_band
    fig.tight_layout(rect=[LEFT_MARGIN_IN / w,
                           bot_in / h,
                           1 - right_in / w,
                           1 - top_in / h])
