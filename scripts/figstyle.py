#!/usr/bin/env python3
"""
figstyle.py -- the shared figure rules for this project.

Both figure scripts import this module, so the rules below are applied once
rather than remembered eleven times:

  1. every figure states its data, its stage and its n, in an overall title
  2. every non-linear axis says so, on the axis label itself
  3. a panel title states the finding, not the question
  4. every axis label is readable cold; jargon goes in brackets afterwards
  5. nothing overlaps anything   (enforced by check(), below)
  6. everything visually distinct appears in a legend
  7. the points under discussion are labelled
  8. panels are lettered, the same way in every figure
  9. numbers are formatted the same way everywhere

Nothing here is specific to one figure. Put figure-specific drawing in the
figure scripts; put anything that should be true of ALL of them here.

Target: 7.2 inches wide (a page / a repository read on screen), smallest
type 8 pt. Change WIDTH_FULL and MIN_PT together if the target changes --
check() reads both, so the whole set follows.

Needs only numpy and matplotlib. No project paths, no data: importable
anywhere, including from a clone of the repository.
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.text import Text

# ------------------------------------------------------------------ sizing
WIDTH_FULL = 7.2      # inches: full page / full repository width
WIDTH_HALF = 3.5      # inches: one journal column
MIN_PT     = 8.0      # smallest type anywhere, at WIDTH_FULL

# ----------------------------------------------------------------- palette
# The two screens keep one colour each, everywhere, in every figure.
SCREEN = {"GWAS": "#b02a4a", "RQC": "#1b5e9c"}

# Controls. Deliberately NOT red/green: about 8% of men cannot separate
# those two, and the rest of this figure set is already red/blue.
POS_CTRL = "#1b5e9c"   # blue   - target vs its own gene
NEG_CTRL = "#d4762a"   # orange - fake target vs random gene

# Discovery
SIG      = "#6a3d9a"   # significant at BH 0.1
NOT_SIG  = "#b9cfe3"   # not significant
NULL_LIN = "#b02a4a"   # the "if nothing were real" line
BAND     = "#d9d9d9"   # confidence band

# Text
INK      = "#1a1a1a"
GREY     = "#5f5f5f"   # in-figure notes
FAINT    = "#9a9a9a"   # guide lines, reference lines


def apply_style(base: float = 10.0) -> None:
    """Set the size ladder and the frame. Call once, before any plotting.

    Three sizes only (rule 5 of the house rules): titles and axis labels at
    `base`, legends and notes one step down, tick labels one step further.
    """
    plt.rcParams.update({
        "font.size":        base,
        "axes.titlesize":   base,
        "axes.labelsize":   base - 1,
        "legend.fontsize":  base - 1.5,
        "xtick.labelsize":  base - 1.5,
        "ytick.labelsize":  base - 1.5,
        "figure.titlesize": base,
        "axes.spines.top":   False,
        "axes.spines.right": False,
        "axes.titlelocation": "left",
        "legend.frameon":   False,
        "xtick.direction":  "out",
        "ytick.direction":  "out",
        "savefig.dpi":      400,
        "savefig.bbox":     "tight",
        "savefig.pad_inches": 0.05,
        "text.color":       INK,
        "axes.labelcolor":  INK,
        "axes.edgecolor":   "#444444",
    })


# ------------------------------------------------------------------ labels
def stage_title(fig, screen: str | None, what: str, stage: str,
                n: str | None = None, y: float | None = None) -> None:
    """The overall title: which data, what is plotted, at which stage.

    Every figure in this project gets one. It is the line that answers
    "what am I looking at, and where in the analysis does it come from?"
    before the reader has to work it out from the axes.

        stage_title(fig, "GWAS", "significance of every target-gene pair",
                    "after pairwise QC", "821,188 pairs")
        -> "GWAS: significance of every target-gene pair,
            after pairwise QC (821,188 pairs)"
    """
    head = f"{screen}: " if screen else ""
    tail = f" ({n})" if n else ""
    text = f"{head}{what}, {stage}{tail}"
    text = text[0].upper() + text[1:]
    # Wrap to the figure's own width. An unwrapped title wider than the
    # figure makes the tight bounding box grow to fit it, which shrinks
    # every other element below the minimum type size -- a defect that
    # shows up nowhere near the title that caused it. The width is measured,
    # not estimated from a character count: an estimate that is a few
    # characters too generous brings the defect straight back.
    size = plt.rcParams["figure.titlesize"]
    r = fig.canvas.get_renderer()
    probe = fig.text(0, 0, "", fontsize=size)
    room = 0.96 * fig.get_window_extent(r).width

    def fits(s):
        probe.set_text(s)
        return probe.get_window_extent(r).width <= room

    lines = [""]
    for word in text.split():
        trial = f"{lines[-1]} {word}".strip()
        if lines[-1] and not fits(trial):
            lines.append(word)
        else:
            lines[-1] = trial
    probe.remove()
    text = "\n".join(lines)
    kw = {"y": y} if y is not None else {}
    fig.suptitle(text, ha="left", x=0.012, **kw)


def log_label(label: str, short: bool = False) -> str:
    """Append the non-linearity warning to an axis label.

    A reader who does not notice a log axis reads the figure wrongly and has
    no way to know it. A reader who notices unflagged uneven tick spacing
    assumes a plotting error. Either way the note is not optional.

    `short` gives the one-line form, for a y axis, where the label is rotated
    and a second line eats the panel's width.
    """
    if short:
        return f"{label} (log scale)"
    return f"{label}\n(log scale - uneven spacing is intended)"


def cut_label(label: str, lo=None, hi=None) -> str:
    """Append a truncated-axis warning to an axis label."""
    if lo is not None and hi is not None:
        rng = f"{lo} to {hi}"
    elif lo is not None:
        rng = f"starts at {lo}, not 0"
    else:
        rng = "truncated"
    return f"{label}\n(axis {rng})"


def panel(ax, letter: str, title: str, pad: float = 6.0) -> None:
    """Panel letter and title, identically placed in every figure."""
    ax.set_title(f"{letter}  {title}", loc="left", pad=pad)


def note(ax, text: str, xy, size: float = None, color: str = GREY, **kw):
    """A small grey note inside the axes, in axes coordinates (0-1).

    Use for interpretation ("flat = no longer depends on the cutoff"), never
    for anything a reader needs in order to identify a mark -- that goes in
    the legend.
    """
    kw.setdefault("xycoords", "axes fraction")
    kw.setdefault("va", "top")
    return ax.annotate(text, xy, fontsize=size or plt.rcParams["legend.fontsize"],
                       color=color, **kw)


def pct(v: float, dp: int = 2) -> str:
    """One format for percentages, everywhere. 0 stays '0%', not '0'."""
    return f"{v:.{dp}f}%" if v else "0%"


def sci_p(p: float) -> str:
    """p-values: never '0.0000'.

    A p of 9e-08 printed as '0.0000' reads as a bug and throws away the
    result. Small values go to one significant figure in scientific form.
    """
    if p is None or (isinstance(p, float) and np.isnan(p)):
        return "n/a"
    if p >= 1e-4:
        return f"{p:.4f}"
    e = int(np.floor(np.log10(p)))
    return f"{p / 10 ** e:.0f}e{e}"


# ------------------------------------------------- bar value labels (rule 5)
def bar_labels(ax, ys, values, fmt="{:+.2f}", pad: float = 4.0,
               inside_frac: float = 0.14, color=None, inside_color="white"):
    """Value labels on a horizontal bar chart that never hit the tick labels.

    The defect this exists to prevent: a long negative bar's label, placed
    outside the bar end, lands on top of the y tick label on the left --
    'ARAP1-MLX <-3.23'. So:

      long negative bar  -> label INSIDE the bar, at its end, in white
      long positive bar  -> label outside the end, to the right
      very short bar     -> label right of the bar AND of zero, whatever its
                            sign (at a negative bar's own end it would be
                            printed across the bar and the zero line),
                            because there is no room inside, and because a
                            bar near zero is nearly invisible and its number
                            IS the result (EDF1-ZZEF1 at -0.06)

    `inside_frac` is the bar length, as a fraction of the axis span, below
    which a bar counts as short.
    """
    x0, x1 = ax.get_xlim()
    span = abs(x1 - x0)
    out = []
    for y, v in zip(ys, values):
        short = abs(v) < inside_frac * span
        if v < 0 and not short:
            ha, dx, col = "left", pad, inside_color
        else:
            ha, dx, col = "left", pad, (color or GREY)
        out.append(ax.annotate(fmt.format(v), (max(v, 0) if short else v, y), textcoords="offset points",
                               xytext=(dx, 0), ha=ha, va="center",
                               fontsize=plt.rcParams["legend.fontsize"], color=col))
    return out


def visible_stub(values, span: float, frac: float = 0.004):
    """Give a near-zero bar a visible length so the reader sees it is there.

    Returns the values to draw. The true value still goes in the label, so
    nothing is misreported -- this only stops a -0.06 bar from vanishing.
    """
    floor = frac * span
    return [np.sign(v) * max(abs(v), floor) if v else 0.0 for v in values]


# -------------------------------------------------------------- the checker
def check(fig, path, width_in: float = WIDTH_FULL, min_pt: float = MIN_PT,
          verbose: bool = True):
    """Save the figure, then look for the defects a bounding box can find.

    Reports, for the figure as it will be shown at `width_in` inches:
      overlaps      pairs of text that collide
      outside       text that falls off the canvas
      small         text below `min_pt`
      on_data       a legend sitting on plotted marks
      text_on_data  a note, title or label with data drawn through it

    This is deliberately self-contained: anyone who clones the repository can
    run it without installing anything beyond matplotlib. It is not a
    substitute for looking at the picture -- it cannot see a confusing colour
    or a label pointing at the wrong dot -- but it catches everything that
    cost us a round trip last time.
    """
    fig.savefig(path)
    # Saving lays the figure out at savefig.dpi and leaves label positions in
    # those pixels. Redraw at the figure's own dpi, or everything below compares
    # positions from two different scales: false collisions, and missed ones.
    fig.canvas.draw()
    r = fig.canvas.get_renderer()

    saved_w = fig.get_size_inches()[0]
    if plt.rcParams.get("savefig.bbox") == "tight":
        try:
            saved_w = (fig.get_tightbbox(r).width
                       + 2 * plt.rcParams["savefig.pad_inches"])
        except Exception:
            pass
    scale = width_in / saved_w if saved_w else 1.0

    # Matplotlib keeps tick-label artists for ticks that fall outside the
    # current view. They are never drawn, but they still report a position,
    # and they produced phantom collisions ("120" against the title) until
    # they were excluded here.
    ghosts = set()
    for ax in fig.axes:
        for axis, lim in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())):
            lo, hi = sorted(lim)
            for tick, loc in zip(axis.get_ticklabels(), axis.get_ticklocs()):
                if loc < lo or loc > hi:
                    ghosts.add(id(tick))

    items = []
    for t in fig.findobj(Text):
        if not t.get_visible() or not t.get_text().strip() or id(t) in ghosts:
            continue
        try:
            # Text's own extent: an Annotation's would include its leader line,
            # which is supposed to touch the data.
            bb = Text.get_window_extent(t, renderer=r)
        except Exception:
            continue
        if bb.width <= 0 or bb.height <= 0:
            continue
        items.append((t, bb))

    overlaps = []
    for i in range(len(items)):
        ti, bi = items[i]
        for j in range(i + 1, len(items)):
            tj, bj = items[j]
            if ti.axes is not None and ti.axes is tj.axes and \
               ti.get_text() == tj.get_text():
                continue
            if bi.overlaps(bj):
                ov = (min(bi.x1, bj.x1) - max(bi.x0, bj.x0)) * \
                     (min(bi.y1, bj.y1) - max(bi.y0, bj.y0))
                if ov > 2.0:                       # ignore a pixel of touching
                    overlaps.append((ti.get_text()[:34], tj.get_text()[:34]))

    # Text outside the canvas is only ever cut off when the bounding box is
    # fixed. Under savefig.bbox="tight" the canvas grows to include it, so
    # the test would be all false positives -- it widens the file instead,
    # which the saved width above already reports.
    if plt.rcParams.get("savefig.bbox") == "tight":
        outside = []
    else:
        fb = fig.get_window_extent(renderer=r)
        outside = [t.get_text()[:34] for t, bb in items
                   if bb.x0 < fb.x0 - 1 or bb.x1 > fb.x1 + 1
                   or bb.y0 < fb.y0 - 1 or bb.y1 > fb.y1 + 1]

    small = [(t.get_text()[:34], round(t.get_fontsize() * scale, 1))
             for t, _ in items if t.get_fontsize() * scale < min_pt - 0.05]

    # Text sitting on a plotted line. The geometric checks above compare text
    # against other text, which is how "if nothing were real, points would sit
    # on this line" survived with the line struck through it. A note or an
    # axis label with data drawn across it is unreadable, so test every text
    # against every line and the points of every collection. Lines are sampled
    # along their segments, not only at their vertices: a reference line has two
    # vertices, both at the panel's edge, and can cross any text in between. The
    # visible spines count as lines too.
    def along(px):
        """Points every ~2 pixels along a polyline given in pixels."""
        out = [px[:1]]
        for p, q in zip(px[:-1], px[1:]):
            if np.isfinite(p).all() and np.isfinite(q).all():
                m = int(min(np.hypot(*(q - p)) // 2 + 2, 5000))
                out.append(p + (q - p) * np.linspace(0, 1, m)[1:, None])
        return np.concatenate(out)

    text_on_data = []
    for ax in fig.axes:
        drawn = []
        for ln in ax.get_lines():
            if not ln.get_visible() or len(ln.get_xydata()) == 0:
                continue
            px = ln.get_transform().transform(np.asarray(ln.get_xydata(), float))
            has_line = ln.get_linestyle() not in ("None", "none", " ", "")
            drawn.append(along(px) if has_line else px)
        for cl in ax.collections:
            xy = np.asarray(cl.get_offsets(), float)
            if cl.get_visible() and len(xy):
                drawn.append(cl.get_offset_transform().transform(xy))
        if ax.axison:
            bx = ax.get_window_extent(r)
            for side, ends in (("left", [(bx.x0, bx.y0), (bx.x0, bx.y1)]),
                               ("right", [(bx.x1, bx.y0), (bx.x1, bx.y1)]),
                               ("bottom", [(bx.x0, bx.y0), (bx.x1, bx.y0)]),
                               ("top", [(bx.x0, bx.y1), (bx.x1, bx.y1)])):
                if ax.spines[side].get_visible():
                    drawn.append(along(np.array(ends, float)))
        if not drawn:
            continue
        for t, bb in items:
            if t.axes is not ax:
                continue
            if t in list(ax.get_xticklabels()) + list(ax.get_yticklabels()):
                continue        # tick labels live outside the data area
            pad = 1.0
            for pts in drawn:
                inside = ((pts[:, 0] >= bb.x0 - pad) & (pts[:, 0] <= bb.x1 + pad) &
                          (pts[:, 1] >= bb.y0 - pad) & (pts[:, 1] <= bb.y1 + pad))
                if inside.any():
                    text_on_data.append(t.get_text()[:34].replace("\n", " / "))
                    break

    on_data = []
    for ax in fig.axes:
        lg = ax.get_legend()
        if lg is None:
            continue
        try:
            lb = lg.get_window_extent(renderer=r)
        except Exception:
            continue
        # A line's bounding box spans everything it passes through, so any
        # legend inside the axes "overlaps" it. Test the drawn points.
        hit = False
        for ln in ax.get_lines():
            try:
                pts = ax.transData.transform(ln.get_xydata())
            except Exception:
                continue
            if len(pts) and any(lb.x0 <= x <= lb.x1 and lb.y0 <= y_ <= lb.y1
                                for x, y_ in pts):
                hit = True; break
        if not hit:
            for cl in ax.collections:
                try:
                    pts = ax.transData.transform(cl.get_offsets())
                except Exception:
                    continue
                if len(pts) and any(lb.x0 <= x <= lb.x1 and lb.y0 <= y_ <= lb.y1
                                    for x, y_ in pts):
                    hit = True; break
        if hit:
            on_data.append("legend sits on plotted points")

    res = {"width_in": round(saved_w, 2), "overlaps": overlaps,
           "outside": outside, "small": small, "on_data": on_data,
           "text_on_data": sorted(set(text_on_data))}

    if verbose:
        name = str(path).split("/")[-1]
        print(f"  [check] {name}  saved width {saved_w:.2f} in", end="")
        bad = {k: v for k, v in res.items() if k != "width_in" and v}
        if not bad:
            print("  -- nothing found")
        else:
            print()
            for k, v in bad.items():
                for entry in v[:6]:
                    print(f"          {k}: {entry}")
                if len(v) > 6:
                    print(f"          {k}: ... and {len(v) - 6} more")
    return res
