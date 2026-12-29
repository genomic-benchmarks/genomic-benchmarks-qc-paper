#!/usr/bin/env python3
"""
Shared figure style: palette, type scale, flag boundaries and layout checks.

- Flags use the *status* palette (good / warning / critical), whose lightness
  falls from Pass to Fail, so severity survives a greyscale print: Pass to Fail
  is 3.12:1 in greyscale. Under the Machado CVD model at full severity the
  closest pair is 14.5 dE2000 (protanopic Pass against Warning; 32.9 in normal
  vision). Every flag mark still carries a label (a P/W/F letter, a count or a
  percentage), and the CSV beside each figure holds the same numbers. Never
  ship a flag mark without its label.
- Collections have their own seven slots (`COLLECTION_SLOTS`), clear of the flag
  hues; an eighth collection folds into "Other". Checks use the categorical
  slots (`CHECK_COLORS`).
- Magnitudes (flag rates in the category heatmap) use a single-hue sequential
  ramp, never a rainbow.
"""

import io
import math
import re
import zlib
from pathlib import Path

import matplotlib as mpl
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib import font_manager


FLAG_ORDER = ["Pass", "Warning", "Fail"]

# `FLAG_FILL` of the `genomic-benchmarks-audit` site, value for value: both report
# the same findings to overlapping readers, so the two lists change together.
#
# Lightness falls across the three (OKLab 0.76 / 0.75 / 0.51), so Pass against
# Fail is the pair a greyscale print or a colour-blind reader separates best. The
# tool's own palette, whose middle stop is its lightest, makes it the pair they
# separate least; that palette is for one HTML report read on screen.
FLAG_COLORS = {
    "Pass": "#7bc48d",     # status: good
    "Warning": "#fd8c35",  # status: warning
    "Fail": "#b91c1c",     # status: critical
    # Unknown: the comparison was not made (too few sequences to score it). Grey,
    # off the status hues, so it cannot read as a mild Pass. Where a figure
    # letters its cells, an Unknown one is lettered "U" like every other.
    "Unknown": "#dbdcde",
}

# Categorical slots, in fixed order.
CATEGORICAL_SLOTS = [
    "#2a78d6",  # blue
    "#eb6834",  # orange
    "#1baf7a",  # aqua
    "#eda100",  # yellow
    "#e87ba4",  # magenta
    "#008300",  # green
    "#4a3aa7",  # violet
]

# One colour per collection, by sorted name, so a collection keeps its colour in
# every figure. Not the categorical slots: their orange, aqua and yellow sit
# within a just-noticeable step of Warning and Pass. Under normal vision every
# slot is at least 15 (OKLab x100) from all three flag colours and 16 from every
# other slot. Under simulated protanopia and deuteranopia the five the positional
# figures draw together (slots 0-3 and 6) clear 11; with all seven, GUE_v2 and
# mRNABench fall to 4.4, and no free slot separates them without losing another
# pair. The one light slot is BEACON's, drawn only as one small multiple.
COLLECTION_SLOTS = [
    "#4fb3e8",  # sky blue      BEACON
    "#2a78d6",  # blue          GUE_v2
    "#005f66",  # dark teal     OmniGenBench
    "#e87ba4",  # magenta       genomic-benchmarks
    "#a24fc7",  # purple        mRNABench
    "#2b2a28",  # near-black    miRBench
    "#4a3aa7",  # violet        nucleotide_benchmarks
]

# Two-series slots for DNA/RNA; validated all-pairs, so safe for scatter/box use.
MOLECULE_COLORS = {"DNA": "#2a78d6", "RNA": "#eb6834"}

# Small multiples group by facet, not hue: one accent over a grey repeat of the
# full data set.
ACCENT = "#2a78d6"
CONTEXT_GREY = "#d3d2cc"

SEQUENTIAL_CMAP = "Blues"

INK_PRIMARY = "#0b0b0b"
INK_SECONDARY = "#52514e"
INK_MUTED = "#8a8983"
GRID = "#e4e3de"

# Marker shape per flag, the same in every scatter coloured by flag. Pass and
# Warning are under 3:1 against white, so on a small mark the shape carries the
# flag in greyscale and for a colour-blind reader.
FLAG_MARKERS = {"Pass": "o", "Warning": "s", "Fail": "^", "Unknown": "D"}

# The ten checks in Figure 1's order: six probe checks, three integrity checks,
# the leakage scan. Every figure and table with a fixed check order uses it; a
# panel sorted by a measured value says so. Keys are the tool's names, as in the
# QC tables.
CHECK_ORDER = [
    "Sequence lengths",
    "Per sequence GC content",
    "Per sequence nucleotide content",
    "Per sequence dinucleotide content",
    "Per position nucleotide content",
    "Per position reversed nucleotide content",
    "Sequence Duplications within Labels",
    "Duplicate Sequences between Labels",
    "Unique bases",
    "Split leakage",
]

# What a figure calls each check; the tool's names are too long for a tick label
# and stay in the tables and the Methods.
CHECK_LABELS = {
    "Sequence lengths": "Sequence length",
    "Per sequence GC content": "GC content",
    "Per sequence nucleotide content": "Nucleotide",
    "Per sequence dinucleotide content": "Dinucleotide",
    "Per position nucleotide content": "Per-position (5′)",
    "Per position reversed nucleotide content": "Per-position (3′)",
    "Unique bases": "Shared alphabet",
    "Sequence Duplications within Labels": "Dup. within class",
    "Duplicate Sequences between Labels": "Dup. across classes",
    "Split leakage": "Train-test leakage",
}

# One colour per probe check, from the categorical slots, so the four crossing
# curves of the size-floor figure stay apart under normal vision and simulated
# protanopia and deuteranopia. Sequence length, the size-floor study's negative
# control, is grey. The two per-position checks share a hue; the 3' scan is the
# violet's lighter step.
# The flag palette's hues are left out, so a check never reads as a flag.
CHECK_COLORS = {
    "Sequence lengths": INK_MUTED,
    "Per sequence GC content": CATEGORICAL_SLOTS[3],
    "Per sequence nucleotide content": CATEGORICAL_SLOTS[4],
    "Per sequence dinucleotide content": CATEGORICAL_SLOTS[5],
    "Per position nucleotide content": CATEGORICAL_SLOTS[6],
    "Per position reversed nucleotide content": "#9085e9",
}


# --------------------------------------------------------------------------
# Which ink goes on a fill. A property of the palette, so it lives here: ink
# chosen by flag *name* prints white counts on a pale Pass once the palette moves.
# --------------------------------------------------------------------------


def relative_luminance(color) -> float:
    """WCAG relative luminance of an sRGB color."""
    linear = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
              for c in mcolors.to_rgb(color)]
    return 0.2126 * linear[0] + 0.7152 * linear[1] + 0.0722 * linear[2]


def contrast_ratio(one, other) -> float:
    """WCAG contrast ratio between two colors, from 1:1 to 21:1."""
    high, low = sorted((relative_luminance(one), relative_luminance(other)),
                       reverse=True)
    return (high + 0.05) / (low + 0.05)


def ink_on(fill) -> str:
    """Whichever of white and `INK_PRIMARY` is legible on `fill`.

    Compares the two contrast ratios instead of thresholding luminance, so there
    is no crossover to retune when a fill moves.
    """
    return ("white" if contrast_ratio(fill, "white") >= contrast_ratio(fill, INK_PRIMARY)
            else INK_PRIMARY)


# Figures are drawn at final printed size, so these point sizes are what a reader
# gets; a figure laid out at 16 in and printed at 7 in loses 57% of every label.
#
# The band is the target journal's: "To add lettering, use Helvetica or Arial
# 8-12pt (sans serif fonts)", with minimal variance of type size within an
# illustration. So 8 pt is a floor, 12 pt a ceiling, and the five sizes below sit
# in 8-10. Not the Nature-family 5 pt floor: a panel that reads only at 5 pt is a
# layout problem here.
#
# The journal sets no width or depth, only that a figure fits on one page; the
# caption is typeset from the manuscript and takes none of it. 183 mm is the
# Nature-family double-column width; 247 mm is an A4 page less a 25 mm margin at
# head and foot. Both are house choices, enforced in `save_figure`.
FIGURE_WIDTH = 7.2        # inches (183 mm)
FIGURE_MAX_HEIGHT = 9.72  # inches (247 mm), one page less its margins
FONT_TITLE = 10
FONT_LABEL = 9
FONT_TICK = 8
FONT_ANNOT = 8          # counts inside marks, heatmap cell values
FONT_SMALL = 8          # free-floating notes - the floor, never go below

# The band `save_figure` holds every glyph to, read off the rendered PDF, not off
# the constants above: a figure can print sizes no constant names.
LETTERING_MIN_PT = 8
LETTERING_MAX_PT = 12

# Line and mark weights at final size. 0.5 pt is about the thinnest rule that
# survives print; the 2 px gap between adjacent fills is 0.5 pt here.
LINE_AXIS = 0.5
LINE_GRID = 0.4
LINE_RULE = 0.8         # threshold lines, reference diagonals
LINE_GAP = 0.5          # white separator between stacked segments
MARKER_AREA = 7         # scatter marker area (pt^2); ~2.5 pt across

# The QC tool's flag thresholds, drawn as reference lines.
AUROC_WARNING_THRESHOLD = 0.6
AUROC_FAIL_THRESHOLD = 0.7
# Leakage passes only at exactly zero: any detected match is at least a Warning.
LEAKAGE_WARNING_THRESHOLD = 0.0
LEAKAGE_FAIL_THRESHOLD = 2.0
# gb-qc 1.0.0 fails a probe check above its boundary and the leakage scan at its
# boundary or more; a threshold label states the comparison.
LEAKAGE_FAIL_OP = "≥"

# Leakage spans 0 to 100%. A symlog axis shows four decades of detected leakage
# and a true 0, where a log axis cannot show Pass at all. The axis starts at 0,
# as the AUROC panel starts at chance, so bars grow from the x axis and the
# Warning boundary is the baseline.
LEAKAGE_LINTHRESH = 0.01
LEAKAGE_LINSCALE = 0.45
LEAKAGE_TICKS = (0, 0.01, 0.1, 1, 10, 100)
LEAKAGE_AXIS_MIN = 0.0
LEAKAGE_AXIS_MAX = 400


def threshold_label(flag, value, fmt="{:g}", wrap=False, op=">"):
    """
    One phrasing for every flag boundary: 'Fail (> 0.7)', 'Fail (≥ 2%)'.

    The number comes from the threshold constants, so a label cannot drift from
    the flags. `op` is the tool's comparison (`LEAKAGE_FAIL_OP` for the leakage
    Fail); `wrap` breaks the label over two lines. The default format prints the
    shortest exact value: `0.60` implies a precision the threshold never had.
    """
    separator = "\n" if wrap else " "
    return f"{flag}{separator}({op} {fmt.format(value)})"


def task_category_label(category):
    """
    A task category as a figure prints it: 'RNA processing', 'Epigenomic'.

    Drops the trailing 'Prediction' or 'Classification' and sets sentence case,
    keeping all-capital words such as RNA. Tables and Methods keep the full names.
    """
    for verb in (" Prediction", " Classification"):
        category = category.removesuffix(verb)
    words = category.split(" ")
    return " ".join([words[0]] + [w if w.isupper() else w.lower() for w in words[1:]])


def draw_thresholds(ax, thresholds, label_x=1.0, label=True, ha="right"):
    """
    Dashed reference lines, each labelled just above the line at one end.

    `thresholds` is an iterable of (value, text). Labels sit in axes fractions,
    so they land the same on linear and symlog axes, and right-aligned by default
    to clear the marks (the leakage Warning line is the baseline). A panel whose
    marks reach the right end takes `ha="left"` with a small `label_x`. A vertical
    boundary is named over the panel's top edge instead.
    """
    for value, text in thresholds:
        ax.axhline(value, color=INK_MUTED, linestyle="--", linewidth=LINE_RULE, zorder=1)
        if label:
            _, y_axes = ax.transAxes.inverted().transform(ax.transData.transform((0, value)))
            ax.text(label_x, y_axes + 0.012, text, transform=ax.transAxes,
                    ha=ha, va="bottom", fontsize=FONT_ANNOT, color=INK_SECONDARY)


AUROC_THRESHOLDS = (
    (AUROC_FAIL_THRESHOLD, threshold_label("Fail", AUROC_FAIL_THRESHOLD)),
    (AUROC_WARNING_THRESHOLD, threshold_label("Warning", AUROC_WARNING_THRESHOLD)),
)

LEAKAGE_THRESHOLDS = (
    (LEAKAGE_FAIL_THRESHOLD, threshold_label("Fail", LEAKAGE_FAIL_THRESHOLD, "{:.0f}%",
                                             op=LEAKAGE_FAIL_OP)),
    # Wrapped: on one line, this baseline label reaches the ranked panel's
    # smallest bars.
    (LEAKAGE_WARNING_THRESHOLD,
     threshold_label("Warning", LEAKAGE_WARNING_THRESHOLD, "{:.0f}%", wrap=True)),
)


def set_leakage_axis(ax, label_thresholds=True, label_x=1.0):
    """Apply the shared symlog leakage scale, ticks, and threshold lines."""
    ax.set_yscale("symlog", linthresh=LEAKAGE_LINTHRESH, linscale=LEAKAGE_LINSCALE)
    ax.set_ylim(LEAKAGE_AXIS_MIN, LEAKAGE_AXIS_MAX)
    ax.set_yticks(LEAKAGE_TICKS, labels=[f"{tick:g}" for tick in LEAKAGE_TICKS])
    draw_thresholds(ax, LEAKAGE_THRESHOLDS, label_x=label_x, label=label_thresholds)


def compact_number(value):
    """A number as a tick label: 0.01, 50, 1.2k, 2M. No exponent, no mathtext."""
    if value == 0:
        return "0"
    magnitude = abs(value)
    if magnitude < 1:
        return f"{value:g}"
    for cut, suffix in ((1e6, "M"), (1e3, "k")):
        if magnitude >= cut:
            return f"{value / cut:g}{suffix}"
    return f"{value:g}"


def plain_log_ticks(ax, which="x"):
    """Relabel a log or symlog axis in plain text instead of powers of ten.

    matplotlib writes 10^n in mathtext, which sets a superscript at 0.7x: ticks
    declared at the 8 pt floor print 5.6 pt digits. Minor ticks stay unlabelled.
    """
    for name in ("x", "y") if which == "both" else (which,):
        axis = getattr(ax, f"{name}axis")
        axis.set_major_formatter(mpl.ticker.FuncFormatter(
            lambda value, _position: compact_number(value)))
        axis.set_minor_formatter(mpl.ticker.NullFormatter())


def text_width_inches(text, fontsize, weight="normal", family=None):
    """
    Width of a string as it will be typeset, in inches.

    Measured with the real font renderer: a character-count estimate clips real
    names at final size. `family` measures in another face; DejaVu Sans Mono is
    about a fifth wider than the sans-serif default.
    """
    fig = plt.figure(figsize=(1, 1))
    kwargs = {"family": family} if family else {}
    artist = fig.text(0, 0, text, fontsize=fontsize, fontweight=weight, **kwargs)
    width = artist.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
    plt.close(fig)
    return width


# The face of every figure. The journal asks for Helvetica or Arial; Liberation
# Sans has Arial's metrics and is free to ship, so it is in common/fonts with its
# licence and registered from there: every machine measures the same widths.
# Figure 1's stylesheet reads the same files.
FONT = "Liberation Sans"
FONT_DIR = Path(__file__).resolve().parents[1] / "fonts"


def apply_style():
    """Publication defaults: thin marks, recessive axes, no top/right spines."""
    faces = sorted(FONT_DIR.glob("LiberationSans-*.ttf"))
    if not faces:
        # No fallback: another face has other metrics, and the figure would pass
        # every check in the wrong font.
        raise FileNotFoundError(f"no {FONT} in {FONT_DIR}")
    for face in faces:
        font_manager.fontManager.addfont(str(face))
    mpl.rcParams.update({
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "axes.edgecolor": INK_SECONDARY,
        "axes.linewidth": LINE_AXIS,
        "axes.labelcolor": INK_PRIMARY,
        "axes.labelsize": FONT_LABEL,
        "axes.titlesize": FONT_TITLE,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": INK_SECONDARY,
        "ytick.color": INK_SECONDARY,
        "xtick.labelsize": FONT_TICK,
        "ytick.labelsize": FONT_TICK,
        "xtick.major.width": LINE_AXIS,
        "ytick.major.width": LINE_AXIS,
        "xtick.major.size": 2.0,
        "ytick.major.size": 2.0,
        "text.color": INK_PRIMARY,
        "legend.frameon": False,
        "legend.fontsize": FONT_TICK,
        "grid.color": GRID,
        "grid.linewidth": LINE_GRID,
        "lines.linewidth": 1.0,
        "font.size": FONT_LABEL,
        # NOT "tight": a tight bbox crops or grows the canvas, so the file is no
        # longer the size it was laid out at. Overflow is then clipped, which
        # `overflow` reports.
        "savefig.bbox": None,
        # DejaVu Sans only for a glyph Liberation Sans lacks; the paper uses none.
        "font.family": "sans-serif",
        "font.sans-serif": [FONT, "DejaVu Sans"],
        # TrueType, not matplotlib's default Type 3, which several publishers
        # (Nature, IEEE, ACM) reject and PDF readers search unreliably.
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def collection_colors(collections):
    """Stable collection -> color map; collections past slot 7 fold into 'Other'."""
    ordered = sorted(set(collections))
    colors = {}
    for i, collection in enumerate(ordered):
        colors[collection] = (COLLECTION_SLOTS[i] if i < len(COLLECTION_SLOTS)
                              else INK_MUTED)
    return colors


# How far an artist may reach past the canvas before it counts as clipped, in
# inches: 0.02 in is about 1.4 pt, half a millimetre. Below that is rounding.
OVERFLOW_TOLERANCE_IN = 0.02

# The same for the page-depth cap: a figure laid out at the cap comes back a
# rounding error over it.
HEIGHT_TOLERANCE_IN = 0.02


def _renderer(fig):
    """A renderer to measure against, and a figure laid out against it.

    Not `fig.canvas.draw()` alone: only the Agg canvas has a renderer, and the
    base canvas's `draw` is a no-op, which leaves every legend at the origin (a
    horizontal legend then measures as labels printed on each other).
    """
    if not hasattr(fig.canvas, "get_renderer"):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        FigureCanvasAgg(fig)        # binds itself as fig.canvas
    fig.canvas.draw()
    return fig.canvas.get_renderer()


def overflow(fig):
    """How far the drawn figure reaches outside its own canvas, in mm per side.

    With `savefig.bbox = None` (see `apply_style`), an artist past the edge is
    **silently clipped**, and nothing raises. Two matplotlibs measure the same
    string differently (up to 6.5% between 3.7.2 and 3.11.1 on this layout's
    tightest strings), so a figure can lose a character with no script changed.
    Returns only the sides that overflow; an empty dict means the figure fits.
    """
    box = fig.get_tightbbox(_renderer(fig))
    width, height = fig.get_size_inches()
    past = {"left": -box.x0, "right": box.x1 - width,
            "bottom": -box.y0, "top": box.y1 - height}
    return {side: over * 25.4 for side, over in past.items()
            if over > OVERFLOW_TOLERANCE_IN}


def lettering_sizes(fig):
    """Every point size the figure actually prints, read back out of a PDF.

    Not from the text artists: a mathtext superscript prints at 0.7x, so a log
    axis declared at 8 pt prints 5.6 pt exponents while the artist reports 8.
    Renders to a buffer, so a failing figure leaves no file. Returns the `Tf`
    operands of the content streams, in points.
    """
    buffer = io.BytesIO()
    fig.savefig(buffer, format="pdf")
    data = buffer.getvalue()
    sizes = []
    for match in re.finditer(rb"stream\r?\n", data):
        start = match.end()
        end = data.find(b"endstream", start)
        if end < 0:
            continue
        try:
            content = zlib.decompress(data[start:end])
        except zlib.error:
            continue  # an uncompressed or image stream; it sets no type
        sizes += [float(m.group(1)) for m in
                  re.finditer(rb"/[A-Za-z0-9]+\s+([\d.]+)\s+Tf", content)]
    return sizes


# How much of a `Text` box is padding, not ink: fractions of the type size to
# discount per edge before an overlap counts. The box is the font's full box
# (ascender to descender, plus side bearings), which few strings fill. Measured on
# the paper's figures: every box overlap under 0.7 mm across the baseline was
# clearance, every one over 1 mm was ink over ink.
INK_INSET_ACROSS = 0.13     # across the baseline: the leading and the descender
INK_INSET_ALONG = 0.02      # along the baseline: the side bearings

# A collision shallower than this is not reported: the insets above average over
# glyphs, so the last fraction of a millimetre is within the model's error.
COLLISION_TOLERANCE_MM = 0.1

# At or above this, a legend's fill hides what is under it. The paper's keys are
# drawn at 0.9, so a gridline shows faintly through but 8 pt type does not.
FRAME_OPAQUE_ALPHA = 0.6


def drawn_tick_labels(ax):
    """The axis tick labels of `ax` whose ticks are inside the view.

    matplotlib keeps the artist of a tick it no longer draws, at its last position,
    possibly outside the axes. A measure of what a panel occupies must drop those.
    """
    kept = []
    for axis, labels, limits in ((ax.xaxis, ax.get_xticklabels(), ax.get_xlim()),
                                 (ax.yaxis, ax.get_yticklabels(), ax.get_ylim())):
        low, high = sorted(limits)
        for tick, label in zip(axis.get_major_ticks(), labels):
            where = tick.get_loc()
            if where is None or low <= where <= high:
                kept.append(label)
    return kept


def text_artists(fig):
    """Every `Text` in the figure that prints something, each one once.

    Not `fig.findobj`, because:

    - tick labels come from `drawn_tick_labels`, or a stale label reports a
      collision;
    - a panel has three title artists (`loc="left"`, `"center"`, `"right"`), and
      the panel letters are in the left one, which `ax.title` is not;
    - legend and colorbar text hangs off objects that are not axes children.
    """
    from matplotlib.text import Text

    found, seen = [], set()

    def add(artist):
        if artist is None or id(artist) in seen:
            return
        if not isinstance(artist, Text) or not artist.get_visible():
            return
        if not artist.get_text().strip() or artist.get_alpha() == 0:
            return
        seen.add(id(artist))
        found.append(artist)

    for artist in fig.texts:
        add(artist)
    for legend in fig.legends:
        for artist in legend.get_texts():
            add(artist)
        add(legend.get_title())

    for ax in fig.axes:
        for artist in ax.get_children():
            add(artist)
        add(ax.xaxis.label)
        add(ax.yaxis.label)
        add(ax.xaxis.get_offset_text())
        add(ax.yaxis.get_offset_text())
        for label in drawn_tick_labels(ax):
            add(label)
        legend = ax.get_legend()
        if legend is not None:
            for artist in legend.get_texts():
                add(artist)
            add(legend.get_title())

    return found


def _ink_rect(artist, renderer):
    """The artist's ink as a rectangle that turns with the text: centre, half
    extents along and across the baseline, and the rotation in radians.

    Not the axis-aligned box: `get_window_extent` returns the *envelope* of a
    rotated text, so 45-degree column names report 14 mm of overlap where they
    clear each other by 2 mm. The envelope still gives the centre; the size is
    measured with the rotation taken off.
    """
    rotation = artist.get_rotation()
    envelope = artist.get_window_extent(renderer)
    centre = ((envelope.x0 + envelope.x1) / 2, (envelope.y0 + envelope.y1) / 2)
    if rotation % 90 == 0:
        upright = rotation % 180 == 0
        along = (envelope.width if upright else envelope.height) / 2
        across = (envelope.height if upright else envelope.width) / 2
    else:
        artist.set_rotation(0)
        try:
            flat = artist.get_window_extent(renderer)
            along, across = flat.width / 2, flat.height / 2
        finally:
            artist.set_rotation(rotation)
    size = artist.get_fontsize() * artist.get_figure().dpi / 72.0
    return (centre,
            max(along - size * INK_INSET_ALONG, 0.0),
            max(across - size * INK_INSET_ACROSS, 0.0),
            math.radians(rotation))


def _penetration(one, other):
    """How deep two ink rectangles overlap, in pixels; 0.0 if they are clear.

    Separating-axis test over four projections: any gap means disjoint, else the
    shallowest overlap is how far one must move to be clear.
    """
    depth = float("inf")
    for rect in (one, other):
        (_, _, _, angle) = rect
        for axis_angle in (angle, angle + math.pi / 2):
            axis = (math.cos(axis_angle), math.sin(axis_angle))
            spans = []
            for (centre, along, across, theta) in (one, other):
                middle = centre[0] * axis[0] + centre[1] * axis[1]
                reach = (along * abs(math.cos(theta) * axis[0]
                                     + math.sin(theta) * axis[1])
                         + across * abs(-math.sin(theta) * axis[0]
                                        + math.cos(theta) * axis[1]))
                spans.append((middle - reach, middle + reach))
            overlap = min(spans[0][1], spans[1][1]) - max(spans[0][0], spans[1][0])
            if overlap <= 0:
                return 0.0
            depth = min(depth, overlap)
    return depth


def text_collisions(fig):
    """Every pair of text artists that print over each other, deepest first.

    `overflow` catches text off the canvas, not text on text. A hit is nearly
    always a **guessed** position (a panel letter at a fixed offset, a centred
    title wider than its panel); the fix is to measure what it was guessed from.
    Compares whole artists, so the lines of one wrapped label never collide.
    Returns `(depth_mm, one, other)`.
    """
    renderer = _renderer(fig)
    rects = [(artist, _ink_rect(artist, renderer))
             for artist in text_artists(fig)]
    mm = 25.4 / fig.dpi
    hits = []
    for index, (one, first) in enumerate(rects):
        for other, second in rects[index + 1:]:
            depth = _penetration(first, second) * mm
            if depth > COLLISION_TOLERANCE_MM:
                hits.append((depth, one, other))
    return sorted(hits, key=lambda hit: -hit[0])


def opaque_frames(fig):
    """Every legend frame solid enough to hide what is drawn under it.

    `text_collisions` cannot see these: a frame is a `Rectangle`, so a note
    printed under a key is not a text-over-text pair. Frameless and transparent
    keys are skipped.
    """
    found = []
    for legend in (*fig.legends, *(ax.get_legend() for ax in fig.axes)):
        if legend is None or not legend.get_visible():
            continue
        frame = legend.get_frame()
        if frame is None or not legend.get_frame_on() or not frame.get_visible():
            continue
        # `framealpha` sets the patch's alpha; a key at 0.9 hides type as
        # completely as one at 1.0.
        alpha = frame.get_alpha()
        if alpha is not None and alpha < FRAME_OPAQUE_ALPHA:
            continue
        own = {id(artist) for artist in legend.get_texts()}
        own.add(id(legend.get_title()))
        found.append((legend, frame, own))
    return found


def text_under_frames(fig):
    """Every text artist an opaque legend frame is printed over, deepest first.

    Returns `(depth_mm, artist, legend)`. The frame is taken at its edge, without
    the insets of `_ink_rect`: a filled rectangle has no white inside its box.
    """
    frames = opaque_frames(fig)
    if not frames:
        return []
    renderer = _renderer(fig)
    mm = 25.4 / fig.dpi
    hits = []
    for legend, frame, own in frames:
        box = frame.get_window_extent(renderer)
        rect = (((box.x0 + box.x1) / 2, (box.y0 + box.y1) / 2),
                box.width / 2, box.height / 2, 0.0)
        for artist in text_artists(fig):
            if id(artist) in own:
                continue
            depth = _penetration(rect, _ink_rect(artist, renderer)) * mm
            if depth > COLLISION_TOLERANCE_MM:
                hits.append((depth, artist, legend))
    return sorted(hits, key=lambda hit: -hit[0])


def describe_text(artist):
    """One line naming a text artist, for a collision report."""
    text = " ".join(artist.get_text().split())
    return text if len(text) <= 44 else text[:41] + "..."


def save_figure(fig, output_dir, basename, dpi=300):
    """Save as PNG and PDF, the two formats the pipeline publishes.

    Five checks: no ink clipped, the canvas no deeper than one page, every glyph
    inside the journal's lettering band, no text over text, no opaque key over
    text. All five are reported before any is raised. `AUDIT_STYLE_STRICT=1` makes
    them errors instead of warnings: set it to re-render the paper's figures, not
    while iterating on a layout.

    `dpi` is the PNG's alone (the PDF is vector); two pipelines write their preview
    at 400 and 600.
    """
    import os
    import sys
    width, height = fig.get_size_inches()
    print(f"{basename}: {width:.2f} x {height:.2f} in "
          f"({width * 25.4:.0f} x {height * 25.4:.0f} mm)", file=sys.stderr)

    problems = []

    past = overflow(fig)
    if past:
        detail = ", ".join(f"{side} {over:.2f} mm"
                           for side, over in sorted(past.items()))
        problems.append(f"OVERFLOW {basename}: drawn past the canvas on {detail} - "
                        f"that ink is clipped, not shrunk")
    else:
        print(f"FITS {basename}: inside the canvas on all four sides",
              file=sys.stderr)

    if height > FIGURE_MAX_HEIGHT + HEIGHT_TOLERANCE_IN:
        problems.append(
            f"TOO TALL {basename}: {height * 25.4:.0f} mm against a "
            f"{FIGURE_MAX_HEIGHT * 25.4:.0f} mm cap - every component of a figure "
            f"has to fit on one page")

    sizes = lettering_sizes(fig)
    if sizes:
        smallest, largest = min(sizes), max(sizes)
        print(f"LETTERING {basename}: {smallest:.1f} - {largest:.1f} pt",
              file=sys.stderr)
        if smallest < LETTERING_MIN_PT:
            problems.append(
                f"TYPE TOO SMALL {basename}: {smallest:.1f} pt against an "
                f"{LETTERING_MIN_PT:g} pt floor")
        if largest > LETTERING_MAX_PT:
            problems.append(
                f"TYPE TOO LARGE {basename}: {largest:.1f} pt against a "
                f"{LETTERING_MAX_PT:g} pt ceiling")

    printed_over = text_collisions(fig)
    if printed_over:
        worst = "; ".join(f"{describe_text(one)!r} over {describe_text(other)!r} "
                          f"by {depth:.2f} mm"
                          for depth, one, other in printed_over[:5])
        if len(printed_over) > 5:
            worst += f"; and {len(printed_over) - 5} more pair(s)"
        problems.append(f"TEXT OVER TEXT {basename}: {worst}")
    else:
        print(f"CLEAR {basename}: no text prints over text", file=sys.stderr)

    buried = text_under_frames(fig)
    if buried:
        worst = "; ".join(f"a key covers {describe_text(one)!r} by {depth:.2f} mm"
                          for depth, one, _ in buried[:5])
        if len(buried) > 5:
            worst += f"; and {len(buried) - 5} more"
        problems.append(f"TEXT UNDER A KEY {basename}: {worst}")
    else:
        print(f"UNCOVERED {basename}: no key prints over text", file=sys.stderr)

    for message in problems:
        print(message, file=sys.stderr)
    if problems and os.environ.get("AUDIT_STYLE_STRICT") == "1":
        raise RuntimeError(" / ".join(problems))

    for ext in ("png", "pdf"):
        path = output_dir / f"{basename}.{ext}"
        fig.savefig(path, dpi=dpi)
        print(f"Saved {path}", file=sys.stderr)
    plt.close(fig)


# Gap between the topmost ink of a panel and the panel letter above it, in points.
PANEL_LETTER_GAP = 2


def panel_extent(ax, renderer):
    """Everything the panel has drawn, as one box in display coordinates.

    Not `ax.get_position()`, the plotting rectangle: panel letters collide with
    what lies outside it (a long rotated y label, a centred title wider than the
    panel, a tick label past the corner). The left and right titles are reached
    through private attributes; `ax.title` is only the centre one, and there is
    no public route to the others.
    """
    from matplotlib.transforms import Bbox

    boxes = [ax.get_window_extent(renderer)]
    for axis in (ax.xaxis, ax.yaxis):
        if axis.label.get_text():
            boxes.append(axis.label.get_window_extent(renderer))
    for label in drawn_tick_labels(ax):
        if label.get_text() and label.get_visible():
            boxes.append(label.get_window_extent(renderer))
    for name in ("title", "_left_title", "_right_title"):
        title = getattr(ax, name, None)
        if title is not None and title.get_text():
            boxes.append(title.get_window_extent(renderer))
    # Notes too: a boundary named over the top edge is ink above the axes, and the
    # letter goes above it.
    for text in ax.texts:
        if text.get_text() and text.get_visible():
            boxes.append(text.get_window_extent(renderer))
    return Bbox.union(boxes)


def panel_letters(fig, panels, letters=None, gap=PANEL_LETTER_GAP, level_rows=True):
    """Letter each panel at the top-left corner of everything it has drawn.

    Measured, not offset: panels differ in how far their labels reach, so a fixed
    offset lands some letters inside a rotated y label. Above the panel, not
    beside it, where a two-line rotated y label may leave no room; only an x label
    wider than the panel can push a letter left, and `overflow` reports that.

    `level_rows` raises every letter in a row to the highest of them, since
    letters at different heights in one row read as one out of place. A row is
    the panels whose axes share a top edge.

    Call it last, after every label and title: it measures what is there. Returns
    the letters' artists, in the order they were placed.
    """
    letters = letters or "abcdefghijklmnopqrstuvwxyz"
    renderer = _renderer(fig)
    gap_px = gap * fig.dpi / 72.0

    corners = []
    for ax in panels:
        box = panel_extent(ax, renderer)
        corners.append([box.x0, box.y1])

    if level_rows:
        rows = {}
        for index, ax in enumerate(panels):
            rows.setdefault(round(ax.get_position().y1, 4), []).append(index)
        for members in rows.values():
            highest = max(corners[index][1] for index in members)
            for index in members:
                corners[index][1] = highest

    placed = []
    for (x0, top), letter in zip(corners, letters):
        x, y = fig.transFigure.inverted().transform((x0, top + gap_px))
        placed.append(fig.text(x, y, letter, fontsize=FONT_TITLE, fontweight="bold",
                               color=INK_PRIMARY, ha="left", va="bottom"))
    return placed


# Gap between a panel's title and its axes, in points; shared so `align_titles`
# re-sets a title without changing its pad.
TITLE_PAD = 6


def set_panel_title(ax, text, pad=TITLE_PAD):
    """
    Left-aligned panel letter, remembering its pad for `align_titles`.

    The letter only: the journal asks for panels "denoted by lowercase letters"
    and to "not include titles or captions within your illustrations". What a
    panel shows goes in its legend; a unit, a threshold or which curve is which
    goes on an axis, into a key or into an annotation.
    """
    ax.set_title(text, loc="left", pad=pad)
    ax._audit_title_pad = pad


def align_titles(fig):
    """
    Left-align each panel title to the panel's full extent, labels included.

    Anchored to the axes, a letter floats right of the row labels, by a different
    amount in each panel; anchored to the leftmost ink, the letters line up.

    Run after a first draw, so tick labels have positions. An `axis("off")` panel
    keeps its tick label artists: call `set_xticks([])`/`set_yticks([])` there, or
    the letter anchors to invisible text outside the panel.
    """
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        text = ax.get_title(loc="left")
        if not text:
            continue
        boxes = [ax.get_window_extent(renderer)]
        boxes += [t.get_window_extent(renderer) for t in ax.get_yticklabels()
                  if t.get_text()]
        if ax.yaxis.label.get_text():
            boxes.append(ax.yaxis.label.get_window_extent(renderer))
        left = min(box.x0 for box in boxes)
        x = ax.transAxes.inverted().transform((left, 0))[0]
        # Through set_title, not ax.title: that is the *centre* title, a different
        # Text from the left-aligned one.
        ax.set_title(text, loc="left", x=x,
                     pad=getattr(ax, "_audit_title_pad", TITLE_PAD))
