#!/usr/bin/env python3
"""
Plot the audit overview figure from the dataset-level summary.

Laid out at final printed size (see audit_style). Panels, in reading order:

  row 1  a  worst flag each dataset received over every check, by collection
         b  per-check Pass/Warning/Fail rates across all audited datasets
  row 2  c  strongest single-feature probe AUROC, one dot per dataset on a's rows
         d  worst-case train-test leakage, the same way
  row 3  e  the strongest probe on train, read again on test
         f  flag rate per check within each category of prediction task

A Fail on an integrity check or the leakage scan (Figure 1b's second row) is
hatched in a and b. Every Fail in d is one too, which a dot is too small to show,
so the legend says it. The flag key has its own row between rows 1 and 2; c and d
give each flag a shape as well as a colour; e draws every dataset in one ink.
Panel f bands its columns by check family (CHECK_FAMILIES).

Usage:
    plot_audit_overview.py <audit_dir> <output_dir>

Arguments:
    audit_dir:  directory holding dataset_level_summary.csv and summary_by_check.csv
                (written by build_audit_summary.py)
    output_dir: directory to save the figure into
"""

import sys
import math
import argparse
from pathlib import Path

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import patheffects
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.transforms import blended_transform_factory, offset_copy

from audit_style import (
    apply_style, save_figure, threshold_label, task_category_label,
    ink_on, FLAG_ORDER, FLAG_COLORS, FLAG_MARKERS, SEQUENTIAL_CMAP,
    INK_PRIMARY, INK_SECONDARY, INK_MUTED,
    CHECK_ORDER, CHECK_LABELS,
    AUROC_WARNING_THRESHOLD, AUROC_FAIL_THRESHOLD,
    LEAKAGE_WARNING_THRESHOLD, LEAKAGE_FAIL_THRESHOLD, LEAKAGE_FAIL_OP,
    LEAKAGE_LINTHRESH, LEAKAGE_LINSCALE, LEAKAGE_TICKS,
    FIGURE_WIDTH, FIGURE_MAX_HEIGHT, FONT_ANNOT, FONT_LABEL, FONT_SMALL, FONT_TICK,
    text_width_inches, LINE_GAP, LINE_RULE, MARKER_AREA,
    set_panel_title, align_titles, TITLE_PAD,
)

# File stems come from the registry, common/bin/manuscript_items.py (bin/ symlink).
import manuscript_items as M  # noqa: E402


# Column order of panel f and of the flag table, which imports it: audit_style's
# check order, as Figure 1 introduces the checks. Panel b sorts by flag rate instead.
CATEGORY_CHECK_ORDER = CHECK_ORDER

# The paper's three check families (Section 2.1); gb-qc itself does not group its
# checks. Say "integrity checks", not "structural checks".
CHECK_FAMILIES = (
    ("Probe checks", (
        "Sequence lengths",
        "Per sequence GC content",
        "Per sequence nucleotide content",
        "Per sequence dinucleotide content",
        "Per position nucleotide content",
        "Per position reversed nucleotide content",
    )),
    ("Integrity checks", (
        "Sequence Duplications within Labels",
        "Duplicate Sequences between Labels",
        "Unique bases",
    )),
    ("Leakage scan", (
        "Split leakage",
    )),
)

# A band spans contiguous columns, so the families must tile the column order, or a
# band silently labels the wrong columns. Checked on import (build_flag_table.py too).
_BANDED = [check for _, family in CHECK_FAMILIES for check in family]
if _BANDED != CATEGORY_CHECK_ORDER:
    raise RuntimeError(
        "CHECK_FAMILIES must tile CATEGORY_CHECK_ORDER in order; "
        f"they differ at {[c for c in _BANDED if c not in CATEGORY_CHECK_ORDER] or 'ordering'}")

# The integrity checks and the leakage scan (Figure 1b's second row); a Fail on any
# is hatched in a and b. They include within-class duplication, which
# build_audit_summary.py's defect count leaves out, so panel a can hatch a dataset
# that count does not (none in the published run).
DEFECT_CHECKS = ("Sequence Duplications within Labels", "Duplicate Sequences between Labels",
                 "Unique bases", "Split leakage")
DEFECT_LABEL = "Integrity or leakage Fail"
# White strokes over the Fail fill, so the segment still reads as a Fail first.
DEFECT_HATCH = dict(hatch="////", hatchcolor="white", hatch_linewidth=0.5)

# Label build_audit_summary.py pools sparse task categories under.
OTHER_CATEGORY = "Other"

# Points between a strip panel and its letter: more than TITLE_PAD, so the letter
# sits level with the two-line boundary names over the top edge.
TITLE_PAD_STRIPS = 13
# Points between a strip panel's top edge and the boundary names over it.
BOUNDARY_NAME_GAP = 2
# How far a strip row's dots may spread from its centre, in rows; under half, so
# neighbouring rows never touch.
STRIP_HALF_HEIGHT = 0.42
# Leakage runs a little past 0 and 100% so end dots are drawn whole; the AUROC
# range is panel e's.
LEAKAGE_STRIP_LIMITS = (-0.004, 160)
AUROC_LIMITS = (0.5, 0.95)

# Panel f's check names are wider than its columns, so they lean 45 degrees down
# to the left: each ends on its column, the longest under the panel, not off the page.
CATEGORY_LABEL_ROTATION = 45
# White between the end of a tick label and the thing beyond it, which a text
# measurement does not include.
TICK_MARGIN = 0.08

# One word each: the leakage family is one 7.5 mm column, and the type is already
# at the 8 pt floor.
FAMILY_BAND_LABELS = {
    "Probe checks": "Probe",
    "Integrity checks": "Integrity",
    "Leakage scan": "Leakage",
}
# Set in the row-label column, left of the first band; the letter is above.
FAMILY_BAND_HEADING = "Check family"
# The band in points, bottom up: white, the rule, white, the name. `main` adds
# FAMILY_BAND_H to row 3's title band and title pads, so its letters clear it.
FAMILY_BAND_GAP = 2.2
FAMILY_BAND_RULE_GAP = 1.4
FAMILY_BAND_LINE = 1.25
FAMILY_BAND_H = (FAMILY_BAND_GAP + FAMILY_BAND_RULE_GAP
                 + FONT_TICK * FAMILY_BAND_LINE)
# Between the heading and the first band rule, as a share of the panel's width.
FAMILY_BAND_HEADING_GAP = 0.03
# White between neighbouring rules, in inches (rules that meet read as one rule
# over all ten columns). Converted to columns from the panel's measured width.
FAMILY_BAND_BREAK = 0.05


# White a count keeps clear at each end of its segment, in inches (0.25 mm); a
# count touching the ends reads as a mark on the bar.
COUNT_PAD_IN = 0.01


def _stacked_flag_bars(ax, y, percentages, counts, height=0.78, room_above=()):
    """
    Draw Pass/Warning/Fail stacked bars at rows `y`, labelling each segment.

    `percentages[DEFECT_LABEL]` is the hatched part of the Fail (integrity or
    leakage), drawn last at its far end; `percentages["Fail"]` holds the rest. A
    count goes inside its segment if it fits with COUNT_PAD_IN clear at both ends
    (in printed width), else above it on a row in `room_above`, else it is reported.
    """
    ax.set_xlim(0, 100)
    inches_per_pct = ax.get_position().width * ax.figure.get_figwidth() / 100
    left = np.zeros(len(y))
    for flag in (*FLAG_ORDER, DEFECT_LABEL):
        if flag not in percentages:
            continue
        widths = percentages[flag]
        defect = flag == DEFECT_LABEL
        fill = FLAG_COLORS["Fail" if defect else flag]
        # A 2px surface gap between segments keeps adjacent fills separable.
        ax.barh(y, widths, left=left, color=fill, height=height,
                linewidth=LINE_GAP, edgecolor="white", label=flag,
                **(DEFECT_HATCH if defect else {}))
        # Every segment is labelled, so colour never carries meaning alone; the ink
        # follows the fill's luminance, not the flag's name.
        for yi, width, start, count in zip(y, widths, left, counts[flag]):
            if width <= 0:
                continue
            text = f"{int(count)}"
            if (width * inches_per_pct
                    >= text_width_inches(text, FONT_ANNOT) + 2 * COUNT_PAD_IN):
                # `center_baseline`, not `center`, which centres the em box and
                # prints digits about 0.3 mm high. On a hatched segment the digits
                # are outlined in the fill so the strokes do not run through them
                # (a box would sit low and leave their tops hatched).
                ax.text(start + width / 2, yi, text, ha="center",
                        va="center_baseline", fontsize=FONT_ANNOT,
                        color=ink_on(fill),
                        path_effects=([patheffects.withStroke(linewidth=2.5,
                                                              foreground=fill)]
                                      if defect else None))
            elif yi in room_above:
                ax.annotate(text, (start + width / 2, yi + height / 2),
                            xytext=(0, 1.5), textcoords="offset points",
                            ha="center", va="bottom", fontsize=FONT_ANNOT,
                            color=INK_PRIMARY)
            else:
                print(f"count {text} ({flag}) does not fit its {width:.1f}% "
                      "segment and has no room above it", file=sys.stderr)
        left = left + widths


def collection_rows(summary):
    """
    Rows of panels a, c and d, top to bottom, and their y: the sorted collections,
    an empty row (None), then the pooled row. One list for all three panels, so a
    collection sits on one line in each.
    """
    rows = sorted(summary["collection"].unique()) + [None, "All datasets"]
    return rows, np.arange(len(rows))[::-1]


def panel_overall_verdict(ax, summary):
    """
    Stacked bars: each dataset's worst flag over every check, including leakage,
    per collection, with a pooled row. The count of datasets passing every check
    is read off this panel.
    """
    rows, y = collection_rows(summary)
    segments = (*FLAG_ORDER, DEFECT_LABEL)
    defective = summary[[f"flag: {check}" for check in DEFECT_CHECKS]].eq("Fail").any(axis=1)

    def verdicts(subset):
        tally = {flag: (subset["overall_verdict"] == flag).sum() for flag in FLAG_ORDER}
        # A defect is always a Fail, so the hatched part comes out of the Fail.
        tally[DEFECT_LABEL] = int(defective[subset.index].sum())
        tally["Fail"] -= tally[DEFECT_LABEL]
        return tally

    counts = {flag: [] for flag in segments}
    sizes, unscored = [], []
    for label in rows:
        subset = (summary if label == "All datasets"
                  else summary[summary["collection"] == label])
        tally = verdicts(subset) if label is not None else {f: 0 for f in segments}
        # Shares of the datasets with a verdict; all-Unknown ones stay out.
        sizes.append(sum(tally.values()) if label is not None else 0)
        unscored.append(int((subset["overall_verdict"] == "Unknown").sum())
                        if label is not None else 0)
        for flag in segments:
            counts[flag].append(tally[flag])

    totals = np.array([max(size, 1) for size in sizes], dtype=float)
    percentages = {flag: 100 * np.array(counts[flag]) / totals for flag in segments}
    # The pooled row has the empty row above it, room for a count that does not fit.
    _stacked_flag_bars(ax, y, percentages, counts,
                       room_above={yi for yi, label in zip(y, rows) if label == "All datasets"})

    # No tick on the empty row: a bare tick reads as a missing name.
    labelled = [(yi, label, size, skipped)
                for yi, label, size, skipped in zip(y, rows, sizes, unscored)
                if label is not None]
    ax.set_yticks([yi for yi, _, _, _ in labelled])
    # The label's count is the bar's denominator, plus any unscored datasets.
    ax.set_yticklabels([f"{label} ({size}{f', +{skipped} unscored' if skipped else ''})"
                        for _, label, size, skipped in labelled])
    ax.get_yticklabels()[-1].set_fontweight("bold")
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xlabel("Datasets scored (%)")
    set_panel_title(ax, "a")
    ax.grid(axis="x", alpha=0.5)
    ax.set_axisbelow(True)


def check_row_labels(by_check):
    """
    Panel b's row names; a check scored on fewer datasets than the rest carries
    its count. `main` measures the a-b gap from these same strings.
    """
    names = [CHECK_LABELS.get(check, check) for check in by_check["check"]]
    if "n_scored" not in by_check.columns:
        return names
    scored = [int(n) for n in by_check["n_scored"]]
    full = max(scored)
    return [name if n == full else f"{name} ({n})"
            for name, n in zip(names, scored)]


def panel_check_rates(ax, by_check):
    """Stacked bars: Pass/Warning/Fail share per check; integrity and leakage Fails hatched."""
    ordered = by_check.sort_values("pct_flagged")
    y = np.arange(len(ordered))

    percentages = {flag: ordered[f"pct_{flag.lower()}"].values for flag in FLAG_ORDER}
    counts = {flag: ordered[f"n_{flag.lower()}"].values for flag in FLAG_ORDER}
    defect = ordered["check"].isin(DEFECT_CHECKS).values
    for table in (percentages, counts):
        table[DEFECT_LABEL] = np.where(defect, table["Fail"], 0)
        table["Fail"] = np.where(defect, 0, table["Fail"])
    _stacked_flag_bars(ax, y, percentages, counts)

    ax.set_yticks(y)
    ax.set_yticklabels(check_row_labels(ordered), fontsize=FONT_TICK)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Datasets scored (%)")
    set_panel_title(ax, "b")
    ax.grid(axis="x", alpha=0.5)
    ax.set_axisbelow(True)


def category_order(summary):
    """Task categories sorted by median probe AUROC, with 'Other' pinned last."""
    medians = summary.groupby("task_category_grouped")["max_probe_auroc"].median()
    ordered = medians.sort_values(ascending=False).index.tolist()
    if OTHER_CATEGORY in ordered:
        ordered = [c for c in ordered if c != OTHER_CATEGORY] + [OTHER_CATEGORY]
    return ordered


def category_labels(summary, order):
    """'Category (n; DNA/RNA mix)' row labels, names shortened by `task_category_label`."""
    labels = []
    for category in order:
        rows = summary[summary["task_category_grouped"] == category]
        levels = rows["molecular_level"].value_counts()
        mix = "/".join(f"{n} {level}" for level, n in levels.items())
        labels.append(f"{task_category_label(category)}\n(n = {len(rows)}; {mix})")
    return labels


def diagonal_depth(labels, size, rotation=CATEGORY_LABEL_ROTATION):
    """How far below its axis a row of labels leaning at `rotation` reaches, from the longest."""
    lean = math.radians(rotation)
    widest = max(text_width_inches(text, size) for text in labels)
    return (widest * math.sin(lean)
            + (size / 72.0) * math.cos(lean) + TICK_MARGIN)


def family_bands(ax):
    """
    Name the three check families over their own columns, above the heatmap.

    Only panel f can: panel b sorts its checks by flag rate, not by family. Each
    name starts at its family's first column, except the last, which hangs off
    its last column: a one-column family is narrower than its name.
    """
    def offset(points, x_axes=False):
        """The band's own baseline: panel top in y, columns or fraction in x."""
        base = (ax.transAxes if x_axes
                else blended_transform_factory(ax.transData, ax.transAxes))
        return offset_copy(base, fig=ax.figure, y=points, units="points")

    rule = offset(FAMILY_BAND_GAP)
    name = offset(FAMILY_BAND_GAP + FAMILY_BAND_RULE_GAP)

    # Column width in inches, from the axes: get_position is exact before the first
    # draw; get_window_extent is not, and has no renderer yet.
    column_in = (ax.get_position().width * ax.figure.get_figwidth()
                 / len(CATEGORY_CHECK_ORDER))
    inset = FAMILY_BAND_BREAK / column_in / 2

    first = 0
    for index, (family, checks) in enumerate(CHECK_FAMILIES):
        last = first + len(checks) - 1
        ax.plot([first - 0.5 + inset, last + 0.5 - inset], [1, 1], transform=rule,
                color=INK_MUTED, linewidth=LINE_RULE, solid_capstyle="butt",
                clip_on=False)
        hung = index == len(CHECK_FAMILIES) - 1
        ax.text(last + 0.5 - inset if hung else first - 0.5 + inset, 1,
                FAMILY_BAND_LABELS[family], transform=name,
                ha="right" if hung else "left", va="bottom",
                fontsize=FONT_TICK, color=INK_PRIMARY)
        first = last + 1

    # The heading: in the empty row-label column at the band's height, in
    # secondary ink so it does not read as a fourth family.
    ax.text(-FAMILY_BAND_HEADING_GAP, 1, FAMILY_BAND_HEADING,
            transform=offset(FAMILY_BAND_GAP + FAMILY_BAND_RULE_GAP, x_axes=True),
            ha="right", va="bottom", fontsize=FONT_TICK, color=INK_SECONDARY)


def panel_category_flag_rates(ax, summary, order, labels, title_pad=TITLE_PAD):
    """
    Heatmap: share of datasets flagged (Warning or Fail) on each check, within
    each category of prediction task. Rows are ordered by median probe AUROC;
    categories under three datasets were pooled into "Other" by build_audit_summary.py.
    """
    rates = np.array([
        [
            100 * summary.loc[summary["task_category_grouped"] == category,
                              f"flag: {check}"].isin(["Warning", "Fail"]).sum()
            / max(summary.loc[summary["task_category_grouped"] == category,
                              f"flag: {check}"].notna().sum(), 1)
            for check in CATEGORY_CHECK_ORDER
        ]
        for category in order
    ])

    ax.imshow(rates, cmap=SEQUENTIAL_CMAP, vmin=0, vmax=100, aspect="auto")
    for i in range(rates.shape[0]):
        for j in range(rates.shape[1]):
            # Every cell is annotated; colour only ranks. Centred on the digits, as on the bars.
            ax.text(j, i, f"{rates[i, j]:.0f}", ha="center", va="center_baseline",
                    fontsize=FONT_ANNOT,
                    color="white" if rates[i, j] > 55 else INK_PRIMARY)

    # Diagonal, see CATEGORY_LABEL_ROTATION; `main` measures their depth.
    ax.set_xticks(np.arange(len(CATEGORY_CHECK_ORDER)))
    ax.set_xticklabels([CHECK_LABELS.get(c, c) for c in CATEGORY_CHECK_ORDER],
                       fontsize=FONT_ANNOT, rotation=CATEGORY_LABEL_ROTATION,
                       ha="right",
                       rotation_mode="anchor")
    ax.set_yticks(np.arange(len(order)))
    ax.set_yticklabels(labels, fontsize=FONT_ANNOT)
    ax.set_xticks(np.arange(-0.5, len(CATEGORY_CHECK_ORDER), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(order), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.8)
    ax.tick_params(which="both", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    family_bands(ax)
    # No colorbar, since every cell is annotated. No unit either: both axes are
    # categorical, so the caption says the cells are percentages.
    set_panel_title(ax, "f", pad=title_pad)


def _flag(value, warning, fail, fail_at_boundary=False):
    """
    The flag a value earns, as gb-qc sets it: above `warning` a Warning, above
    `fail` (or at it, for the leakage scan) a Fail.
    """
    failed = value >= fail if fail_at_boundary else value > fail
    return "Fail" if failed else "Warning" if value > warning else "Pass"


# Strip-panel marks: at the base area a square or triangle prints under 1 mm across.
STRIP_MARKER_AREA = 2 * MARKER_AREA


def _swarm_offsets(ax, x, half_height):
    """
    Vertical offsets, in rows, that keep one row's dots from covering each other.

    Dots are placed in x order, each at the offset nearest the row's centre that
    clears those already placed, measured on the page. A row reaching past
    `half_height` is scaled down to it, overlapping a little instead.
    """
    diameter = math.sqrt(STRIP_MARKER_AREA) * ax.figure.dpi / 72.0 * 1.1
    across = ax.transData.transform(np.column_stack([x, np.zeros(len(x))]))[:, 0]
    per_row = abs(ax.transData.transform((0, 1))[1] - ax.transData.transform((0, 0))[1])
    placed, offsets = [], np.zeros(len(x))
    for i in np.argsort(across, kind="stable"):
        for step in [0] + [sign * k for k in range(1, len(x) + 1) for sign in (1, -1)]:
            up = step * diameter / 2
            if all((across[i] - u) ** 2 + (up - v) ** 2 >= diameter ** 2 for u, v in placed):
                break
        placed.append((across[i], up))
        offsets[i] = up
    if not len(x):
        return offsets
    reach, limit = np.abs(offsets).max(), half_height * per_row
    if reach > limit:
        offsets *= limit / reach
    return offsets / per_row


def _strip_panel(ax, summary, column, boundaries, xlabel, letter, row_names,
                 fail_at_boundary=False, pool_at=None):
    """
    One mark per dataset on its collection's row of panel a, in its flag's colour
    and shape; the pooled row is a box (median, IQR, whiskers to the extremes).

    Set the x axis first: marks are spread in page distance. `boundaries` is
    (warning, fail, [(value, name), ...]): the two values set each mark's flag,
    each named value is a dashed rule named over the top edge. A row's datasets at
    `pool_at` (0% leakage) are one mark with their count, since a stack of them
    would run into the neighbouring rows.
    """
    warning, fail, rules = boundaries
    rows, y = collection_rows(summary)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    labelled = []
    # Clear of the pooled mark's edge: half its width and a point and a half.
    count_offset = math.sqrt(STRIP_MARKER_AREA) / 2 + 1.5
    for row, yi in zip(rows, y):
        if row is None:
            continue
        subset = summary if row == "All datasets" else summary[summary["collection"] == row]
        values = subset[column].dropna().to_numpy()
        labelled.append((yi, f"{row} ({len(values)})"))
        if row == "All datasets":
            continue
        pooled = (values == pool_at) if pool_at is not None else np.zeros(len(values), bool)
        spread = values[~pooled]
        offsets = _swarm_offsets(ax, spread, STRIP_HALF_HEIGHT)
        flags = np.array([_flag(v, warning, fail, fail_at_boundary) for v in spread])
        for flag in FLAG_ORDER:
            chosen = flags == flag
            ax.scatter(spread[chosen], yi + offsets[chosen], marker=FLAG_MARKERS[flag],
                       color=FLAG_COLORS[flag], s=STRIP_MARKER_AREA,
                       linewidths=0.3, edgecolors="white", zorder=3)
        if pooled.any():
            flag = _flag(pool_at, warning, fail, fail_at_boundary)
            ax.scatter([pool_at], [yi], marker=FLAG_MARKERS[flag], color=FLAG_COLORS[flag],
                       s=STRIP_MARKER_AREA, linewidths=0.3, edgecolors="white", zorder=3)
            if pooled.sum() > 1:
                ax.annotate(f"×{pooled.sum()}", (pool_at, yi),
                            xytext=(count_offset, 0), textcoords="offset points",
                            ha="left", va="center_baseline", fontsize=FONT_ANNOT,
                            color=INK_SECONDARY)

    line = dict(color=INK_SECONDARY, linewidth=LINE_RULE)
    ax.boxplot(summary[column].dropna().to_numpy(), positions=[y[-1]],
               orientation="horizontal", widths=0.6, whis=(0, 100), showfliers=False,
               patch_artist=True, manage_ticks=False,
               boxprops=dict(facecolor="white", edgecolor=INK_SECONDARY, linewidth=LINE_RULE),
               medianprops=dict(color=INK_PRIMARY, linewidth=1.5),
               whiskerprops=line, capprops=line)

    for value, name in rules:
        ax.axvline(value, color=INK_MUTED, linestyle="--", linewidth=LINE_RULE, zorder=1)
        ax.annotate(name, (value, 1), xycoords=("data", "axes fraction"),
                    xytext=(0, BOUNDARY_NAME_GAP), textcoords="offset points",
                    ha="center", va="bottom", fontsize=FONT_ANNOT, color=INK_SECONDARY)

    # Panel d's rows get empty names rather than hidden ones: align_titles sets
    # the letter at the leftmost tick label with text, hidden or not.
    ax.set_yticks([yi for yi, _ in labelled],
                  labels=[name if row_names else "" for _, name in labelled])
    if row_names:
        ax.get_yticklabels()[-1].set_fontweight("bold")
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(xlabel)
    set_panel_title(ax, letter, pad=TITLE_PAD_STRIPS)
    ax.grid(axis="x", alpha=0.5)
    ax.set_axisbelow(True)


def panel_leakage(ax, summary, letter="d"):
    """
    Worst-case train-test leakage, one dot per dataset, on panel a's rows.

    Unmodified values on the shared symlog scale, so datasets at exactly zero sit
    on a real 0 tick. Zero is also the Warning boundary; it gets no rule, which
    would run through the marks on it.
    """
    ax.set_xscale("symlog", linthresh=LEAKAGE_LINTHRESH, linscale=LEAKAGE_LINSCALE)
    ax.set_xlim(*LEAKAGE_STRIP_LIMITS)
    ax.set_xticks(LEAKAGE_TICKS, labels=[f"{tick:g}" for tick in LEAKAGE_TICKS])
    _strip_panel(
        ax, summary, "max_leaked_test_pct",
        (LEAKAGE_WARNING_THRESHOLD, LEAKAGE_FAIL_THRESHOLD,
         [(LEAKAGE_FAIL_THRESHOLD,
           threshold_label("Fail", LEAKAGE_FAIL_THRESHOLD, "{:.0f}%", wrap=True,
                           op=LEAKAGE_FAIL_OP))]),
        "Test sequences with a train match (%)", letter, row_names=False,
        fail_at_boundary=True, pool_at=0.0,
    )


def panel_probe_auroc(ax, summary, letter="c"):
    """
    Strongest single-feature probe AUROC, one dot per dataset, on panel a's rows.

    Both boundary names wrap: 0.1 AUROC apart, on one line each they overlap.
    """
    ax.set_xlim(*AUROC_LIMITS)
    _strip_panel(
        ax, summary, "max_probe_auroc",
        (AUROC_WARNING_THRESHOLD, AUROC_FAIL_THRESHOLD,
         [(value, threshold_label(flag, value, wrap=True))
          for flag, value in (("Warning", AUROC_WARNING_THRESHOLD),
                              ("Fail", AUROC_FAIL_THRESHOLD))]),
        "Strongest single-feature AUROC", letter, row_names=True,
    )


def panel_transfer(ax, summary, title_pad=TITLE_PAD):
    """
    Train vs test probe AUROC: does the training-split separability persist at test?

    The test value is the training split's probe read on test, not re-selected
    there: the reading the Results quote, with the rho of audit_statistics.csv.
    One ink, not the flag palette: the Fail rules already say which side of 0.7 a
    dot is on.
    """
    train, test = "strongest_probe_auroc: train", "strongest_probe_auroc: test"
    paired = summary.dropna(subset=[train, test])
    ax.scatter(paired[train], paired[test],
               color=INK_SECONDARY, s=STRIP_MARKER_AREA,
               linewidths=0.3, edgecolors="white", zorder=3)

    limits = AUROC_LIMITS
    ax.plot(limits, limits, color=INK_MUTED, linestyle="-", linewidth=LINE_RULE, zorder=1)
    for threshold in (AUROC_FAIL_THRESHOLD,):
        ax.axvline(threshold, color=INK_MUTED, linestyle="--", linewidth=LINE_RULE, zorder=1)
        ax.axhline(threshold, color=INK_MUTED, linestyle="--", linewidth=LINE_RULE, zorder=1)

    rho = paired[train].corr(paired[test], method="spearman")
    both = int(((paired[train] > AUROC_FAIL_THRESHOLD) &
                (paired[test] > AUROC_FAIL_THRESHOLD)).sum())
    failing = int((paired[train] > AUROC_FAIL_THRESHOLD).sum())

    ax.set_xlim(*limits)
    ax.set_ylim(*limits)
    ax.set_xlabel("Strongest AUROC, train split")
    # Two lines: on one, it reaches past the panel's top into its letter.
    ax.set_ylabel("Same probe's AUROC,\ntest split")
    set_panel_title(ax, "e", pad=title_pad)
    ax.grid(alpha=0.5)
    ax.set_axisbelow(True)
    # On a white box: no corner is clear of the Fail rule, and an outline would let
    # the rule show between the words.
    ax.text(0.03, 0.95, f"Spearman ρ = {rho:.2f}\n{both}/{failing} Fail on both splits",
            transform=ax.transAxes, va="top", fontsize=FONT_SMALL, color=INK_SECONDARY,
            bbox=dict(facecolor="white", edgecolor="none", pad=1.5), zorder=2)


def flag_legend(fig, top, centre, unscored=0):
    """
    Pass/Warning/Fail key for the bars in a and b and the dots in c and d, on its
    own row between them: inside a panel it would cover bars and read as that
    panel's alone.

    `Unknown` is keyed only when `unscored` > 0, as panel a's labels then name it.
    The hatched Fail comes last: a kind of Fail, not a fourth flag. Each flag is
    keyed by its c/d marker, so the key gives colour and shape.
    """
    flags = (*FLAG_ORDER, "Unknown") if unscored else FLAG_ORDER
    handles = [Line2D([], [], marker=FLAG_MARKERS[flag], linestyle="", markersize=5,
                      markeredgewidth=0, color=FLAG_COLORS[flag], label=flag)
               for flag in flags]
    handles.append(Patch(facecolor=FLAG_COLORS["Fail"], edgecolor="none",
                         label=DEFECT_LABEL, **DEFECT_HATCH))
    # Spacings are in font widths, so the row is measured, not assumed to fit;
    # handleheight makes the swatch squarer.
    HANDLE, HEIGHT, TEXT_PAD, COL_SPACE = 1.1, 0.9, 0.35, 1.2
    furniture = (HANDLE + TEXT_PAD + COL_SPACE) * FONT_TICK / 72.0
    row_width = sum(text_width_inches(handle.get_label(), FONT_TICK) + furniture
                    for handle in handles)
    span = 2 * min(centre, 1 - centre) * FIGURE_WIDTH
    if row_width > span:
        print(f"flag key: {len(handles)} values measure {row_width:.2f} in "
              f"of {span:.2f} available", file=sys.stderr)
    fig.legend(handles=handles, loc="upper center", ncol=len(handles),
               bbox_to_anchor=(centre, top), columnspacing=COL_SPACE,
               handletextpad=TEXT_PAD, handlelength=HANDLE, handleheight=HEIGHT)


def main():
    parser = argparse.ArgumentParser(
        description="Plot the audit overview figure",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("audit_dir", help="Directory with build_audit_summary.py output")
    parser.add_argument("output_dir", help="Directory to save the figure into")
    args = parser.parse_args()

    audit_path = Path(args.audit_dir)
    output_path = Path(args.output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    audited = pd.read_csv(audit_path / "dataset_level_summary.csv")
    summary = audited[audited["has_reference_split"]]
    by_check = pd.read_csv(audit_path / "summary_by_check.csv")
    print(f"Plotting {len(summary)} datasets over {len(by_check)} checks", file=sys.stderr)

    apply_style()
    counts = summary["collection"].value_counts().to_dict()

    order = category_order(summary)

    # Each row is its own gridspec: tight_layout and constrained_layout both leave
    # these panels overlapping. The figure is stacked bottom-up in inches at final
    # size, and the canvas is whatever the stack adds up to, because every gap
    # holds text that does not scale with the canvas.
    # Line spacing as a multiple of the type size, for the measurements below.
    LINE_PITCH = 1.25
    PAGE_EDGE = 0.02          # so no ink sits hard against the page edge
    AXIS_FURNITURE = 0.39     # a numeric x axis: its tick labels and its label
    TITLE_H = 0.23            # a panel letter at TITLE_PAD, and white above it
    TITLE_H_STRIPS = 0.31     # the same at TITLE_PAD_STRIPS, level with the
                              # two-line boundary names over panels c and d
    KEY_PAD = 0.045           # white over and under the flag key's single row
    FLAG_KEY_H = FONT_TICK * LINE_PITCH / 72.0 + 2 * KEY_PAD
    BAND_H = FAMILY_BAND_H / 72.0
    # Rows 1 and 2 share one depth, so c and d draw a's rows at its pitch. Row 3's
    # depth comes from its row labels; a depth past the scatter's 1.90 in width
    # would tilt its diagonal off 45 degrees.
    ROW1_H = 1.78             # nine bars, each deep enough to hold a count
    ROW2_H = ROW1_H

    # How far panel f's diagonal names reach below it: the deepest gap in the figure.
    heatmap_labels = category_labels(summary, order)
    f_names = [CHECK_LABELS.get(c, c) for c in CATEGORY_CHECK_ORDER]
    f_label_depth = diagonal_depth(f_names, FONT_ANNOT)

    # Each heatmap row holds a two-line label (7.1 mm at 8 pt); less prints each
    # category name into the next.
    F_ROW_LINES = 2
    ROW3_H = len(order) * F_ROW_LINES * FONT_ANNOT * LINE_PITCH / 72.0

    PAGE_MARGIN = 0.07
    RIGHT_IN = 7.09
    # Row 3 starts after the page margin, panel e's two-line rotated label and its
    # tick labels, measured from the type.
    Y_LABEL_LINES = 2
    AXIS_LEFT_IN = (PAGE_MARGIN
                    + Y_LABEL_LINES * FONT_LABEL * LINE_PITCH / 72.0
                    + text_width_inches("0.00", FONT_TICK)
                    + 2 * TICK_MARGIN)
    # Rows 1 and 2 start after the longest collection name (panels a and c), measured.
    LABEL_LEFT_IN = (PAGE_MARGIN
                     + max(text_width_inches(f"{c} ({n})", FONT_TICK)
                           for c, n in counts.items())
                     + TICK_MARGIN)
    # The a-b gap: panel b's row names, measured from the labels it sets, plus white.
    ROW1_SPLIT = 0.20
    b_labels = max(text_width_inches(t, FONT_TICK)
                   for t in check_row_labels(by_check)) + TICK_MARGIN
    row1_gap = b_labels + ROW1_SPLIT
    # Split row 1 so names plus bars come to one width on both sides: panel b is
    # wider by the difference between the two label columns.
    a_labels = LABEL_LEFT_IN - PAGE_MARGIN
    row1_width = RIGHT_IN - LABEL_LEFT_IN - row1_gap
    row1_b = (row1_width + a_labels - b_labels) / 2
    # Row 2 takes row 1's edges: c under a, d under b's bars; c also takes b's
    # name column.
    d_left = LABEL_LEFT_IN + (row1_width - row1_b) + row1_gap
    c_right = d_left - ROW1_SPLIT

    # Row 3: the e-f gap holds f's row names, measured. The heatmap gives up the
    # width, since its columns only hold three digits and the scatter must stay
    # near square.
    E_WIDTH = 1.90
    f_rows = max(text_width_inches(line, FONT_ANNOT)
                 for label in heatmap_labels for line in label.split("\n"))
    f_left = AXIS_LEFT_IN + E_WIDTH + f_rows + TICK_MARGIN
    f_column = (RIGHT_IN - f_left) / len(CATEGORY_CHECK_ORDER)

    row3_bottom = PAGE_EDGE + max(f_label_depth, AXIS_FURNITURE)
    row3_top = row3_bottom + ROW3_H
    # Between rows 3 and 2, bottom up: f's family bands, row 3's letters, row 2's x axis.
    row2_bottom = row3_top + BAND_H + TITLE_H + AXIS_FURNITURE
    row2_top = row2_bottom + ROW2_H
    # Between rows 2 and 1: row 2's letters and boundary names, the flag key, row
    # 1's x axis.
    row1_bottom = row2_top + TITLE_H_STRIPS + FLAG_KEY_H + AXIS_FURNITURE
    row1_top = row1_bottom + ROW1_H
    FIGURE_HEIGHT = row1_top + TITLE_H + PAGE_EDGE
    if FIGURE_HEIGHT > FIGURE_MAX_HEIGHT:
        raise RuntimeError(
            f"figure is {FIGURE_HEIGHT * 25.4:.0f} mm against a "
            f"{FIGURE_MAX_HEIGHT * 25.4:.0f} mm page - a panel has to give up "
            f"depth, since every component of a figure has to fit on one page")

    fig = plt.figure(figsize=(FIGURE_WIDTH, FIGURE_HEIGHT))

    def across(inches):
        """An x measurement in inches as the fraction a gridspec wants."""
        return inches / FIGURE_WIDTH

    def up(inches):
        """A y measurement in inches as the fraction a gridspec wants."""
        return inches / FIGURE_HEIGHT

    # Row 1: the two stacked-bar panels, as wide as the rows below.
    row1 = fig.add_gridspec(1, 2, left=across(LABEL_LEFT_IN), right=across(RIGHT_IN),
                            top=up(row1_top), bottom=up(row1_bottom),
                            width_ratios=(row1_width - row1_b, row1_b),
                            # gridspec's wspace is a fraction of the mean
                            # panel width, half the pair's total at any
                            # split, so the gap is row1_gap.
                            wspace=2 * row1_gap / row1_width)
    panel_overall_verdict(fig.add_subplot(row1[0]), summary)
    panel_check_rates(fig.add_subplot(row1[1]), by_check)
    # Centred on the panels, not the page: they start after the collection names.
    flag_legend(fig, up(row1_bottom - AXIS_FURNITURE),
                across((LABEL_LEFT_IN + RIGHT_IN) / 2),
                unscored=int((summary["overall_verdict"] == "Unknown").sum()))

    # Row 2: separability, then leakage, on panel a's rows.
    row2 = dict(top=up(row2_top), bottom=up(row2_bottom))
    panel_probe_auroc(fig.add_subplot(fig.add_gridspec(
        1, 1, left=across(LABEL_LEFT_IN), right=across(c_right), **row2)[0]), summary)
    panel_leakage(fig.add_subplot(fig.add_gridspec(
        1, 1, left=across(d_left), right=across(RIGHT_IN), **row2)[0]), summary)

    row3_e = fig.add_gridspec(1, 1, left=across(AXIS_LEFT_IN),
                              right=across(AXIS_LEFT_IN + E_WIDTH),
                              top=up(row3_top), bottom=up(row3_bottom))
    row3_f = fig.add_gridspec(1, 1, left=across(f_left), right=across(RIGHT_IN),
                              top=up(row3_top), bottom=up(row3_bottom))
    # Both row 3 letters clear the bands, so they stay level.
    row3_title_pad = TITLE_PAD + FAMILY_BAND_H
    panel_transfer(fig.add_subplot(row3_e[0]), summary, title_pad=row3_title_pad)
    panel_category_flag_rates(fig.add_subplot(row3_f[0]), summary, order,
                              heatmap_labels, title_pad=row3_title_pad)
    print(f"panel f: row names {f_rows:.2f} in, "
          f"{f_column:.2f} in per column, "
          f"diagonal names {f_label_depth:.2f} in deep", file=sys.stderr)
    # Letters are aligned from measured label extents, so draw once first.
    fig.canvas.draw()
    align_titles(fig)
    save_figure(fig, output_path, M.stem("audit_overview"))

if __name__ == "__main__":
    main()
