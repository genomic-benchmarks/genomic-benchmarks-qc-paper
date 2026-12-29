#!/usr/bin/env python3
"""Draw every released state of AGO2_eCLIP_Manakov2022 as `gb-qc` reports it.

    compare_runs.py <before_run> <after_run> <output_dir>

`before_run` is this workflow's `dataset_qc` run over `miRBench_history` (the
superseded states); `after_run` is the corpus-wide run the manuscript reports
(the current release). Nothing is re-measured: every column comes out of the
same pipeline. Writes Figure 4, its table and `reports/`.

States, in publication order: Zenodo 13909173 (pre-fix, at its native 1:1
negative-sampling ratio), miRBench 1.0.1 (Zenodo 14501607) and miRBench 1.0.3
(the audited corpus). 13909173's 1:1 variant already holds the audited
release's class balance, so no ratio-matched control is built.

a     Positive against negative training examples per microRNA, for the states
      of panels c and d. The only panel not read from the report. The
      microRNA's held-out AUROC (`verify_provenance.py`'s function) goes into
      the table, not onto the panel.
b     One grid, one column per state. Above, checks read by their flag alone:
      the three integrity checks, and leakage against `test` and `test_leftout`
      separately (`zenodo13909173` has no `test_leftout`, so Unknown). Below,
      the six probes, each cell filled with its flag and printed with its value.
c, d  The report's per-position plot, all four bases, along the concatenated
      target site and microRNA, for the release before the negatives were
      redrawn and the one that redrew them. Positions the report flags Warning
      or Fail are shaded in panel b's colours.

Everything is drawn on the `merged` view of the training split. gb-qc's HTML
reports are copied into `reports/`, with an index carrying panel b's grids.
Panels c and d are redrawn rather than embedded: gb-qc's PNG, placed at this
size, would print its labels near 3 pt, under the 8 pt floor `audit_style`
enforces.
"""
from __future__ import annotations

import argparse
import html
import re
import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.transforms import Bbox, offset_copy  # noqa: E402
import pandas as pd  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT / "workflows" / "dataset_audit" / "bin"))
import audit_style  # noqa: E402
# The file stem comes from the display-item registry,
# common/bin/manuscript_items.py, reached through dataset_audit/bin.
import manuscript_items as M  # noqa: E402
from check_names import canonicalize  # noqa: E402
# verify_provenance.py's own function, so the table and the provenance report agree.
from verify_provenance import guide_auroc_held_out  # noqa: E402

DATASET = "AGO2_eCLIP_Manakov2022"
BEFORE = f"{DATASET}_zenodo13909173"
MIRBENCH_101 = f"{DATASET}_miRBench_1.0.1"
SEQ_COLUMN = "merged"
SPLIT = "train"

# In the order gb-qc concatenates them for `merged`; panels c and d mark the boundary.
SEQ_COLS = ["gene", "noncodingRNA"]

BASES = ["A", "C", "G", "T"]

# The per-position checks' rows shade panels c and d; no threshold is set here.
PER_POSITION_PREFIX = "Per position nucleotide content"
POSITION_PATTERN = re.compile(rf"^{re.escape(PER_POSITION_PREFIX)} - ([ACGT]) position (\d+)$")

# Three lines for the first state: a grid column is about 16 mm wide.
SERIES = [
    ("before", "Zenodo\n13909173\n(pre-fix)"),
    ("v101", "miRBench\n1.0.1"),
    ("after", "miRBench\n1.0.3"),
]

# Panels a, c and d: the release before the negatives were redrawn, and 1.0.1,
# the release that removed the microRNA bias (1.0.3 redrew them again).
PROFILE_PANELS = [("before", "Zenodo 13909173"), ("v101", "miRBench 1.0.1")]

# gb-qc's check names, in report order. Panel b reads the integrity checks and
# leakage by flag alone (leakage warns at any overlap, so its flag says almost
# all its number would), and shows the probes' AUROC.
INTEGRITY_CHECKS = [
    "Sequence Duplications within Labels",
    "Duplicate Sequences between Labels",
    "Unique bases",
]
PROBE_CHECKS = [
    "Sequence lengths",
    "Per sequence GC content",
    "Per sequence nucleotide content",
    "Per sequence dinucleotide content",
    "Per position nucleotide content",
    "Per position reversed nucleotide content",
]
LEAKAGE_CHECK_TEST = "Data Leakage - test"
LEAKAGE_CHECK_LEFTOUT = "Data Leakage - test_leftout"
# This figure's row labels: combined_splits_results.csv calls both rows
# "Data Leakage" and tells them apart by its `test_split` column.
LEAKAGE_CHECKS = [(LEAKAGE_CHECK_TEST, "test"),
                  (LEAKAGE_CHECK_LEFTOUT, "test_leftout")]

# The paper's short check names (audit_style), as in Figure 2; the leakage rows
# add their test split.
DISPLAY_NAMES = {
    **{check: audit_style.CHECK_LABELS[check] for check in INTEGRITY_CHECKS + PROBE_CHECKS},
    LEAKAGE_CHECK_TEST: f"{audit_style.CHECK_LABELS['Split leakage']} (test)",
    # On two lines, to spare panel a's width; the second line hangs into the
    # `GROUP_GAP` below it.
    LEAKAGE_CHECK_LEFTOUT: f"{audit_style.CHECK_LABELS['Split leakage']}\n(test_leftout)",
}

# Panel b's upper rows: the three integrity checks, then leakage.
FLAG_ROWS = INTEGRITY_CHECKS + [name for name, _ in LEAKAGE_CHECKS]

# Panel b's lower rows: the six probes, each an AUROC.
SCORE_ROWS = list(PROBE_CHECKS)

# White between the verdict rows and the AUROC rows, in rows.
GROUP_GAP = 0.8
# How far, in rows, a two-line label is lowered so that its first line is
# level with its row.
WRAPPED_LABEL_DROP = 0.3
SCORE_ROW_OFFSET = len(FLAG_ROWS) + GROUP_GAP
GRID_EXTENT = SCORE_ROW_OFFSET + len(SCORE_ROWS)

# gb-qc's own class colours, so panels c and d match the reports beside the
# figure. Copied from genomic_benchmarks_qc.report.colors.CLASS_COLORS (1.0.0):
# the tool is not installed in this environment. A lightness pair, so it reads
# in greyscale and under CVD; the flag palette stays reserved for panel b.
LABEL_COLORS = {0: "#003D99", 1: "#66A3FF"}
LABEL_NAMES = {0: "0, negative", 1: "1, positive"}
# Line widths in points: class 1, drawn under class 0, wide enough to show on
# both sides of it.
PROFILE_LINE_WIDTHS = {0: 0.7, 1: 1.6}

# gb-qc's coverage rule: a position is drawn only while this share of a class
# still reaches it.
MIN_COVERAGE = 0.25

# Room above the highest frequency any panel reaches, for the region labels.
PROFILE_YMAX = 0.68

# Pads left of panel c, in points: tick labels to ticks, base letter to tick
# labels, axis label to base letter. Each point comes out of the width of
# panels c and d; constrained layout does not place the axis label.
YTICK_PAD = 2.0
YLABEL_PAD = 2.0
SUPYLABEL_GAP = 3.0

# White between the profiles' axis label and the class key under them, in points.
LEGEND_GAP = 6.0

# White between the upper block's ink and the letters of panels c and d, in points.
BLOCK_GAP = 12.0

# Width of each of panel a's two plots, relative to panel b's grid.
PANEL_A_COLUMN = 0.95

# Panel a's column: the microRNA is the second sequence column.
MICRORNA = SEQ_COLS[1]
# Panel a: symlog, so a microRNA with no examples in one class sits on the
# axis; the same ticks on both axes, so the diagonal is equal counts; plain
# numbers, because a superscript prints under the 8 pt floor.
COUNT_LINTHRESH = 1
COUNT_TICKS = (0, 1, 100, 10_000)
COUNT_MAX = 3e5

# Laid out at the dpi it is saved at: text metrics round to whole device
# pixels, and the two halves of the figure are aligned by measurement.
SAVE_DPI = 400

# Figure height in inches, and the profiles' height relative to the grids'.
FIGURE_HEIGHT = 6.0
PROFILE_SHARE = 1.3

# Ink for text on a fill: audit_style compares the two contrast ratios.
ink_on = audit_style.ink_on

# The flag colours, as in Figure 2; one key under panel b serves the whole grid.
FLAG_FILLS = {flag: mcolors.to_rgba(colour)
              for flag, colour in audit_style.FLAG_COLORS.items()}


def score_cell(value: float, flag: str) -> tuple[tuple[float, ...], str]:
    """The fill and the printed text for one probe cell of panel b: flag, value."""
    return FLAG_FILLS.get(flag, FLAG_FILLS["Unknown"]), f"{value:.3f}"

# A probe never measured gets the Unknown fill, not a second grey.
NO_DATA_FILL = FLAG_FILLS["Unknown"]


def report_path(run: Path, collection: str, dataset: str, split: str,
                column: str = SEQ_COLUMN) -> Path:
    """gb-qc's own per-column report, which the combined tables flatten away."""
    return (run / "datasets" / collection / dataset / split / "class"
            / column / "0_vs_1" / "gb-qc-report.csv")


def load_report(path: Path) -> pd.DataFrame | None:
    if not path.exists():
        print(f"  missing: {path}", file=sys.stderr)
        return None
    return pd.read_csv(path)


def split_path(root: Path, collection: str, dataset: str, split: str) -> Path:
    return root / collection / f"{dataset}_{split}.csv.gz"


def positional_frequencies(frame: pd.DataFrame) -> dict[str, dict[int, pd.Series]]:
    """Frequency of every base at each position, per label, on the merged view.

    Recomputed from the split file (the report holds the plot only as a
    picture), with the columns concatenated in the metadata's order so that
    positions line up with the report.
    """
    merged = frame[SEQ_COLS[0]].astype(str)
    for column in SEQ_COLS[1:]:
        merged = merged + frame[column].astype(str)

    out: dict[str, dict[int, pd.Series]] = {base: {} for base in BASES}
    for label in (0, 1):
        sequences = merged[frame["label"] == label].tolist()
        if not sequences:
            continue
        width = max(len(s) for s in sequences)
        hits = {base: np.zeros(width) for base in BASES}
        reach = np.zeros(width)
        for sequence in sequences:
            arr = np.frombuffer(sequence.encode(), dtype="S1")
            reach[:len(arr)] += 1
            for base in BASES:
                hits[base][:len(arr)] += (arr == base.encode())
        covered = reach / len(sequences) >= MIN_COVERAGE
        for base in BASES:
            frequency = np.divide(hits[base], reach, out=np.full(width, np.nan),
                                  where=reach > 0)
            out[base][label] = pd.Series(np.where(covered, frequency, np.nan),
                                         index=np.arange(1, width + 1))
    return out


def strongest_base(report: pd.DataFrame) -> str:
    """The base whose per-position scan the summary flag was taken from.

    `gb-qc` scores each base and reports the worst; read from the report rather
    than picked by eye, and printed with the table.
    """
    # `AU-ROC` is gb-qc's own column name.
    rows = report[report["Check"].str.match(
        r"^Per position nucleotide content - [ACGT]$", na=False)]
    if rows.empty:
        return "T"
    return str(rows.loc[rows["AU-ROC"].astype(float).idxmax(),
                        "Check"]).rsplit(" - ", 1)[1]


def check_table(report: pd.DataFrame) -> pd.DataFrame:
    """Flag and score for every top-level check, indexed by gb-qc's own name."""
    names = INTEGRITY_CHECKS + PROBE_CHECKS
    exact = report[report["Check"].isin(names)]
    return exact.set_index("Check")[["Flag", "AU-ROC"]].reindex(names)


def leakage(run: Path, collection: str, dataset: str,
           test_split: str) -> tuple[str, float] | None:
    """One test split's leakage flag and percentage against train.

    `combined_splits_results.csv` names both test splits' rows "Data Leakage",
    so rows are selected by `test_split`. A state without that split
    (`zenodo13909173` has no `test_leftout`) returns None: Unknown, not zero.
    """
    combined = run / "combined_splits_results.csv"
    if not combined.exists():
        return None
    table = canonicalize(pd.read_csv(combined))
    rows = table[(table["collection"] == collection)
                 & (table["dataset_name"] == dataset)
                 & (table["test_split"] == test_split)]
    if rows.empty or "percentage_of_leaked_queries" not in rows:
        return None
    # A formatted percentage, blank on the rollup row after each split pair:
    # strip the '%', coerce, and report the worst of what is left.
    values = pd.to_numeric(
        rows["percentage_of_leaked_queries"].astype(str).str.rstrip("%"),
        errors="coerce")
    if values.dropna().empty:
        return None
    worst = values.idxmax()
    return str(rows.loc[worst, "flag"]), float(values.loc[worst])


def position_flags(report: pd.DataFrame, bases: list[str]) -> dict[str, dict[int, str]]:
    """Warning and Fail positions, read from the report's per-position checks.

    The rows `gb-qc`'s own per-position viewer shades. Pass is left out, as in
    the viewer; so is Unknown, which past the compared window is no finding.
    """
    flags: dict[str, dict[int, str]] = {base: {} for base in bases}
    for check, flag in zip(report["Check"], report["Flag"]):
        if flag not in ("Warning", "Fail"):
            continue
        match = POSITION_PATTERN.match(str(check))
        if match and match.group(1) in flags:
            flags[match.group(1)][int(match.group(2))] = flag
    return flags


def draw_profile_column(axes, frequencies: dict[str, dict[int, pd.Series]],
                        boundary: int, title: str, show_ylabels: bool,
                        flags: dict[str, dict[int, str]] | None = None) -> None:
    """One state's per-position plot, one axes per base, stacked as in the report.

    The microRNA half is shaded, since it carries the whole finding. `flags`
    adds the report's Warning/Fail bands per base, as `mark_failed_positions`
    does in the tool's report, in this figure's flag colours.
    """
    # Drawn to the last position the coverage rule kept, not the longest sequence.
    width = max(int(series.notna()[::-1].idxmax())
                for by_label in frequencies.values()
                for series in by_label.values())
    for ax, base in zip(axes, BASES):
        ax.set_xlim(0.5, width + 0.5)
        ax.axvspan(boundary + 0.5, width + 0.5, color=audit_style.GRID,
                   alpha=0.55, zorder=0, linewidth=0)
        ax.axvline(boundary + 0.5, color=audit_style.INK_MUTED, linestyle="--",
                   linewidth=audit_style.LINE_RULE, zorder=1)
        for position, flag in (flags or {}).get(base, {}).items():
            if position > width:
                continue
            ax.axvspan(position - 0.5, position + 0.5,
                       color=audit_style.FLAG_COLORS[flag], alpha=0.5,
                       zorder=2, linewidth=0)
        # Class 1 under and wider, class 0 over and thinner, so both stay
        # visible where they agree.
        for label, series in sorted(frequencies[base].items()):
            ax.plot(series.index, series.values, color=LABEL_COLORS[label],
                    linewidth=PROFILE_LINE_WIDTHS[label], solid_capstyle="round",
                    zorder=4 - label, label=LABEL_NAMES[label])
        ax.set_ylim(0, PROFILE_YMAX)
        ax.set_yticks([0, 0.3, 0.6])
        if show_ylabels:
            ax.set_ylabel(base, rotation=0, ha="right", va="center",
                          fontsize=audit_style.FONT_LABEL, labelpad=YLABEL_PAD)
            ax.tick_params(axis="y", pad=YTICK_PAD)
        else:
            ax.tick_params(labelleft=False)

    axes[0].set_title(title, loc="center", fontsize=audit_style.FONT_LABEL,
                      fontweight="normal")
    axes[0].text(boundary - 1, PROFILE_YMAX * 0.96, "target site ", ha="right",
                 va="top", fontsize=audit_style.FONT_ANNOT,
                 color=audit_style.INK_SECONDARY)
    axes[0].text(boundary + 2, PROFILE_YMAX * 0.96, " microRNA", ha="left",
                 va="top", fontsize=audit_style.FONT_ANNOT,
                 color=audit_style.INK_SECONDARY)
    for ax in axes[:-1]:
        ax.tick_params(labelbottom=False)
    axes[-1].set_xlabel("Position in concatenated sequence")


# `va='center'` centres a text's layout box, which reserves room for a
# descender the grids never print. This shift, measured on a rendered cell at
# `audit_style.FONT_ANNOT`, puts the ink on the cell's centre.
CELL_TEXT_VOFFSET = -0.8  # points


def draw_flag_grid(ax, columns: list[tuple[str, str]],
                   flags: dict[str, dict[str, tuple[str, str]]]) -> None:
    """Panel b's upper rows: checks read by their flag alone, on the flag colours.

    Every cell also prints the flag's initial, so no verdict rests on colour.
    """
    text_transform = offset_copy(ax.transData, fig=ax.get_figure(),
                                 y=CELL_TEXT_VOFFSET, units="points")
    for x, (key, _) in enumerate(columns):
        for y, check in enumerate(FLAG_ROWS):
            flag, text = flags[key].get(check, ("Unknown", "-"))
            colour = FLAG_FILLS.get(flag, FLAG_FILLS["Unknown"])
            ax.add_patch(plt.Rectangle(
                (x - 0.5, y - 0.5), 1, 1, zorder=2, edgecolor="white",
                linewidth=audit_style.LINE_GAP, facecolor=colour))
            ax.text(x, y, text, ha="center", va="center", zorder=3,
                    fontsize=audit_style.FONT_ANNOT, color=ink_on(colour),
                    transform=text_transform)
    # A wider white rule before the first leakage row, where the unit changes.
    ax.axhline(len(INTEGRITY_CHECKS) - 0.5, color="white",
              linewidth=audit_style.LINE_RULE * 2.5, zorder=4)


def add_flag_key(ax) -> None:
    """The flag colours in one row under panel b's grid, Pass first, Unknown last.

    It keys panels c and d's bands too. Right-aligned with the grid, which ends
    at the page edge, because the key is wider than the grid.
    """
    from matplotlib.patches import Patch
    order = [*audit_style.FLAG_ORDER, "Unknown"]
    ax.legend(handles=[Patch(facecolor=FLAG_FILLS[flag], edgecolor="none",
                             label=flag) for flag in order],
              loc="upper right", bbox_to_anchor=(1.0, -0.03), ncol=len(order),
              frameon=False, fontsize=audit_style.FONT_TICK, handlelength=1.0,
              handleheight=1.0, handletextpad=0.4, columnspacing=1.0,
              borderpad=0.0, borderaxespad=0.0)


def draw_auroc_grid(ax, columns: list[tuple[str, str]],
                    flags: dict[str, dict[str, tuple[str, str]]],
                    scores: dict[str, dict[str, float]]) -> None:
    """Panel b's lower rows: each probe filled with its flag, printed with its value."""
    text_transform = offset_copy(ax.transData, fig=ax.get_figure(),
                                 y=CELL_TEXT_VOFFSET, units="points")
    for x, (key, _) in enumerate(columns):
        for y, check in enumerate(SCORE_ROWS):
            y += SCORE_ROW_OFFSET
            score = scores[key].get(check)
            if score is None or not np.isfinite(score):
                colour, text = NO_DATA_FILL, "-"
            else:
                colour, text = score_cell(score, flags[key].get(check, ("Unknown", ""))[0])
            ax.add_patch(plt.Rectangle(
                (x - 0.5, y - 0.5), 1, 1, zorder=2, edgecolor="white",
                linewidth=audit_style.LINE_GAP, facecolor=colour))
            ax.text(x, y, text, ha="center", va="center", zorder=3,
                    fontsize=audit_style.FONT_ANNOT, color=ink_on(colour),
                    transform=text_transform)


def frame_grid(ax, columns) -> None:
    """Axis treatment for panel b: the states head the columns from above."""
    ax.set_xlim(-0.5, len(columns) - 0.5)
    ax.set_ylim(GRID_EXTENT - 0.5, -0.5)
    ax.set_xticks(range(len(columns)))
    ax.set_xticklabels([label for _, label in columns])
    ax.xaxis.tick_top()
    rows = FLAG_ROWS + SCORE_ROWS
    positions = [*range(len(FLAG_ROWS)),
                 *(SCORE_ROW_OFFSET + y for y in range(len(SCORE_ROWS)))]
    ax.set_yticks([y + WRAPPED_LABEL_DROP * ("\n" in DISPLAY_NAMES[c])
                   for y, c in zip(positions, rows)])
    ax.set_yticklabels([DISPLAY_NAMES[c] for c in rows])
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)


def microrna_counts(frame: pd.DataFrame) -> pd.DataFrame:
    """Examples per microRNA in each class, one row per microRNA: panel a's points."""
    return (frame.groupby(MICRORNA)["label"].value_counts().unstack(fill_value=0)
            .reindex(columns=[0, 1], fill_value=0))


def draw_microrna_panel(axes, counts: dict[str, pd.DataFrame]) -> None:
    """Positive against negative examples per microRNA, one plot per state.

    The bias read from the microRNA's identity, which `gb-qc` does not compute:
    before the fix the points form a horizontal band (about the same number of
    negatives whatever the positives), after it they lie on the diagonal.
    """
    for ax, (key, title) in zip(axes, PROFILE_PANELS):
        table = counts[key]
        ax.plot([0, COUNT_MAX], [0, COUNT_MAX], color=audit_style.INK_MUTED,
                linestyle="--", linewidth=audit_style.LINE_RULE, zorder=1)
        ax.scatter(table[1], table[0], s=audit_style.MARKER_AREA,
                   color=audit_style.INK_SECONDARY, alpha=0.35, linewidth=0,
                   zorder=2, rasterized=True)
        ax.set_xscale("symlog", linthresh=COUNT_LINTHRESH)
        ax.set_yscale("symlog", linthresh=COUNT_LINTHRESH)
        ax.set_xlim(0, COUNT_MAX)
        ax.set_ylim(0, COUNT_MAX)
        ax.set_xticks(COUNT_TICKS)
        ax.set_yticks(COUNT_TICKS)
        # After the scale: setting one replaces the formatter.
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}"))
        ax.minorticks_off()
        ax.set_title(title, loc="center", fontsize=audit_style.FONT_LABEL,
                     fontweight="normal")
    axes[0].set_ylabel("Negatives per microRNA")
    axes[0].set_xlabel("Positives per microRNA")
    axes[1].tick_params(labelleft=False)


def centre_xlabel(axes) -> None:
    """Move the left plot's x label to the middle of the pair it is shared by."""
    left, right = axes[0].get_window_extent(), axes[-1].get_window_extent()
    axes[0].xaxis.label.set_x(((left.x0 + right.x1) / 2 - left.x0) / left.width)


def ink_extent(axes, renderer) -> Bbox:
    """The rectangle a set of axes actually draws in, decorations included.

    An axes with its frame off reports its layout cell rather than its ink, and
    the two key axes are mostly empty page.
    """
    boxes = []
    for ax in axes:
        if ax.axison:
            boxes.append(ax.get_tightbbox(renderer))
            continue
        for child in ax.get_children():
            if (child is ax.patch or child in ax.spines.values()
                    or child in (ax.xaxis, ax.yaxis) or not child.get_visible()):
                continue
            box = (child.get_tightbbox(renderer)
                   if hasattr(child, "get_tightbbox")
                   else child.get_window_extent(renderer))
            # An empty label's null bbox has width -inf and would take the page.
            if box is not None and box.width > 0 and box.height > 0:
                boxes.append(box)
    return Bbox.union(boxes)


def shift_text(subfigure, text, dx: float = 0.0, dy: float = 0.0) -> None:
    """Slide a subfigure-level label by `dx`, `dy` display units."""
    x, y = text.get_position()
    text.set_position((x + dx / subfigure.bbox.width,
                       y + dy / subfigure.bbox.height))


def stretch_profiles(fig, subfigure, profile_axes, floor: float,
                     ceiling: float) -> None:
    """Set the profiles between `ceiling` and `floor`, keeping their proportions.

    `floor` is met by the ink hanging under the bottom row (tick and axis
    labels), not by the axes box.
    """
    renderer = fig.canvas.get_renderer()
    last = profile_axes[-1, 0].get_window_extent()
    overhang = last.y0 - profile_axes[-1, 0].get_tightbbox(renderer).y0
    top = profile_axes[0, 0].get_window_extent().y1
    scale = (ceiling - floor - overhang) / (top - last.y0)
    for ax in profile_axes.ravel():
        box = ax.get_window_extent()
        y0, y1 = (ceiling - (top - y) * scale for y in (box.y0, box.y1))
        (_, a), (_, b) = subfigure.transSubfigure.inverted().transform(
            [[0.0, y0], [0.0, y1]])
        position = ax.get_position()
        ax.set_position([position.x0, a, position.width, b - a])


def place_legend(fig, subfigure, legend, xmid: float, y0: float) -> None:
    """Seat a frozen figure legend with its centre on `xmid` and its foot on `y0`.

    Set and re-measured, because `loc` adds a border pad matplotlib does not
    expose. The anchor is stored in subfigure fractions, not pixels: the figure
    is laid out at one dpi and saved at another.
    """
    for _ in range(2):
        box = legend.get_window_extent(fig.canvas.get_renderer())
        anchor = legend.get_bbox_to_anchor()
        legend.set_bbox_to_anchor(subfigure.transSubfigure.inverted().transform_bbox(
            Bbox.from_bounds(anchor.x0 + (xmid - (box.x0 + box.x1) / 2),
                             anchor.y0 + (y0 - box.y0),
                             anchor.width, anchor.height)))
        fig.draw_without_rendering()


def align_blocks(fig, top, bottom, profile_axes, supylabel, legend, top_axes,
                 top_panels) -> None:
    """Make the two halves of the figure the same block of page.

    The profiles fill the width of the block above, decorations on both sides
    counted (panel a's axis label, panel b's key). Constrained layout sizes the
    two subfigures independently and parks the `supylabel` far from panel c, so
    this is done by measurement. Panel letters are placed here too: a and b
    first, c and d after the profiles move. Called on a frozen layout.
    """
    renderer = fig.canvas.get_renderer()
    # Shrink the top row by the letters' overhang so they stay on the page,
    # then set the letters again.
    ceiling = ink_extent(top_axes, renderer).y1
    letters = audit_style.panel_letters(fig, top_panels, letters="ab")
    drop = max(letter.get_window_extent(renderer).y1 for letter in letters) - ceiling
    for letter in letters:
        letter.remove()
    for ax in top_axes:
        position = ax.get_position()
        ax.set_position([position.x0, position.y0, position.width,
                         position.height - drop / top.bbox.height])
    letters = audit_style.panel_letters(fig, top_panels, letters="ab")

    # The upper block's ink, labels and letters included (a subfigure's own
    # bbox is its page cell, not its ink).
    target = Bbox.union([ink_extent(top_axes, renderer),
                         *(letter.get_window_extent(renderer) for letter in letters)])

    # Room left of panel c: tick labels, base letters and the axis label.
    decoration = min(ax.get_tightbbox(renderer).x0 for ax in profile_axes[:, 0])
    lead = (profile_axes[0, 0].get_window_extent().x0 - decoration
            + supylabel.get_window_extent(renderer).width
            + SUPYLABEL_GAP * fig.dpi / 72)

    # Panels c and d share an x axis, so they stay equal in width.
    left = target.x0 + lead
    right = target.x1
    seam = (left + right) / 2

    gap = (profile_axes[0, 1].get_window_extent().x0
           - profile_axes[0, 0].get_window_extent().x1)
    spans = [(left, seam - gap / 2), (seam + gap / 2, right)]
    for row in profile_axes:
        for ax, (x0, x1) in zip(row, spans):
            # In the subfigure's coordinates, which axes positions are relative to.
            (a, _), (b, _) = bottom.transSubfigure.inverted().transform(
                [[x0, 0.0], [x1, 0.0]])
            position = ax.get_position()
            ax.set_position([a, position.y0, b - a, position.height])

    shift_text(bottom, supylabel,
               left - lead - supylabel.get_window_extent(renderer).x0)
    # Centred on the seam between c and d, not on the page; its foot stays where
    # the layout put it.
    place_legend(fig, bottom, legend, seam, legend.get_window_extent(renderer).y0)
    # Fit the profiles between the key (`LEGEND_GAP`) and the upper block
    # (`BLOCK_GAP`), leaving room for the letters and the states' titles.
    gap = LEGEND_GAP * fig.dpi / 72
    room = (letters[0].get_window_extent(renderer).height
            + audit_style.PANEL_LETTER_GAP * fig.dpi / 72)
    title = (profile_axes[0, 0].get_tightbbox(renderer).y1
             - profile_axes[0, 0].get_window_extent().y1)
    stretch_profiles(fig, bottom, profile_axes,
                     legend.get_window_extent(renderer).y1 + gap,
                     target.y0 - BLOCK_GAP * fig.dpi / 72 - room - title)

    # Re-centre the axis label on the rows, which have moved.
    middle = (profile_axes[0, 0].get_window_extent().y1
              + profile_axes[-1, 0].get_window_extent().y0) / 2
    box = supylabel.get_window_extent(renderer)
    shift_text(bottom, supylabel, dy=middle - (box.y0 + box.y1) / 2)

    # `panel_letters` does not measure the subfigure's axis label, so letter c
    # goes to that label's left edge, as to a y label's in other figures.
    letter_c, _ = audit_style.panel_letters(fig, list(profile_axes[0]), letters="cd")
    letter_c.set_x(fig.transFigure.inverted().transform(
        (supylabel.get_window_extent(renderer).x0, 0))[0])


# One folder per state, numbered so a listing is in publication order.
REPORT_FOLDERS = {
    "before": "1_zenodo13909173",
    "v101": "2_miRBench_1.0.1",
    "after": "3_miRBench_1.0.3",
}


def publish_reports(sources: dict, keys: list[str], out_dir: Path) -> Path:
    """Copy gb-qc's own HTML reports where they can be opened side by side.

    Copied, not symlinked, so a superseded run cannot leave a dead link.
    """
    root = out_dir / "reports"
    for key in keys:
        run, collection, dataset, _ = sources[key]
        base = run / "datasets" / collection / dataset
        for column_dir in sorted(base.glob(f"{SPLIT}/class/*/0_vs_1")):
            dest = root / REPORT_FOLDERS[key] / f"class_{column_dir.parent.name}"
            dest.mkdir(parents=True, exist_ok=True)
            for name in ("gb-qc-report.html", "gb-qc-report.csv"):
                if (column_dir / name).exists():
                    shutil.copy2(column_dir / name, dest / name)
            if (column_dir / "plots").is_dir():
                shutil.copytree(column_dir / "plots", dest / "plots",
                                dirs_exist_ok=True)
        for report in sorted(base.glob("splits/*/split/**/gb-qc-report.html")):
            dest = root / REPORT_FOLDERS[key] / f"split_{report.parents[3].name}"
            dest.mkdir(parents=True, exist_ok=True)
            shutil.copy2(report, dest / report.name)
            for sibling in report.parent.glob("*.csv"):
                shutil.copy2(sibling, dest / sibling.name)
    return root


def write_index(root: Path, columns: list[tuple[str, str]],
                flags: dict[str, dict[str, tuple[str, str]]],
                scores: dict[str, dict[str, float]]) -> Path:
    """Panel b's two grids as an HTML page, coloured as the figure is.

    Each column heading links to that state's reports.
    """
    parts = ["<!doctype html><meta charset='utf-8'>",
             "<title>miRBench history - gb-qc reports</title>",
             "<style>body{font:14px/1.5 system-ui,sans-serif;margin:2rem;"
             "max-width:60rem}table{border-collapse:collapse;margin-bottom:1rem}"
             "td,th{padding:.35rem .6rem;text-align:center;border:1px solid #fff}"
             "th.check{text-align:right;background:#f4f4f2;font-weight:normal}"
             "td.cell{font-variant-numeric:tabular-nums}"
             "h2{font-size:1rem;margin:1.5rem 0 .4rem}"
             "p.note{color:#52514e;max-width:44rem}a{color:inherit}</style>",
             "<h1>AGO2_eCLIP_Manakov2022, every released state</h1>",
             f"<p class='note'>{html.escape(SEQ_COLUMN)} view of the "
             f"{html.escape(SPLIT)} split, as <code>gb-qc</code> reports it. "
             "Each column heading links to that state's reports, which carry "
             "every sequence column and all four bases.</p>"]

    def heading_row() -> str:
        cells = ["<tr><th></th>"]
        for key, label in columns:
            folder = REPORT_FOLDERS[key]
            cells.append(f"<th><a href='{folder}/'>"
                         f"{html.escape(label.replace(chr(10), ' '))}</a></th>")
        return "".join(cells) + "</tr>"

    parts.append("<h2>Checks read here by their flag alone</h2>")
    parts.append("<p class='note'>Leakage returns a percentage too, but any "
                 "overlap at all is already a Warning, so the flag says "
                 "almost everything the number would; its exact reading is "
                 "in the linked report.</p><table>")
    parts.append(heading_row())
    for check in FLAG_ROWS:
        parts.append(f"<tr><th class='check'>{html.escape(check)}</th>")
        for key, _ in columns:
            flag, text = flags[key].get(check, ("Unknown", "-"))
            colour = mcolors.to_hex(FLAG_FILLS.get(flag, FLAG_FILLS["Unknown"]))
            ink = mcolors.to_hex(ink_on(colour))
            parts.append(f"<td class='cell' style='background:{colour};"
                         f"color:{ink}' title='{html.escape(flag)}'>"
                         f"{html.escape(text)}</td>")
        parts.append("</tr>")
    parts.append("</table>")

    parts.append("<h2>The six probes, by flag and value</h2>")
    parts.append(f"<p class='note'>Each cell is filled with its flag and shows "
                 f"its AUROC; Warning is above "
                 f"{audit_style.AUROC_WARNING_THRESHOLD:.2f} and Fail above "
                 f"{audit_style.AUROC_FAIL_THRESHOLD:.2f}.</p><table>")
    parts.append(heading_row())
    for check in SCORE_ROWS:
        parts.append(f"<tr><th class='check'>{html.escape(check)}</th>")
        for key, _ in columns:
            score = scores[key].get(check)
            flag = flags[key].get(check, ("Unknown", "-"))[0]
            if score is None or not np.isfinite(score):
                colour, text = mcolors.to_hex(NO_DATA_FILL), "-"
            else:
                # Through score_cell, so this page and panel b cannot differ.
                fill, text = score_cell(score, flag)
                colour = mcolors.to_hex(fill)
            ink = mcolors.to_hex(ink_on(colour))
            parts.append(f"<td class='cell' style='background:{colour};"
                         f"color:{ink}' title='{html.escape(flag)}'>"
                         f"{html.escape(text)}</td>")
        parts.append("</tr>")
    parts.append("</table>")

    listing = ["<h2>Reports</h2><ul>"]
    for key, label in columns:
        listing.append(f"<li>{html.escape(label.replace(chr(10), ' '))}<ul>")
        folder = root / REPORT_FOLDERS[key]
        for report in sorted(folder.glob("*/gb-qc-report.html")):
            rel = report.relative_to(root)
            listing.append(f"<li><a href='{rel}'>{html.escape(report.parent.name)}</a></li>")
        listing.append("</ul></li>")
    listing.append("</ul>")
    parts.extend(listing)

    path = root / "index.html"
    path.write_text("\n".join(parts) + "\n", encoding="utf-8")
    return path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before_run", type=Path)
    parser.add_argument("after_run", type=Path)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--after-collection", default="miRBench")
    parser.add_argument("--before-collection", default="miRBench_history")
    parser.add_argument("--before-datasets", type=Path,
                        default=Path(__file__).resolve().parents[1] / "datasets")
    parser.add_argument("--after-datasets", type=Path,
                        default=REPO_ROOT / "datasets")
    args = parser.parse_args()

    sources = {
        "before": (args.before_run, args.before_collection, BEFORE,
                   args.before_datasets),
        "v101": (args.before_run, args.before_collection, MIRBENCH_101,
                 args.before_datasets),
        "after": (args.after_run, args.after_collection, DATASET,
                  args.after_datasets),
    }
    reports = {key: load_report(report_path(run, collection, dataset, SPLIT))
               for key, (run, collection, dataset, _) in sources.items()}
    if reports["before"] is None or reports["after"] is None:
        print("both the before and after runs are required", file=sys.stderr)
        return 1

    # Per state: each check's flag and cell text, and the probe scores. A check
    # with no score prints its flag's initial.
    flags: dict[str, dict[str, tuple[str, str]]] = {}
    scores: dict[str, dict[str, float]] = {}
    for key, report in reports.items():
        if report is None:
            continue
        cells, values = {}, {}
        for check, row in check_table(report).iterrows():
            flag, score = str(row["Flag"]), row["AU-ROC"]
            cells[check] = (flag, flag[0] if pd.isna(score) else f"{score:.3f}")
            if not pd.isna(score):
                values[check] = float(score)
        run, collection, dataset, _ = sources[key]
        for check_name, test_split in LEAKAGE_CHECKS:
            found = leakage(run, collection, dataset, test_split)
            if found:
                flag = found[0]
                cells[check_name] = (flag, flag[0])
        flags[key] = cells
        scores[key] = values

    # Panel a's counts and the table's microRNA AUROC, for every state; two
    # columns per split are enough.
    counts: dict[str, pd.DataFrame] = {}
    aurocs: dict[str, float] = {}
    for key, (_, collection, dataset, root) in sources.items():
        train, test = (pd.read_csv(split_path(root, collection, dataset, split),
                                   usecols=[MICRORNA, "label"])
                       for split in (SPLIT, "test"))
        counts[key] = microrna_counts(train)
        aurocs[key] = guide_auroc_held_out(train, test)

    audit_style.apply_style()
    # No tight bbox on save (audit_style pins savefig.bbox to None): the figure
    # keeps its fixed width, so everything must fit the layout's rectangles.
    fig = plt.figure(figsize=(audit_style.FIGURE_WIDTH, FIGURE_HEIGHT), dpi=SAVE_DPI,
                     layout="constrained")
    # Subfigures, not one gridspec: the grids and the profiles need very
    # different room for labels.
    top, bottom = fig.subfigures(2, 1, height_ratios=[1.0, PROFILE_SHARE])
    profile_axes = bottom.subplots(len(BASES), 2, sharex=True, sharey=True)

    for column, (key, label) in enumerate(PROFILE_PANELS):
        _, collection, dataset, root = sources[key]
        frame = pd.read_csv(split_path(root, collection, dataset, SPLIT))
        # The target site's width, read from the data.
        boundary = int(frame[SEQ_COLS[0]].astype(str).str.len().max())
        draw_profile_column(profile_axes[:, column], positional_frequencies(frame),
                            boundary, label, show_ylabels=column == 0,
                            flags=position_flags(reports[key], BASES))
    supylabel = bottom.supylabel("Frequency of base", fontsize=audit_style.FONT_LABEL)
    handles, labels = profile_axes[0, 0].get_legend_handles_labels()
    # Under the panels, by the shared x axis; `align_blocks` re-centres it once
    # the panels have their final width.
    legend = bottom.legend(handles[:2], labels[:2], loc="outside lower center", ncol=2,
                        fontsize=audit_style.FONT_TICK, handlelength=1.4,
                        columnspacing=1.0, borderpad=0.0, title="Class",
                        title_fontsize=audit_style.FONT_TICK)

    drawn = [entry for entry in SERIES if entry[0] in flags]
    # A narrow grid (three columns) with its key under it; panel a's two plots
    # take the rest of the row.
    *ax_a, ax_grid = top.subplots(
        1, 3, width_ratios=[PANEL_A_COLUMN, PANEL_A_COLUMN, 1])
    ax_a[1].sharex(ax_a[0])
    ax_a[1].sharey(ax_a[0])
    draw_flag_grid(ax_grid, drawn, flags)
    draw_auroc_grid(ax_grid, drawn, flags, scores)
    frame_grid(ax_grid, drawn)
    add_flag_key(ax_grid)
    draw_microrna_panel(ax_a, counts)
    # Lay out once, then freeze, so the positions measured below stay put.
    fig.draw_without_rendering()
    fig.set_layout_engine("none")
    centre_xlabel(ax_a)
    align_blocks(fig, top, bottom, profile_axes, supylabel, legend, [*ax_a, ax_grid],
                 [ax_a[0], ax_grid])

    args.output_dir.mkdir(parents=True, exist_ok=True)
    basename = M.stem("mirbench_history")
    stem = args.output_dir / basename
    # save_figure enforces the paper's limits: page depth, lettering band,
    # clipped ink and text over text.
    audit_style.save_figure(fig, args.output_dir, basename, dpi=SAVE_DPI)

    rows = []
    for key, label in SERIES:
        if key not in flags:
            continue
        _, collection, dataset, _ = sources[key]
        entry = {"release": label.replace("\n", " "), "collection": collection,
                 "dataset_name": dataset, "split": SPLIT,
                 "sequence_column": SEQ_COLUMN,
                 "per-position flagged base": strongest_base(reports[key])}
        for check, (flag, text) in flags[key].items():
            entry[check] = text
            entry[f"{check} (flag)"] = flag
        entry["microRNA identity AUROC (train rates, test)"] = f"{aurocs[key]:.3f}"
        rows.append(entry)
    table = pd.DataFrame(rows)
    # The figure's own table, under the figure's stem.
    table_path = args.output_dir / f"{basename}.csv"
    table.to_csv(table_path, index=False)

    reports_root = publish_reports(sources, [key for key, _ in drawn],
                                   args.output_dir)
    index = write_index(reports_root, drawn, flags, scores)

    print(f"wrote {stem}.pdf, {stem}.png and {table_path.name}")
    print(f"reports: {index}")
    shown = ["release"] + [c for c in table.columns
                           if c not in ("release", "collection", "dataset_name",
                                        "split", "sequence_column")
                           and not c.endswith("(flag)")]
    print(table[shown].to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
