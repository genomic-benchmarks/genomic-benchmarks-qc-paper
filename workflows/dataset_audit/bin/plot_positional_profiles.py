#!/usr/bin/env python3
"""
Plot per-position probe AUROC along the sequence (Figure 3, Supplementary Figure 3).

The supplementary figure draws every dataset flagged (Warning or Fail) on the
per-position nucleotide content check; Figure 3 compares families built the same
way. Each panel's peak is checked against the aggregate the flag was set from (the
tool's maximum over all position, base pairs). Only the 5' scan is drawn: at
constant length the 3' scan is the same tests read from the other end (verified
identical), and every flagged dataset is flagged on the 5' one. A panel ends at the
last scored position; datasets whose lengths vary are scanned only part-way
(`human_enhancers_ensembl` to 361 of 573) and marked `*`.

Usage:
    plot_positional_profiles.py <combined_csv> <combined_full_csv> <output_dir>
        --annotations FILE [FILE ...] [--reference-split train]

Arguments:
    combined_csv:      combined_classes_results.csv - the aggregate flags, which
                       decide which datasets are drawn
    combined_full_csv: combined_classes_results_full.csv - the per-position
                       breakdown the profiles are drawn from
    output_dir:        directory to save the figure into
    --annotations:     *_annotations.tsv files from parse_dataset_annotations.py,
                       which is where the per-dataset sequence lengths come from
"""

import re
import sys
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

from audit_style import (
    apply_style, save_figure, draw_thresholds, collection_colors,
    AUROC_THRESHOLDS, AUROC_WARNING_THRESHOLD, INK_PRIMARY, INK_SECONDARY, INK_MUTED,
    FIGURE_WIDTH, FONT_ANNOT, FONT_SMALL, FONT_TICK, LINE_RULE, MARKER_AREA,
    GRID, set_panel_title, align_titles, text_width_inches,
)

# File stems come from the registry, common/bin/manuscript_items.py (bin/ symlink).
import manuscript_items as M  # noqa: E402

# Archived runs spell the dataset column two ways; normalised on read.
from check_names import canonicalize  # noqa: E402

# The check whose shape this figure unpacks, and the flags that get a panel.
POSITION_CHECK_NAME = "Per position nucleotide content"
FLAGGED = ("Warning", "Fail")

# "Per position nucleotide content - A position 17". The reverse scan is matched
# only to be excluded, in both spellings archived runs use ("Per reverse position"
# and "Per position reversed").
POSITION_BREAKDOWN = re.compile(
    r"^Per (?P<reverse_old>reverse )?position(?P<reverse_new> reversed)? "
    r"nucleotide content - (?P<base>[ACGT]) position (?P<pos>\d+)$")

# Three, not four: at 8 pt a quarter-width panel cannot hold
# `poly_a_chlamydomonas_reinhardtii` on two lines, and wrap_title refuses.
COLUMNS = 3
# Line spacing as a multiple of the type size; the vertical stack is measured in it.
LINE_PITCH = 1.25
Y_LIMITS = (0.5, 0.85)
Y_TICKS = [0.5, 0.6, 0.7, 0.8]

# Named because the title-width check needs the panel width before any panel exists.
LEFT_MARGIN = 0.052
RIGHT_MARGIN = 0.988
WSPACE = 0.22


def dataset_shapes(annotation_files):
    """
    Per dataset: (min length, max length, number of sequence columns).

    The tool numbers positions continuously across sequence columns, so a
    two-column dataset has no single 5'-to-3' axis.
    """
    shapes = {}
    for path in sorted(annotation_files):
        table = pd.read_csv(path, sep="\t")
        for _, row in table.iterrows():
            low, high = row["min_seq_length"], row["max_seq_length"]
            if pd.notna(low) and pd.notna(high):
                shapes[row["dataset_name"]] = (int(low), int(high),
                                          int(row.get("n_seq_columns") or 1))
    return shapes


def forward_profiles(results, split):
    """
    Per dataset: the strongest base at each 5'-scan position.

    Returns {dataset: DataFrame indexed by position with columns au_roc, base}. Its
    maximum is the number the flag was set from, as the tool reduces the check.
    """
    rows = results[results["split"] == split].copy()
    parsed = rows["check"].str.extract(POSITION_BREAKDOWN)
    keep = parsed["pos"].notna() & parsed["reverse_old"].isna() & parsed["reverse_new"].isna()
    rows = rows[keep & rows["au_roc"].notna()]
    rows = rows.assign(position=parsed.loc[rows.index, "pos"].astype(int),
                       base=parsed.loc[rows.index, "base"])

    profiles = {}
    for dataset, group in rows.groupby("dataset_name"):
        strongest = group.loc[group.groupby("position")["au_roc"].idxmax()]
        profiles[dataset] = (strongest.set_index("position")[["au_roc", "base"]]
                             .sort_index())
    return profiles


def wrap_title(text, width):
    """
    Break a dataset name at an underscore over at most two lines to fit `width`
    inches; exit if it cannot.
    """
    if text_width_inches(text, FONT_SMALL) <= width:
        return text
    parts = text.split("_")
    # Break as late as possible, so the second line stays short.
    for cut in range(len(parts) - 1, 0, -1):
        head, tail = "_".join(parts[:cut]) + "_", "_".join(parts[cut:])
        if max(text_width_inches(line, FONT_SMALL)
               for line in (head, tail)) <= width:
            return f"{head}\n{tail}"
    raise SystemExit(f"'{text}' does not fit a {width:.2f} in panel on two lines; "
                     "use fewer columns")


def draw_panel(ax, panel, color, first_column, bottom_of_column):
    """One small multiple: probe AUROC against 5'-scan position."""
    profile = panel["profile"]
    window = panel["window"]

    ax.plot(profile.index, profile["au_roc"].values, color=color,
            linewidth=0.6, solid_capstyle="round")
    ax.axvline(panel["peak"], color=INK_MUTED, linestyle=":",
               linewidth=LINE_RULE, zorder=0)
    draw_thresholds(ax, AUROC_THRESHOLDS, label=False)

    # Padding, because a peak at position 1 would hide in the y-axis spine.
    pad = max(1.0, window * 0.012)
    ax.set_xlim(1 - pad, window + pad)
    ax.set_ylim(*Y_LIMITS)
    ax.set_yticks(Y_TICKS)
    # Both x ticks sit on an edge; centred, their labels would hang half outside.
    ax.set_xticks([1, window])
    ax.set_xticklabels(["1", f"{window:,}"], fontsize=FONT_SMALL)
    for label, alignment in zip(ax.get_xticklabels(), ("left", "right")):
        label.set_horizontalalignment(alignment)
    ax.tick_params(axis="y", labelsize=FONT_SMALL, labelleft=first_column)
    if first_column:
        ax.set_ylabel("Probe AUROC", fontsize=FONT_ANNOT, labelpad=1.5)
    if bottom_of_column:
        ax.set_xlabel("Position from 5′ end (nt)", fontsize=FONT_ANNOT, labelpad=1.5)

    # The peak label goes in the top corner away from the peak.
    on_the_left = panel["peak"] < window / 2
    ax.text(0.97 if on_the_left else 0.03, 0.93,
            f"{panel['base']}{panel['peak']}   {panel['auroc']:.2f}",
            transform=ax.transAxes, ha="right" if on_the_left else "left",
            va="top", fontsize=FONT_SMALL, color=INK_SECONDARY)

    # Bottom-aligned, so one- and two-line titles share a baseline.
    ax.set_title(panel["title"], loc="left", pad=2.5, va="bottom",
                 fontsize=FONT_SMALL, fontweight="normal", color=INK_PRIMARY,
                 linespacing=1.15)


# ---------------------------------------------------------------------------
# The main figure: the same profiles, two families of datasets built the same way.
# A coordinate shared across six plant species is a property of how the windows
# were cut; a peak at a TATA box's usual distance from the TSS is a genuine motif,
# which the shared coordinate still turns into a single position.
# ---------------------------------------------------------------------------

# Membership is named, not derived: the coincidence is the finding. Every name is
# asserted to be in the flagged set, so a re-run that stops flagging one fails
# here instead of quietly dropping a curve.
ANCHOR_FAMILIES = (
    {
        "key": "poly_a",
        "align": "absolute",
        "xlabel": "Position from 5′ end (nt)",
        # Both panels show 100 nt around their peaks; outside, every curve is flat
        # (Supplementary Figure 3 draws the whole windows). Each note and the
        # caption state the crop.
        "xlim": (250, 350),
        "tolerance": 0,
        "subsets": {
            "poly_a_arabidopsis_thaliana": "",
            "poly_a_chlamydomonas_reinhardtii": "",
            "poly_a_medicago_truncatula": "",
            "poly_a_oryza_sativa_indica_group": "",
            "poly_a_oryza_sativa_japonica_group": "",
            "poly_a_trifolium_pratense": "",
        },
        "style": "single",
    },
    {
        "key": "promoter",
        # Aligned on the TSS: GUE cut the 300 nt windows from 249 nt upstream to
        # 50 nt downstream of the EPDnew TSS (DNABERT-2, appendix), so it is
        # position 250. The 70 nt `core_promoter_detection` windows peak on the
        # same coordinates (Supplementary Figure 3), and each `all` subset is the
        # union of the other two, nine tenths non-TATA; neither is drawn.
        "align": "tss",
        "tss": {"promoter_detection_300": 250},
        "xlabel": "Position relative to the TSS (nt)",
        "zero_label": "TSS",
        # The same 100 nt span as the poly(A) panel.
        "xlim": (-60, 40),
        "tolerance": 0,
        "subsets": {
            "promoter_detection_300_notata": "non-TATA",
            "promoter_detection_300_tata": "TATA",
        },
        "style": "subset",
    },
)

# Line style, not colour, tells panel b's subsets apart: every colour means a collection.
SUBSET_STYLES = {"non-TATA": (":", 0.7), "TATA": ("-", 0.9)}

# Up to 1.0, so no curve runs through the two-line note at the top of each panel.
ANCHOR_Y_LIMITS = (0.5, 1.0)
ANCHOR_Y_TICKS = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
# How far a dotted peak line rises past the highest peak, in AUROC; it stops short
# of the note.
PEAK_LINE_OVERSHOOT = 0.02


def aligned_family(family, panels_by_dataset):
    """One family's curves on a common x axis, with the measured peak offsets.

    Returns (curves, offsets): curves carry the shifted positions; offsets maps
    each subset to the aligned coordinate its members peak on.
    """
    members = [panels_by_dataset[name] for name in family["subsets"]]

    curves = []
    for panel in members:
        if family["align"] == "absolute":
            origin = 0
        else:
            matches = [p for p in family["tss"] if panel["dataset_name"].startswith(p)]
            if len(matches) != 1:
                raise SystemExit(
                    f"{panel['dataset_name']} matches {len(matches)} TSS windows "
                    f"in family '{family['key']}'; each dataset needs exactly one")
            origin = family["tss"][matches[0]]
        curves.append({
            "panel": panel,
            "subset": family["subsets"][panel["dataset_name"]],
            "x": panel["profile"].index.to_numpy() - origin,
            "y": panel["profile"]["au_roc"].to_numpy(),
            "peak": panel["peak"] - origin,
        })

    # Members of a subset must peak together: each is checked against the subset's
    # median, not zero (where a promoter subset sits against the TSS is the
    # finding).
    offsets = {}
    for subset in dict.fromkeys(curve["subset"] for curve in curves):
        members = [curve for curve in curves if curve["subset"] == subset]
        middle = float(np.median([curve["peak"] for curve in members]))
        worst = max(abs(curve["peak"] - middle) for curve in members)
        if worst > family["tolerance"]:
            named = ", ".join(f"{curve['panel']['dataset_name']} at {curve['peak']:+g}"
                              for curve in members)
            raise SystemExit(
                f"family '{family['key']}'{f', subset {subset!r}' if subset else ''}: "
                f"a peak sits {worst:g} nt off the coordinate this family is drawn on "
                f"the claim of, over its {family['tolerance']} nt tolerance - {named}. "
                "The figure says these datasets peak together; they no longer do.")
        offsets[subset] = middle
    return curves, offsets


def draw_anchor_panel(ax, letter, family, curves, offsets, colors):
    """One family: every member's profile on the family's common coordinate."""
    for curve in curves:
        color = (colors[curve["panel"]["collection"]]
                 if family["style"] != "single"
                 else colors[curves[0]["panel"]["collection"]])
        style, width = SUBSET_STYLES.get(curve["subset"], ("-", 0.7))
        ax.plot(curve["x"], curve["y"], color=color, linestyle=style,
                linewidth=width, solid_capstyle="round", zorder=3)
        ax.scatter([curve["peak"]], [curve["panel"]["auroc"]], s=MARKER_AREA,
                   color=color, linewidths=0, zorder=4)

    top = max(curve["panel"]["auroc"] for curve in curves) + PEAK_LINE_OVERSHOOT
    for offset in offsets.values():
        ax.plot([offset, offset], [ANCHOR_Y_LIMITS[0], top], color=INK_MUTED,
                linestyle=":", linewidth=LINE_RULE, zorder=0)

    if family.get("xlim"):
        ax.set_xlim(*family["xlim"])
    else:
        span = max(curve["x"].max() for curve in curves)
        low = min(curve["x"].min() for curve in curves)
        pad = max(1.0, (span - low) * 0.012)
        ax.set_xlim(low - pad, span + pad)
    if family.get("zero_label"):
        # Name the landmark on its tick.
        ax.xaxis.set_major_formatter(FuncFormatter(
            lambda value, _: family["zero_label"] if value == 0 else signed(value)))
    ax.set_ylim(*ANCHOR_Y_LIMITS)
    ax.set_yticks(ANCHOR_Y_TICKS)
    # After the limits, which place the labels; on the left, as the peaks and
    # panel b's key take the right.
    draw_thresholds(ax, AUROC_THRESHOLDS, label_x=0.015, ha="left")
    ax.tick_params(labelsize=FONT_TICK)
    ax.set_ylabel("Probe AUROC", fontsize=FONT_ANNOT, labelpad=1.5)
    ax.set_xlabel(family["xlabel"], fontsize=FONT_ANNOT, labelpad=1.5)
    set_panel_title(ax, letter)
    ax.grid(axis="y", alpha=0.5)
    ax.set_axisbelow(True)
    return ax


def anchor_note(family, curves, offsets):
    """A panel's note, from the measured values."""
    windows = sorted({curve["panel"]["window"] for curve in curves})
    window_text = " and ".join(f"{w:,}" for w in windows) + " nt"
    peak_bases = sorted({f"{c['panel']['base']}" for c in curves})

    if family["key"] == "poly_a":
        species = len(curves)
        peak = next(iter(offsets.values()))
        return (f"{species} species, {window_text} windows, cropped\n"
                f"all peak on {peak_bases[0]} at position {peak:g}")
    return (f"{window_text} windows, cropped\n"
            f"TATA peaks at {signed(offsets['TATA'])}, "
            f"non-TATA at {signed(offsets['non-TATA'])}")


def signed(value):
    """A coordinate as the axis prints it, with a true minus sign."""
    return f"{value:g}".replace("-", "−")


def draw_anchor_figure(panels, colors, output_path):
    """The main figure: two construction-defined anchors, side by side."""
    panels_by_dataset = {panel["dataset_name"]: panel for panel in panels}
    missing = [name for family in ANCHOR_FAMILIES for name in family["subsets"]
               if name not in panels_by_dataset]
    if missing:
        raise SystemExit(
            "The main figure names datasets that this run does not flag on "
            f"'{POSITION_CHECK_NAME}': {', '.join(missing)}. Either the check has "
            "changed or the corpus has; the figure claims these are flagged, so "
            "it must not be drawn from a run where they are not.")

    apply_style()
    # One row in inches: letters above, tick and axis labels below. No collection
    # key: each panel is one collection, named in the caption.
    PANEL_H = 1.9
    TOP_IN = 0.27
    BOTTOM_IN = 0.40
    columns = len(ANCHOR_FAMILIES)
    height = TOP_IN + PANEL_H + BOTTOM_IN
    fig = plt.figure(figsize=(FIGURE_WIDTH, height))
    # The gap between the panels holds the right one's y tick labels.
    grid = fig.add_gridspec(1, columns, left=0.075, right=0.985,
                            top=1 - TOP_IN / height, bottom=BOTTOM_IN / height,
                            wspace=0.18)

    for index, family in enumerate(ANCHOR_FAMILIES):
        curves, offsets = aligned_family(family, panels_by_dataset)
        ax = draw_anchor_panel(fig.add_subplot(grid[0, index]),
                               "abc"[index], family, curves, offsets, colors)
        if index:
            # The axis label is the left panel's; both share the scale.
            ax.set_ylabel("")
        # The note goes in the top corner away from the peaks.
        on_the_left = np.mean([curve["peak"] for curve in curves]) < np.mean(ax.get_xlim())
        ax.text(0.98 if on_the_left else 0.02, 0.95, anchor_note(family, curves, offsets),
                transform=ax.transAxes, ha="right" if on_the_left else "left",
                va="top", fontsize=FONT_SMALL, color=INK_SECONDARY)
        if family["style"] == "subset":
            handles = [Line2D([], [], color=colors[curves[0]["panel"]["collection"]],
                              linestyle=SUBSET_STYLES[s][0],
                              linewidth=SUBSET_STYLES[s][1])
                       for s in SUBSET_STYLES]
            # At the right edge, midway between the two threshold rules: away from
            # the peaks every curve stays under the Warning rule, so that band is
            # empty by construction.
            midway = sum(value for value, _ in AUROC_THRESHOLDS) / len(AUROC_THRESHOLDS)
            ax.legend(handles, list(SUBSET_STYLES), loc="center right",
                      # x in axes fraction, y in data: the anchor is a threshold.
                      bbox_to_anchor=(1.0, midway),
                      bbox_transform=ax.get_yaxis_transform(),
                      fontsize=FONT_SMALL, handlelength=1.1, borderpad=0.2,
                      labelspacing=0.25, handletextpad=0.4, frameon=True,
                      framealpha=0.9, edgecolor=GRID, facecolor="white")

    fig.canvas.draw()
    align_titles(fig)
    save_figure(fig, output_path, M.stem("positional_anchors"))


def main():
    parser = argparse.ArgumentParser(
        description="Plot per-position probe AUROC profiles",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("combined_csv",
                        help="combined_classes_results.csv from the dataset_qc pipeline")
    parser.add_argument("combined_full_csv",
                        help="combined_classes_results_full.csv from the dataset_qc pipeline")
    parser.add_argument("output_dir", help="Directory to save the figure into")
    parser.add_argument("--annotations", nargs="+", required=True,
                        help="*_annotations.tsv files from parse_dataset_annotations.py")
    parser.add_argument("--reference-split", default="train",
                        help="Split the profiles are read from (default: train)")
    args = parser.parse_args()

    output_path = Path(args.output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    split = args.reference_split

    aggregate = canonicalize(pd.read_csv(args.combined_csv))
    flagged = aggregate[(aggregate["split"] == split)
                        & (aggregate["check"] == POSITION_CHECK_NAME)
                        & (aggregate["flag"].isin(FLAGGED))]
    if flagged.empty:
        raise SystemExit(f"No dataset is flagged on '{POSITION_CHECK_NAME}' "
                         f"in split '{split}'; nothing to plot")

    # Colours over the whole corpus, so they do not depend on which datasets are flagged.
    colors = collection_colors(aggregate["collection"].unique())
    shapes = dataset_shapes(Path(f) for f in args.annotations)
    profiles = forward_profiles(canonicalize(pd.read_csv(args.combined_full_csv)), split)

    panels = []
    for row in flagged.itertuples():
        profile = profiles.get(row.dataset_name)
        if profile is None or profile.empty:
            raise SystemExit(f"{row.dataset_name} is flagged on '{POSITION_CHECK_NAME}' "
                             "but carries no per-position breakdown; "
                             "combined_classes_results_full.csv is incomplete")
        peak = int(profile["au_roc"].idxmax())
        auroc = float(profile["au_roc"].max())
        # The tool's aggregate is the maximum over all (position, base) pairs; a
        # mismatch means the two tables are not from the same run.
        if not np.isclose(auroc, row.au_roc, atol=5e-4):
            raise SystemExit(
                f"{row.dataset_name}: per-position maximum {auroc:.4f} does not match "
                f"the aggregate {row.au_roc:.4f} the flag was set from")

        window = int(profile.index.max())
        low, high, columns = shapes.get(row.dataset_name, (None, None, 1))
        if columns > 1:
            raise SystemExit(
                f"{row.dataset_name} has {columns} sequence columns, whose positions the "
                "tool numbers continuously; the x axis would be a concatenation, "
                "not a position from the 5′ end. Split the panel per column before "
                "plotting it.")
        varies = low is not None and low != high
        panels.append(dict(
            dataset_name=row.dataset_name, collection=row.collection,
            title=f"{row.dataset_name}*" if varies else row.dataset_name,
            profile=profile, window=window, peak=peak, auroc=auroc,
            base=profile.loc[peak, "base"], varies=varies))
        print(f"{row.dataset_name:42s} window {window:5d} of {high} nt, peak "
              f"{panels[-1]['base']}{peak} AUROC {auroc:.3f}, "
              f"median {profile['au_roc'].median():.3f}, "
              f"{(profile['au_roc'] > AUROC_WARNING_THRESHOLD).sum()} positions "
              f"above {AUROC_WARNING_THRESHOLD}", file=sys.stderr)

    # By collection, then name, so datasets built the same way (the six poly(A)
    # species, the three promoter windows) sit together; an AUROC ranking scatters them.
    panels.sort(key=lambda panel: (panel["collection"], panel["dataset_name"]))
    rows = -(-len(panels) // COLUMNS)

    # matplotlib clips a title wider than its panel rather than wrapping it.
    panel_width = ((RIGHT_MARGIN - LEFT_MARGIN) * FIGURE_WIDTH / COLUMNS
                   / (1 + WSPACE * (COLUMNS - 1) / COLUMNS))
    for panel in panels:
        panel["title"] = wrap_title(panel["title"], panel_width)

    apply_style()
    # Stacked in inches, bottom up; the canvas is whatever it adds up to. The row
    # gap holds one row's x tick labels and the next row's two-line titles; the
    # band under the grid holds the x axis labels and, below them, the collection
    # key. Only the panel depth is a choice: the 0.6 and 0.7 rules must stay apart.
    PANEL_H = 0.49
    TITLE_LINES = 2
    TITLE_PITCH = 1.15          # `set_title(linespacing=...)` below
    ROW_GAP = (FONT_SMALL * LINE_PITCH / 72.0
               + TITLE_LINES * FONT_SMALL * TITLE_PITCH / 72.0
               + 0.06)
    TOP_IN = TITLE_LINES * FONT_SMALL * TITLE_PITCH / 72.0 + 0.04
    LEGEND_H = 0.26             # one row of collection names, and white over it
    BOTTOM_IN = (FONT_SMALL * LINE_PITCH / 72.0
                 + FONT_ANNOT * LINE_PITCH / 72.0
                 + 0.05 + LEGEND_H)
    grid_h = rows * PANEL_H + (rows - 1) * ROW_GAP
    height = TOP_IN + grid_h + BOTTOM_IN

    fig = plt.figure(figsize=(FIGURE_WIDTH, height))
    grid = fig.add_gridspec(
        rows, COLUMNS,
        left=LEFT_MARGIN, right=RIGHT_MARGIN,
        top=1 - TOP_IN / height, bottom=BOTTOM_IN / height,
        hspace=ROW_GAP / PANEL_H, wspace=WSPACE)

    # The last row can be short, so each column labels the x axis on its own last panel.
    bottom_of_column = {index % COLUMNS: index for index in range(len(panels))}
    for index, panel in enumerate(panels):
        row, column = divmod(index, COLUMNS)
        draw_panel(fig.add_subplot(grid[row, column]), panel,
                   colors[panel["collection"]],
                   first_column=(column == 0),
                   bottom_of_column=(bottom_of_column[column] == index))

    present = sorted({panel["collection"] for panel in panels})
    handles = [Line2D([], [], color=colors[c], linewidth=1.2) for c in present]
    fig.legend(handles, present, loc="lower center", ncol=len(present),
               fontsize=FONT_ANNOT, handlelength=1.4, columnspacing=1.6,
               handletextpad=0.5, bbox_to_anchor=(0.5, 0.0))
    # The key has its own band, under the axis labels, not behind them.
    assert LEGEND_H > FONT_ANNOT * LINE_PITCH / 72.0

    save_figure(fig, output_path, M.stem("positional_profiles"))

    # Drawn here from the same profiles, so the main figure and its catalogue cannot
    # disagree on which datasets are flagged or where they peak.
    draw_anchor_figure(panels, colors, output_path)


if __name__ == "__main__":
    main()
