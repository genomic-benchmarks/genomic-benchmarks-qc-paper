#!/usr/bin/env python3
"""Build the threshold-sensitivity supplementary figure from the tables.

Run `build_threshold_grid.py` first. Style and the shipped flag thresholds come
from `common/bin/audit_style.py`; the grid's shipped row is checked against
those thresholds first. Colour is never the only signal: every stacked segment
deep enough prints its count, and the caption gives the rest.

Usage:
    plot_threshold_sensitivity.py <tables_dir> <figures_dir>
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Shared palette and type scale; bin/audit_style.py is a symlink to common/bin.
import audit_style as S

# File stem from the display-item registry, common/bin/manuscript_items.py
# (bin/manuscript_items.py is a symlink to it).
import manuscript_items as M  # noqa: E402

BASENAME = M.stem("threshold_sensitivity")

# Splits come from its own splitting function; panel b is the corpus with and
# without it.
GENERATED_SPLIT_COLLECTION = "mRNABench"


def check_shipped_thresholds(grid: pd.DataFrame) -> None:
    """Exit unless the grid's shipped row has audit_style's thresholds.

    `build_threshold_grid.py` keeps its own copy, to avoid importing matplotlib.
    """
    shipped = grid[grid["is_shipped"]]
    if len(shipped) != 1:
        sys.exit(f"threshold_grid.csv marks {len(shipped)} rows as shipped; expected 1.")
    row = shipped.iloc[0]
    expected = {
        "probe_warning": S.AUROC_WARNING_THRESHOLD,
        "probe_fail": S.AUROC_FAIL_THRESHOLD,
        "leakage_fail_pct": S.LEAKAGE_FAIL_THRESHOLD,
    }
    drifted = {name: (float(row[name]), value) for name, value in expected.items()
               if abs(float(row[name]) - value) > 1e-9}
    if drifted:
        sys.exit(
            "the grid's shipped row no longer matches audit_style: "
            + "; ".join(f"{name} is {got:g} in the grid, {want:g} in audit_style"
                        for name, (got, want) in drifted.items())
            + ". Update SHIPPED_PROBE / SHIPPED_LEAKAGE in build_threshold_grid.py "
              "and re-run it."
        )


# White a count keeps clear above and below it inside its segment, in inches.
COUNT_PAD_IN = 0.01


def panel_a(ax, grid):
    """Stacked worst-flag counts over the threshold grid.

    Counts print only in segments deep enough on the page; the caption gives the
    Pass counts of 3 and 4.
    """
    grid = grid.sort_values(["probe_warning", "leakage_fail_pct"]).reset_index(drop=True)
    n_total = grid["n_datasets"].iloc[0]
    ax.set_ylim(0, n_total * 1.34)
    inches_per_dataset = (ax.get_position().height * ax.figure.get_figheight()
                          / (n_total * 1.34))
    # A count is all digits, whose ink is about three quarters of the type size.
    needed = 0.75 * S.FONT_ANNOT / 72.0 + 2 * COUNT_PAD_IN
    x = np.arange(len(grid))
    bottom = np.zeros(len(grid))
    for flag in S.FLAG_ORDER:
        h = grid[f"n_{flag.lower()}"].to_numpy(dtype=float)
        ax.bar(x, h, bottom=bottom, color=S.FLAG_COLORS[flag], width=0.78,
               linewidth=S.LINE_GAP, edgecolor="white", label=flag)
        for xi, hi, bi in zip(x, h, bottom):
            if hi * inches_per_dataset >= needed:
                # Ink from the fill's luminance: white is lost on two flag colours.
                ax.text(xi, bi + hi / 2, f"{int(hi)}", ha="center", va="center",
                        fontsize=S.FONT_ANNOT, color=S.ink_on(S.FLAG_COLORS[flag]))
        bottom += h

    ax.set_xticks(x)
    ax.set_xticklabels([f"{v:g}" for v in grid["leakage_fail_pct"]], fontsize=S.FONT_TICK)
    ax.set_xlabel("Leakage Fail threshold (% of held-out split); bold tick = shipped setting")
    ax.set_ylabel("Datasets")

    # Group brackets naming the probe Warning/Fail pair each block of four uses.
    n_leak = grid["leakage_fail_pct"].nunique()
    y = n_total * 1.05
    for i, (pair, block) in enumerate(grid.groupby(["probe_warning", "probe_fail"], sort=True)):
        xs = x[i * n_leak:(i + 1) * n_leak]
        ax.plot([xs[0] - 0.35, xs[-1] + 0.35], [y, y], color=S.INK_MUTED,
                linewidth=S.LINE_AXIS, clip_on=False)
        ax.text(xs.mean(), y * 1.015, f"probe {pair[0]:g}/{pair[1]:g}", ha="center",
                va="bottom", fontsize=S.FONT_SMALL, color=S.INK_SECONDARY)

    for i in np.flatnonzero(grid["is_shipped"].to_numpy()):
        ax.get_xticklabels()[i].set_fontweight("bold")
        ax.get_xticklabels()[i].set_color(S.INK_PRIMARY)
    ax.legend(frameon=False, fontsize=S.FONT_SMALL, loc="upper right", ncols=3,
              handlelength=1.0, columnspacing=0.8, borderpad=0.1,
              bbox_to_anchor=(1.0, 1.02))


def panel_b(ax, prox):
    """Ranked leaked fraction, all datasets against the generated splits removed."""
    leak_all = np.sort(prox["max_leaked_test_pct"].to_numpy())[::-1]
    leak_sub = np.sort(
        prox.loc[prox["collection"] != GENERATED_SPLIT_COLLECTION,
                 "max_leaked_test_pct"].to_numpy()
    )[::-1]

    # Inks, not a categorical hue, which other figures spend on collections or checks.
    for values, colour, label in (
        (leak_all, S.INK_PRIMARY, f"All datasets (n = {len(leak_all)})"),
        (leak_sub, S.INK_MUTED,
         f"{GENERATED_SPLIT_COLLECTION} removed (n = {len(leak_sub)})"),
    ):
        share = 100 * np.arange(1, len(values) + 1) / len(values)
        ax.plot(share, values, color=colour, linewidth=S.LINE_RULE, label=label)

    ax.set_yscale("symlog", linthresh=S.LEAKAGE_LINTHRESH)
    S.plain_log_ticks(ax, "y")
    ax.set_ylim(0, 120)
    S.draw_thresholds(ax, [(S.LEAKAGE_FAIL_THRESHOLD,
                            S.threshold_label("Fail", S.LEAKAGE_FAIL_THRESHOLD, "{:.0f}%",
                                              op=S.LEAKAGE_FAIL_OP))])
    ax.set_xlabel("Datasets, ranked most leaked first (% of subset)")
    ax.set_ylabel("Held-out sequences with a\n≥90%-identity match in train (%)")
    ax.legend(frameon=False, fontsize=S.FONT_SMALL, loc="lower left",
              handlelength=1.4, borderpad=0.1)


def panel_c(ax, prox):
    """Where the corpus sits relative to the probe flag boundaries."""
    auroc = prox["max_probe_auroc"].to_numpy()
    bins = np.arange(0.50, 0.95 + 1e-9, 0.0125)
    # Greys only, so no colour reads as a flag.
    ax.hist(auroc, bins=bins, color=S.INK_MUTED, edgecolor="white",
            linewidth=S.LINE_GAP, zorder=2)

    for boundary, flag in ((S.AUROC_WARNING_THRESHOLD, "Warning"),
                           (S.AUROC_FAIL_THRESHOLD, "Fail")):
        ax.axvspan(boundary - 0.02, boundary + 0.02, color=S.GRID, linewidth=0, zorder=0)
        ax.axvline(boundary, color=S.INK_MUTED, linestyle="--", linewidth=S.LINE_RULE,
                   zorder=1)
        # A vertical rule, so named over the panel's top edge, two lines deep.
        ax.annotate(S.threshold_label(flag, boundary, wrap=True), (boundary, 1),
                    xycoords=("data", "axes fraction"), xytext=(0, 2),
                    textcoords="offset points", ha="center", va="bottom",
                    fontsize=S.FONT_ANNOT, color=S.INK_SECONDARY)

    within = int(prox["within_0.02"].sum())
    ax.set_xlabel("AUROC of the strongest single-feature probe")
    ax.set_ylabel("Datasets")
    # Top right, over the low bars past the Fail band.
    ax.text(0.98, 0.98, f"{within} of {len(auroc)} datasets\nwithin 0.02 of a\n"
            "boundary (shaded)", transform=ax.transAxes, ha="right", va="top",
            fontsize=S.FONT_SMALL, color=S.INK_SECONDARY)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("tables_dir", type=Path,
                        help="directory build_threshold_grid.py wrote its tables to")
    parser.add_argument("figures_dir", type=Path, help="directory to write the figure to")
    return parser.parse_args(argv)


def main(argv=None) -> None:
    args = parse_args(argv)
    S.apply_style()
    args.figures_dir.mkdir(parents=True, exist_ok=True)

    grid = pd.read_csv(args.tables_dir / "threshold_grid.csv")
    prox = pd.read_csv(args.tables_dir / "boundary_proximity.csv")
    check_shipped_thresholds(grid)

    fig = plt.figure(figsize=(S.FIGURE_WIDTH, 4.647))
    # `top` leaves room for the panel letters, set above each panel's topmost ink
    # (in row 2, panel b's y label). Panel a is 1.44 in deep, the least that holds
    # a count in a Pass segment of nine; row 2 is 1.20 in deep, 1.13 in below it.
    gs = fig.add_gridspec(2, 2, height_ratios=[1.1427, 0.95], hspace=0.8572, wspace=0.32,
                          left=0.10, right=0.965, top=0.9098, bottom=0.0990)
    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])

    panel_a(ax_a, grid)
    panel_b(ax_b, prox)
    panel_c(ax_c, prox)

    S.panel_letters(fig, (ax_a, ax_b, ax_c))

    S.save_figure(fig, args.figures_dir, BASENAME)


if __name__ == "__main__":
    main()
