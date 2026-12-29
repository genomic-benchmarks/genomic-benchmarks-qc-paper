#!/usr/bin/env python3
"""
The paper's GENEB figure: 40 models beside the audit and the QC-feature baseline.

One panel: per dataset, the baseline's MCC against the 40 models' median and
interquartile range, marked by the audit's worst flag. Draws geneb_comparison.py's
table and nothing else, so the figure and geneb_summary.txt cannot disagree. Its
number and file name come from common/bin/manuscript_items.py.
"""

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

# audit_style.py and manuscript_items.py are staged beside this script in the
# task and are symlinks into common/bin/ in the checkout. The task directory goes
# first: Python resolves a staged symlink to the checkout's bin/.
for _candidate in (Path.cwd(), Path(__file__).resolve().parent):
    if (_candidate / "audit_style.py").exists():
        sys.path.insert(0, str(_candidate))
        break
else:
    raise SystemExit("audit_style.py not found: stage it beside this script")

import audit_style as S  # noqa: E402
import manuscript_items as M  # noqa: E402

STEM = M.stem("geneb_comparison")
FLAGS = ("Pass", "Warning", "Fail")
# A square panel, PANEL_W inches a side, on a full-width canvas: the manuscript
# sets every figure at text width, so a narrower canvas would be enlarged.
PANEL_W = 2.592
LOW, HIGH = -0.1, 1.0
# The canvas around the panel, in inches: tick labels and the axis label below,
# the top tick label above.
MARGIN_BOTTOM, MARGIN_TOP = 0.506, 0.12


def flag_points(ax, data, x, y):
    for flag in FLAGS:
        group = data[data["worst_flag"] == flag]
        # Shape as well as colour, as in every figure, so the flag does not rest
        # on colour alone.
        ax.scatter(group[x], group[y], s=S.MARKER_AREA * 3, marker=S.FLAG_MARKERS[flag],
                   color=S.FLAG_COLORS[flag], edgecolor="white", linewidth=0.3,
                   zorder=4, label=f"{flag} ({len(group)})")


def draw(datasets, out_dir):
    # Both axes reach the lowest MCC drawn, in steps of 0.1, so no dataset scored
    # below chance falls off the panel; one range on both puts equality on the diagonal.
    lowest = min(datasets["baseline_mcc"].min(), datasets["models_q25_mcc"].min())
    low = min(LOW, np.floor(lowest * 10) / 10)
    height = PANEL_W + MARGIN_BOTTOM + MARGIN_TOP
    fig = plt.figure(figsize=(S.FIGURE_WIDTH, height))
    left = (S.FIGURE_WIDTH - PANEL_W) / 2 / S.FIGURE_WIDTH
    ax = fig.add_axes([left, MARGIN_BOTTOM / height, PANEL_W / S.FIGURE_WIDTH,
                       PANEL_W / height])

    # The bar spans the 40 models' interquartile range, not their full range,
    # which one outlying model sets.
    ax.vlines(datasets["baseline_mcc"], datasets["models_q25_mcc"],
              datasets["models_q75_mcc"], color=S.CONTEXT_GREY, linewidth=0.8, zorder=2)
    flag_points(ax, datasets, "baseline_mcc", "models_median_mcc")
    ax.plot([low, HIGH], [low, HIGH], color=S.INK_MUTED, linewidth=S.LINE_RULE,
            linestyle=":", zorder=1)
    ticks = np.round(np.arange(np.ceil(low * 5) / 5, HIGH + 0.0001, 0.2), 1) + 0.0
    ax.set_xlim(low, HIGH)
    ax.set_ylim(low, HIGH)
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xlabel("MCC, QC-feature baseline")
    ax.set_ylabel("MCC, 40 GENEB models")
    rho = stats.spearmanr(datasets["baseline_mcc"], datasets["models_median_mcc"]).statistic
    ax.text(0.97, 0.03, f"ρ = {rho:.2f}, n = {len(datasets)}", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=S.FONT_ANNOT, color=S.INK_SECONDARY)
    # Beside the panel: inside, the key would cover the datasets scored below chance.
    ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), handletextpad=0.2,
              borderaxespad=0, labelspacing=0.3, fontsize=S.FONT_SMALL,
              title="Worst flag", title_fontsize=S.FONT_SMALL)

    S.save_figure(fig, out_dir, STEM)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("by_dataset", type=Path, help="geneb_comparison.py's geneb_by_dataset.csv")
    parser.add_argument("out_dir", type=Path)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    try:
        datasets = pd.read_csv(args.by_dataset)
    except pd.errors.EmptyDataError:
        print(f"{STEM}: no confirmed GENEB rows, nothing drawn", file=sys.stderr)
        return
    S.apply_style()
    draw(datasets, args.out_dir)


if __name__ == "__main__":
    main()
