#!/usr/bin/env python3
"""Supplementary figure for the 250-sequence class floor.

Five panels: what the floor prevents, what the checks still find, what it costs
the audit, why this floor and not another, and the zero-fill rule ruled out.
The floor is read from floor_sweep.csv, where the simulation recorded the
package's value, not typed here.

Usage:
    plot_size_floor.py <tables_dir> <figures_dir>
"""

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import NullFormatter

# Shared palette and type scale; bin/audit_style.py is a symlink to common/bin.
import audit_style as style

# File stem from the display-item registry, common/bin/manuscript_items.py
# (bin/manuscript_items.py is a symlink to it).
import manuscript_items as M  # noqa: E402

# Fewest tests first, the order the curves come in: a worst case over more tests
# drifts higher. Per-position comes from the other arm of the study.
PER_SEQUENCE_CHECKS = [
    ('Sequence lengths', 1),
    ('Per sequence GC content', 1),
    ('Per sequence nucleotide content', 4),
    ('Per sequence dinucleotide content', 16),
]
PER_POSITION_CHECK = ('Per position nucleotide content', 1600)
LABELS = {check: f'{style.CHECK_LABELS[check]}, {tests:,}' + (' test' if index == 0 else '')
          for index, (check, tests) in enumerate(PER_SEQUENCE_CHECKS + [PER_POSITION_CHECK])}

# A marker as well as a colour per series (the journal asks for more than colour).
# Series are solid; dashed is the tolerance, dotted the floor.
MARKERS = ['o', 's', '^', 'D', 'v']
COLORS = style.CHECK_COLORS

# The tolerance the false-alarm criteria are read against, stated once.
TOLERANCE = 5.0

# Panel e's three rules, in the caption's words.
RULE_LABELS = {
    'legacy': 'counted as base absent',
    'unguarded': 'left out, all positions',
    'shipped': 'left out, window at floor',
}
# The shipped rule keeps the per-position check's colour from panels a-b; the
# two rules the tool does not apply are in the inks.
RULE_COLORS = {'legacy': style.INK_MUTED,
               'unguarded': style.INK_SECONDARY,
               'shipped': COLORS[PER_POSITION_CHECK[0]]}
RULE_STYLES = {'legacy': (1.1, 'X'),
               'unguarded': (1.1, 's'),
               'shipped': (1.3, 'v')}


def load(tables_dir: Path):
    null_rates = pd.read_csv(tables_dir / 'null_flag_rates.csv')
    detection = pd.read_csv(tables_dir / 'detection.csv')
    position = pd.read_csv(tables_dir / 'position_scoring.csv')
    sweep = pd.read_csv(tables_dir / 'floor_sweep.csv')
    scale = pd.read_csv(tables_dir / 'real_dataset_scale.csv')
    return null_rates, detection, position, sweep, scale


def shipped_floor(sweep: pd.DataFrame) -> int:
    """The floor the simulation read out of the package, not a number typed here."""
    marked = sweep[sweep['is_shipped_floor']]
    if len(marked) != 1:
        sys.exit(f'floor_sweep.csv marks {len(marked)} rows as the shipped floor; '
                 'the figure cannot name a floor the simulation did not identify')
    return int(marked.iloc[0]['candidate_floor'])


def size_axis(ax, xlim=(45, 6200), ticks=(50, 200, 1000, 5000),
              labels=('50', '200', '1k', '5k'), xlabel='Sequences per class'):
    ax.set_xscale('log')
    ax.set_xlim(*xlim)
    ax.set_xticks(list(ticks))
    ax.set_xticklabels(list(labels))
    # Below ~2.5 decades matplotlib labels minor log ticks too, with 5.6-pt
    # mathtext exponents under the journal's 8-pt minimum.
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.grid(axis='y', zorder=0)
    ax.set_xlabel(xlabel, fontsize=style.FONT_LABEL)


# Y labels go on two lines: on one, a rotated label is as tall as the panel and
# lifts the panel letter into the figure key's row.
def percentage_axis(ax, label):
    ax.set_ylim(-4, 104)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel(label, fontsize=style.FONT_LABEL)


def tolerance_rule(ax, where=(0.985, 0.07), align='right'):
    """The 5% line, named on itself rather than in a key."""
    ax.axhline(TOLERANCE, color=style.INK_MUTED, linestyle='--',
               linewidth=style.LINE_RULE, zorder=1)
    ax.text(where[0], where[1], f'{TOLERANCE:.0f}%', transform=ax.transAxes,
            fontsize=style.FONT_SMALL, color=style.INK_SECONDARY,
            ha=align, va='bottom')


def floor_rule(ax, floor, label=None, at=0.6):
    """The floor, on the value it stands at, with the side it silences named once."""
    ax.axvline(floor, color=style.INK_MUTED, linestyle=':',
               linewidth=style.LINE_RULE, zorder=1)
    if label:
        ax.text(floor * 1.25, at, label, fontsize=style.FONT_SMALL,
                color=style.INK_SECONDARY, ha='left', va='center',
                transform=ax.get_xaxis_transform())


def draw_checks(ax, per_sequence, position, column, position_rule='unguarded',
                position_scenario='null_fixed_length'):
    """All five AUROC checks on one axis, the floor lifted on every one of them.

    Left of the dotted floor line the tool reports Unknown instead.
    """
    for index, (check, _) in enumerate(PER_SEQUENCE_CHECKS):
        sub = per_sequence[per_sequence.check == check].sort_values('class_size')
        ax.plot(sub.class_size, sub[column] * 100, color=COLORS[check],
                marker=MARKERS[index], markersize=2.2, linewidth=1.1,
                markeredgewidth=0, label=LABELS[check], zorder=3)

    reference = position[(position.rule == position_rule)
                         & (position.scenario == position_scenario)].sort_values('class_size')
    reference = reference[reference.class_size.isin(per_sequence.class_size.unique())]
    check = PER_POSITION_CHECK[0]
    ax.plot(reference.class_size, reference.flag_rate * 100,
            color=COLORS[check], marker=MARKERS[4], markersize=2.2,
            linewidth=1.1, markeredgewidth=0, label=LABELS[check], zorder=3)


def draw_false_alarms(ax, null_rates, position, floor):
    """Criteria N and S: what the checks do when there is nothing to find."""
    draw_checks(ax, null_rates, position, 'flag_rate')
    tolerance_rule(ax)
    floor_rule(ax, floor, f'{floor} per\nclass', at=0.62)
    percentage_axis(ax, 'Identical classes\nflagged (%)')
    size_axis(ax)


def draw_detection(ax, detection, position, floor):
    """Criterion P: detection of a difference planted at the Fail boundary.

    The difference is compositional, so Sequence lengths is a negative control.
    """
    draw_checks(ax, detection, position, 'detection_rate',
                position_rule='unguarded', position_scenario='signal_one_position')
    floor_rule(ax, floor)
    percentage_axis(ax, 'Real difference\ndetected (%)')
    size_axis(ax, xlim=(45, 620), ticks=(50, 100, 250, 500),
              labels=('50', '100', '250', '500'))


def draw_corpus_cost(ax, scale, sweep, floor):
    """Criterion C: the cost, in the units the benefit was measured in."""
    smaller = np.sort(scale['n_smaller_class'].dropna().to_numpy())
    share = np.arange(1, smaller.size + 1) / smaller.size * 100

    # In the ink, as in panel d: comparisons, not a check.
    ax.step(smaller, share, where='post', color=style.INK_PRIMARY, linewidth=1.3, zorder=3)
    floor_rule(ax, floor)

    # Bottom right, the corner a rising cumulative curve leaves clear; no leader.
    row = sweep[sweep.candidate_floor == floor].iloc[0]
    ax.text(0.98, 0.04,
            f'{int(row.suppressed)} of {int(row.comparisons)}\ncomparisons '
            f'({row.suppressed_fraction:.1%}),\n{int(row.datasets_affected)} datasets,\n'
            f'all held-out splits',
            transform=ax.transAxes, fontsize=style.FONT_SMALL,
            color=style.INK_SECONDARY, va='bottom', ha='right')

    percentage_axis(ax, 'Audited comparisons at or\nbelow this size (%)')
    size_axis(ax, xlim=(80, 3e6), ticks=(100, 1000, 10000, 100000, 1000000),
              labels=('100', '1k', '10k', '100k', '1M'),
              xlabel='Sequences in the smaller class')


def draw_floor_sweep(ax, sweep, floor):
    """Why this floor: worst false-alarm rate and share suppressed, per candidate floor.

    Both are shares, so they share one axis.
    """
    ordered = sweep.sort_values('candidate_floor')

    # Neither is one check, so both are in the inks, as in panel c.
    ax.plot(ordered.candidate_floor, ordered.worst_flag_rate * 100,
            color=style.INK_SECONDARY, marker='D', markersize=3.0,
            linewidth=1.3, markeredgewidth=0, zorder=3,
            label='Worst check, false alarms')
    ax.plot(ordered.candidate_floor, ordered.suppressed_fraction * 100,
            color=style.INK_PRIMARY, marker='o', markersize=3.0, linewidth=1.3,
            markeredgewidth=0, zorder=3,
            label='Comparisons suppressed')

    tolerance_rule(ax, where=(0.015, 0.09), align='left')
    floor_rule(ax, floor)

    ax.set_ylim(-3, 78)
    ax.set_yticks([0, 25, 50, 75])
    ax.set_ylabel('Share (%)', fontsize=style.FONT_LABEL)
    size_axis(ax, xlim=(90, 560), ticks=(100, 150, 200, 250, 300, 500),
              labels=('100', '150', '200', '250', '300', '500'),
              xlabel='Candidate floor, sequences per class')
    # Upper right is clear only right of ~200, so the key labels stay short; the
    # caption says which share is which.
    ax.legend(loc='upper right', fontsize=style.FONT_SMALL, handlelength=1.8,
              labelspacing=0.3, handletextpad=0.4, borderpad=0.3)


def draw_scoring_rule(ax, position, floor):
    """The ruled-out rule, on classes of one composition that differ only in length.

    Every flag here is a false alarm produced by the scoring rule alone.
    """
    artefact = position[position.scenario == 'null_lengths_differ']
    for rule, label in RULE_LABELS.items():
        sub = artefact[artefact.rule == rule].sort_values('class_size')
        linewidth, marker = RULE_STYLES[rule]
        # The shipped rule on top: it runs along zero, under the other two's tails.
        ax.plot(sub.class_size, sub.flag_rate * 100, color=RULE_COLORS[rule],
                marker=marker, markersize=2.6, linewidth=linewidth,
                markeredgewidth=0, label=label, zorder=4 if rule == 'shipped' else 3)

    tolerance_rule(ax)
    floor_rule(ax, floor)
    percentage_axis(ax, 'Identical classes\nflagged (%)')
    size_axis(ax)
    # Lower right above the tolerance rule, right of 300: the only area no series
    # crosses.
    ax.legend(loc='lower right', bbox_to_anchor=(1.0, 0.10),
              fontsize=style.FONT_SMALL, handlelength=1.8, labelspacing=0.25,
              handletextpad=0.4, borderpad=0.3,
              title='A sequence too short to\nreach the position is',
              title_fontsize=style.FONT_SMALL, alignment='left')


def build_table(null_rates, detection, position, sweep):
    """The grid behind the figure, one row per check and class size."""
    rates = null_rates[['check', 'n_tests', 'class_size', 'replicates',
                        'flag_rate', 'median_auroc', 'p95_auroc']].copy()
    unguarded = position[(position.rule == 'unguarded')
                         & (position.scenario == 'null_fixed_length')]
    rates = pd.concat([
        rates,
        unguarded.assign(check='Per position nucleotide content', n_tests=np.nan)[
            ['check', 'n_tests', 'class_size', 'replicates', 'flag_rate']],
    ], ignore_index=True)

    found = detection[['check', 'class_size', 'detection_rate']]
    table = rates.merge(found, on=['check', 'class_size'], how='left')
    table = table.sort_values(['check', 'class_size'])
    for column in ('flag_rate', 'detection_rate'):
        table[column] = (table[column] * 100).round(2)
    return table, sweep


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('tables_dir', type=Path,
                        help='directory holding the four simulation tables and '
                             'real_dataset_scale.csv; the supplementary table is '
                             'written back here')
    parser.add_argument('figures_dir', type=Path, help='directory to write the figure to')
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    style.apply_style()
    null_rates, detection, position, sweep, scale = load(args.tables_dir)
    floor = shipped_floor(sweep)

    fig = plt.figure(figsize=(style.FIGURE_WIDTH, 4.53))
    # Six columns: three panels on top, two below, whose in-axes keys do not fit
    # a third of the width at 8 pt. `wspace` clears each two-line y label and the
    # last tick of the panel to its left. The 0.75 in above the panels holds row
    # a's panel letters and, above them, the key.
    grid = GridSpec(2, 6, figure=fig, left=0.098, right=0.972, top=0.8334,
                    bottom=0.0930, hspace=0.95, wspace=1.35)
    axes = [
        fig.add_subplot(grid[0, 0:2]),
        fig.add_subplot(grid[0, 2:4]),
        fig.add_subplot(grid[0, 4:6]),
        fig.add_subplot(grid[1, 0:3]),
        fig.add_subplot(grid[1, 3:6]),
    ]

    draw_false_alarms(axes[0], null_rates, position, floor)
    draw_detection(axes[1], detection, position, floor)
    draw_corpus_cost(axes[2], scale, sweep, floor)
    draw_floor_sweep(axes[3], sweep, floor)
    draw_scoring_rule(axes[4], position, floor)

    # A figure-level key, since one inside a panel would cover its curves; one
    # row above the panel letters (167 mm of the 183 mm page).
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5, 1.0),
               ncol=5, fontsize=style.FONT_SMALL, handlelength=1.4,
               labelspacing=0.25, columnspacing=1.0, handletextpad=0.4)

    style.panel_letters(fig, axes)

    args.figures_dir.mkdir(parents=True, exist_ok=True)
    style.save_figure(fig, args.figures_dir, M.stem("size_floor"))

    table, sweep_table = build_table(null_rates, detection, position, sweep)
    table.to_csv(args.tables_dir / 'supplementary_table_size_floor.csv', index=False)
    pd.set_option('display.width', 200)
    print('\n' + sweep_table.to_string(index=False))


if __name__ == '__main__':
    sys.exit(main())
