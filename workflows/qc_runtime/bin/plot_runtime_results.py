#!/usr/bin/env python3

import argparse
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

NUMERIC_COLUMNS = [
    'sequence_length',
    'sequence_count',
    'replicate',
    'runtime_seconds',
    'startup_seconds',
    'runtime_net_seconds',
    'user_seconds',
    'sys_seconds',
    'max_rss_kb',
    'cpu_percent',
    'threads',
    'status',
]

# Wall clock minus the measured interpreter-and-import time; timed whole, the small
# end of the grid would measure filesystem contention.
RUNTIME_COLUMN = 'runtime_net_seconds'

# Fixed panel order.
TOOL_ORDER = ('evaluate-classes', 'evaluate-splits')

# Ordered magnitudes, so one hue stepped light->dark (blue ramp steps
# 250/350/450/550/650/700), with marker shape carrying identity too. Only nine steps
# clear 2:1 contrast on white, so the one tight pair sits at the dark end, where the
# curves are furthest apart.
SERIES_COLORS = ('#86b6ef', '#5598e7', '#2a78d6', '#1c5cab', '#104281', '#0d366b')
SERIES_MARKERS = ('o', 's', '^', 'D', 'v', 'X')

# Sizes, weights and inks come from the paper's shared figure module
# (bin/audit_style.py, a symlink into common/bin/, staged by the plot task). Figures
# are drawn at final printed size (183 mm double column) and saved without a tight
# bounding box, so anything that does not fit is a layout bug.
from audit_style import (  # noqa: E402
    FIGURE_WIDTH,
    FONT_ANNOT,
    FONT_LABEL,
    FONT_TICK,
    FONT_TITLE,
    GRID,
    INK_MUTED,
    INK_PRIMARY,
    INK_SECONDARY,
    LINE_AXIS,
    LINE_GRID,
    LINE_RULE,
    apply_style,
    panel_letters,
    save_figure,
)

# The figure's file stem comes from the registry `common/bin/manuscript_items.py`
# (bin/manuscript_items.py is a symlink, staged like the style module), so a
# standalone run needs nothing on PYTHONPATH.
import manuscript_items as M  # noqa: E402

# This figure's own series marks.
LINE_SERIES = 1.0
MARKER_SIZE = 2.6

METRICS = {
    'runtime': {
        'column': RUNTIME_COLUMN,
        'scale': 1.0,
        'axis_label': 'Runtime (s)',
        # Seconds are hard to read over four orders of magnitude; these hairlines
        # give the reader something to budget against.
        'reference_lines': ((60.0, '1 min'), (3600.0, '1 h')),
    },
}

AXIS_VARIABLES = {
    'sequence_count': {
        'series_column': 'sequence_length',
        'x_label': 'Sequences per dataset',
        'legend_title': 'Sequence length (nt)',
    },
}


def load_runtime_tables(paths):
    # Sorted: input order varies (Nextflow staging, shell glob), and concatenation
    # order changes the last digits of `groupby().std()`, so a published CSV would
    # differ from itself.
    frames = []
    for path in sorted(paths, key=lambda p: Path(p).name):
        frame = pd.read_csv(path, sep='\t')
        frame['source_file'] = Path(path).name
        frames.append(frame)
    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True)


def apply_plot_style():
    """The paper's figure standard (`LINE_SERIES` matches its `lines.linewidth`)."""
    apply_style()


def compact_number(value):
    """1000 -> '1k', 500000 -> '500k', 250 -> '250'."""
    value = float(value)
    if value >= 1000 and value % 1000 == 0:
        return f'{int(value // 1000)}k'
    if value >= 1:
        return f'{value:g}'
    return f'{value:g}'


def style_axes(ax):
    ax.set_xscale('log')
    ax.set_yscale('log')
    # Hairline grid at the labelled ticks only, as in every other figure.
    ax.grid(True, which='major', color=GRID, linewidth=LINE_GRID, linestyle='-')
    ax.set_axisbelow(True)
    ax.tick_params(which='minor', length=0)


def save_line_plot(dataframe, metric_name, x_column, output_dir):
    """Supplementary Figure 1: a panel per tool, a line per level of the other grid
    variable. Both axes logarithmic: the measurements span three and a half orders of
    magnitude.
    """
    metric = METRICS[metric_name]
    axis_spec = AXIS_VARIABLES[x_column]
    series_column = axis_spec['series_column']

    plot_df = dataframe.copy()
    plot_df['value'] = plot_df[metric['column']] * metric['scale']

    stats = (
        plot_df.groupby(['tool', series_column, x_column], as_index=False)
        .agg(mean=('value', 'mean'), sd=('value', 'std'), n=('value', 'size'))
    )

    tools = [tool for tool in TOOL_ORDER if tool in set(stats['tool'])]
    if not tools:
        return
    series_levels = sorted(stats[series_column].unique())
    if len(series_levels) > len(SERIES_COLORS):
        raise SystemExit(
            f'{len(series_levels)} levels of {series_column} but only '
            f'{len(SERIES_COLORS)} ordered colours are defined'
        )

    fig, axes = plt.subplots(
        1, len(tools),
        figsize=(FIGURE_WIDTH, 2.5),
        sharey=True,
        layout='constrained',
    )
    axes = np.atleast_1d(axes)
    # Reserve the top strip for the panel letters, which constrained layout does not
    # see. Replicates and error bars are stated in the caption: the journal wants no
    # caption text inside an illustration.
    fig.get_layout_engine().set(rect=(0.0, 0.0, 1.0, 0.925), w_pad=0.03, h_pad=0.03)

    # Room for the lowest markers and error bars above the bottom spine.
    data_low = stats['mean'].min()
    data_high = (stats['mean'] + stats['sd'].fillna(0.0)).max()
    low, high = data_low / 1.6, data_high * 1.6

    handles = []
    for ax, tool in zip(axes, tools):
        style_axes(ax)
        tool_stats = stats[stats['tool'] == tool]

        for threshold, label in metric['reference_lines']:
            # Draw and name a line only if the data range reaches it.
            if not low <= threshold <= high:
                continue
            ax.axhline(threshold, color=INK_MUTED, linestyle='--',
                       linewidth=LINE_RULE, zorder=1)
            # Named at the left end, above the rule: the empty corner, as every curve
            # rises to the right.
            ax.annotate(
                label,
                xy=(0.0, threshold), xycoords=('axes fraction', 'data'),
                xytext=(2, 1), textcoords='offset points',
                ha='left', va='bottom', fontsize=FONT_ANNOT, color=INK_SECONDARY,
                zorder=10,
            )

        for index, level in enumerate(series_levels):
            level_stats = tool_stats[tool_stats[series_column] == level].sort_values(x_column)
            if level_stats.empty:
                continue
            ax.errorbar(
                level_stats[x_column],
                level_stats['mean'],
                # Replicate SD (three runs per grid point).
                yerr=level_stats['sd'].fillna(0.0),
                color=SERIES_COLORS[index],
                marker=SERIES_MARKERS[index],
                markersize=MARKER_SIZE,
                # White ring keeps a marker legible on another series' line.
                markeredgecolor='white',
                markeredgewidth=0.4,
                linewidth=LINE_SERIES,
                elinewidth=0.5,
                capsize=1.0,
                zorder=3 + index,
            )
            if ax is axes[0]:
                # A proxy: the errorbar container's legend key would draw the caps.
                handles.append(mpl.lines.Line2D(
                    [], [],
                    color=SERIES_COLORS[index],
                    marker=SERIES_MARKERS[index],
                    markersize=MARKER_SIZE,
                    markeredgecolor='white',
                    markeredgewidth=0.4,
                    linewidth=LINE_SERIES,
                    label=compact_number(level),
                ))

        threads = sorted(plot_df.loc[plot_df['tool'] == tool, 'threads'].dropna().unique())
        thread_note = ''
        if len(threads) == 1:
            count = int(threads[0])
            thread_note = f' ({count} thread{"s" if count != 1 else ""})'
        # Panel title at label size and weight; the letter is the only bold.
        ax.set_title(f'{tool}{thread_note}', color=INK_PRIMARY, pad=3,
                     fontsize=FONT_LABEL, fontweight='normal')
        ax.set_xlabel(axis_spec['x_label'])

        # A tick per grid point, labelled at decades and both ends (50k and 100k
        # are too close on a log axis to both carry a label).
        x_ticks = sorted(tool_stats[x_column].unique())
        labelled = [tick for tick in x_ticks
                    if np.isclose(np.log10(tick) % 1, 0) or tick in (x_ticks[0], x_ticks[-1])]
        ax.set_xticks(x_ticks)
        ax.set_xticklabels([compact_number(tick) if tick in labelled else ''
                            for tick in x_ticks])
        ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())

    axes[0].set_ylabel(metric['axis_label'])
    axes[0].yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: compact_number(v)))

    axes[0].set_ylim(low, high)

    axes[0].yaxis.set_minor_formatter(mpl.ticker.NullFormatter())

    fig.legend(
        handles=handles,
        title=axis_spec['legend_title'],
        loc='outside right upper',
        handlelength=1.6,
        labelspacing=0.55,
        borderaxespad=0.0,
    )
    fig.legends[0].get_title().set_color(INK_SECONDARY)
    fig.legends[0].get_title().set_fontsize(FONT_TICK)

    # Draw, freeze the layout, then letter: `panel_letters` measures the drawn
    # panels, and a layout engine left running would move them at save time.
    fig.canvas.draw()
    fig.set_layout_engine('none')
    panel_letters(fig, axes)

    # `save_figure` enforces the paper's limits: page depth, lettering band, clipped
    # ink, text over text.
    save_figure(fig, output_dir, M.stem('runtime'), dpi=600)


def main():
    parser = argparse.ArgumentParser(description='Combine genomic-benchmarks-qc runtime TSVs and generate plots')
    parser.add_argument('runtime_files', nargs='+', help='Runtime TSV files to combine')
    parser.add_argument('output_dir', help='Directory for the combined CSV and plots')
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    df = load_runtime_tables(args.runtime_files)
    if df.empty:
        raise SystemExit('No runtime data found')

    for column in NUMERIC_COLUMNS:
        if column in df.columns:
            # A column that will not parse becomes visible NaN, not text that breaks
            # a groupby.
            df[column] = pd.to_numeric(df[column], errors='coerce')

    df.to_csv(output_dir / 'combined_runtime_results.csv', index=False)

    # Failed grid points are recorded, so separate them: a timeout averaged into a
    # curve reports work that never finished.
    failed = df[df['status'] != 0]
    failed.to_csv(output_dir / 'failed_runtime_points.csv', index=False)
    if not failed.empty:
        print(f'WARNING: {len(failed)} of {len(df)} grid points did not complete; '
              f'excluded from summary and plots (see failed_runtime_points.csv)')

    ok = df[df['status'] == 0].copy()
    if ok.empty:
        raise SystemExit('Every grid point failed; nothing to summarise')

    summary = (
        ok.groupby(['tool', 'sequence_length', 'sequence_count'], as_index=False)
        .agg(
            n=(RUNTIME_COLUMN, 'size'),
            mean_runtime_seconds=(RUNTIME_COLUMN, 'mean'),
            median_runtime_seconds=(RUNTIME_COLUMN, 'median'),
            std_runtime_seconds=(RUNTIME_COLUMN, 'std'),
            min_runtime_seconds=(RUNTIME_COLUMN, 'min'),
            max_runtime_seconds=(RUNTIME_COLUMN, 'max'),
            mean_startup_seconds=('startup_seconds', 'mean'),
            mean_wall_seconds=('runtime_seconds', 'mean'),
            mean_max_rss_mb=('max_rss_kb', lambda values: values.mean() / 1024.0),
            mean_cpu_percent=('cpu_percent', 'mean'),
            nodes=('hostname', lambda values: values.nunique()),
        )
        .sort_values(['tool', 'sequence_length', 'sequence_count'])
    )
    summary.to_csv(output_dir / 'runtime_summary.csv', index=False)

    apply_plot_style()

    plotted = ok[ok['tool'].isin(TOOL_ORDER)]
    save_line_plot(plotted, 'runtime', 'sequence_count', output_dir)


if __name__ == '__main__':
    main()
