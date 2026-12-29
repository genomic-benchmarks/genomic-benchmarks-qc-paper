#!/usr/bin/env python3
"""Extract the per-class cohort sizes and window widths of the audited datasets.

Reads the class comparison reports of a dataset_qc run and writes, per
comparison, the two class sizes and the length statistics. The size-floor study
uses this table as the denominator of what a floor costs.

Usage:
    extract_dataset_scale.py <qc_results_dir> <output_csv>

<qc_results_dir> is a full dataset_qc results directory; the reports are read
from its `datasets/` subtree, which the Zenodo record does not carry.
"""

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

# Each statistic is a table row: a label cell, then one centred cell per class.
ROW = (r'<td><span>{label}</span></td>\s*'
       r'<td style="text-align: center;">([^<]*)</td>\s*'
       r'<td style="text-align: center;">([^<]*)</td>')

KEY = ['collection', 'dataset_name', 'split', 'comparison']


def field(html: str, label: str) -> tuple[str, str] | None:
    match = re.search(ROW.format(label=re.escape(label)), html)
    return match.groups() if match else None


def numeric(value: str) -> float | None:
    try:
        return float(value.replace(',', ''))
    except (ValueError, AttributeError):
        return None


def locate(path: Path) -> tuple[str, str, str, str]:
    """Split a report path into collection, dataset, split and comparison.

    Flat:   <collection>/<dataset>/<split>/evaluate-classes_<comparison>.html
    Nested: <collection>/<dataset>/<split>/class/<column>/<classA>_vs_<classB>/
            gb-qc-report.html (or report.html)
    """
    if path.name.endswith('report.html') and path.name != 'evaluate-classes.html':
        comparison_dir = path.parent
        column = comparison_dir.parent.name
        split_dir = comparison_dir.parent.parent.parent  # skip the 'class' level
        comparison = f'{column}/{comparison_dir.name}'
    else:
        split_dir = path.parent
        comparison = path.stem.replace('evaluate-classes_', '')

    return (split_dir.parent.parent.name, split_dir.parent.name,
            split_dir.name, comparison)


def parse_report(path: Path) -> dict | None:
    html = path.read_text(errors='replace')

    counts = field(html, 'Number of sequences')
    if counts is None:
        return None

    collection, dataset, split, comparison = locate(path)
    record = {
        'collection': collection,
        'dataset_name': dataset,
        'split': split,
        'comparison': comparison,
        'n_class_1': numeric(counts[0]),
        'n_class_2': numeric(counts[1]),
    }

    for label, key in [('Minimum length', 'min_length'),
                       ('Maximum length', 'max_length'),
                       ('Mean length', 'mean_length')]:
        values = field(html, label)
        if values:
            record[f'{key}_1'] = numeric(values[0])
            record[f'{key}_2'] = numeric(values[1])

    return record


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('qc_results_dir', type=Path,
                        help='full dataset_qc results directory (not the Zenodo record)')
    parser.add_argument('output_csv', type=Path, help='CSV to write')
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    datasets_dir = args.qc_results_dir / 'datasets'
    if not datasets_dir.is_dir():
        sys.exit(f'no datasets/ under {args.qc_results_dir}; --qc_results_dir must point '
                 'at a full dataset_qc results directory. The Zenodo record does not '
                 'carry datasets/.')

    # All three report filenames the tool has written: globbing one would silently
    # read nothing from a run written with another.
    reports = sorted(datasets_dir.rglob('evaluate-classes_*.html'))
    for name in ('report.html', 'gb-qc-report.html'):
        reports += sorted(datasets_dir.glob(f'*/*/*/class/*/*/{name}'))
    records = [record for path in reports
               if (record := parse_report(path)) is not None]
    if not records:
        sys.exit(f'no parsable class reports under {datasets_dir}. Expected either '
                 '<collection>/<dataset>/<split>/evaluate-classes_*.html or '
                 '<collection>/<dataset>/<split>/class/<column>/<a>_vs_<b>/report.html.')

    frame = pd.DataFrame(records)

    # An archive unpacked over a fresh run holds both layouts; count each
    # comparison once, since every rate downstream is a share of these rows.
    duplicated = frame.duplicated(subset=KEY).sum()
    if duplicated:
        print(f'note: dropping {duplicated} comparisons found in both report layouts',
              file=sys.stderr)
        frame = frame.drop_duplicates(subset=KEY, keep='first')

    missing = [column for column in
               ['min_length_1', 'max_length_1', 'min_length_2', 'max_length_2']
               if column not in frame.columns]
    if missing:
        sys.exit(f'reports carry no length statistics ({", ".join(missing)}); the '
                 'fixed-length flag cannot be derived from them.')

    # The smaller class is what a minimum-cohort rule binds on.
    frame['n_smaller_class'] = frame[['n_class_1', 'n_class_2']].min(axis=1)
    frame['fixed_length'] = (frame['min_length_1'] == frame['max_length_1']) & \
                            (frame['min_length_2'] == frame['max_length_2'])

    frame = frame.sort_values(KEY)
    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.output_csv, index=False)

    datasets = frame[['collection', 'dataset_name']].drop_duplicates()
    print(f'{len(frame)} class comparisons from {len(datasets)} datasets')
    print(f'written to {args.output_csv}')
    print()
    print('Smaller class size, all comparisons:')
    print(frame['n_smaller_class'].describe(percentiles=[.05, .1, .25, .5, .75, .95]).to_string())
    print()
    for threshold in [50, 100, 150, 200, 500]:
        share = (frame['n_smaller_class'] < threshold).mean()
        print(f'  smaller class < {threshold:>4}: {share:6.1%} of comparisons')
    print()
    print(f"fixed-length comparisons: {frame['fixed_length'].mean():.1%}")


if __name__ == '__main__':
    main()
