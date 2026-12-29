#!/usr/bin/env python3
"""
Measure how often a held-out example reuses one sequence of a training example.

Nine datasets have two sequence columns (enhancer and promoter, target site and
microRNA). `gb-qc evaluate-splits` searches the joined pair, so a pair that reuses
only one of its sequences is not a near-identical match. This counts, per column
and per held-out split, the rows whose sequence occurs exactly in that column of
the reference split, and of those the rows whose label is the one that sequence
carries most often there (a tie is no label). Reuse is leakage only when the label
follows. The full pair gets its own row, as the column names joined by `+`. Labels
follow the tool's rules (`measure_defect_sizes.load_split`).

With `--shifted-copies`, it also counts shifted copies in the GUE v2
enhancer-promoter datasets, whose windows were cut 20 times from each positive pair
at shifted positions (Methods 4.4). A held-out example has one if, for some
reference example, one of the two contains the central 40 nt of the other in both
columns (compared in upper case).

Usage:
    measure_pair_reuse.py <combined_classes_csv> <dataset_dir> <output_csv>
                          [--reference-split train] [--shifted-copies <csv>]

Output, one row per dataset, held-out split and column:
    n_rows               rows in the held-out split
    n_rows_reused        rows whose sequence in this column occurs in the
                         reference split
    pct_rows_reused      n_rows_reused as a percentage of n_rows
    n_rows_same_label    reused rows whose label is the one that sequence
                         carries most often in the reference split
    pct_same_label       n_rows_same_label as a percentage of n_rows_reused

Shifted-copy output, one row per dataset, held-out split and label:
    n_rows                   held-out rows with this label
    n_rows_with_copy         rows with a shifted copy in the reference split
    pct_rows_with_copy       n_rows_with_copy as a percentage of n_rows
    n_copy_same_label        rows with a shifted copy that carries the same label
    pct_copy_same_label      n_copy_same_label as a percentage of n_rows_with_copy
"""

import sys
import argparse
from collections import defaultdict

import pandas as pd

from check_names import canonicalize
from measure_defect_sizes import load_entry, load_split


def reuse(train, held, column):
    """Reuse counts for one column (or several, joined) of one held-out split."""
    counts = train.groupby([column, "label"]).size().unstack(fill_value=0)
    top = counts.max(axis=1)
    # The label a sequence carries most often, or none where two labels tie.
    single = counts.eq(top, axis=0).sum(axis=1).eq(1)
    majority = counts.idxmax(axis=1).where(single)

    seen = held[column].isin(counts.index)
    same = held.loc[seen, "label"].eq(held.loc[seen, column].map(majority))
    return {
        "n_rows": len(held),
        "n_rows_reused": int(seen.sum()),
        "pct_rows_reused": 100 * seen.mean(),
        "n_rows_same_label": int(same.sum()),
        "pct_same_label": 100 * same.mean() if seen.any() else float("nan"),
    }


# Collection with shifted paired windows, and the centre a copy must contain (Methods 4.4).
SHIFTED_COPY_COLLECTION = "GUE_v2"
CENTRE = 40


def centre_containers(outer, inner):
    """For each `outer` sequence, the `inner` indices whose central CENTRE nt it contains."""
    anchors = defaultdict(list)
    for i, seq in enumerate(inner):
        middle = len(seq) // 2
        anchors[seq[middle:middle + CENTRE]].append(i)
    found = defaultdict(set)
    for j, seq in enumerate(outer):
        for start in range(len(seq) - CENTRE + 1):
            for i in anchors.get(seq[start:start + CENTRE], ()):
                found[j].add(i)
    return found


def shifted_copies(train, held, columns):
    """Shifted-copy counts for each label of one held-out split."""
    reference = {c: train[c].str.upper().tolist() for c in columns}
    heldout = {c: held[c].str.upper().tolist() for c in columns}
    links = defaultdict(set)
    # A held-out row that contains the centre of a training row, in both columns.
    found = [centre_containers(heldout[c], reference[c]) for c in columns]
    for j in range(len(held)):
        links[j] |= set.intersection(*(f.get(j, set()) for f in found))
    # A training row that contains the centre of a held-out row, in both columns.
    found = [centre_containers(reference[c], heldout[c]) for c in columns]
    for i in range(len(train)):
        for j in set.intersection(*(f.get(i, set()) for f in found)):
            links[j].add(i)

    train_labels, held_labels = train["label"].tolist(), held["label"].tolist()
    with_copy = pd.Series([bool(links[j]) for j in range(len(held))])
    same = pd.Series([any(train_labels[i] == held_labels[j] for i in links[j])
                      for j in range(len(held))])
    rows = []
    for label in sorted(set(held_labels)):
        mask = pd.Series(held_labels).eq(label)
        n_copy = int(with_copy[mask].sum())
        n_same = int(same[mask].sum())
        rows.append({"label": label, "n_rows": int(mask.sum()),
                     "n_rows_with_copy": n_copy,
                     "pct_rows_with_copy": 100 * n_copy / mask.sum(),
                     "n_copy_same_label": n_same,
                     "pct_copy_same_label": 100 * n_same / n_copy if n_copy else float("nan")})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("combined_classes_csv", help="Path to combined_classes_results.csv")
    parser.add_argument("dataset_dir", help="Datasets directory holding the split files")
    parser.add_argument("output_csv", help="Where to write the reuse table")
    parser.add_argument("--reference-split", default="train",
                        help="Split the held-out splits are compared with (default: train)")
    parser.add_argument("--shifted-copies", metavar="CSV",
                        help="Also write the shifted copies of the GUE v2 pairs here")
    args = parser.parse_args()

    classes = canonicalize(pd.read_csv(args.combined_classes_csv))
    audited = classes[["collection", "dataset_name"]].drop_duplicates()

    rows, copies = [], []
    for collection, dataset_name in audited.itertuples(index=False):
        entry = load_entry(args.dataset_dir, collection, dataset_name)
        columns = entry["seq_col"]
        splits = entry["split_metadata"]
        if not isinstance(columns, list) or len(columns) < 2 or args.reference_split not in splits:
            continue
        pair = "+".join(columns)
        train = load_split(args.dataset_dir, entry, args.reference_split, joined=False)
        train[pair] = train[columns].agg("\t".join, axis=1)
        for split in sorted(s for s in splits if s != args.reference_split):
            held = load_split(args.dataset_dir, entry, split, joined=False)
            held[pair] = held[columns].agg("\t".join, axis=1)
            for column in columns + [pair]:
                rows.append({"collection": collection, "dataset_name": dataset_name,
                             "split": split, "column": column, **reuse(train, held, column)})
            if args.shifted_copies and collection == SHIFTED_COPY_COLLECTION:
                copies += [{"collection": collection, "dataset_name": dataset_name,
                            "split": split, **row} for row in shifted_copies(train, held, columns)]
        print(f"{collection}/{dataset_name}: {len(splits) - 1} held-out split(s)", file=sys.stderr)

    columns = ["collection", "dataset_name", "split", "column", "n_rows", "n_rows_reused",
               "pct_rows_reused", "n_rows_same_label", "pct_same_label"]
    pd.DataFrame(rows, columns=columns).to_csv(args.output_csv, index=False)
    print(f"Measured reuse in {len(rows)} dataset, split and column combinations", file=sys.stderr)
    if args.shifted_copies:
        columns = ["collection", "dataset_name", "split", "label", "n_rows", "n_rows_with_copy",
                   "pct_rows_with_copy", "n_copy_same_label", "pct_copy_same_label"]
        pd.DataFrame(copies, columns=columns).to_csv(args.shifted_copies, index=False)
        print(f"Measured shifted copies in {len(copies)} dataset, split and label combinations",
              file=sys.stderr)


if __name__ == "__main__":
    main()
