#!/usr/bin/env python3
"""
Measure how much of a split each Fail on contradictory labels or class-only characters rests on.

A QC report says that a dataset failed `Duplicate Sequences between Labels` or
`Unique bases`, not how many rows the Fail rests on. This counts them on the
reference split of each dataset that failed either check there, under the tool's
own rules, and stops if it cannot re-derive the Fail: sequence columns are joined
per row (the `merged` comparison), characters are compared as written, and a
regression target is split at its median into high (>= median) and low.

With `--duplication-rates`, it also measures, for each dataset flagged on
`Sequence Duplications within Labels` on that split, the share of rows that repeat
the sequence and label of an earlier row.

Usage:
    measure_defect_sizes.py <combined_classes_csv> <dataset_dir> <output_csv>
                            [--reference-split train] [--duplication-rates <csv>]

Output, one row per dataset and failed check:
    n_rows                 rows in the split
    n_rows_affected        rows whose sequence also occurs under the other label, or
                           that carry a character the other label never has
    pct_rows_affected      n_rows_affected as a percentage of n_rows
    n_distinct_sequences   distinct sequences that occur under both labels
    max_accuracy           the highest accuracy any model can reach on the split,
                           since a sequence under both labels is wrong under all
                           but its most frequent one
    class_only_characters  the characters only one label has, as "label: characters"
    n_rows_only_class_characters
                           rows made only of characters that the other label never has

Duplication-rate output, one row per flagged dataset, highest rate first:
    flag                   the flag gb-qc gave the dataset on that split
    n_rows                 rows in the split
    n_rows_duplicated      rows that repeat the sequence and label of an earlier row
    pct_rows_duplicated    n_rows_duplicated as a percentage of n_rows
"""

import sys
import json
import argparse
from pathlib import Path

import pandas as pd

from check_names import canonicalize


CHECKS = ["Duplicate Sequences between Labels", "Unique bases"]
DUPLICATION_CHECK = "Sequence Duplications within Labels"


def load_entry(dataset_dir, collection, dataset_name):
    """The dataset's record in its collection's metadata JSON."""
    path = Path(dataset_dir) / collection / f"{collection}_metadata.json"
    datasets = json.loads(path.read_text())["datasets"]
    return next(d for d in datasets if d["dataset_name"] == dataset_name)


def load_split(dataset_dir, entry, split, joined=True):
    """Sequences and labels of one split, as gb-qc compared them.

    `joined=False` keeps the sequence columns apart instead of joining them into
    `sequence`; the labels are the same either way.
    """
    df = pd.read_csv(Path(dataset_dir) / entry["split_metadata"][split]["dataset_path"])
    columns = entry["seq_col"] if isinstance(entry["seq_col"], list) else [entry["seq_col"]]
    sequences = df[columns].astype(str)
    frame = (pd.DataFrame({"sequence": sequences.agg("".join, axis=1)}) if joined
             else sequences.copy())
    frame["label"] = df[entry["label_col"]]
    if entry["task_type"] == "Regression":
        frame["label"] = pd.to_numeric(frame["label"], errors="coerce")
        frame = frame.dropna(subset=["label"])
        frame["label"] = frame["label"].ge(frame["label"].median()).map({True: "high", False: "low"})
    else:
        names = entry.get("label_categories") or {}
        frame["label"] = frame["label"].map(lambda value: names.get(str(value), str(value)))
    return frame


def contradictory_labels(frame):
    counts = frame.groupby(["sequence", "label"]).size().unstack(fill_value=0)
    shared = counts[counts.gt(0).sum(axis=1) > 1]
    errors = int((shared.sum(axis=1) - shared.max(axis=1)).sum())
    return {
        "n_rows_affected": int(shared.to_numpy().sum()),
        "n_distinct_sequences": len(shared),
        "max_accuracy": 1 - errors / len(frame),
    }


def class_only_characters(frame):
    alphabets = {label: set("".join(group)) for label, group in frame.groupby("label")["sequence"]}
    only = {
        label: alphabet - set().union(*(a for other, a in alphabets.items() if other != label))
        for label, alphabet in alphabets.items()
    }
    affected = frame.apply(lambda row: bool(only[row["label"]] & set(row["sequence"])), axis=1)
    entirely = frame.apply(lambda row: set(row["sequence"]) <= only[row["label"]], axis=1)
    return {
        "n_rows_affected": int(affected.sum()),
        "class_only_characters": "; ".join(
            f"{label}: {''.join(sorted(chars))}" for label, chars in only.items() if chars),
        "n_rows_only_class_characters": int(entirely.sum()),
    }


def duplication_rates(classes, dataset_dir, split):
    """The share of duplicated rows in each dataset the within-label check flags."""
    flagged = classes[classes["check"].eq(DUPLICATION_CHECK) & classes["split"].eq(split)
                      & classes["flag"].isin(["Warning", "Fail"])]
    rows = []
    for collection, dataset_name, flag in flagged[["collection", "dataset_name", "flag"]].itertuples(
            index=False):
        frame = load_split(dataset_dir, load_entry(dataset_dir, collection, dataset_name), split)
        duplicated = len(frame) - len(frame.drop_duplicates(["sequence", "label"]))
        if duplicated == 0:
            sys.exit(f"{collection}/{dataset_name}: gb-qc reports a {flag} on "
                     f"'{DUPLICATION_CHECK}' but the {split} split repeats no row; the rules "
                     f"here no longer match the tool's.")
        rows.append({"collection": collection, "dataset_name": dataset_name, "split": split,
                     "flag": flag, "n_rows": len(frame), "n_rows_duplicated": duplicated,
                     "pct_rows_duplicated": 100 * duplicated / len(frame)})
    columns = ["collection", "dataset_name", "split", "flag", "n_rows", "n_rows_duplicated",
               "pct_rows_duplicated"]
    return pd.DataFrame(rows, columns=columns).sort_values("pct_rows_duplicated", ascending=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("combined_classes_csv", help="Path to combined_classes_results.csv")
    parser.add_argument("dataset_dir", help="Datasets directory holding the split files")
    parser.add_argument("output_csv", help="Where to write the size table")
    parser.add_argument("--reference-split", default="train",
                        help="Split the class checks are summarized on (default: train)")
    parser.add_argument("--duplication-rates", metavar="CSV",
                        help="Also write the duplication rate of each flagged dataset here")
    args = parser.parse_args()

    classes = canonicalize(pd.read_csv(args.combined_classes_csv))
    failed = classes[classes["check"].isin(CHECKS) & classes["flag"].eq("Fail")
                     & classes["split"].eq(args.reference_split)]

    rows = []
    for (collection, dataset_name), checks in failed.groupby(["collection", "dataset_name"]):
        entry = load_entry(args.dataset_dir, collection, dataset_name)
        frame = load_split(args.dataset_dir, entry, args.reference_split)
        for check in sorted(checks["check"]):
            size = contradictory_labels(frame) if check == CHECKS[0] else class_only_characters(frame)
            if size["n_rows_affected"] == 0:
                sys.exit(f"{collection}/{dataset_name}: gb-qc reports a Fail on '{check}' "
                         f"but the {args.reference_split} split shows none; the rules here "
                         f"no longer match the tool's.")
            rows.append({
                "collection": collection,
                "dataset_name": dataset_name,
                "split": args.reference_split,
                "check": check,
                "n_rows": len(frame),
                **size,
                "pct_rows_affected": 100 * size["n_rows_affected"] / len(frame),
            })

    columns = ["collection", "dataset_name", "split", "check", "n_rows", "n_rows_affected",
               "pct_rows_affected", "n_distinct_sequences", "max_accuracy", "class_only_characters",
               "n_rows_only_class_characters"]
    table = pd.DataFrame(rows, columns=columns)
    for column in ["n_distinct_sequences", "n_rows_only_class_characters"]:
        table[column] = table[column].astype("Int64")
    table.to_csv(args.output_csv, index=False)
    print(f"Measured {len(rows)} defect Fails on the {args.reference_split} split", file=sys.stderr)

    if args.duplication_rates:
        rates = duplication_rates(classes, args.dataset_dir, args.reference_split)
        rates.to_csv(args.duplication_rates, index=False)
        print(f"Measured the duplication rate of {len(rates)} flagged datasets", file=sys.stderr)


if __name__ == "__main__":
    main()
