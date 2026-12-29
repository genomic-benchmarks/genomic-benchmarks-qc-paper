#!/usr/bin/env python3
"""
Extract per-dataset biological annotations from a collection metadata JSON.

The descriptive fields the audit needs (task category, molecular level, species,
size, length), one row per dataset; dataset_qc's `parse_metadata.py` emits the
technical ones.

Usage:
    parse_dataset_annotations.py <collection> <dataset_dir>

Arguments:
    collection:  Name of the collection to process
    dataset_dir: Path to the datasets directory

Output:
    {collection}_annotations.tsv: one row per dataset entry, excluded ones included.
"""

import json
import sys
import argparse
from pathlib import Path


FIELDS = [
    "collection",
    "dataset_name",
    "task_category",
    "molecular_level",
    "task_type",
    "species",
    "n_species",
    "splits",
    "train_size",
    "total_size",
    "min_seq_length",
    "max_seq_length",
    "n_seq_columns",
    "excluded",
]

# Hand-curated metadata varies in case and spacing ("Binary Classification"); fold
# it so one task type is not grouped as two.
TASK_TYPE_CANONICAL = {
    "binary classification": "Binary classification",
    "regression": "Regression",
    "multi-class classification": "Multi-class classification",
    "multi-label classification": "Multi-label classification",
}

# Multi-species datasets are pipe-separated.
SPECIES_SEPARATOR = "|"


def canonical_task_type(task_type):
    if not task_type:
        return ""
    return TASK_TYPE_CANONICAL.get(task_type.strip().lower(), task_type.strip())


def summarize_sizes(split_metadata):
    """Return (train_size, total_size) over all splits; blank when unavailable."""
    if not split_metadata:
        return "", ""

    sizes = {
        split: entry.get("dataset_size")
        for split, entry in split_metadata.items()
        if entry.get("dataset_size") is not None
    }
    if not sizes:
        return "", ""

    train_size = sizes.get("train", "")
    return train_size, sum(sizes.values())


def summarize_lengths(split_metadata):
    """
    Return (min, max) sequence length across every split.

    Several sequence columns are measured concatenated, as in the QC tables'
    `merged` report: their minima and maxima are added, which is exact when at most
    one column varies in length (as in miRBench). Splits with an unrecorded column
    length are skipped.
    """
    if not split_metadata:
        return "", ""

    minima, maxima = [], []
    for entry in split_metadata.values():
        columns = list((entry.get("seq_length") or {}).values())
        if not columns or any(s.get("min") is None or s.get("max") is None
                              for s in columns):
            continue
        minima.append(sum(s["min"] for s in columns))
        maxima.append(sum(s["max"] for s in columns))

    if not minima or not maxima:
        return "", ""
    return int(min(minima)), int(max(maxima))


def dataset_row(collection, dataset):
    species = dataset.get("species") or ""
    split_metadata = dataset.get("split_metadata") or {}
    train_size, total_size = summarize_sizes(split_metadata)
    min_length, max_length = summarize_lengths(split_metadata)

    return {
        "collection": collection,
        "dataset_name": dataset["dataset_name"],
        "task_category": dataset.get("task_category") or "",
        "molecular_level": dataset.get("molecular_level") or "",
        "task_type": canonical_task_type(dataset.get("task_type")),
        "species": species,
        "n_species": len([s for s in species.split(SPECIES_SEPARATOR) if s.strip()]),
        "splits": ",".join(dataset.get("splits") or []),
        "train_size": train_size,
        "total_size": total_size,
        "min_seq_length": min_length,
        "max_seq_length": max_length,
        # Several columns have no single 5'-to-3' axis; positional plots check this.
        "n_seq_columns": len(dataset.get("seq_col") or []),
        "excluded": dataset.get("excluded") or "",
    }


def parse_annotations(collection, dataset_dir):
    meta_path = Path(dataset_dir) / collection / f"{collection}_metadata.json"
    if not meta_path.exists():
        print(f"Error: Metadata file not found: {meta_path}", file=sys.stderr)
        return None

    with open(meta_path) as f:
        metadata = json.load(f)

    rows = [dataset_row(collection, dataset) for dataset in metadata["datasets"]]

    output_file = f"{collection}_annotations.tsv"
    with open(output_file, "w") as f:
        f.write("\t".join(FIELDS) + "\n")
        for row in rows:
            f.write("\t".join(str(row[field]) for field in FIELDS) + "\n")

    included = sum(1 for row in rows if not row["excluded"])
    print(
        f"{collection}: {len(rows)} dataset entries "
        f"({included} included, {len(rows) - included} excluded) -> {output_file}",
        file=sys.stderr,
    )
    return output_file


def main():
    parser = argparse.ArgumentParser(
        description="Extract per-dataset annotations from a collection metadata JSON",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("collection", help="Name of the collection to process")
    parser.add_argument("dataset_dir", help="Path to the datasets directory")
    args = parser.parse_args()

    try:
        if parse_annotations(args.collection, args.dataset_dir):
            sys.exit(0)
        sys.exit(1)
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
