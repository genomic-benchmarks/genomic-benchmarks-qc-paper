#!/usr/bin/env python
"""Which datasets get a baseline, how big each one will be, and which cannot.

Runs off the collection metadata alone - no sequence file is opened here. The
corpus is 6.7 million sequences and the training jobs are about to read all of
them once, so a planning stage that read them again would double the pipeline's
I/O to learn what the metadata already records.

**The inclusion decision.** A dataset needs a training split, and
`miRBench/AGO2_eCLIP_Klimentova2022` does not have one: it ships a test split by
design, to be scored by a model trained on one of the other two miRBench
datasets. It goes to `excluded_datasets.csv` with that reason rather than being
dropped where nobody sees it.

**A size class per dataset**, which lets Nextflow ask for 16 GB for the
eighty-odd small ones instead of 64 GB for all of them. The estimate is
deliberately an over-estimate - it assumes the tool's position window reaches the
longest sequence, where the training job will usually resolve something shorter -
because a job that asks for too much memory queues slowly while a job that asks
for too little dies four hours in.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

# Above this many matrix cells - rows x columns, after the training job's own
# subsampling - a dataset goes to the large-memory queue. From the measured
# float32 matrices: 5e7 cells is 200 MB of features, and every dataset is either
# far below or far above.
LARGE_CELL_THRESHOLD = 5e7


def normalise_task(task_type: str) -> str:
    """`Binary classification` and `Binary Classification` are one task type.

    The collections disagree on the capital, and grouping on the raw string
    splits the corpus into three task types instead of two.
    """
    lowered = (task_type or "").strip().lower()
    if lowered.startswith("binary"):
        return "binary"
    if lowered.startswith("regression"):
        return "regression"
    return lowered or "unknown"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset-dir", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--max-positions", type=int, default=1000)
    parser.add_argument("--max-cells", type=float, default=4e8)
    parser.add_argument("--use-val-in-train", type=int, default=1,
                        help="1 folds a shipped validation split into the training pool")
    args = parser.parse_args()

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import gb_data  # noqa: E402

    args.out_dir.mkdir(parents=True, exist_ok=True)
    specs = gb_data.load_specs(args.dataset_dir)

    included, excluded = [], []
    for (collection, dataset), spec in sorted(specs.items()):
        train_pool_splits = ["train"]
        if args.use_val_in_train and "val" in spec.paths:
            train_pool_splits.append("val")
        # Everything the model is scored on: what is left once the training pool is
        # taken out. `test_leftout` is a held-out split like any other.
        held_out = [s for s in spec.paths if s not in train_pool_splits and s != "train"]

        if "train" not in spec.paths:
            excluded.append({
                "collection": collection,
                "dataset_name": dataset,
                "task_type": spec.task_type,
                "splits": ",".join(sorted(spec.paths)),
                "reason": "no training split: the collection ships this dataset to be "
                          "scored by a model trained on another one of its datasets",
            })
            continue
        if not held_out:
            excluded.append({
                "collection": collection,
                "dataset_name": dataset,
                "task_type": spec.task_type,
                "splits": ",".join(sorted(spec.paths)),
                "reason": "no held-out split left once the training pool is taken out",
            })
            continue

        n_train_pool = sum(spec.sizes.get(s, 0) for s in train_pool_splits)
        alphabet = len(spec.alphabet) or 4
        min_length, max_length = _length_range(args.dataset_dir, collection, dataset)
        fixed_length = min_length == max_length and min_length > 0

        # The upper bound on the window, not the window: the training job
        # recomputes the tool's own, which is never wider than this.
        positions = min(max_length, args.max_positions)
        directions = 1 if fixed_length else 2
        n_features = 2 + alphabet + alphabet ** 2 + positions * alphabet * directions
        n_rows = min(n_train_pool, int(args.max_cells // max(n_features, 1)))

        included.append({
            "collection": collection,
            "dataset_name": dataset,
            "task": normalise_task(spec.task_type),
            "task_type": spec.task_type,
            "train_pool_splits": "+".join(train_pool_splits),
            "held_out_splits": ",".join(held_out),
            "n_train_pool": n_train_pool,
            "n_held_out": sum(spec.sizes.get(s, 0) for s in held_out),
            "min_seq_length": min_length,
            "max_seq_length": max_length,
            "fixed_length": fixed_length,
            "alphabet_size": alphabet,
            "est_n_features": n_features,
            "est_n_rows": n_rows,
            "est_cells": n_features * n_rows,
            "size_class": "large" if n_features * n_rows > LARGE_CELL_THRESHOLD else "small",
        })

    index = pd.DataFrame(included)
    index.to_csv(args.out_dir / "dataset_index.csv", index=False)
    pd.DataFrame(excluded).to_csv(args.out_dir / "excluded_datasets.csv", index=False)

    print(f"{len(index)} datasets to train, {len(excluded)} excluded")
    if len(index):
        print(index.groupby(["task", "size_class"]).size().to_string())
        capped = index[index["max_seq_length"] > args.max_positions]
        print(f"position cap may bind on {len(capped)} datasets "
              f"(--max-positions {args.max_positions})")
        print(f"cell budget may bind on {(index.est_n_rows < index.n_train_pool).sum()} datasets "
              f"(--max-cells {args.max_cells:g})")
    for row in excluded:
        print(f"  excluded {row['collection']}/{row['dataset_name']}: {row['reason']}")


def _length_range(dataset_dir: Path, collection: str, dataset: str) -> tuple[int, int]:
    """Shortest and longest sequence over every split, from the metadata.

    A pair dataset's two columns are concatenated by the loader, so its length is
    the sum of its columns': this reads the per-column ranges and adds them rather
    than taking the maximum.
    """
    record = json.loads(
        (dataset_dir / collection / f"{collection}_metadata.json").read_text())
    entry = next(e for e in record["datasets"] if e["dataset_name"] == dataset)
    minimum = maximum = 0
    for split in (entry.get("split_metadata") or {}).values():
        low = high = 0
        for column in (split.get("seq_length") or {}).values():
            if isinstance(column, dict):
                low += int(column.get("min") or 0)
                high += int(column.get("max") or 0)
        minimum = low if minimum == 0 else min(minimum, low)
        maximum = max(maximum, high)
    return minimum, maximum


if __name__ == "__main__":
    main()
