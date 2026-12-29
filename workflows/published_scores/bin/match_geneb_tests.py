#!/usr/bin/env python3
"""Check the `confirmed` column of published_scores.csv against GENEB's own test splits.

Methods 4.5 matches a GENEB task to a corpus dataset when the two test splits contain
identical (sequence, label) pairs. For each dataset in published_scores.csv (its GENEB
task is the key in the `table` column), this downloads GENEB's test split from the
Hugging Face dataset that GENEB's benchmark specification pins, reads the corpus test
split from `datasets/`, and compares the two as multisets of (upper-cased sequence,
label) pairs. Every row of a matching dataset must say `confirmed = yes`, except those
of a model not in GENEB's paper; every row of another dataset must say `no`. Exits
non-zero if the column disagrees.

    match_geneb_tests.py                      # downloads into a temporary folder
    match_geneb_tests.py --cache DIR          # keeps the downloads in DIR for a re-run

Standard library only. Needs the corpus test splits under `datasets/`
(`common/bin/fetch_datasets.py` downloads the published ones; the 16 test splits
of `nucleotide_benchmarks` come from their notebook).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import sys
import tempfile
import urllib.request
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SCORES = Path(__file__).resolve().parents[1] / "published_scores.csv"

# `dataset` in benchmark/benchmark_spec.json of github.com/darlednik/GENEB at commit
# 9642d48, the commit published_scores.csv reads its values from.
GENEB_DATA = ("https://huggingface.co/datasets/darlednik/geneb-tasks/resolve/"
              "4edd705be573e48c585c2cf79dc320f9f43c7b04/tasks/{task}/test.csv")
TASK_KEY = re.compile(r"results\.full\.(\S+)\.MCC\b")


def label_key(value: str) -> str:
    """`1`, `1.0` and ` 1` are one label."""
    value = value.strip()
    try:
        number = float(value)
    except ValueError:
        return value
    return str(int(number)) if number.is_integer() else value


def pairs(rows, sequence_column: str, label_column: str) -> Counter:
    return Counter((row[sequence_column].strip().upper(), label_key(row[label_column]))
                   for row in rows)


def corpus_test(datasets_dir: Path, collection: str, dataset: str) -> Counter:
    record = json.loads((datasets_dir / collection / f"{collection}_metadata.json").read_text())
    entry = next(e for e in record["datasets"] if e["dataset_name"] == dataset)
    (sequence_column,) = entry["seq_col"]
    path = datasets_dir / entry["split_metadata"]["test"]["dataset_path"].lstrip("./")
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return pairs(csv.DictReader(handle), sequence_column, entry["label_col"])


def geneb_test(task: str, cache: Path) -> Counter:
    path = cache / task / "test.csv"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        request = urllib.request.Request(GENEB_DATA.format(task=task),
                                         headers={"User-Agent": "match_geneb_tests.py"})
        with urllib.request.urlopen(request, timeout=120) as response:
            path.write_bytes(response.read())
    with path.open(newline="") as handle:
        return pairs(csv.DictReader(handle), "text", "label")


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--datasets-dir", type=Path, default=ROOT / "datasets")
    parser.add_argument("--scores", type=Path, default=SCORES)
    parser.add_argument("--cache", type=Path,
                        help="where to keep GENEB's test splits; a temporary folder if not given")
    args = parser.parse_args()

    with args.scores.open(newline="") as handle:
        rows = [row for row in csv.DictReader(handle) if row["metric"] == "mcc"]
    datasets = {}
    for row in rows:
        key = (row["collection"], row["dataset_name"])
        task = TASK_KEY.search(row["table"]).group(1)
        if datasets.setdefault(key, task) != task:
            raise SystemExit(f"{key}: two GENEB tasks, {datasets[key]} and {task}")
    # A model that is not in GENEB's paper is `no` on every dataset, matched or not.
    models = {row["model"] for row in rows}
    unpublished = {m for m in models
                   if all(r["confirmed"] == "no" for r in rows if r["model"] == m)}

    with tempfile.TemporaryDirectory() as temporary:
        cache = args.cache or Path(temporary)
        problems, matched = [], 0
        for (collection, dataset), task in sorted(datasets.items()):
            ours = corpus_test(args.datasets_dir, collection, dataset)
            theirs = geneb_test(task, cache)
            if ours == theirs:
                verdict, matched = "identical", matched + 1
            elif not ours - theirs:
                verdict = f"GENEB holds the corpus test split and {sum((theirs - ours).values())} more"
            else:
                verdict = f"differ: {sum((ours - theirs).values())} corpus pairs not in GENEB"
            print(f"{collection}/{dataset} vs {task}: {sum(ours.values())} and "
                  f"{sum(theirs.values())} pairs, {verdict}")
            expected = "yes" if ours == theirs else "no"
            wrong = [r["model"] for r in rows
                     if (r["collection"], r["dataset_name"]) == (collection, dataset)
                     and r["model"] not in unpublished and r["confirmed"] != expected]
            if wrong:
                problems.append(f"{collection}/{dataset}: confirmed is not '{expected}' "
                                f"for {len(wrong)} models, e.g. {wrong[0]}")

    print(f"\n{matched} of {len(datasets)} GENEB tasks have the corpus test split exactly; "
          f"not in GENEB's paper, so never confirmed: {', '.join(sorted(unpublished)) or 'none'}.")
    for line in problems:
        print(f"MISMATCH  {line}")
    if not problems:
        print("The confirmed column agrees with the comparison on every dataset.")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
