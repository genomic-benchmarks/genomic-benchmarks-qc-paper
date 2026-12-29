#!/usr/bin/env python3
"""
Score the QC-feature baseline's archived held-out predictions in MCC, the metric
GENEB reports, so that the baseline and GENEB's models can be set side by side on
the same test split.

Reads `predictions/` and `tables/baseline_results.csv` from the corpus arm of a
joint_checks run; nothing is trained or tuned. Only the classifier arm is read,
on all 92 datasets. MCC comes from the score cut at 0.5 (score > 0.5 is class 1,
XGBoost's own `predict` rule), fixed in advance and never moved on the test split.

The AUROC and row count recomputed here must equal those baseline_results.csv
reports for the same dataset, arm and split; a difference means a file was
misread, and the script stops.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd
from sklearn import metrics as skm

ARM = "classifier"
THRESHOLD = 0.5
AUROC_TOLERANCE = 1e-6


def check_against_results(frame, results, collection, dataset, split):
    """Stop if this file does not reproduce the corpus arm's own AUROC and row count."""
    row = results[(results["collection"] == collection) & (results["dataset_name"] == dataset)
                  & (results["model"] == ARM) & (results["split"] == split)]
    if len(row) != 1:
        sys.exit(f"{collection}/{dataset} {ARM} {split}: {len(row)} rows in "
                 "baseline_results.csv, expected 1.")
    row = row.iloc[0]
    if int(row["n"]) != len(frame):
        sys.exit(f"{collection}/{dataset} {ARM} {split}: {len(frame)} predictions, but "
                 f"baseline_results.csv reports n = {int(row['n'])}.")
    auroc = skm.roc_auc_score(frame["label"].to_numpy(dtype=int), frame["score"].to_numpy(dtype=float))
    if abs(auroc - float(row["auroc"])) > AUROC_TOLERANCE:
        sys.exit(f"{collection}/{dataset} {ARM} {split}: AUROC {auroc:.6f} recomputed, "
                 f"{float(row['auroc']):.6f} in baseline_results.csv.")
    return abs(auroc - float(row["auroc"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("predictions_dir", type=Path,
                        help="corpus_arm/predictions/ of a joint_checks run")
    parser.add_argument("baseline_results", type=Path,
                        help="corpus_arm/tables/baseline_results.csv of the same run")
    parser.add_argument("out_csv", type=Path)
    args = parser.parse_args()

    results = pd.read_csv(args.baseline_results)
    files = sorted(args.predictions_dir.glob("*__predictions.csv"))
    if not files:
        sys.exit(f"No *__predictions.csv files in {args.predictions_dir}.")

    rows, worst_delta = [], 0.0
    for path in files:
        predictions = pd.read_csv(path)
        collection = predictions["collection"].iloc[0]
        dataset = predictions["dataset_name"].iloc[0]
        classifier = predictions[predictions["model"] == ARM]
        if classifier.empty:
            sys.exit(f"{path.name}: no {ARM} predictions.")
        for split, frame in classifier.groupby("split", sort=True):
            worst_delta = max(worst_delta,
                              check_against_results(frame, results, collection, dataset, split))
            predicted = (frame["score"].to_numpy(dtype=float) > THRESHOLD).astype(int)
            rows.append({
                "collection": collection,
                "dataset_name": dataset,
                "split": split,
                "n": len(frame),
                "mcc": float(skm.matthews_corrcoef(frame["label"].to_numpy(dtype=int), predicted)),
            })

    table = pd.DataFrame(rows)
    table.to_csv(args.out_csv, index=False)
    print(f"{len(files)} prediction files, {len(table)} values; "
          f"largest AUROC difference from baseline_results.csv {worst_delta:.2e}.")


if __name__ == "__main__":
    main()
