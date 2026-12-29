#!/usr/bin/env python3
"""One row per mRNABench reporter library and held-out split: as audited, and on its UTR alone.

Joins the UTR reuse counts of `cut_reporter_utrs.py`, the leaked share and flag
of `evaluate-splits` on the UTRs alone, and the audited leaked share of the whole
sequence from the QC run's combined table. As in Methods 4.4, a dataset is
described by whichever held-out split leaks more.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_report(path: Path) -> tuple[str, float]:
    """The flag and the leaked share of held-out sequences from one gb-qc report."""
    with path.open() as fh:
        rows = list(csv.DictReader(fh))
    if len(rows) != 1 or rows[0]["Check"] != "Data Leakage":
        raise SystemExit(f"{path}: expected one Data Leakage row, found {rows}")
    return rows[0]["Flag"], float(rows[0]["Percentage of leaked queries"].rstrip("%"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variable-regions", type=Path, required=True,
                    help="the per-split table cut_reporter_utrs.py writes")
    ap.add_argument("--reports", type=Path, nargs="+", required=True,
                    help="gb-qc reports named <dataset>_train_vs_<held-out split>.csv")
    ap.add_argument("--qc-results-dir", type=Path, required=True,
                    help="the dataset_qc run the audit read, for combined_splits_results.csv")
    ap.add_argument("--out", type=Path, required=True, help="output directory")
    args = ap.parse_args()

    scans = {}
    for path in args.reports:
        dataset, held_out = path.stem.rsplit("_train_vs_", 1)
        scans[(dataset, held_out)] = read_report(path)

    audited = {}
    with (args.qc_results_dir / "combined_splits_results.csv").open() as fh:
        for row in csv.DictReader(fh):
            if row["check"] == "Data Leakage" and row["train_split"] == "train":
                audited[(row["dataset_name"], row["test_split"])] = (
                    row["flag"], float(row["percentage_of_leaked_queries"].rstrip("%")))

    with args.variable_regions.open() as fh:
        rows = list(csv.DictReader(fh))
    for row in rows:
        key = (row["dataset_name"], row["held_out_split"])
        if key not in scans or key not in audited:
            raise SystemExit(f"{key}: missing a UTR scan or an audited leakage result")
        row["audited_flag"], row["audited_leaked_pct"] = audited[key]
        row["utr_flag"], row["utr_leaked_pct"] = scans[key]
    if len(scans) != len(rows):
        raise SystemExit(f"{len(scans)} scans for {len(rows)} split pairs")

    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "utr_leakage.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
