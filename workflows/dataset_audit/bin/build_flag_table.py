#!/usr/bin/env python3
"""
Build the full per-dataset QC flag table, the data of Supplementary Data 2.

Every audited dataset, including those the rollups leave out, by every check,
named in full. It is a table, not a figure: at the 8 pt floor its 100 rows (93
datasets, 7 collection headers) need 340 mm, and a figure gets one 247 mm page.

The counts are over all ten checks, as the table prints them; the summary's
`n_checks_failed` and `n_checks_warning` count the nine class checks only.

Usage:
    build_flag_table.py <audit_dir> <output_dir>

Arguments:
    audit_dir:  directory holding dataset_level_summary.csv (build_audit_summary.py)
    output_dir: directory to write the CSV into
"""

import argparse
import csv
import sys
from pathlib import Path

import pandas as pd

# The audit figure's check order and names, imported so the two cannot drift.
from plot_audit_overview import CATEGORY_CHECK_ORDER, CHECK_LABELS  # noqa: E402

# A check that could not run (leakage, for the one dataset without a training
# split): not a Pass, so it is written as a word.
NOT_EVALUATED = "n/a"

# The four columns before the ten flags.
LEADING = [
    ("collection", "Collection"),
    ("dataset_name", "Dataset"),
    # The split the class checks were read on: train, or test for the one dataset
    # without a training split.
    ("reference_split", "Reference split"),
    # Worst of the ten, as Figure 2a counts it; read from the summary, not recomputed.
    ("overall_verdict", "Worst flag"),
]


def flag_columns():
    """The ten flag columns of the summary, in the order the paper reads them."""
    return [f"flag: {check}" for check in CATEGORY_CHECK_ORDER]


def ordered(summary):
    """
    One row per dataset: collections alphabetically, worst-first within each.

    Sorted by flags, then Fails, then name, so the order never depends on the input's.
    """
    checks = flag_columns()
    summary = summary.copy()
    summary["n_flagged"] = summary[checks].isin(["Warning", "Fail"]).sum(axis=1)
    summary["n_failed"] = summary[checks].eq("Fail").sum(axis=1)
    return summary.sort_values(
        ["collection", "n_flagged", "n_failed", "dataset_name"],
        ascending=[True, False, False, True])


def rows(summary):
    """Every dataset as one record, in the printing order and with the headers."""
    checks = flag_columns()
    out = []
    for _, dataset in ordered(summary).iterrows():
        record = {header: dataset[column] for column, header in LEADING}
        record["Checks flagged"] = int(
            sum(dataset[c] in ("Warning", "Fail") for c in checks))
        record["Checks failed"] = int(sum(dataset[c] == "Fail" for c in checks))
        for check, column in zip(CATEGORY_CHECK_ORDER, checks):
            flag = dataset[column]
            record[CHECK_LABELS.get(check, check)] = (
                NOT_EVALUATED if pd.isna(flag) else flag)
        out.append(record)
    return out


def write(records, path):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def main():
    parser = argparse.ArgumentParser(
        description="Build the full per-dataset QC flag table",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("audit_dir", help="Directory with build_audit_summary.py output")
    parser.add_argument("output_dir", help="Directory to write the CSV into")
    args = parser.parse_args()

    output_path = Path(args.output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    # Every audited dataset, including those without the reference split.
    summary = pd.read_csv(Path(args.audit_dir) / "dataset_level_summary.csv")
    records = rows(summary)

    # A fixed name, not the registry's stem: this is the workbook's data, not the
    # item, so renumbering the paper needs no re-run here.
    path = output_path / "flag_matrix.csv"
    write(records, path)

    flagged = sum(r["Checks flagged"] for r in records)
    unevaluated = sum(1 for r in records for v in r.values() if v == NOT_EVALUATED)
    print(f"Wrote {path}: {len(records)} datasets x "
          f"{len(CATEGORY_CHECK_ORDER)} checks, {flagged} flags, "
          f"{unevaluated} cell(s) not evaluated", file=sys.stderr)


if __name__ == "__main__":
    main()
