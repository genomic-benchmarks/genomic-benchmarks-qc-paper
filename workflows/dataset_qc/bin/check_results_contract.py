#!/usr/bin/env python3
"""What a dataset_qc results directory promises, and whether this one keeps it.

The readers of a finished run and what each reads are tabled in ../README.md. They
name these paths with no shared import, so a renamed table would go unnoticed until a
reader ran. This file is that contract, executable. run_pipeline.sh runs it on the
tree it just published; by hand it also checks an unpacked Zenodo archive:

    python3 check_results_contract.py runs/dataset_qc/published

Reads only published files (never work/), needs only the standard library, and
writes nothing.
"""

import argparse
import csv
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_names import COLUMN_ALIASES, canonical_row_key  # noqa: E402
from derive_data4agents_record import (  # noqa: E402
    RECORD_DIR, VISIBLE_SPLITS, visible_member, worst_flag)

# The three tables dataset_audit opens by name, and the columns it reads from them.
# Columns are matched by name; their order is not part of the contract. The _full
# table adds the per-position and per-nucleotide rows and is three orders of
# magnitude larger.
COMBINED_TABLES = {
    "combined_classes_results.csv": (
        "collection", "dataset_name", "split", "check", "flag"),
    "combined_classes_results_full.csv": (
        "collection", "dataset_name", "split", "check", "flag"),
    "combined_splits_results.csv": (
        "collection", "dataset_name", "train_split", "test_split", "check", "flag",
        "percentage_of_leaked_queries", "percentage_of_leaked_targets"),
}

# What identifies one class comparison, in both class tables.
CLASS_KEY = ("collection", "dataset_name", "split")

# combined_splits_results.csv holds two kinds of row. A comparison (empty
# `statistic`) carries the two leakage percentages and has a report under
# datasets/. A rollup carries this string: one per dataset, synthesised by
# combine_splits_results.py with the worst flag of its comparisons, and no report.
#
# The string is also spelled out in combine_splits_results.py
# (LEAKAGE_STATISTIC_NAME), derive_data4agents_record.py (LEAKAGE_STATISTIC) and
# dataset_audit/bin/build_audit_summary.py (LEAKAGE_STATISTIC_KEY), which selects
# on it. None imports it from another, so a change to one should fail here.
LEAKAGE_STATISTIC = "Split leakage (percentage_of_leaked_queries)"

# Everything else a consumer may rely on, as <path>: <who reads it>.
REQUIRED_DIRS = {
    "datasets": "design_studies/bin/extract_dataset_scale.py, and any reader tracing "
                "a flag back to the report that raised it",
    "metadata": "the dataset/split manifest the run was scheduled from",
    "validation": "why a collection was skipped, when one was",
    "zenodo": "one HTML archive per dataset - what a reader downloads",
}

# gb-qc lower-cases its directory names, so only the shape of a report path is
# predictable, not the sequence-column part.
CLASS_REPORTS = "{collection}/{dataset}/{split}/class/*/*/gb-qc-report.csv"
SPLIT_REPORTS = ("{collection}/{dataset}/splits/{train}_vs_{test}"
                 "/split/*/*/gb-qc-report.csv")


class Report:
    """Every check's finding, so one run says everything rather than the first thing."""

    def __init__(self):
        self.failures = []
        self.notes = []

    def ok(self, note):
        self.notes.append(f"  ok    {note}")

    def fail(self, problem, advice=""):
        self.failures.append(problem + (f"\n        {advice}" if advice else ""))
        self.notes.append(f"  FAIL  {problem.splitlines()[0]}")


def read_table(path, required_columns, report, key_columns=None):
    """The rows of one combined table, or None if it is unusable.

    With key_columns, only the set of those columns' values is kept: the _full
    table is 2.6 million rows and 360 MB, and only its comparisons are needed.
    """
    if not path.exists():
        report.fail(
            f"{path.name} is missing from {path.parent}",
            "dataset_audit opens all three by name and refuses to start without "
            "them, and core_set opens two of the three. If this is an unpacked "
            "archive, the archive is incomplete.")
        return None

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        # Archived and fresh runs spell the dataset column differently; check_names
        # maps the alias, so the contract checks what downstream reads.
        header = [COLUMN_ALIASES.get(c, c) for c in (reader.fieldnames or [])]
        missing = [column for column in required_columns if column not in header]
        if missing:
            report.fail(
                f"{path.name} is missing column(s): {', '.join(missing)}",
                f"It has: {', '.join(header) or '(no header)'}. These columns are "
                "read by name downstream, so a rename here is a silent wrong "
                "answer there rather than an error.")
            return None
        if key_columns:
            rows = {tuple(canonical_row_key(row, column) for column in key_columns)
                    for row in reader}
        else:
            rows = [{COLUMN_ALIASES.get(k, k): v for k, v in row.items()}
                    for row in reader]

    if not rows:
        report.fail(f"{path.name} has a header and no rows",
                    "A run that measured nothing publishes exactly this.")
        return None

    unit = "distinct comparisons" if key_columns else "rows"
    report.ok(f"{path.name}: {len(rows)} {unit}, {len(header)} columns")
    return rows


def check_tables(results, report):
    """The three tables, their columns, and whether the two class tables agree."""
    tables = {
        name: read_table(results / name, columns, report,
                         key_columns=CLASS_KEY if name.endswith("_full.csv")
                         else None)
        for name, columns in COMBINED_TABLES.items()
    }

    summary = tables["combined_classes_results.csv"]
    full = tables["combined_classes_results_full.csv"]
    if summary and full:
        missing = {tuple(row[column] for column in CLASS_KEY)
                   for row in summary} - full
        if missing:
            report.fail(
                f"{len(missing)} (collection, dataset_name, split) in "
                f"combined_classes_results.csv are absent from the _full table, "
                f"e.g. {'/'.join(sorted(missing)[0])}",
                "The two are written by one process from one manifest, so they "
                "cannot disagree unless the files came from different runs.")
        else:
            report.ok("combined_classes_results_full.csv covers every summary row")

    return tables


def check_reports(results, tables, report):
    """Every table row has its report, and every class report its HTML beside the CSV."""
    datasets = results / "datasets"
    if not datasets.is_dir():
        return

    summary = tables["combined_classes_results.csv"]
    if summary:
        wanted = {(row["collection"], row["dataset_name"], row["split"])
                  for row in summary}
        missing = sorted(
            key for key in wanted
            if not any(datasets.glob(CLASS_REPORTS.format(
                collection=key[0], dataset=key[1], split=key[2]))))
        if missing:
            report.fail(
                f"{len(missing)} of {len(wanted)} class comparisons have a row in "
                f"combined_classes_results.csv and no report under datasets/, "
                f"e.g. {'/'.join(missing[0])}",
                "design_studies/bin/extract_dataset_scale.py reads the per-comparison "
                "class sizes out of those reports; the combined table does not "
                "carry them.")
        else:
            report.ok(f"{len(wanted)} class comparisons: report and table row both present")

    # design_studies reads class sizes from the HTML, not the CSV found here.
    class_reports = sorted(datasets.glob(CLASS_REPORTS.format(
        collection="*", dataset="*", split="*")))
    no_html = [path.parent for path in class_reports
               if not path.with_suffix(".html").exists()]
    if no_html:
        report.fail(
            f"{len(no_html)} of {len(class_reports)} class reports have no HTML "
            f"report beside the CSV, e.g. {no_html[0].relative_to(datasets)}",
            "design_studies/bin/extract_dataset_scale.py reads the per-comparison "
            "class sizes out of the HTML report.")
    elif class_reports:
        report.ok(f"{len(class_reports)} class reports: HTML beside each CSV")

    splits = tables["combined_splits_results.csv"]
    if splits:
        comparisons, _ = split_row_kinds(splits)
        wanted = {(row["collection"], row["dataset_name"],
                   row["train_split"], row["test_split"])
                  for row in comparisons}
        missing = sorted(
            key for key in wanted
            if not any(datasets.glob(SPLIT_REPORTS.format(
                collection=key[0], dataset=key[1], train=key[2], test=key[3]))))
        if missing:
            report.fail(
                f"{len(missing)} of {len(wanted)} split comparisons have a row in "
                f"combined_splits_results.csv and no report under datasets/, "
                f"e.g. {'/'.join(missing[0])}")
        else:
            report.ok(f"{len(wanted)} split comparisons: report and table row both present")


def split_row_kinds(rows):
    """The comparison rows and the per-dataset rollup rows, told apart."""
    rollups = [row for row in rows if row["statistic"] == LEAKAGE_STATISTIC]
    comparisons = [row for row in rows if row["statistic"] != LEAKAGE_STATISTIC]
    return comparisons, rollups


def check_leakage_rollup(tables, report):
    """One rollup row per dataset that has comparisons, and no others.

    dataset_audit takes each dataset's leakage flag straight off these rows, so a
    missing one is recorded as no leakage finding: a wrong answer, not a missing one.
    """
    splits = tables["combined_splits_results.csv"]
    if not splits:
        return

    comparisons, rollups = split_row_kinds(splits)
    if not rollups:
        report.fail(
            f"combined_splits_results.csv has no rows with statistic "
            f"'{LEAKAGE_STATISTIC}'",
            "dataset_audit/bin/build_audit_summary.py selects on that exact "
            "string. If combine_splits_results.py has renamed it, the audit "
            "silently reports no leakage for every dataset.")
        return

    measured = {(row["collection"], row["dataset_name"]) for row in comparisons}
    rolled = [(row["collection"], row["dataset_name"]) for row in rollups]

    missing = sorted(measured - set(rolled))
    if missing:
        report.fail(
            f"{len(missing)} dataset(s) have split comparisons and no leakage "
            f"rollup row, e.g. {'/'.join(missing[0])}")

    duplicated = sorted({key for key in rolled if rolled.count(key) > 1})
    if duplicated:
        report.fail(
            f"{len(duplicated)} dataset(s) have more than one leakage rollup "
            f"row, e.g. {'/'.join(duplicated[0])}",
            "build_audit_summary.py expects one flag per dataset and will take "
            "whichever it meets first.")

    if not missing and not duplicated:
        report.ok(f"{len(rollups)} leakage rollup rows: exactly one for each of "
                  f"the {len(measured)} datasets with comparisons")


def check_archives(results, tables, report):
    """One zip per dataset, named as PREPARE_ZENODO_ARCHIVE names it."""
    zenodo = results / "zenodo"
    if not zenodo.is_dir():
        return

    present = {path.stem for path in zenodo.glob("*.zip")}
    wanted = set()
    for name in ("combined_classes_results.csv", "combined_splits_results.csv"):
        for row in tables.get(name) or []:
            wanted.add(f"{row['collection']}-{row['dataset_name']}")

    missing = sorted(wanted - present)
    if missing:
        report.fail(
            f"{len(missing)} dataset(s) have QC rows and no archive in zenodo/, "
            f"e.g. {missing[0]}.zip",
            "The archives are what the Zenodo record carries, so a dataset "
            "missing one is measured in the paper and undownloadable.")
    else:
        report.ok(f"zenodo/: {len(present)} archives, one for every measured dataset")

    extra = sorted(present - wanted)
    if extra:
        report.ok(f"zenodo/: {len(extra)} archive(s) from a wider run than these "
                  f"tables, e.g. {extra[0]}.zip - kept, not an error")


def check_data4agents(results, report):
    """data4agents/: nothing in it is about a split the agents package hides.

    The record is served as is, so a row, rollup or report on test or test_leftout
    reaches an agent; a rollup copied from the run is one (it covers train/test).
    Absent is not a failure: it can be derived from a finished run at any time.
    """
    record = results / RECORD_DIR
    if not record.is_dir():
        report.ok(f"{RECORD_DIR}/ absent - bin/derive_data4agents_record.py "
                  f"derives it from this run")
        return

    hidden = set()
    for name in ("combined_classes_results.csv", "combined_classes_results_full.csv"):
        if not (record / name).is_file():
            report.fail(f"{RECORD_DIR}/{name} is missing")
            continue
        with (record / name).open(newline="") as handle:
            hidden |= {row["split"] for row in csv.DictReader(handle)} - set(VISIBLE_SPLITS)

    stale = []
    splits = record / "combined_splits_results.csv"
    if not splits.is_file():
        report.fail(f"{RECORD_DIR}/combined_splits_results.csv is missing")
    else:
        with splits.open(newline="") as handle:
            comparisons, rollups = split_row_kinds(list(csv.DictReader(handle)))
        flags = {}
        for row in comparisons:
            hidden |= {row["train_split"], row["test_split"]} - set(VISIBLE_SPLITS)
            flags.setdefault((row["collection"], row["dataset_name"]), []).append(row["flag"])
        stale = [row["dataset_name"] for row in rollups
                 if row["flag"] != worst_flag(flags.get((row["collection"], row["dataset_name"]), []))]

    entries = []
    for path in sorted((record / "zenodo").glob("*.zip")):
        with zipfile.ZipFile(path) as archive:
            for name in archive.namelist():
                parts = name.split("/")
                if (not visible_member(name) if not name.endswith("/")
                        else len(parts) > 3 and parts[1] == "class"
                        and parts[2] not in VISIBLE_SPLITS):
                    entries.append(name)

    if hidden:
        report.fail(f"{RECORD_DIR}/ tables have rows on {', '.join(sorted(hidden))}",
                    "Re-derive it with bin/derive_data4agents_record.py.")
    if stale:
        report.fail(f"{RECORD_DIR}/combined_splits_results.csv: {len(stale)} leakage "
                    f"rollup(s) are not the worst flag over the train/val comparisons, "
                    f"e.g. {stale[0]}",
                    "Re-derive it with bin/derive_data4agents_record.py.")
    if entries:
        report.fail(f"{RECORD_DIR}/zenodo/ has {len(entries)} entries about a hidden "
                    f"split, e.g. {entries[0]}",
                    "Re-derive it with bin/derive_data4agents_record.py.")
    if not hidden and not stale and not entries:
        report.ok(f"{RECORD_DIR}/: only {' and '.join(VISIBLE_SPLITS)} in the tables, "
                  f"rollups and archives")


def main():
    parser = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "results_dir", type=Path,
        help="a dataset_qc results directory, or an unpacked archive of one")
    args = parser.parse_args()

    results = args.results_dir
    if not results.is_dir():
        raise SystemExit(f"not a directory: {results}")

    print(f"dataset_qc results contract: {results}")
    report = Report()

    for name, reader in REQUIRED_DIRS.items():
        if (results / name).is_dir():
            report.ok(f"{name}/ present - read by {reader}")
        else:
            report.fail(f"{name}/ is missing", f"Read by {reader}.")

    tables = check_tables(results, report)
    check_reports(results, tables, report)
    check_leakage_rollup(tables, report)
    check_archives(results, tables, report)
    check_data4agents(results, report)

    # Flush first, so the checklist prints above the failures on stderr.
    print("\n".join(report.notes), flush=True)

    if report.failures:
        print(f"\n{len(report.failures)} contract failure(s):\n", file=sys.stderr)
        for problem in report.failures:
            print(f"  - {problem}\n", file=sys.stderr)
        raise SystemExit(1)

    print("\nEvery path this contract names is present.")


if __name__ == "__main__":
    main()
