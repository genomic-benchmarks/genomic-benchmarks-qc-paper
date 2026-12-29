#!/usr/bin/env python3
"""The data4agents Zenodo record, derived from a finished dataset_qc run.

One run is deposited as two Zenodo records: `data`, the run as measured, read by
genomic-benchmarks-data; and `data4agents`, read by genomic-benchmarks-data4agents.
That package fetches the same file names and hides test and test_leftout from the
agent, QC included, so this record must hold nothing about them. This script keeps:

  class tables   the rows on train and val
  split table    the train/val comparisons, and one leakage rollup per dataset
                 recomputed over them (the run's own covers train/test too)
  archives       class/train/, class/val/ and split/train_val.html; no archive
                 for a dataset that has none of these

    python3 derive_data4agents_record.py runs/dataset_qc/published

writes runs/dataset_qc/published/data4agents/ with the run's layout: tables at
the root, archives in zenodo/. A second derivation from the same run is byte
identical.
"""

import argparse
import csv
import shutil
import zipfile
from pathlib import Path

RECORD_DIR = "data4agents"

# As in genomic-benchmarks-data4agents' _qc_config.py.
VISIBLE_SPLITS = ("train", "val")

# Split report names cannot be parsed back into a pair (train_test_leftout.html),
# so a report is kept only if its name is one a visible pair produces.
VISIBLE_SPLIT_REPORTS = {f"{a}_{b}.html" for a in VISIBLE_SPLITS
                         for b in VISIBLE_SPLITS if a != b}

# As in combine_splits_results.py.
LEAKAGE_STATISTIC = "Split leakage (percentage_of_leaked_queries)"
FLAG_RANK = {"Pass": 0, "Warning": 1, "Fail": 2}

TABLES = ("combined_classes_results.csv", "combined_classes_results_full.csv",
          "combined_splits_results.csv")


def filter_class_table(source, target):
    """Copy the rows on a visible split. Streams, because _full is 360 MB."""
    kept = 0
    with source.open(newline="") as inp, target.open("w", newline="") as out:
        reader, writer = csv.reader(inp), csv.writer(out)
        header = next(reader)
        writer.writerow(header)
        split = header.index("split")
        for row in reader:
            if row[split] in VISIBLE_SPLITS:
                writer.writerow(row)
                kept += 1
    return kept


def worst_flag(flags):
    flags = [flag for flag in flags if flag]
    return max(flags, key=FLAG_RANK.__getitem__) if flags else None


def filter_splits_table(source, target):
    """Keep the visible comparisons and roll each dataset up over them."""
    with source.open(newline="") as inp:
        reader = csv.DictReader(inp)
        header, rows = reader.fieldnames, list(reader)

    kept = [row for row in rows
            if row["statistic"] != LEAKAGE_STATISTIC
            and row["train_split"] in VISIBLE_SPLITS
            and row["test_split"] in VISIBLE_SPLITS]

    flags = {}
    for row in kept:
        flags.setdefault((row["collection"], row["dataset_name"]), []).append(row["flag"])
    rollups = [{"collection": collection, "dataset_name": dataset,
                "statistic": LEAKAGE_STATISTIC, "flag": worst_flag(dataset_flags)}
               for (collection, dataset), dataset_flags in flags.items()
               if worst_flag(dataset_flags)]

    with target.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=header)
        writer.writeheader()
        writer.writerows(kept + rollups)
    return len(kept), len(rollups)


def visible_member(name):
    """Whether a file in a report archive is about visible splits only.

    The layout is PREPARE_ZENODO_ARCHIVE's:
        <collection>-<dataset>/class/<split>/<column>.html
        <collection>-<dataset>/split/<train>_<test>.html
    """
    parts = name.split("/")
    if len(parts) == 4 and parts[1] == "class":
        return parts[2] in VISIBLE_SPLITS
    if len(parts) == 3 and parts[1] == "split":
        return parts[2] in VISIBLE_SPLIT_REPORTS
    return False


def filter_archive(source, target):
    """Write the visible reports of one archive. Writes nothing if there are none.

    Directory entries are kept only above a kept report (no empty class/test/).
    Each entry keeps its source ZipInfo, which makes a second derivation byte
    identical.
    """
    with zipfile.ZipFile(source) as archive:
        entries = archive.infolist()
        kept = [entry for entry in entries
                if not entry.is_dir() and visible_member(entry.filename)]
        if not kept:
            return 0
        kept_dirs = {"/".join(entry.filename.split("/")[:depth]) + "/"
                     for entry in kept
                     for depth in range(1, entry.filename.count("/") + 1)}
        with zipfile.ZipFile(target, "w") as out:
            for entry in entries:
                if entry.is_dir() and entry.filename in kept_dirs:
                    out.writestr(entry, b"")
                elif entry in kept:
                    out.writestr(entry, archive.read(entry))
    return len(kept)


def derive(results, out):
    missing = [name for name in TABLES if not (results / name).is_file()]
    archives = sorted((results / "zenodo").glob("*.zip"))
    if missing or not archives:
        raise SystemExit(f"{results} is not a finished dataset_qc run: "
                         f"{'missing ' + ', '.join(missing) if missing else 'no archives in zenodo/'}")

    out.mkdir(parents=True, exist_ok=True)
    for name in TABLES[:2]:
        print(f"  {name}: {filter_class_table(results / name, out / name)} rows")
    kept, rollups = filter_splits_table(results / TABLES[2], out / TABLES[2])
    print(f"  {TABLES[2]}: {kept} comparisons, {rollups} leakage rollups")

    # Replaced whole, so no archive from an earlier derivation is left behind.
    zenodo = out / "zenodo"
    if zenodo.exists():
        shutil.rmtree(zenodo)
    zenodo.mkdir()
    counts = [filter_archive(archive, zenodo / archive.name) for archive in archives]
    print(f"  zenodo/: {sum(1 for n in counts if n)} archives, {sum(counts)} reports")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results_dir", type=Path, help="a finished dataset_qc run")
    parser.add_argument("--out", type=Path,
                        help=f"where to write the record (default: <results_dir>/{RECORD_DIR})")
    args = parser.parse_args()

    out = args.out or args.results_dir / RECORD_DIR
    print(f"data4agents record: {args.results_dir} -> {out}")
    derive(args.results_dir, out)


if __name__ == "__main__":
    main()
