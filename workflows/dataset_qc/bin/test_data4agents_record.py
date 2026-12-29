#!/usr/bin/env python3
"""
Tests for derive_data4agents_record.py and check_data4agents() in
check_results_contract.py:

    python3 bin/test_data4agents_record.py

Stdlib only, on a small run in a temporary directory. The check is also run on
records that leak, so a check that checks nothing would fail.
"""

import csv
import io
import sys
import tempfile
import unittest
import zipfile
from contextlib import redirect_stdout
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import check_results_contract as contract
import derive_data4agents_record as d4a

CLASS_HEADER = ["collection", "dataset_name", "split", "check", "flag"]
SPLIT_HEADER = ["collection", "dataset_name", "statistic", "check", "flag",
                "percentage_of_leaked_queries", "test_split", "train_split"]

# C-full has train, val and test, and its train/test pair is the one that Fails.
# C-onlytest has nothing visible.
SPLITS = {"C-full": ["train", "val", "test"], "C-onlytest": ["test"]}
PAIRS = [("train", "val", "Pass"), ("train", "test", "Fail")]


def write_csv(path, header, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header)
        writer.writeheader()
        writer.writerows(rows)


def read_csv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def make_run(root):
    class_rows = [{"collection": name.split("-")[0], "dataset_name": name.split("-")[1],
                   "split": split, "check": "Sequence lengths", "flag": "Pass"}
                  for name, splits in SPLITS.items() for split in splits]
    write_csv(root / "combined_classes_results.csv", CLASS_HEADER, class_rows)
    write_csv(root / "combined_classes_results_full.csv", CLASS_HEADER, class_rows)

    split_rows = [{"collection": "C", "dataset_name": "full", "statistic": "",
                   "check": "Data Leakage", "flag": flag,
                   "percentage_of_leaked_queries": "1%",
                   "train_split": train, "test_split": test}
                  for train, test, flag in PAIRS]
    split_rows.append({"collection": "C", "dataset_name": "full",
                       "statistic": d4a.LEAKAGE_STATISTIC, "flag": "Fail"})
    write_csv(root / "combined_splits_results.csv", SPLIT_HEADER, split_rows)

    (root / "zenodo").mkdir()
    for name, splits in SPLITS.items():
        members = [f"{name}/", f"{name}/class/"]
        for split in splits:
            members += [f"{name}/class/{split}/", f"{name}/class/{split}/seq.html"]
        if name == "C-full":
            members += [f"{name}/split/"] + [f"{name}/split/{train}_{test}.html"
                                             for train, test, _ in PAIRS]
        with zipfile.ZipFile(root / "zenodo" / f"{name}.zip", "w") as archive:
            for member in members:
                archive.writestr(member, b"" if member.endswith("/") else member.encode())
    return root


class Data4AgentsRecord(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.run = make_run(Path(self.tmp.name))
        self.out = self.run / d4a.RECORD_DIR
        self.derive()

    def tearDown(self):
        self.tmp.cleanup()

    def derive(self):
        with redirect_stdout(io.StringIO()):
            d4a.derive(self.run, self.out)

    def failures(self):
        report = contract.Report()
        contract.check_data4agents(self.run, report)
        return report.failures

    def test_class_tables_keep_train_and_val_only(self):
        for name in ("combined_classes_results.csv", "combined_classes_results_full.csv"):
            self.assertEqual({row["split"] for row in read_csv(self.out / name)},
                             {"train", "val"})

    def test_only_the_train_val_pair_is_kept_and_the_rollup_is_recomputed(self):
        rows = read_csv(self.out / "combined_splits_results.csv")
        self.assertEqual([(r["train_split"], r["test_split"]) for r in rows if not r["statistic"]],
                         [("train", "val")])
        # The run's rollup is Fail, from train/test.
        self.assertEqual([r["flag"] for r in rows if r["statistic"]], ["Pass"])

    def test_archives_hold_visible_reports_and_no_empty_hidden_directory(self):
        with zipfile.ZipFile(self.out / "zenodo" / "C-full.zip") as archive:
            self.assertEqual(sorted(archive.namelist()), [
                "C-full/", "C-full/class/",
                "C-full/class/train/", "C-full/class/train/seq.html",
                "C-full/class/val/", "C-full/class/val/seq.html",
                "C-full/split/", "C-full/split/train_val.html"])
        self.assertFalse((self.out / "zenodo" / "C-onlytest.zip").exists())

    def test_a_second_derivation_is_byte_identical(self):
        before = {p: p.read_bytes() for p in self.out.rglob("*") if p.is_file()}
        self.derive()
        self.assertEqual(before, {p: p.read_bytes() for p in self.out.rglob("*") if p.is_file()})

    def test_a_derived_record_passes_the_check(self):
        self.assertEqual(self.failures(), [])

    def test_the_check_fails_a_test_row(self):
        path = self.out / "combined_classes_results_full.csv"
        write_csv(path, CLASS_HEADER, read_csv(path) + [dict(read_csv(path)[0], split="test")])
        self.assertTrue(any("rows on test" in f for f in self.failures()))

    def test_the_check_fails_a_rollup_copied_from_the_run(self):
        path = self.out / "combined_splits_results.csv"
        rows = [dict(r, flag="Fail") if r["statistic"] else r for r in read_csv(path)]
        write_csv(path, SPLIT_HEADER, rows)
        self.assertTrue(any("rollup" in f for f in self.failures()))

    def test_the_check_fails_the_runs_own_archive(self):
        (self.out / "zenodo" / "C-full.zip").write_bytes(
            (self.run / "zenodo" / "C-full.zip").read_bytes())
        self.assertTrue(any("hidden split" in f for f in self.failures()))


if __name__ == "__main__":
    unittest.main(verbosity=2)
