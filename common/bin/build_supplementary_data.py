#!/usr/bin/env python3
"""Write Supplementary Data 1-4, one Excel workbook each.

    build_supplementary_data.py             # check: every workbook says what its sources say
    build_supplementary_data.py --out DIR   # write the four workbooks, then check them

Each workbook opens on a README sheet, then its data sheets. The README gives the
item's name and title (from `manuscript_items.py`), a paragraph and a definition of
every column (declared below, as the paper prints them), and each sheet's size
(counted from the data).

**Nothing here is measured.** Each sheet is the CSV its step wrote. The only changes
are presentation: Supplementary Data 3 keeps the 39 of `baseline_results.csv`'s
columns that the paper defines, and Supplementary Data 4 names the runtime columns
by their units, converts memory to MB and rounds. Values are typed, so a spreadsheet
sorts numbers as numbers; an empty cell stays empty, and `n/a` stays text (a value
of Supplementary Data 2, not a missing one).

The check reads every workbook back and compares it, cell by cell, with what a write
would put there. It also fails when a sheet has a column its README does not define,
or the README defines one the sheet does not have.

Needs `openpyxl`, so it runs from `.venv`.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import manuscript_items as M  # noqa: E402

REPO = Path(__file__).resolve().parents[2]

# Each sheet's source, repo-relative: the published run of the pipeline that
# measured it or, for the corpus, the CSV `build_corpus_tables.py` writes.
CORPUS = Path(M.item("corpus_table").companions[0])
FLAGS = Path("runs/dataset_audit/published/audit/flag_matrix.csv")
BASELINE = Path("runs/joint_checks/published/corpus_arm/tables/baseline_results.csv")
RUNS = Path("runs/qc_runtime/published/plots/combined_runtime_results.csv")
SUMMARY = Path("runs/qc_runtime/published/plots/runtime_summary.csv")

# ---------------------------------------------------------------------------
# DECLARED, not computed: what each workbook carries and its README text.
# ---------------------------------------------------------------------------

CORPUS_DESCRIPTION = (
    "One row per dataset entry, covering all 147 entries defined by the seven "
    "collections: the 93 retained for the audit and the 54 excluded during "
    "curation. An entry is one prediction target over one set of sequences, so an "
    "upstream dataset with several separable targets contributes one row per "
    "target. The columns fall into five groups:\n"
    "1. Identification: collection and dataset name.\n"
    "2. Task description: description, source publication, species, molecular "
    "level, task type and task category.\n"
    "3. Data layout: sequence and label columns and class labels.\n"
    "4. Curation outcome: reason for exclusion, if any, the available splits and "
    "the total number of sequences.\n"
    "5. Splits: one block of five columns for each of the four standardised split "
    "names (train, val, test and test_leftout), giving the number of examples, the "
    "class proportions, the sequence-length summary, the observed alphabet and the "
    "file name of the curated split.\n"
    "Split blocks are empty where a dataset has no such split, and all split "
    "columns are empty for excluded entries, for which no files were written. "
    "Licence and redistribution status, download URLs and SHA-256 checksums are "
    "given in the collection metadata records distributed with "
    "genomic-benchmarks-data.")

CORPUS_COLUMNS = [
    ("collection",
     "Benchmark collection that defines the entry, as named in Table 1."),
    ("dataset_name",
     "Name of the entry in the curated corpus; used in file names and sequence "
     "identifiers."),
    ("task_description",
     "One-sentence description of the prediction task."),
    ("dataset_doi",
     "DOI of the publication describing the dataset; collection_doi means the "
     "collection's own reference (Table 1)."),
    ("species",
     "Species of the sequences; two species are separated by |; may be empty for "
     "excluded entries."),
    ("molecular_level",
     "Molecule type of the input sequences: DNA or RNA."),
    ("task_type",
     "Format of the target, from a controlled vocabulary (e.g. Binary "
     "classification, Regression, Multi-label classification)."),
    ("task_category",
     "Category of the biological prediction task, assigned across collections."),
    ("seq_col",
     "Name(s) of the input sequence column(s); two columns (paired-sequence "
     "examples) are separated by ; ."),
    ("label_col",
     "Name of the target column."),
    ("label_categories",
     "Class labels of a classification task, separated by ; ; empty for "
     "regression."),
    ("excluded",
     "Exclusion criterion, worded as in Supplementary Table 1, with the target "
     "format in parentheses where the table breaks the criterion down; empty for "
     "the 93 retained datasets."),
    ("splits",
     "Splits available after standardisation, separated by /."),
    ("sequences",
     "Total number of examples over all splits of a retained dataset."),
    ("train_n, val_n, test_n, test_leftout_n",
     "Number of examples in the split."),
    ("train_class_ratio, val_class_ratio, test_class_ratio, test_leftout_class_ratio",
     "Proportion of examples in each class, keyed by class label and rounded to "
     "two decimals; empty for regression."),
    ("train_seq_length, val_seq_length, test_seq_length, test_leftout_seq_length",
     "Sequence length in nucleotides, per sequence column, as "
     "column:minimum-median-maximum (median truncated to an integer)."),
    ("train_alphabet, val_alphabet, test_alphabet, test_leftout_alphabet",
     "Characters observed in the split, per sequence column, as column:characters."),
    ("train_path, val_path, test_path, test_leftout_path",
     "File name of the curated split, relative to the corpus root "
     "(<collection>/<dataset>_<split>.csv.gz)."),
]

FLAGS_DESCRIPTION = (
    "Supplementary Data 2 gives the flag of each of the ten checks for each of the "
    "93 curated datasets, with one row per dataset. The nine class-distribution "
    "checks are reported on the dataset's training split, and the leakage scan as "
    "the worst flag over all pairs of the training split with a held-out split. "
    "AGO2_eCLIP_Klimentova2022 (miRBench), which has no training split, is "
    "included for completeness. Its class-distribution flags are from its test "
    "split, its leakage cell reads n/a, and it is left out of every aggregate in "
    "the main text. Rows are grouped by collection and, within a collection, "
    "ordered by the number of checks flagged (most first), then the number failed, "
    "then the dataset name. For datasets with two sequence columns, the "
    "class-distribution flags are those of the concatenated sequences.")

FLAGS_COLUMNS = [
    ("Collection",
     "Benchmark collection, as identified in the curated corpus (for example "
     "GUE_v2 for GUE v2 and nucleotide_benchmarks for nucleotide benchmarks)"),
    ("Dataset",
     "Dataset name within the collection"),
    ("Reference split",
     "Split on which the nine class-distribution checks are reported: train, or "
     "test for the one dataset without a training split"),
    ("Worst flag",
     "Most severe flag over the ten checks (Fail > Warning > Pass; Unknown and n/a "
     "are ignored when a scored flag exists)"),
    ("Checks flagged",
     "Number of the ten checks flagged Warning or Fail"),
    ("Checks failed",
     "Number of the ten checks flagged Fail"),
    ("Sequence length",
     "Flag of the Sequence length probe check (Pass, Warning, Fail or Unknown)"),
    ("GC content",
     "Flag of the GC content probe check"),
    ("Nucleotide",
     "Flag of the nucleotide-composition probe check"),
    ("Dinucleotide",
     "Flag of the dinucleotide-composition probe check"),
    ("Per-position (5′)",
     "Flag of the per-position probe check read from the 5′ end"),
    ("Per-position (3′)",
     "Flag of the per-position probe check read from the 3′ end"),
    ("Dup. within class",
     "Flag of the integrity check on duplicates within a class (Sequence "
     "Duplications within Labels)"),
    ("Dup. across classes",
     "Flag of the integrity check on identical sequences in both classes "
     "(Duplicate Sequences between Labels)"),
    ("Shared alphabet",
     "Flag of the integrity check on the characters each class uses (Unique bases)"),
    ("Train-test leakage",
     "Flag of the leakage scan, worst over the dataset's training–held-out pairs; "
     "n/a where the dataset has no training split"),
]

# The 39 columns of `baseline_results.csv` that the paper defines, in the table's
# order. The other 15 (each fit's window, size class and timing) stay in the
# pipeline's table, which `core_set` reads.
BASELINE_KEEP = [
    "collection", "dataset_name", "task", "model", "split", "n", "positive_rate",
    "auroc", "auroc_lo", "auroc_hi", "aupr", "spearman", "pearson", "rmse", "r2",
    "n_features", "alphabet", "n_train_pool", "n_train_pool_full", "best_rounds",
    "regression_threshold", "validation_n_checks", "validation_worst_delta",
    "task_type", "train_pool_splits", "held_out_splits", "n_held_out",
    "min_seq_length", "max_seq_length", "fixed_length", "task_category",
    "task_category_grouped", "molecular_level", "overall_verdict",
    "max_probe_auroc", "strongest_probe", "max_leaked_test_pct", "auroc_over_probe",
    "share_of_headroom",
]
BASELINE_RENAME = {"overall_verdict": "worst_flag"}

BASELINE_DESCRIPTION = (
    "Supplementary Data 3 lists the held-out performance of the QC-feature "
    "baseline for the 92 audited datasets with a training split. Each row is one "
    "dataset, fitted model and held-out split. There are 93 rows for the "
    "classifier reported in the paper: the test split of all 92 datasets, plus "
    "test_leftout for miRBench AGO2_eCLIP_Manakov2022. A further 18 rows hold the "
    "test-split results of a regressor fitted to the raw target of the 18 "
    "regression datasets; for the regression datasets of the Core Set, these give "
    "the QC-feature scores in Table 2. For each row, the table gives the size and "
    "class balance of the split, AUROC with its 95% bootstrap interval, average "
    "precision and, for regression datasets, rank correlation with the raw target. "
    "It also records how the model was built (alphabet, number of features, "
    "training-pool size and splits, boosting rounds), the result of the feature "
    "validation, and the dataset's audit results (worst flag, strongest probe and "
    "its AUROC, and leakage) for comparison. Rows are sorted by split and then by "
    "decreasing AUROC.")

BASELINE_COLUMNS = [
    ("collection",
     "Benchmark collection."),
    ("dataset_name",
     "Dataset name within the collection."),
    ("task",
     "binary or regression."),
    ("model",
     "classifier (the model reported in the paper; fitted to the binarised target "
     "on regression datasets) or regressor (squared-error model fitted to the raw "
     "target; regression datasets only; gives the QC-feature scores of regression "
     "datasets in Table 2)."),
    ("split",
     "Held-out split scored: test or test_leftout."),
    ("n",
     "Number of sequences in the held-out split."),
    ("positive_rate",
     "Fraction of class 1 in the held-out split (for regression datasets, the "
     "fraction at or above the training-pool median)."),
    ("auroc",
     "AUROC of the model's score on the held-out split; not reported as max(AUROC, "
     "1 − AUROC), so values below 0.5 are kept."),
    ("auroc_lo, auroc_hi",
     "2.5th and 97.5th percentiles of 2,000 class-stratified bootstrap resamples "
     "of the held-out split (95% interval)."),
    ("aupr",
     "Average precision on the held-out split."),
    ("spearman",
     "Spearman correlation between the score and the raw target (regression "
     "datasets only)."),
    ("pearson",
     "Pearson correlation between the prediction and the raw target (regressor "
     "rows only)."),
    ("rmse",
     "Root-mean-square error of the prediction against the raw target (regressor "
     "rows only)."),
    ("r2",
     "Coefficient of determination, 1 − SS_res/SS_tot (regressor rows only)."),
    ("n_features",
     "Number of features the model was fitted on (2 + B + B², where B is the "
     "alphabet size)."),
    ("alphabet",
     "Characters in the training pool, which define the mononucleotide and "
     "dinucleotide features."),
    ("n_train_pool",
     "Number of training-pool sequences used for fitting."),
    ("n_train_pool_full",
     "Number of training-pool sequences before rows with a non-numeric label were "
     "removed."),
    ("best_rounds",
     "Number of boosting rounds chosen by early stopping and used in the refit."),
    ("regression_threshold",
     "Training-pool median used to binarise the target (regression datasets only)."),
    ("validation_n_checks",
     "Number of probe-check AUROCs recomputed in the feature validation."),
    ("validation_worst_delta",
     "Largest absolute difference between a recomputed and a reported probe-check "
     "AUROC."),
    ("task_type",
     "Task type as recorded in the collection metadata."),
    ("train_pool_splits",
     "Splits forming the training pool (train or train+val)."),
    ("held_out_splits",
     "Splits the model was scored on."),
    ("n_held_out",
     "Total number of held-out sequences, from the metadata."),
    ("min_seq_length, max_seq_length",
     "Shortest and longest sequence over all splits, from the metadata (for paired "
     "datasets, the sum of the two columns)."),
    ("fixed_length",
     "Whether all sequences have the same length."),
    ("task_category, task_category_grouped",
     "Task category from the corpus metadata, and the grouping used in Figure 2."),
    ("molecular_level",
     "DNA or RNA."),
    ("worst_flag",
     "Worst flag across the nine class-distribution checks on the training split "
     "and the leakage scan."),
    ("max_probe_auroc",
     "AUROC of the strongest probe check on the training split."),
    ("strongest_probe",
     "Name of that probe check."),
    ("max_leaked_test_pct",
     "Largest percentage of held-out sequences flagged as leaked, over the "
     "dataset's split pairs."),
    ("auroc_over_probe",
     "auroc − max_probe_auroc (held-out baseline AUROC minus training-split probe "
     "AUROC)."),
    ("share_of_headroom",
     "auroc_over_probe / (1 − max_probe_auroc); empty where 1 − max_probe_auroc ≤ "
     "0.01."),
]

RUNTIME_DESCRIPTION = (
    "Supplementary Data 4 gives the runtime and peak memory of the two "
    "sub-commands of genomic-benchmarks-qc on the synthetic datasets of Section "
    "4.2, behind Supplementary Figure 1. The Runs sheet has one row per timed run: "
    "108 datasets, from six sequence lengths, six dataset sizes and three "
    "independently generated replicates, each scanned once by each sub-command "
    "(216 rows). For each run it gives the grid point, whether the run completed, "
    "the runtime (wall-clock time minus start-up), the wall-clock, start-up and "
    "CPU times, peak memory, the number of cores and the processor model. The "
    "Summary sheet has one row per sub-command and grid point (72 rows), with the "
    "mean, standard deviation, minimum and maximum runtime and the mean peak "
    "memory over the completed runs; these are the values plotted in Supplementary "
    "Figure 1.")

RUNTIME_SOFTWARE = (
    "Software: genomic-benchmarks-qc 1.0.0 and MMseqs2 release 18-8cc5c; each run "
    "was a Slurm job limited to 16 GB of memory on an Intel Xeon Gold 6246 node "
    "(Section 4.2).")

RUNTIME_RUNS_COLUMNS = [
    ("Sub-command",
     "gb-qc sub-command timed: evaluate-classes (the nine class-distribution "
     "checks on the whole dataset) or evaluate-splits (leakage scan of the 20% "
     "held-out split against the 80% training split)."),
    ("Dataset",
     "Identifier of the synthetic dataset: sequence length, number of sequences "
     "and replicate."),
    ("Sequence length (nt)",
     "Length of every sequence in the dataset."),
    ("Sequences",
     "Number of sequences in the dataset, in two equally sized classes."),
    ("Replicate",
     "Index of the independently generated dataset at this grid point (1–3)."),
    ("Completed",
     "yes if the run exited with status 0."),
    ("Exit status",
     "Exit status of the timed gb-qc call; 0 is success."),
    ("Runtime (s)",
     "Wall-clock time minus start-up time, as reported in the paper (Section 4.2 "
     "and Supplementary Figure 1)."),
    ("Wall-clock time (s)",
     "Elapsed time of the gb-qc call, from /usr/bin/time."),
    ("Start-up time (s)",
     "Elapsed time of a gb-qc call that only starts the interpreter and imports "
     "the package, made in the same job before the timed run."),
    ("User CPU time (s)",
     "User-mode CPU time of the timed run, from /usr/bin/time."),
    ("System CPU time (s)",
     "Kernel-mode CPU time of the timed run, from /usr/bin/time."),
    ("Peak memory (MB)",
     "Maximum resident set size of the timed run, from /usr/bin/time (kB / 1,024)."),
    ("CPU utilisation (%)",
     "CPU time as a percentage of wall-clock time, from /usr/bin/time; above 100% "
     "when several cores were used."),
    ("Threads",
     "Cores allocated to the run: 1 for evaluate-classes, 4 for evaluate-splits."),
    ("CPU model",
     "Processor of the node that ran the job."),
]

RUNTIME_SUMMARY_COLUMNS = [
    ("Sub-command, Sequence length (nt), Sequences",
     "Grid point, as in the Runs sheet."),
    ("Completed runs",
     "Number of completed runs at the grid point (of 3)."),
    ("Mean runtime (s), SD runtime (s)",
     "Mean and standard deviation of Runtime (s) over the completed runs; the "
     "points and error bars of Supplementary Figure 1."),
    ("Min runtime (s), Max runtime (s)",
     "Lowest and highest Runtime (s) over the completed runs."),
    ("Mean peak memory (MB)",
     "Mean of Peak memory (MB) over the completed runs."),
]

# Column widths of the README sheet, and the widest a data column is drawn.
README_WIDTHS = {"A": 38, "B": 110}
MAX_WIDTH = 45

# ---------------------------------------------------------------------------
# Computed from here down.
# ---------------------------------------------------------------------------


def read(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def typed(value: str):
    """A CSV cell as the value it holds: a number, a boolean, text or nothing."""
    if value == "":
        return None
    if value in ("True", "False"):
        return value == "True"
    try:
        number = float(value)
    except ValueError:
        return value
    if not math.isfinite(number):
        return value
    return int(number) if number.is_integer() and "." not in value else number


def two_decimals(value: str) -> float:
    return round(float(value), 2)


def as_is(path: Path) -> tuple[list[str], list[list]]:
    """A sheet that is its CSV, every cell typed."""
    rows = read(path)
    header = list(rows[0])
    return header, [[typed(row[h]) for h in header] for row in rows]


def corpus(root: Path):
    return as_is(root / CORPUS)


def flags(root: Path):
    return as_is(root / FLAGS)


def baseline(root: Path):
    """The columns of the QC-feature baseline that the paper defines, its names."""
    rows = read(root / BASELINE)
    missing = [c for c in BASELINE_KEEP if c not in rows[0]]
    if missing:
        raise SystemExit(f"{BASELINE} has no column {', '.join(missing)}")
    header = [BASELINE_RENAME.get(c, c) for c in BASELINE_KEEP]
    return header, [[typed(row[c]) for c in BASELINE_KEEP] for row in rows]


def runtime_runs(root: Path):
    """One row per timed run, in grid order, in the paper's units."""
    rows = sorted(read(root / RUNS), key=lambda r: (
        r["tool"], int(r["sequence_length"]), int(r["sequence_count"]),
        int(r["replicate"])))
    header = ["Sub-command", "Dataset", "Sequence length (nt)", "Sequences",
              "Replicate", "Completed", "Exit status", "Runtime (s)",
              "Wall-clock time (s)", "Start-up time (s)", "User CPU time (s)",
              "System CPU time (s)", "Peak memory (MB)", "CPU utilisation (%)",
              "Threads", "CPU model"]
    data = [[r["tool"], r["dataset_id"], int(r["sequence_length"]),
             int(r["sequence_count"]), int(r["replicate"]),
             "yes" if int(r["status"]) == 0 else "no", int(r["status"]),
             two_decimals(r["runtime_net_seconds"]), two_decimals(r["runtime_seconds"]),
             two_decimals(r["startup_seconds"]), two_decimals(r["user_seconds"]),
             two_decimals(r["sys_seconds"]), round(int(r["max_rss_kb"]) / 1024, 1),
             typed(r["cpu_percent"]), int(r["threads"]), r["cpu_model"]]
            for r in rows]
    return header, data


def runtime_summary(root: Path):
    """One row per sub-command and grid point: what Supplementary Figure 1 plots."""
    rows = sorted(read(root / SUMMARY), key=lambda r: (
        r["tool"], int(r["sequence_length"]), int(r["sequence_count"])))
    header = ["Sub-command", "Sequence length (nt)", "Sequences", "Completed runs",
              "Mean runtime (s)", "SD runtime (s)", "Min runtime (s)",
              "Max runtime (s)", "Mean peak memory (MB)"]
    data = [[r["tool"], int(r["sequence_length"]), int(r["sequence_count"]),
             int(r["n"]), two_decimals(r["mean_runtime_seconds"]),
             two_decimals(r["std_runtime_seconds"]),
             two_decimals(r["min_runtime_seconds"]),
             two_decimals(r["max_runtime_seconds"]),
             round(float(r["mean_max_rss_mb"]), 1)]
            for r in rows]
    return header, data


# Each workbook: its registry key, README paragraph, data sheets as (sheet name,
# reader, column definitions), and any README line under the sheet lines.
WORKBOOKS = [
    ("corpus_table", CORPUS_DESCRIPTION,
     [("Corpus", corpus, CORPUS_COLUMNS)], []),
    ("flag_matrix", FLAGS_DESCRIPTION,
     [("Flags", flags, FLAGS_COLUMNS)], []),
    ("baseline_table", BASELINE_DESCRIPTION,
     [("Baseline", baseline, BASELINE_COLUMNS)], []),
    ("runtime_data", RUNTIME_DESCRIPTION,
     [("Runs", runtime_runs, RUNTIME_RUNS_COLUMNS),
      ("Summary", runtime_summary, RUNTIME_SUMMARY_COLUMNS)],
     [RUNTIME_SOFTWARE]),
]


def sheet_line(name: str, header: list[str], data: list[list]) -> str:
    """'Runs: 216 rows, 16 columns.', and how many runs completed, if it says."""
    line = f"{name}: {len(data)} rows, {len(header)} columns."
    if "Completed" in header:
        done = sum(row[header.index("Completed")] == "yes" for row in data)
        line += (f" All {done} runs completed." if done == len(data)
                 else f" {done} of {len(data)} runs completed.")
    return line


def readme(key: str, description: str, sheets: list, notes: list[str]) -> list:
    """The README sheet, one (column A, column B, A bold, B bold) per row."""
    rows = [(f"{M.name(key)} | {M.item(key).title}", None, True, False),
            (None, description, False, False),
            (None, None, False, False)]
    for index, (name, header, data, _columns) in enumerate(sheets):
        rows.append(("Sheet" if index == 0 else None, sheet_line(name, header, data),
                     True, False))
    rows += [(None, note, False, False) for note in notes]
    rows += [(None, None, False, False), ("Column", "Definition", True, True)]
    for name, _header, _data, columns in sheets:
        if len(sheets) > 1:
            rows.append((f"{name} sheet", None, True, False))
        rows += [(label, definition, False, False) for label, definition in columns]
    return rows


def undefined(sheets: list) -> list[str]:
    """Columns a sheet has that its README does not define, and the reverse."""
    problems = []
    for name, header, _data, columns in sheets:
        defined = [part.strip() for label, _ in columns for part in label.split(",")]
        problems += [f"[{name}]: column {c!r} has no definition in the README"
                     for c in header if c not in defined]
        problems += [f"[{name}]: the README defines {c!r}, which is not a column"
                     for c in defined if c not in header]
    return problems


def write(path: Path, readme_rows: list, sheets: list) -> None:
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Font
    from openpyxl.utils import get_column_letter

    bold, wrapped = Font(bold=True), Alignment(wrap_text=True, vertical="top")
    book = Workbook()
    sheet = book.active
    sheet.title = "README"
    for r, (a, b, bold_a, bold_b) in enumerate(readme_rows, start=1):
        for c, value, strong in ((1, a, bold_a), (2, b, bold_b)):
            if value is None:
                continue
            cell = sheet.cell(row=r, column=c, value=value)
            cell.alignment = wrapped
            if strong:
                cell.font = bold
    for column, width in README_WIDTHS.items():
        sheet.column_dimensions[column].width = width

    for name, header, data, _columns in sheets:
        sheet = book.create_sheet(name)
        sheet.append(header)
        for row in data:
            sheet.append(row)
        for cell in sheet[1]:
            cell.font = bold
        # The header row and the two columns that name a row stay in view.
        sheet.freeze_panes = "C2"
        for index, title in enumerate(header):
            widest = max([len(title)] + [len(str(row[index])) for row in data
                                         if row[index] is not None])
            sheet.column_dimensions[get_column_letter(index + 1)].width = (
                min(widest + 2, MAX_WIDTH))

    path.parent.mkdir(parents=True, exist_ok=True)
    book.save(path)


def same(want, got) -> bool:
    """Whether a cell read back out of a workbook holds the value written.

    The file stores a float to 16 significant digits and a whole float as an
    integer, so numbers are compared at that precision.
    """
    if isinstance(want, bool) or isinstance(got, bool):
        return want is got
    if isinstance(want, (int, float)) and isinstance(got, (int, float)):
        return math.isclose(want, got, rel_tol=1e-12, abs_tol=0.0)
    return want == got


def check(path: Path, readme_rows: list, sheets: list) -> list[str]:
    """Whether the workbook on disk holds what a write would put there."""
    from openpyxl import load_workbook

    if not path.exists():
        return [f"{path.name}: not written - run with --out {M.PUBLISHED_DIR}"]
    want = {"README": [[a, b] for a, b, _bold_a, _bold_b in readme_rows]}
    want.update({name: [header] + data for name, header, data, _c in sheets})
    book = load_workbook(path, data_only=True)
    problems = []
    if book.sheetnames != list(want):
        problems.append(f"{path.name}: sheets {book.sheetnames}, "
                        f"expected {list(want)}")
    for name, rows in want.items():
        if name not in book.sheetnames:
            continue
        got = [list(row) for row in book[name].iter_rows(values_only=True)]
        if len(got) != len(rows):
            problems.append(f"{path.name}[{name}]: {len(got)} rows, "
                            f"expected {len(rows)}")
            continue
        for index, (row, expected) in enumerate(zip(got, rows), start=1):
            if len(row) != len(expected) or not all(map(same, expected, row)):
                problems.append(f"{path.name}[{name}]: row {index} differs from "
                                f"its source")
                break
    return problems


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=REPO,
                        help="repository root (default: inferred from this file)")
    parser.add_argument("--out", type=Path,
                        help="write the workbooks here (default: check only)")
    args = parser.parse_args()
    try:
        import openpyxl  # noqa: F401
    except ImportError:
        raise SystemExit("openpyxl is needed: pip install openpyxl")

    problems: list[str] = []
    for key, description, specs, notes in WORKBOOKS:
        try:
            sheets = [(name, *build(args.root), columns)
                      for name, build, columns in specs]
        except FileNotFoundError as error:
            problems.append(f"{M.name(key)}: no source at {error.filename}")
            continue
        problems += [f"{M.name(key)} {p}" for p in undefined(sheets)]
        rows = readme(key, description, sheets, notes)
        path = (args.out or args.root / M.PUBLISHED_DIR) / M.item(key).filename
        if args.out:
            write(path, rows, sheets)
        for name, header, data, _columns in sheets:
            print(f"{M.name(key):22} {name:8} {len(data):4} rows x "
                  f"{len(header):2} columns  {path.name}")
        problems += check(path, rows, sheets)

    if problems:
        print(f"\n{len(problems)} problem(s):", file=sys.stderr)
        for problem in problems:
            print(f"  - {problem}", file=sys.stderr)
        return 1
    print("\nEvery workbook matches its sources.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
