#!/usr/bin/env python3
"""Stage data4agents CSVs, validate them, and run Agentomics."""
from __future__ import annotations

import argparse
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable

import genomic_benchmarks_data4agents as gbd
import pandas as pd
from dotenv import load_dotenv


TASK_TYPE_MAP = {
    "Binary classification": "classification",
    "Regression": "regression",
}
METRIC_MAP = {
    "Average precision score": "AUPRC",
    "Spearman correlation": "SPEARMAN",
}

WORKFLOW_DIR = Path(__file__).resolve().parents[1]
DEFAULT_WORK_DIR = WORKFLOW_DIR / "work"
DEFAULT_DATASETS_DIR = DEFAULT_WORK_DIR / "datasets"
DEFAULT_RUNS_DIR = DEFAULT_WORK_DIR / "runs"
CSV_CHUNK_ROWS = 100_000


def load_workflow_environment() -> None:
    """Load local workflow settings without replacing exported variables."""
    load_dotenv(WORKFLOW_DIR / ".env", override=False)


def parse_dataset_ref(value: str) -> tuple[str, str]:
    try:
        collection, dataset = value.split("/", 1)
    except ValueError as error:
        raise ValueError(
            f"Dataset {value!r} must be written as COLLECTION/DATASET."
        ) from error
    if not collection or not dataset:
        raise ValueError(
            f"Dataset {value!r} must be written as COLLECTION/DATASET."
        )
    return collection, dataset


def dataset_directory_name(collection: str, dataset: str) -> str:
    """Join package identifiers without silently rewriting either name."""
    for kind, value in (("collection", collection), ("dataset", dataset)):
        if (
            not value
            or value in {".", ".."}
            or "/" in value
            or "\\" in value
            or not re.fullmatch(r"[A-Za-z0-9._-]+", value)
        ):
            raise ValueError(f"Unsafe {kind} name for a directory: {value!r}.")
    return f"{collection}__{dataset}"


def sequence_columns(info: dict) -> list[str]:
    columns = info.get("seq_col") or []
    if isinstance(columns, str):
        columns = [columns]
    if not columns or not all(isinstance(column, str) and column for column in columns):
        raise ValueError(
            f"{info.get('dataset_name', '<dataset>')} has no valid seq_col metadata."
        )
    return list(dict.fromkeys(columns))


def label_column(info: dict) -> str:
    column = info.get("label_col")
    if not isinstance(column, str) or not column:
        raise ValueError(
            f"{info.get('dataset_name', '<dataset>')} has no valid label_col metadata."
        )
    return column


def task_type(info: dict) -> str:
    value = info.get("task_type")
    try:
        return TASK_TYPE_MAP[value]
    except (KeyError, TypeError) as error:
        raise ValueError(f"Unsupported task type {value!r}.") from error


def validation_metric(info: dict) -> str:
    value = info.get("scoring_metric")
    try:
        return METRIC_MAP[value]
    except (KeyError, TypeError) as error:
        raise ValueError(f"Unsupported scoring metric {value!r}.") from error


def resolve_datasets(
    explicit: list[str] | None,
) -> list[tuple[str, str]]:
    if explicit:
        datasets = [parse_dataset_ref(value) for value in explicit]
    else:
        core = gbd.list_datasets(core_set=True)
        datasets = [
            (collection, dataset)
            for collection, collection_datasets in core.items()
            for dataset in collection_datasets
        ]

    if len(datasets) != len(set(datasets)):
        raise ValueError("The dataset selection contains duplicates.")
    if not datasets:
        raise ValueError("The dataset selection is empty.")
    return datasets


def agentomics_metadata(info: dict) -> dict:
    metadata = {
        "task_type": task_type(info),
        "label_column": label_column(info),
        "id_column": "id",
    }
    categories = info.get("label_categories") or {}
    if task_type(info) == "classification" and isinstance(categories, dict):
        by_meaning = {
            str(meaning).strip().lower(): str(value)
            for value, meaning in categories.items()
        }
        if {"negative", "positive"}.issubset(by_meaning):
            metadata["negative_class"] = by_meaning["negative"]
            metadata["positive_class"] = by_meaning["positive"]
    return metadata


def dataset_description(collection: str, dataset: str, info: dict) -> str:
    seq_columns = ", ".join(f"`{column}`" for column in sequence_columns(info))
    lines = [
        f"# {dataset}",
        "",
        str(info.get("task_description") or "").strip(),
        "",
        f"- Collection: {collection}",
        f"- Species: {info.get('species') or 'Not specified'}",
        f"- Molecular level: {info.get('molecular_level') or 'Not specified'}",
        f"- Task category: {info.get('task_category') or 'Not specified'}",
        f"- Task type: {info.get('task_type') or 'Not specified'}",
        f"- Input column(s): {seq_columns}",
        f"- Target column: `{label_column(info)}`",
        f"- Evaluation metric: {info.get('scoring_metric') or 'Not specified'}",
    ]
    categories = info.get("label_categories")
    if isinstance(categories, dict) and categories:
        meanings = ", ".join(
            f"`{value}` = {meaning}" for value, meaning in categories.items()
        )
        lines.append(f"- Target meanings: {meanings}")
    return "\n".join(lines) + "\n"


def expected_dataset_entries(info: dict) -> set[str]:
    entries = {"train.csv", "metadata.json", "dataset_description.md"}
    if "val" in info.get("splits", []):
        entries.add("validation.csv")
    return entries


def reusable_dataset(path: Path, info: dict) -> bool:
    if not path.is_dir():
        return False
    return {entry.name for entry in path.iterdir()} == expected_dataset_entries(info)


def write_split_csv(
    collection: str,
    dataset: str,
    split: str,
    destination: Path,
    info: dict,
) -> None:
    columns = list(dict.fromkeys(["id", *sequence_columns(info), label_column(info)]))
    source = gbd.download_dataset(collection, dataset, split)
    if ".csv" not in source.suffixes:
        raise ValueError(
            f"{collection}/{dataset} {split} is not a CSV dataset: {source.name}"
        )

    wrote_rows = False
    try:
        chunks = pd.read_csv(source, usecols=columns, chunksize=CSV_CHUNK_ROWS)
        for chunk in chunks:
            if chunk.empty:
                continue
            chunk.to_csv(
                destination,
                mode="a" if wrote_rows else "w",
                header=not wrote_rows,
                index=False,
            )
            wrote_rows = True
    except ValueError as error:
        raise ValueError(
            f"{collection}/{dataset} {split} does not contain the required "
            f"columns {columns}: {error}"
        ) from error

    if not wrote_rows:
        raise ValueError(f"{collection}/{dataset} {split} contains no rows.")


def stage_dataset(
    collection: str,
    dataset: str,
    datasets_dir: Path,
    info: dict,
) -> Path:
    splits = info.get("splits", [])
    if "train" not in splits:
        raise ValueError(f"{collection}/{dataset} has no train split.")
    forbidden = set(splits) - {"train", "val"}
    if forbidden:
        raise ValueError(
            "genomic-benchmarks-data4agents exposed forbidden split(s) for "
            f"{collection}/{dataset}: {', '.join(sorted(forbidden))}."
        )

    name = dataset_directory_name(collection, dataset)
    target = datasets_dir / name
    if reusable_dataset(target, info):
        print(f"reuse    {collection}/{dataset}")
        return target
    if target.exists():
        raise RuntimeError(
            f"{target} is not in the current flat-CSV layout. Move or remove that "
            "dataset directory, then rerun; the wrapper will not delete it."
        )

    datasets_dir.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=f".{name}-", dir=datasets_dir))
    try:
        write_split_csv(collection, dataset, "train", stage / "train.csv", info)
        if "val" in splits:
            write_split_csv(
                collection,
                dataset,
                "val",
                stage / "validation.csv",
                info,
            )
        (stage / "metadata.json").write_text(
            json.dumps(agentomics_metadata(info), indent=2) + "\n",
            encoding="utf-8",
        )
        (stage / "dataset_description.md").write_text(
            dataset_description(collection, dataset, info),
            encoding="utf-8",
        )
        os.replace(stage, target)
    finally:
        if stage.exists():
            shutil.rmtree(stage)
    print(f"staged   {collection}/{dataset}")
    return target


def validation_command(dataset_dir: Path) -> list[str]:
    return ["agentomics-check-dataset", "--dataset-dir", str(dataset_dir)]


def agentomics_command(
    collection: str,
    dataset: str,
    info: dict,
    datasets_dir: Path,
    workspace: Path,
    model: str,
    iterations: int,
    cpu_only: bool,
    run_python_timeout: int | None,
    exploration_iterations: int | None,
) -> list[str]:
    command = [
        "agentomics-run",
        "--provider",
        "codex",
        "--model",
        model,
        "--dataset",
        dataset_directory_name(collection, dataset),
        "--iterations",
        str(iterations),
        "--val-metric",
        validation_metric(info),
        "--task-type",
        task_type(info),
        "--datasets-dir",
        str(datasets_dir),
        "--workspace-dir",
        str(workspace),
    ]
    if cpu_only:
        command.append("--cpu-only")
    if run_python_timeout is not None:
        command.extend(["--run-python-timeout", str(run_python_timeout)])
    if exploration_iterations is not None:
        command.extend(["--exploration-iterations", str(exploration_iterations)])
    return command


def require_executables() -> None:
    missing = [
        executable
        for executable in ("agentomics-check-dataset", "agentomics-run", "docker", "codex")
        if shutil.which(executable) is None
    ]
    if missing:
        raise RuntimeError(
            "Required executable(s) not found on PATH: " + ", ".join(missing)
        )


def run_one(
    collection: str,
    dataset: str,
    info: dict,
    datasets_dir: Path,
    run_dir: Path,
    args: argparse.Namespace,
) -> bool:
    ref = f"{collection}/{dataset}"
    try:
        dataset_dir = stage_dataset(collection, dataset, datasets_dir, info)
        workspace = (
            run_dir / "agentomics" / dataset_directory_name(collection, dataset)
        )
        if workspace.exists():
            raise FileExistsError(
                f"Agentomics workspace already exists: {workspace}. Choose a new "
                "--results-dir."
            )

        print(f"validate {ref}")
        checked = subprocess.run(validation_command(dataset_dir), check=False)
        if checked.returncode != 0:
            print(f"failed   {ref} (dataset validation)", file=sys.stderr)
            return False

        command = agentomics_command(
            collection=collection,
            dataset=dataset,
            info=info,
            datasets_dir=datasets_dir,
            workspace=workspace,
            model=args.model,
            iterations=args.iterations,
            cpu_only=args.cpu_only,
            run_python_timeout=args.run_python_timeout,
            exploration_iterations=args.exploration_iterations,
        )
        print(f"run      {ref}")
        completed = subprocess.run(command, check=False)
        if completed.returncode == 0:
            print(f"success  {ref}")
            return True
        print(f"failed   {ref} (Agentomics)", file=sys.stderr)
        return False
    except (KeyError, OSError, RuntimeError, ValueError) as error:
        print(f"failed   {ref}: {error}", file=sys.stderr)
        return False


def default_run_directory(runs_dir: Path, label: str) -> Path:
    if (
        not label
        or label in {".", ".."}
        or "/" in label
        or "\\" in label
        or not re.fullmatch(r"[A-Za-z0-9._-]+", label)
    ):
        raise ValueError(f"Unsafe run label for a directory: {label!r}.")
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H%M%SZ")
    return runs_dir / f"{timestamp}_{label}"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Stage data4agents CSVs, validate them and run Agentomics sequentially. "
            "With no --dataset, run the full Core Set."
        )
    )
    parser.add_argument(
        "--dataset",
        action="append",
        dest="datasets",
        metavar="COLLECTION/DATASET",
        help="Run an explicit dataset; repeat for a batch (default: full Core Set).",
    )
    parser.add_argument("--model", required=True)
    parser.add_argument("--iterations", type=int, default=1)
    parser.add_argument(
        "--exploration-iterations",
        type=int,
        help="Pass Agentomics' exploration-iteration count.",
    )
    parser.add_argument("--run-label", default="unlabelled")
    parser.add_argument(
        "--results-dir",
        type=Path,
        help="Exact batch run directory (default: work/runs/<UTC timestamp>_<label>).",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print staging, validation and Agentomics commands without running them.",
    )
    parser.add_argument(
        "--keep-going",
        action="store_true",
        help="Continue to later datasets after a failure.",
    )
    parser.add_argument("--cpu-only", action="store_true")
    parser.add_argument(
        "--run-python-timeout",
        type=int,
        help="Pass a per-run_python timeout; omit for Agentomics' 21600-second default.",
    )
    return parser


def main(argv: Iterable[str] | None = None) -> int:
    load_workflow_environment()
    args = build_parser().parse_args(argv)
    if args.iterations < 1:
        print("error: --iterations must be positive", file=sys.stderr)
        return 2
    if args.exploration_iterations is not None and args.exploration_iterations < 0:
        print("error: --exploration-iterations must be non-negative", file=sys.stderr)
        return 2
    if args.run_python_timeout is not None and args.run_python_timeout < 1:
        print("error: --run-python-timeout must be positive", file=sys.stderr)
        return 2

    try:
        selected = resolve_datasets(args.datasets)
        infos = {
            item: gbd.get_dataset_info(item[0], item[1])
            for item in selected
        }
        datasets_dir = DEFAULT_DATASETS_DIR.resolve()
        run_dir = (
            args.results_dir.resolve()
            if args.results_dir
            else default_run_directory(DEFAULT_RUNS_DIR.resolve(), args.run_label)
        )

        if args.dry_run:
            for collection, dataset in selected:
                info = infos[(collection, dataset)]
                dataset_dir = datasets_dir / dataset_directory_name(collection, dataset)
                workspace = (
                    run_dir
                    / "agentomics"
                    / dataset_directory_name(collection, dataset)
                )
                print(f"stage {collection}/{dataset} -> {dataset_dir}")
                print(shlex.join(validation_command(dataset_dir)))
                print(
                    shlex.join(
                        agentomics_command(
                            collection,
                            dataset,
                            info,
                            datasets_dir,
                            workspace,
                            args.model,
                            args.iterations,
                            args.cpu_only,
                            args.run_python_timeout,
                            args.exploration_iterations,
                        )
                    )
                )
            return 0

        require_executables()
        run_dir.mkdir(parents=True, exist_ok=True)
        print(f"results  {run_dir}")
        failures = 0
        for collection, dataset in selected:
            if not run_one(
                collection,
                dataset,
                infos[(collection, dataset)],
                datasets_dir,
                run_dir,
                args,
            ):
                failures += 1
                if not args.keep_going:
                    break
        return 1 if failures else 0
    except (KeyError, OSError, RuntimeError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
