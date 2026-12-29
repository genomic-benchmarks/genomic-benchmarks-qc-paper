#!/usr/bin/env python3
"""Run frozen Agentomics models on full-package test splits."""
from __future__ import annotations

import argparse
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Iterable

import genomic_benchmarks_data as gbd


TEST_SPLITS = ("test", "test_leftout")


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


def resolve_datasets(
    run_dir: Path,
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
            if (
                run_dir / "agentomics" / dataset_directory_name(collection, dataset)
            ).is_dir()
        ]
    if len(datasets) != len(set(datasets)):
        raise ValueError("The dataset selection contains duplicates.")
    if not datasets:
        raise ValueError(
            "No Core Set Agentomics workspaces were found; provide --dataset explicitly."
        )
    return datasets


def resolve_agent_dir(
    run_dir: Path,
    collection: str,
    dataset: str,
    iteration_dir: str,
) -> Path:
    agentomics_dir = (run_dir / "agentomics").resolve()
    agent_dir = (
        agentomics_dir / dataset_directory_name(collection, dataset)
    ).resolve()
    if agent_dir.parent != agentomics_dir or not agent_dir.is_dir():
        raise FileNotFoundError(
            f"Agentomics workspace for {collection}/{dataset} is missing: {agent_dir}"
        )
    relative = Path(iteration_dir)
    if relative.is_absolute():
        raise ValueError("--iteration-dir must be relative to the Agentomics workspace.")
    selected = (agent_dir / relative).resolve()
    if not selected.is_relative_to(agent_dir):
        raise ValueError("--iteration-dir must stay inside the Agentomics workspace.")
    if not selected.is_dir():
        raise FileNotFoundError(f"Agentomics iteration directory is missing: {selected}")
    return agent_dir


def available_test_splits(info: dict) -> list[str]:
    splits = info.get("splits") or []
    selected = [split for split in TEST_SPLITS if split in splits]
    if not selected:
        raise ValueError(
            f"{info.get('dataset_name', '<dataset>')} has no test split in "
            "genomic-benchmarks-data."
        )
    return selected


def stage_test_csv(
    collection: str,
    dataset: str,
    split: str,
    destination: Path,
    info: dict,
) -> None:
    frame = gbd.load_dataset(collection, dataset, split)
    columns = list(dict.fromkeys(["id", *sequence_columns(info), label_column(info)]))
    missing = [column for column in columns if column not in frame.columns]
    if missing:
        raise ValueError(
            f"{collection}/{dataset} {split} is missing columns: {', '.join(missing)}"
        )
    if frame.empty:
        raise ValueError(f"{collection}/{dataset} {split} contains no rows.")
    destination.parent.mkdir(parents=True, exist_ok=True)
    frame.loc[:, columns].to_csv(destination, index=False)
    print(f"staged   {collection}/{dataset} {split}")


def inference_command(
    agent_dir: Path,
    input_path: Path,
    output_path: Path,
    label: str,
    iteration_dir: str,
    cpu_only: bool,
) -> list[str]:
    command = [
        "agentomics-inference",
        "--agent-dir",
        str(agent_dir),
        "--input",
        str(input_path),
        "--output",
        str(output_path),
        "--label-col",
        label,
    ]
    if iteration_dir != "best_iteration_snapshot":
        command.extend(["--iteration-dir", iteration_dir])
    if cpu_only:
        command.append("--cpu-only")
    return command


def require_executables() -> None:
    missing = [
        executable
        for executable in ("agentomics-inference", "docker")
        if shutil.which(executable) is None
    ]
    if missing:
        raise RuntimeError(
            "Required executable(s) not found on PATH: " + ", ".join(missing)
        )


def run_dataset(
    run_dir: Path,
    collection: str,
    dataset: str,
    args: argparse.Namespace,
) -> bool:
    ref = f"{collection}/{dataset}"
    try:
        info = gbd.get_dataset_info(collection, dataset)
        splits = available_test_splits(info)
        agent_dir = resolve_agent_dir(
            run_dir,
            collection,
            dataset,
            args.iteration_dir,
        )
        inference_dir = (
            run_dir
            / "inference"
            / dataset_directory_name(collection, dataset)
        )
        failed = False
        for split in splits:
            split_dir = inference_dir / split
            output_path = split_dir / "predictions.csv"
            if args.dry_run:
                input_path = Path(f"<temporary-{split}.csv>")
                print(f"prepare temporary {ref} {split} input")
                command = inference_command(
                    agent_dir=agent_dir,
                    input_path=input_path,
                    output_path=output_path,
                    label=label_column(info),
                    iteration_dir=args.iteration_dir,
                    cpu_only=args.cpu_only,
                )
                print(shlex.join(command))
                continue

            split_dir.mkdir(parents=True, exist_ok=True)
            name = dataset_directory_name(collection, dataset)
            with tempfile.TemporaryDirectory(
                prefix=f".inference-{name}-{split}-",
                dir=run_dir,
            ) as temporary:
                input_path = Path(temporary) / "input.csv"
                stage_test_csv(collection, dataset, split, input_path, info)
                command = inference_command(
                    agent_dir=agent_dir,
                    input_path=input_path,
                    output_path=output_path,
                    label=label_column(info),
                    iteration_dir=args.iteration_dir,
                    cpu_only=args.cpu_only,
                )
                completed = subprocess.run(command, check=False)
            if completed.returncode != 0:
                print(f"failed   {ref} {split} (Agentomics inference)", file=sys.stderr)
                failed = True
                if not args.keep_going:
                    break
            else:
                print(f"success  {ref} {split}")
        return not failed
    except (KeyError, OSError, RuntimeError, ValueError) as error:
        print(f"failed   {ref}: {error}", file=sys.stderr)
        return False


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Run Agentomics inference on every test split exposed by the full data package."
        )
    )
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument(
        "--dataset",
        action="append",
        dest="datasets",
        metavar="COLLECTION/DATASET",
        help="Evaluate an explicit workspace; repeat for more than one.",
    )
    parser.add_argument("--iteration-dir", default="best_iteration_snapshot")
    parser.add_argument("--cpu-only", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument(
        "--keep-going",
        action="store_true",
        help="Continue after a failed split or dataset.",
    )
    return parser


def main(argv: Iterable[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        run_dir = args.run_dir.resolve()
        if not run_dir.is_dir():
            raise FileNotFoundError(f"Batch run directory is missing: {run_dir}")
        datasets = resolve_datasets(run_dir, args.datasets)
        if not args.dry_run:
            require_executables()

        failures = 0
        for collection, dataset in datasets:
            if not run_dataset(run_dir, collection, dataset, args):
                failures += 1
                if not args.keep_going:
                    break
        return 1 if failures else 0
    except (KeyError, OSError, RuntimeError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
