"""Build metadata files for the public data packages from a Core Set CSV.

Both packages omit datasets marked as excluded, remove the ``excluded`` and local
``dataset_path`` fields, and add a boolean ``core_set`` field. The data4agents
package additionally omits held-out test splits and drops datasets that would
have no splits left as a result.
"""

import argparse
import csv
import json
from pathlib import Path
from typing import Any


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
DATASETS_DIR = REPOSITORY_ROOT / "datasets"
PACKAGE_METADATA_DIR = DATASETS_DIR / "metadata_for_data_packages"
DATA_OUTPUT_DIR = PACKAGE_METADATA_DIR / "genomic-benchmarks-data"
DATA4AGENTS_OUTPUT_DIR = (
    PACKAGE_METADATA_DIR / "genomic-benchmarks-data4agents"
)
HIDDEN_AGENT_SPLITS = {"test", "test_leftout"}


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--core_set",
        type=Path,
        required=True,
        metavar="CSV",
        help="CSV containing collection and dataset_name columns",
    )
    return parser.parse_args()


def load_core_set(path: Path) -> frozenset[tuple[str, str]]:
    """Load unique ``(collection, dataset_name)`` pairs from a Core Set CSV."""
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        required_columns = {"collection", "dataset_name"}
        missing_columns = required_columns - set(reader.fieldnames or [])
        if missing_columns:
            missing = ", ".join(sorted(missing_columns))
            raise ValueError(f"{path}: missing required column(s): {missing}")

        core_set: dict[tuple[str, str], int] = {}
        for row in reader:
            collection = (row.get("collection") or "").strip()
            dataset_name = (row.get("dataset_name") or "").strip()
            if not collection or not dataset_name:
                raise ValueError(
                    f"{path}:{reader.line_num}: collection and dataset_name "
                    "must both be non-empty"
                )

            key = (collection, dataset_name)
            if key in core_set:
                raise ValueError(
                    f"{path}:{reader.line_num}: duplicate Core Set entry "
                    f"{collection}/{dataset_name}; first seen on line {core_set[key]}"
                )
            core_set[key] = reader.line_num

    if not core_set:
        raise ValueError(f"{path}: Core Set CSV contains no datasets")
    return frozenset(core_set)


def remove_field(value: Any, field_name: str) -> Any:
    """Return a copy of a JSON-compatible value without ``field_name``."""
    if isinstance(value, dict):
        return {
            key: remove_field(child, field_name)
            for key, child in value.items()
            if key != field_name
        }
    if isinstance(value, list):
        return [remove_field(child, field_name) for child in value]
    return value


def filter_included_datasets(metadata: dict[str, Any]) -> dict[str, Any]:
    """Return metadata containing only datasets not marked as excluded."""
    projected = dict(metadata)
    projected["datasets"] = [
        dataset
        for dataset in metadata.get("datasets", [])
        if dataset.get("excluded") is None
    ]
    return projected


def add_core_set_field(
    metadata: dict[str, Any],
    collection_name: str,
    core_set_datasets: frozenset[tuple[str, str]],
) -> dict[str, Any]:
    """Mark whether each dataset belongs to the benchmark core set."""
    projected = dict(metadata)
    projected["datasets"] = []

    for source_dataset in metadata.get("datasets", []):
        dataset = dict(source_dataset)
        dataset["core_set"] = (
            collection_name,
            dataset.get("dataset_name"),
        ) in core_set_datasets
        projected["datasets"].append(dataset)

    return projected


def build_data4agents_metadata(metadata: dict[str, Any]) -> dict[str, Any]:
    """Remove held-out splits and datasets containing only held-out splits."""
    projected = dict(metadata)
    projected_datasets = []

    for source_dataset in metadata.get("datasets", []):
        dataset = dict(source_dataset)
        splits = dataset.get("splits")

        if isinstance(splits, list):
            visible_splits = [
                split for split in splits if split not in HIDDEN_AGENT_SPLITS
            ]
            if splits and not visible_splits:
                continue
            dataset["splits"] = visible_splits

        split_metadata = dataset.get("split_metadata")
        if isinstance(split_metadata, dict):
            dataset["split_metadata"] = {
                split: details
                for split, details in split_metadata.items()
                if split not in HIDDEN_AGENT_SPLITS
            }

        projected_datasets.append(dataset)

    projected["datasets"] = projected_datasets
    return projected


def load_metadata(path: Path) -> dict[str, Any]:
    """Load and minimally validate a collection metadata document."""
    with path.open(encoding="utf-8") as handle:
        metadata = json.load(handle)

    if not isinstance(metadata, dict) or not isinstance(metadata.get("datasets"), list):
        raise ValueError(f"Expected a metadata object with a datasets list: {path}")
    return metadata


def write_metadata(metadata: dict[str, Any], path: Path) -> None:
    """Write metadata using the repository's standard JSON formatting."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(metadata, handle, indent=4)
        handle.write("\n")


def main() -> None:
    """Create metadata projections for both public data packages."""
    args = parse_args()
    try:
        core_set_datasets = load_core_set(args.core_set)
    except (OSError, ValueError) as error:
        raise SystemExit(str(error)) from error

    source_paths = sorted(DATASETS_DIR.glob("*/*.json"))
    if not source_paths:
        raise SystemExit(f"No metadata JSON files found under {DATASETS_DIR}")

    source_documents = [(path, load_metadata(path)) for path in source_paths]
    included_dataset_keys = {
        (source_path.parent.name, dataset.get("dataset_name"))
        for source_path, source_metadata in source_documents
        for dataset in source_metadata["datasets"]
        if dataset.get("excluded") is None
    }
    unknown_core_set_entries = sorted(core_set_datasets - included_dataset_keys)
    if unknown_core_set_entries:
        entries = "\n".join(
            f"  {collection}/{dataset_name}"
            for collection, dataset_name in unknown_core_set_entries
        )
        raise SystemExit(
            "Core Set entries not found among included package datasets:\n" + entries
        )

    for source_path, source_metadata in source_documents:
        metadata = filter_included_datasets(source_metadata)
        excluded_count = len(source_metadata["datasets"]) - len(metadata["datasets"])
        metadata = remove_field(metadata, "dataset_path")
        metadata = remove_field(metadata, "excluded")
        metadata = add_core_set_field(
            metadata,
            source_path.parent.name,
            core_set_datasets,
        )
        agents_metadata = build_data4agents_metadata(metadata)

        write_metadata(metadata, DATA_OUTPUT_DIR / source_path.name)
        write_metadata(agents_metadata, DATA4AGENTS_OUTPUT_DIR / source_path.name)

        test_only_count = len(metadata["datasets"]) - len(agents_metadata["datasets"])
        print(
            f"{source_path.name}: wrote {len(metadata['datasets'])} included datasets; "
            f"omitted {excluded_count} excluded dataset(s); data4agents additionally "
            f"omitted {test_only_count} test-only dataset(s)"
        )


if __name__ == "__main__":
    main()
