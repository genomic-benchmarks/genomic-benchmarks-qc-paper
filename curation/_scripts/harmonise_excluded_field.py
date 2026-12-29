"""
Set the harmonised ``excluded`` field in each collection's metadata from a mapping CSV.

Reads ``../_mappings/dataset_excluded_harmonised_mapping.csv`` and sets
``excluded`` of each dataset, matched by ``collection`` and ``dataset_name``, in
``../../datasets/<collection>/<collection>_metadata.json``, rewritten in place.
Reports datasets with no mapping entry. Run from ``curation/_scripts/``.
"""

import csv
import json
from pathlib import Path

EXCLUDED_CSV = Path("../_mappings/dataset_excluded_harmonised_mapping.csv")
DATASETS_DIR = Path("../../datasets")


def clean_excluded(value: str):
    """Strip whitespace; an empty value becomes ``None``."""
    value = (value or "").strip()
    return value if value else None


def load_excluded_mapping():
    """Map (collection, dataset_name) to the harmonised excluded value or ``None``.

    Raises ValueError if the CSV lacks a required column.
    """
    with EXCLUDED_CSV.open() as f:
        reader = csv.DictReader(f)

        required = {"collection", "dataset_name", "excluded_updated"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"CSV missing columns: {sorted(missing)}")

        return {
            (row["collection"].strip(), row["dataset_name"].strip()):
            clean_excluded(row["excluded_updated"])
            for row in reader
        }


def main():
    """Update dataset metadata files using the excluded mapping CSV."""    
    mapping = load_excluded_mapping()
    collections = sorted({collection for collection, _ in mapping})

    for collection in collections:
        metadata_path = DATASETS_DIR / collection / f"{collection}_metadata.json"

        if not metadata_path.exists():
            print(f"Missing metadata file: {metadata_path}")
            continue

        with metadata_path.open() as f:
            metadata = json.load(f)

        updated = 0
        missing = []

        for dataset in metadata.get("datasets", []):
            dataset_name = dataset.get("dataset_name")
            key = (collection, dataset_name)

            if key not in mapping:
                missing.append(dataset_name)
                continue

            dataset["excluded"] = mapping[key]
            updated += 1

        with metadata_path.open("w") as f:
            json.dump(metadata, f, indent=4)
            f.write("\n")

        print(f"{metadata_path}: updated excluded for {updated} dataset(s)")

        if missing:
            print("  No excluded mapping for:")
            for name in missing:
                print(f"   - {name}")


if __name__ == "__main__":
    main()