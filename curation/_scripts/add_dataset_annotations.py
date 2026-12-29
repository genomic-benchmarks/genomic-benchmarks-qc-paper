"""
Fill dataset annotation fields in each collection's metadata from a mapping CSV.

Reads ``../_mappings/dataset_annotation_mapping.csv`` and sets ``task_category``,
``molecular_level``, ``positive_label``, ``scoring_splits`` and ``scoring_metric``
of each dataset, matched by ``collection`` and ``dataset_name``, in
``../../datasets/<collection>/<collection>_metadata.json``, rewritten in place.
Reports datasets with no mapping entry. Run from ``curation/_scripts/``.
"""

import csv
import json
from pathlib import Path

MAPPING_CSV = Path("../_mappings/dataset_annotation_mapping.csv")
DATASETS_DIR = Path("../../datasets")


def parse_optional_string(value):
    """Return a stripped string, or None for an empty CSV field."""
    value = value.strip()
    return value or None


def parse_scoring_splits(value):
    """Parse a comma-separated CSV field into a list of split names."""
    value = value.strip()
    if not value:
        return None
    return [split.strip() for split in value.split(",")]


def load_mapping():
    """Map (collection, dataset_name) to that dataset's annotations."""

    with MAPPING_CSV.open() as f:
        reader = csv.DictReader(f)
        return {
            (row["collection"].strip(), row["dataset_name"].strip()): {
                "task_category": row["task_category"].strip(),
                "molecular_level": row["molecular_level"].strip(),
                "positive_label": parse_optional_string(row["positive_label"]),
                "scoring_splits": parse_scoring_splits(row["scoring_splits"]),
                "scoring_metric": parse_optional_string(row["scoring_metric"]),
            }
            for row in reader
        }


def main():
    """Update dataset metadata files using the annotation mapping CSV."""    
    mapping = load_mapping()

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
            values = mapping.get((collection, dataset_name))

            if values is None:
                missing.append(dataset_name)
                continue

            dataset["task_category"] = values["task_category"]
            dataset["molecular_level"] = values["molecular_level"]
            dataset["positive_label"] = values["positive_label"]
            dataset["scoring_splits"] = values["scoring_splits"]
            dataset["scoring_metric"] = values["scoring_metric"]
            updated += 1

        with metadata_path.open("w") as f:
            json.dump(metadata, f, indent=4)
            f.write("\n")

        print(f"{metadata_path}: updated {updated} dataset(s)")

        if missing:
            print("  No mapping for:")
            for name in missing:
                print(f"   - {name}")


if __name__ == "__main__":
    main()