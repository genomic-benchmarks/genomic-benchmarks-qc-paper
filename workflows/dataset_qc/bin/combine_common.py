#!/usr/bin/env python3
"""
Shared helpers for combining genomic-benchmarks-qc CSV results into a single table.

Provides manifest reading, generic CSV parsing that preserves all CSV columns
and writes a combined CSV with a stable column ordering.
"""

import csv
import sys
from pathlib import Path
from typing import List, Dict, Tuple, Any


def read_manifest(manifest_path: str, delimiter='\t') -> List[Dict[str, str]]:
    rows = []
    with open(manifest_path, 'r') as f:
        reader = csv.DictReader(f, delimiter=delimiter)
        for row in reader:
            # strip whitespace from path-like fields
            if 'csv_file' in row and row['csv_file'] is not None:
                row['csv_file'] = row['csv_file'].strip()
            rows.append(row)
    return rows


def normalize_field(name: str) -> str:
    if name is None:
        return ''
    return name.lower().replace(' ', '_').replace('-', '_')


def parse_csv_with_metadata_generic(csv_file: str, metadata: Dict[str, Any]) -> List[Dict[str, Any]]:
    results: List[Dict[str, Any]] = []
    csv_path = csv_file.strip()
    try:
        with open(csv_path, 'r') as f:
            reader = csv.DictReader(f)
            fieldnames = reader.fieldnames or []
            for row in reader:
                # skip rows without a Check column (header-only rows)
                if not row.get('Check'):
                    continue

                # start with metadata (collection/dataset_name/split/train_split/test_split...)
                result = dict(metadata)

                # add all CSV columns, normalizing names
                for field in fieldnames:
                    if not field:
                        continue
                    key = normalize_field(field)
                    result[key] = row.get(field, '')

                results.append(result)
    except Exception as e:
        print(f"Warning: Could not parse {csv_path}: {e}", file=sys.stderr)

    return results


def write_combined_csv(output_file: str, all_results: List[Dict[str, Any]], prepend_fields: List[str] = None) -> None:
    if not all_results:
        print("Warning: No results to combine", file=sys.stderr)
        return

    fieldnames_set = set()
    for r in all_results:
        fieldnames_set.update(r.keys())

    prepend_fields = prepend_fields or []
    other_fields = [f for f in sorted(fieldnames_set) if f not in prepend_fields]
    fieldnames = prepend_fields + other_fields

    with open(output_file, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(all_results)


def file_exists(path: str) -> bool:
    return Path(path).exists()
