#!/usr/bin/env python3
"""
Combine genomic-benchmarks-qc class-evaluation results into a single table (wrapper using combine_common).

Writes two files:
- <output>_full.csv: every row, including per-position/per-nucleotide breakdowns.
- <output>.csv:      aggregate rows only (the base checks the plots use); much smaller.
"""

import sys
import argparse
from pathlib import Path

from combine_common import read_manifest, parse_csv_with_metadata_generic, write_combined_csv, file_exists


# Base (aggregate) checks kept in the default output file. Every other row is a
# per-position/per-nucleotide breakdown that only the full file retains.
# NOTE: must stay in sync with CLASS_CHECKS in dataset_audit/bin/build_audit_summary.py.
# Both spellings of the reversed per-position check are listed, to keep the row
# whichever gb-qc version wrote it. Names are published as the tool wrote them;
# the audit canonicalizes them.
BASE_TARGET_STATISTICS = [
    "Sequence lengths",
    "Per sequence GC content",
    "Per sequence nucleotide content",
    "Per sequence dinucleotide content",
    "Per position nucleotide content",
    "Per position reversed nucleotide content",
    "Per reverse position nucleotide content",
    "Unique bases",
    "Sequence Duplications within Labels",
    "Duplicate Sequences between Labels",
]


def combine_results(output_file, input_data):
    all_results = []
    collections_seen = set()

    for csv_file, collection, dataset, split in input_data:
        print(f"Processing: {collection}/{dataset}/{split}", file=sys.stderr)
        collections_seen.add(collection)
        metadata = {
            'collection': collection,
            'dataset_name': dataset,
            'split': split
        }
        results = parse_csv_with_metadata_generic(csv_file, metadata)
        all_results.extend(results)

    if not all_results:
        print("Warning: No results to combine", file=sys.stderr)
        return

    prepend = ['collection', 'dataset_name', 'split']

    # Full file: all rows (incl. per-position breakdowns), named <output>_full.csv.
    out = Path(output_file)
    full_file = str(out.with_name(f"{out.stem}_full{out.suffix}"))
    write_combined_csv(full_file, all_results, prepend_fields=prepend)

    # Default file: aggregate rows only (the base checks the plots actually use).
    base_set = set(BASE_TARGET_STATISTICS)
    aggregate_results = [r for r in all_results if r.get('check', '') in base_set]
    write_combined_csv(output_file, aggregate_results, prepend_fields=prepend)

    print(f"Combined {len(all_results)} rows from {len(input_data)} datasets", file=sys.stderr)
    print(f"Collections processed: {', '.join(sorted(collections_seen))}", file=sys.stderr)
    print(f"Number of collections: {len(collections_seen)}", file=sys.stderr)
    print(f"Full output ({len(all_results)} rows) written to {full_file}", file=sys.stderr)
    print(f"Aggregate output ({len(aggregate_results)} rows) written to {output_file}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(
        description="Combine genomic-benchmarks-qc results into a single table",
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("output_file", help="Path to output combined CSV file")
    parser.add_argument("input_manifest", help="TSV file with columns: csv_file, collection, dataset_name, split")

    args = parser.parse_args()

    try:
        rows = read_manifest(args.input_manifest, delimiter='\t')
        input_data = []
        collections_in_manifest = set()
        files_found = 0
        files_missing = 0

        for row in rows:
            csv_file = row.get('csv_file', '').strip()
            collection = row.get('collection', '')
            dataset = row.get('dataset_name', '')
            split = row.get('split', '')

            collections_in_manifest.add(collection)

            if file_exists(csv_file):
                input_data.append((csv_file, collection, dataset, split))
                files_found += 1
            else:
                print(f"Warning: File not found: {csv_file} (collection: {collection}, dataset: {dataset}, split: {split})", file=sys.stderr)
                files_missing += 1

        print(f"\nManifest summary:", file=sys.stderr)
        print(f"  Collections in manifest: {', '.join(sorted(collections_in_manifest))}", file=sys.stderr)
        print(f"  Number of collections: {len(collections_in_manifest)}", file=sys.stderr)
        print(f"  Files found: {files_found}", file=sys.stderr)
        print(f"  Files missing: {files_missing}", file=sys.stderr)
        print(file=sys.stderr)

        combine_results(args.output_file, input_data)
        sys.exit(0)
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    main()
