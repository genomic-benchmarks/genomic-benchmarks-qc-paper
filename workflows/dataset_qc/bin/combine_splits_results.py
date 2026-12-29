#!/usr/bin/env python3
"""
Combine genomic-benchmarks-qc evaluate-splits results from multiple CSV files into a single table.

Each split-pair comparison keeps the flag gb-qc gave it. For each dataset, the worst of those
flags is added as a synthetic row with statistic='Split leakage (percentage_of_leaked_queries)'.

Usage:
    combine_splits_results.py <output_file> <manifest_file>

manifest_file: TSV with columns csv_file, collection, dataset_name, train_split, test_split.
Output columns: collection, dataset_name, statistic, check, flag, percentage_of_leaked_queries,
percentage_of_leaked_targets, test_split, train_split.
"""

import sys
import argparse

from combine_common import read_manifest, parse_csv_with_metadata_generic, write_combined_csv, file_exists


LEAKAGE_STATISTIC_NAME = "Split leakage (percentage_of_leaked_queries)"


def combine_results(output_file, input_data):
    all_results = []
    collections_seen = set()
    dataset_flags = {}  # Track worst flag per (collection, dataset)

    for csv_file, collection, dataset, train_split, test_split in input_data:
        if train_split and test_split:
            print(f"Processing: {collection}/{dataset} [{train_split} vs {test_split}]", file=sys.stderr)
        else:
            print(f"Processing: {collection}/{dataset}", file=sys.stderr)
        collections_seen.add(collection)
        metadata = {
            'collection': collection,
            'dataset_name': dataset,
        }
        if train_split:
            metadata['train_split'] = train_split
        if test_split:
            metadata['test_split'] = test_split

        results = parse_csv_with_metadata_generic(csv_file, metadata)
        
        # Track the worst flag gb-qc gave per dataset
        for result in results:
            flag = result.get('flag') or None

            dataset_key = (collection, dataset)
            if flag is not None:
                if dataset_key not in dataset_flags:
                    dataset_flags[dataset_key] = flag
                else:
                    # Update to worst (Pass < Warning < Fail)
                    flag_rank = {'Pass': 0, 'Warning': 1, 'Fail': 2}
                    if flag_rank.get(flag, -1) > flag_rank.get(dataset_flags[dataset_key], -1):
                        dataset_flags[dataset_key] = flag
        
        all_results.extend(results)

    # Add synthetic rows for leakage flags (one per dataset with worst flag)
    for (collection, dataset), worst_flag in dataset_flags.items():
        leakage_row = {
            'collection': collection,
            'dataset_name': dataset,
            'statistic': LEAKAGE_STATISTIC_NAME,
            'flag': worst_flag
        }
        all_results.append(leakage_row)

    if all_results:
        prepend = ['collection', 'dataset_name', 'statistic']
        write_combined_csv(output_file, all_results, prepend_fields=prepend)
        print(f"Combined {len(all_results)} rows from {len(input_data)} result files", file=sys.stderr)
        print(f"Collections processed: {', '.join(sorted(collections_seen))}", file=sys.stderr)
        print(f"Number of collections: {len(collections_seen)}", file=sys.stderr)
        print(f"Datasets with leakage flags: {len(dataset_flags)}", file=sys.stderr)
        print(f"Output written to {output_file}", file=sys.stderr)
    else:
        print("Warning: No results to combine", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(
        description="Combine genomic-benchmarks-qc evaluate-splits results into a single table",
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("output_file", help="Path to output combined CSV file")
    parser.add_argument("input_manifest", help="TSV file with columns: csv_file, collection, dataset_name, train_split, test_split")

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
            train_split = row.get('train_split', '').strip() or None
            test_split = row.get('test_split', '').strip() or None

            collections_in_manifest.add(collection)

            if file_exists(csv_file):
                input_data.append((csv_file, collection, dataset, train_split, test_split))
                files_found += 1
            else:
                split_suffix = ''
                if train_split and test_split:
                    split_suffix = f", train_split: {train_split}, test_split: {test_split}"
                print(f"Warning: File not found: {csv_file} (collection: {collection}, dataset: {dataset}{split_suffix})", file=sys.stderr)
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
