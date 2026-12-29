#!/usr/bin/env python3
"""
Parse genomic dataset metadata and extract dataset/split information.

Usage:
    parse_metadata.py <collection> <dataset_dir> <max_labels>

Arguments:
    collection: Name of the collection to process
    dataset_dir: Path to the datasets directory
    max_labels: Maximum number of labels to include (for classification only)

Output:
    {collection}_metadata.tsv: TSV file with dataset/split combinations
"""

import json
import sys
import argparse
import math
from pathlib import Path


def parse_metadata(collection, dataset_dir, max_labels):
    """Parse metadata JSON and extract dataset/split information."""
    meta_path = Path(dataset_dir) / collection / f"{collection}_metadata.json"
    
    print(f"\n{'='*60}", file=sys.stderr)
    print(f"Processing collection: {collection}", file=sys.stderr)
    print(f"Metadata path: {meta_path}", file=sys.stderr)
    
    if not meta_path.exists():
        print(f"Error: Metadata file not found: {meta_path}", file=sys.stderr)
        print(f"{'='*60}\n", file=sys.stderr)
        return None
    
    with open(meta_path, "r") as f:
        metadata = json.load(f)
    
    print(f"Total datasets in metadata: {len(metadata['datasets'])}", file=sys.stderr)
    
    output_lines = []
    output_lines.append("collection\tdataset_name\tsplit\tdataset_path\tseq_cols\tlabel_col\tregression\tnum_labels")
    
    datasets_processed = 0
    datasets_skipped = 0
    splits_processed = 0
    splits_skipped = 0
    
    for dataset in metadata["datasets"]:

        if dataset['excluded'] is None:
            datasets_processed += 1
            print(f"Processing dataset: {dataset['dataset_name']}", file=sys.stderr)
            
            seq_col = dataset['seq_col']
            if type(seq_col) is list:
                seq_cols = ",".join(seq_col)
                print(f"Multiple sequence columns: {seq_col}", file=sys.stderr)
            else:
                seq_cols = seq_col
            
            label_col = dataset['label_col']
            regression = "true" if dataset['task_type'] == "Regression" else "false"
            
            for split in dataset['splits']:
                print(f"  Processing split: {split}", file=sys.stderr)

                split_meta = dataset['split_metadata'][split]

                class_ratio = split_meta.get('class_ratio')
                if isinstance(class_ratio, dict):
                    has_zero_ratio = any(float(value) == 0.0 for value in class_ratio.values())
                    if has_zero_ratio:
                        print(
                            f"  Skipping split due to zero class ratio: {dataset['dataset_name']} / {split}",
                            file=sys.stderr
                        )
                        splits_skipped += 1
                        continue
                
                labels = split_meta['labels']
                if isinstance(labels, list):
                    real_labels = [label for label in labels if not (isinstance(label, float) and math.isnan(label))]
                    if not real_labels:
                        print(
                            f"  Skipping split with no valid labels: {dataset['dataset_name']} / {split}",
                            file=sys.stderr
                        )
                        splits_skipped += 1
                        continue
                    num_labels = len(set(real_labels))
                else:
                    num_labels = len(labels)
                
                # Classification: skip above max_labels. Regression: keep all.
                if regression == "false" and num_labels > max_labels:
                    print(f"  Skipping. Num labels: {num_labels} > max_labels: {max_labels}", file=sys.stderr)
                    splits_skipped += 1
                    continue
                
                dataset_path = split_meta['dataset_path']
                
                output_lines.append(f"{collection}\t{dataset['dataset_name']}\t{split}\t{dataset_path}\t{seq_cols}\t{label_col}\t{regression}\t{num_labels}")
                splits_processed += 1
        else:
            datasets_skipped += 1
            print(f"Skipping dataset: {dataset['dataset_name']} (excluded={dataset['excluded']})", file=sys.stderr)
    
    output_file = f"{collection}_metadata.tsv"
    with open(output_file, "w") as f:
        f.write("\n".join(output_lines))
    
    print(f"\nSummary for {collection}:", file=sys.stderr)
    print(f"  Datasets processed: {datasets_processed}", file=sys.stderr)
    print(f"  Datasets skipped: {datasets_skipped}", file=sys.stderr)
    print(f"  Splits processed: {splits_processed}", file=sys.stderr)
    print(f"  Splits skipped: {splits_skipped}", file=sys.stderr)
    print(f"  Total dataset/split combinations generated: {len(output_lines) - 1}", file=sys.stderr)
    print(f"  Output written to: {output_file}", file=sys.stderr)
    print(f"{'='*60}\n", file=sys.stderr)
    
    return output_file


def main():
    parser = argparse.ArgumentParser(
        description="Parse genomic dataset metadata",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__
    )
    parser.add_argument("collection", help="Name of the collection to process")
    parser.add_argument("dataset_dir", help="Path to the datasets directory")
    parser.add_argument("max_labels", type=int, help="Maximum number of labels for classification tasks")
    
    args = parser.parse_args()
    
    try:
        output_file = parse_metadata(args.collection, args.dataset_dir, args.max_labels)
        if output_file:
            sys.exit(0)
        else:
            sys.exit(1)
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
