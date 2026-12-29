#!/usr/bin/env python3

import argparse
import csv
import json
import random
import time
from pathlib import Path


def random_dna(rng: random.Random, length: int) -> str:
    alphabet = ['A', 'C', 'G', 'T']
    return ''.join(rng.choices(alphabet, k=length))


def mutate_dna(rng: random.Random, sequence: str, mutation_rate: float) -> str:
    alphabet = ['A', 'C', 'G', 'T']
    mutated = []
    for base in sequence:
        if rng.random() >= mutation_rate:
            mutated.append(base)
            continue

        alternatives = [candidate for candidate in alphabet if candidate != base]
        mutated.append(rng.choice(alternatives))

    return ''.join(mutated)


def build_similarity_templates(rng: random.Random, sequence_length: int, family_count: int):
    base_template = random_dna(rng, sequence_length)
    templates = [base_template]

    for family_index in range(1, family_count):
        anchor_rate = 0.08 * family_index
        templates.append(mutate_dna(rng, base_template, min(0.9, anchor_rate)))

    return templates


# (name, mutation rate, sampling weight), weighted toward the more mutated bands so
# the split benchmark sees a spread of similarities. Sampler and manifest both read it.
SIMILARITY_BANDS = [
    ('identical', 0.00, 2),
    ('near', 0.02, 4),
    ('close', 0.06, 8),
    ('moderate', 0.12, 16),
    ('diverse', 0.30, 30),
    ('far', 0.55, 40),
]


def choose_similarity_band(rng: random.Random):
    chosen_index = rng.choices(
        range(len(SIMILARITY_BANDS)),
        weights=[band[2] for band in SIMILARITY_BANDS],
        k=1,
    )[0]
    name, mutation_rate, _ = SIMILARITY_BANDS[chosen_index]
    return name, mutation_rate


def main():
    parser = argparse.ArgumentParser(description='Generate synthetic benchmark datasets for genomic-benchmarks-qc runtime testing')
    parser.add_argument('--dataset-id', required=True)
    parser.add_argument('--sequence-length', type=int, required=True)
    parser.add_argument('--sequence-count', type=int, required=True)
    parser.add_argument('--replicate', type=int, required=True)
    parser.add_argument('--train-fraction', type=float, required=True)
    parser.add_argument('--class-balance', type=float, required=True)
    parser.add_argument('--seed', type=int, required=True)
    parser.add_argument('--dataset-csv', required=True)
    parser.add_argument('--train-csv', required=True)
    parser.add_argument('--test-csv', required=True)
    parser.add_argument('--manifest-json', required=True)
    parser.add_argument('--runtime-tsv', required=True)
    parser.add_argument('--log-file', required=True)
    args = parser.parse_args()

    start = time.perf_counter()
    rng = random.Random(args.seed)

    if args.sequence_count < 2:
        raise SystemExit('sequence-count must be at least 2')

    positive_count = round(args.sequence_count * args.class_balance)
    positive_count = max(1, min(args.sequence_count - 1, positive_count))
    negative_count = args.sequence_count - positive_count

    positive_train_count = round(positive_count * args.train_fraction)
    negative_train_count = round(negative_count * args.train_fraction)

    if positive_count > 1:
        positive_train_count = max(1, min(positive_count - 1, positive_train_count))
    else:
        positive_train_count = positive_count

    if negative_count > 1:
        negative_train_count = max(1, min(negative_count - 1, negative_train_count))
    else:
        negative_train_count = negative_count

    positive_test_count = positive_count - positive_train_count
    negative_test_count = negative_count - negative_train_count
    family_count = min(8, max(3, round(args.sequence_count / 25)))
    similarity_band_names = [band[0] for band in SIMILARITY_BANDS]
    similarity_band_rates = [band[1] for band in SIMILARITY_BANDS]

    dataset_path = Path(args.dataset_csv)
    train_path = Path(args.train_csv)
    test_path = Path(args.test_csv)
    manifest_path = Path(args.manifest_json)
    runtime_path = Path(args.runtime_tsv)
    log_path = Path(args.log_file)

    with dataset_path.open('w', newline='', encoding='utf-8') as dataset_handle, \
            train_path.open('w', newline='', encoding='utf-8') as train_handle, \
            test_path.open('w', newline='', encoding='utf-8') as test_handle:
        dataset_writer = csv.DictWriter(dataset_handle, fieldnames=['sample_id', 'sequence', 'label'])
        train_writer = csv.DictWriter(train_handle, fieldnames=['sample_id', 'sequence', 'label'])
        test_writer = csv.DictWriter(test_handle, fieldnames=['sample_id', 'sequence', 'label'])

        dataset_writer.writeheader()
        train_writer.writeheader()
        test_writer.writeheader()

        family_templates = build_similarity_templates(rng, args.sequence_length, family_count)
        sample_index = 0

        for label, total_count, train_count in (
            ('1', positive_count, positive_train_count),
            ('0', negative_count, negative_train_count),
        ):
            # Train rows drawn at random, not the first N: rows cycle through the
            # family templates, and the family mix drives the split evaluator's
            # runtime. Indices, not rows: at n=500000 x 5000 bp the rows are gigabytes.
            train_indices = set(rng.sample(range(total_count), train_count))

            for class_index in range(total_count):
                family_template = family_templates[sample_index % family_count]
                _, mutation_rate = choose_similarity_band(rng)
                sequence = mutate_dna(rng, family_template, mutation_rate)
                sample_id = f'{args.dataset_id}_{sample_index:05d}'
                sample_index += 1
                row = {
                    'sample_id': sample_id,
                    'sequence': sequence,
                    'label': label,
                }
                dataset_writer.writerow(row)
                if class_index in train_indices:
                    train_writer.writerow(row)
                else:
                    test_writer.writerow(row)

    with manifest_path.open('w', encoding='utf-8') as handle:
        json.dump(
            {
                'dataset_id': args.dataset_id,
                'sequence_length': args.sequence_length,
                'sequence_count': args.sequence_count,
                'replicate': args.replicate,
                'train_fraction': args.train_fraction,
                'class_balance': args.class_balance,
                'seed': args.seed,
                'similarity_model': 'template_mutation_bands',
                'split_assignment': 'random_without_replacement',
                'family_count': family_count,
                'similarity_band_names': similarity_band_names,
                'similarity_band_rates': similarity_band_rates,
                'positive_count': positive_count,
                'negative_count': negative_count,
                'positive_train_count': positive_train_count,
                'positive_test_count': positive_test_count,
                'negative_train_count': negative_train_count,
                'negative_test_count': negative_test_count,
                'train_count': positive_train_count + negative_train_count,
                'test_count': positive_test_count + negative_test_count,
            },
            handle,
            indent=2,
            sort_keys=True,
        )

    runtime_seconds = time.perf_counter() - start

    with runtime_path.open('w', encoding='utf-8') as handle:
        handle.write('tool\tdataset_id\tsequence_length\tsequence_count\treplicate\truntime_seconds\tstatus\n')
        handle.write(
            f"generate-datasets\t{args.dataset_id}\t{args.sequence_length}\t{args.sequence_count}\t{args.replicate}\t{runtime_seconds:.6f}\t0\n"
        )

    with log_path.open('w', encoding='utf-8') as handle:
        handle.write(f'dataset_id={args.dataset_id}\n')
        handle.write(f'sequence_length={args.sequence_length}\n')
        handle.write(f'sequence_count={args.sequence_count}\n')
        handle.write(f'replicate={args.replicate}\n')
        handle.write(f'train_fraction={args.train_fraction}\n')
        handle.write(f'class_balance={args.class_balance}\n')
        handle.write(f'seed={args.seed}\n')
        handle.write('similarity_model=template_mutation_bands\n')
        handle.write('split_assignment=random_without_replacement\n')
        handle.write(f'family_count={family_count}\n')
        handle.write(f'runtime_seconds={runtime_seconds:.6f}\n')


if __name__ == '__main__':
    main()
