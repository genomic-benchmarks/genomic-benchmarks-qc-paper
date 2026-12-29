#!/usr/bin/env python3
"""Whether 250 sequences per class is the right floor for genomic-benchmarks-qc's class checks.

The tool reports `Unknown` for a statistical class check when the smaller class
holds fewer than `MIN_SEQUENCES_PER_CLASS` sequences (250 in 1.0.0, the release
the audit used). The floor is imported, not restated, so the study measures the
shipped number. Write-up: ../docs/size_floor.md.

CRITERIA, stated before any result was read
  N  NECESSARY.  Below the floor the checks flag classes that do not differ, at a
     rate above the 5% a reader would tolerate.
  S  SUFFICIENT.  At and above the floor every AUROC check holds that 5% under a
     null: every check, not on average.
  P  PAID FOR.  At the floor the checks still detect the difference they exist to
     catch.
  C  CHEAP.  On the audited benchmarks it silences few comparisons, and what it
     silences is `Unknown`, not `Pass`.
Which floor: per candidate floor f, the worst false-alarm rate measured at class
size f against the share of audited comparisons below f (the last table); the
choice is the smallest f that holds the first under 5% with margin.

Also measured: zero-fill (a sequence too short to reach a position counts as
"base absent") against the tool's conditional scoring, under a null where the
classes differ only in length. Not measured: the integrity checks, which are
exempt from the floor.

Usage:
    simulate_size_floor.py <real_dataset_scale_csv> <output_dir>
                           [--null-replicates N] [--power-replicates N]

Outputs (in <output_dir>):
  null_flag_rates.csv   false-alarm rate per check and class size, floor lifted
  detection.csv         share detecting a Fail-level difference, floor lifted
  position_scoring.csv  per-position null and signal, by rule and class size
  floor_sweep.csv       every candidate floor priced against what it prevents
"""

import argparse
import logging
import sys
import time
import zlib
from pathlib import Path

import numpy as np
import pandas as pd

# GBQC_SRC may point at a checkout's src/ instead of the installed package.
from gbqc_compat import auroc, load_testing, report_version  # noqa: E402

from scoring_rules import (  # noqa: E402
    MIN_COVERAGE, MIN_SEQUENCES_PER_CLASS,
    RULES, coverage_counts, score_feature, window_end,
)

# The shipped scorers log one INFO line per call; formatting hundreds of thousands
# of them costs about a third of the run. No result is read from them.
logging.disable(logging.INFO)

_testing = load_testing()
_score_dataframe_features = _testing._score_dataframe_features
_score_scalar_feature = _testing._score_scalar_feature
_flag_on_score = _testing._flag_on_score
report_version()

# The floor under test, read from the package; deliberately not a parameter.
SHIPPED_FLOOR = _testing.MIN_SEQUENCES_PER_CLASS

BASES = np.array(list('ACGT'))
DINUCLEOTIDES = [a + b for a in 'ACGT' for b in 'ACGT']

# Tolerance of criteria N and S. Not derived: the rate at which a reader would
# stop believing a flag.
TOLERANCE = 0.05

# 42% GC, near the median of the audited DNA benchmarks.
COMPOSITION = np.array([0.29, 0.21, 0.21, 0.29])

# AT-rich, as in 3' UTR and plant intergenic benchmarks: the zero-fill artefact
# scales with base frequency, so here it crosses Warning without sampling noise.
AT_RICH_COMPOSITION = np.array([0.50, 0.15, 0.15, 0.20])

# Every candidate floor must be a simulated class size: the sweep reads a floor's
# rate there and never interpolates. 50 is below anything audited.
CLASS_SIZES = [50, 100, 150, 200, 250, 300, 500, 1000, 2000, 5000]
CANDIDATE_FLOORS = [100, 150, 200, 250, 300, 500]

# The detection arm stops at 500: above it every check detects this effect in
# every replicate.
POWER_CLASS_SIZES = [50, 100, 150, 200, 250, 300, 500]

# At 2,000 replicates a true 5% rate is estimated to within about +/-1 point,
# which is the resolution criteria N and S are read at.
NULL_REPLICATES = 2000
POWER_REPLICATES = 500

# GC 42% -> 45.7%: AUROC 0.70 on GC content for large classes, the tool's Fail
# boundary.
POWER_COMPOSITION = np.array([0.2717, 0.2283, 0.2283, 0.2717])

# Lengths vary (same distribution in both classes), so `Sequence lengths` has
# something to score; with one length the tool short-circuits to 0.5.
LENGTH_RANGE = (80, 120)

# Window width of the OmniGenBench poly(A) and splicing datasets, where the
# manuscript's single-coordinate positional finding sits.
POSITION_LENGTH = 400

# Target AUROC planted at one coordinate: the low end of the 0.689-0.821 that
# the manuscript reports at position 301 of the poly(A) windows.
POSITION_TARGET = 0.69

CHECKS = [
    ('Sequence lengths', 1),
    ('Per sequence GC content', 1),
    ('Per sequence nucleotide content', 4),
    ('Per sequence dinucleotide content', 16),
]

# The per-position check's name in the tool's reports.
POSITION_CHECK = 'Per position nucleotide content'


def row_counts(codes, valid, n_codes):
    """How many times each code 0..n_codes-1 occurs in each row of `codes`, where `valid`.

    One offset `bincount` over the whole array rather than a pass per code, which
    is what makes the large cells affordable.
    """
    rows = np.broadcast_to(np.arange(codes.shape[0])[:, None], codes.shape)
    flat = (rows * n_codes + codes)[valid]
    return np.bincount(flat, minlength=codes.shape[0] * n_codes).reshape(
        codes.shape[0], n_codes)


def draw_class(rng, class_size, length_range=LENGTH_RANGE, composition=None):
    """The four per-sequence feature tables the shipped scorers consume, for one class."""
    lengths = rng.integers(length_range[0], length_range[1] + 1, class_size)
    max_length = int(lengths.max())

    # One padded matrix of base indices; positions past a sequence's length are -1
    # and excluded from its frequencies.
    draws = rng.choice(4, size=(class_size, max_length),
                       p=COMPOSITION if composition is None else composition)
    valid = np.arange(max_length)[None, :] < lengths[:, None]
    draws = np.where(valid, draws, -1)

    nucleotide_counts = row_counts(draws, draws >= 0, 4)
    nucleotide_frequencies = nucleotide_counts / lengths[:, None]

    # Adjacent pairs, both positions inside the sequence.
    pair_codes = draws[:, :-1] * 4 + draws[:, 1:]
    pair_valid = (draws[:, :-1] >= 0) & (draws[:, 1:] >= 0)
    dinucleotide_counts = row_counts(pair_codes, pair_valid, 16)
    dinucleotide_frequencies = (dinucleotide_counts
                                / np.maximum(pair_valid.sum(axis=1), 1)[:, None])

    gc = nucleotide_frequencies[:, 1] + nucleotide_frequencies[:, 2]

    return {
        'Sequence lengths': pd.DataFrame({'Sequence lengths': lengths.astype(float)}),
        'Per sequence GC content': pd.DataFrame({'Per sequence GC content': gc}),
        'Per sequence nucleotide content': pd.DataFrame(nucleotide_frequencies, columns=BASES),
        'Per sequence dinucleotide content': pd.DataFrame(dinucleotide_frequencies,
                                                          columns=DINUCLEOTIDES),
    }


def score_one_replicate(tables_1, tables_2, class_size):
    """Score one replicate with the shipped scorers, floor lifted (`min_class_size=0`).

    What the floor prevents is only visible with it lifted; the shipped result is
    `Unknown` below the floor and this flag above it.
    """
    indices = np.arange(class_size)
    records = []

    for check, _ in CHECKS:
        if check in ('Sequence lengths', 'Per sequence GC content'):
            metrics = _score_scalar_feature(tables_1[check], tables_2[check], check,
                                            indices, indices, min_class_size=0)
            aurocs = np.array([auroc(metrics)])
        else:
            scored = _score_dataframe_features(tables_1[check], tables_2[check], check,
                                               indices, indices, min_class_size=0)
            columns = [key for key in scored if key.startswith(f'{check} - ')]
            aurocs = np.array([auroc(scored[key]) for key in columns])

        aggregate = float(np.nanmax(aurocs))
        records.append({
            'check': check,
            'n_tests': aurocs.size,
            'class_size': class_size,
            'auroc': aggregate,
            'flag': _flag_on_score(aggregate),
        })

    return records


def summarise(frame, rate_name, results, filename):
    """Flag rates per check and class size, written and returned."""
    frame['flagged'] = frame['flag'].isin(['Warning', 'Fail'])
    summary = (frame.groupby(['check', 'n_tests', 'class_size'], as_index=False)
               .agg(replicates=('check', 'count'),
                    **{rate_name: ('flagged', 'mean')},
                    median_auroc=('auroc', 'median'),
                    p95_auroc=('auroc', lambda values: float(np.percentile(values, 95)))))
    summary.to_csv(results / filename, index=False)
    return summary


def run_per_sequence(results, replicates, power_replicates):
    """The four per-sequence AUROC checks, under a null and against a real difference."""
    null_records = []
    for class_size in CLASS_SIZES:
        rng = np.random.default_rng(1000 + class_size)
        for _ in range(replicates):
            null_records.extend(score_one_replicate(draw_class(rng, class_size),
                                                    draw_class(rng, class_size),
                                                    class_size))
        print(f'  null n={class_size}: {replicates} replicates', file=sys.stderr, flush=True)

    signal_records = []
    for class_size in POWER_CLASS_SIZES:
        rng = np.random.default_rng(4000 + class_size)
        for _ in range(power_replicates):
            signal_records.extend(score_one_replicate(
                draw_class(rng, class_size),
                draw_class(rng, class_size, composition=POWER_COMPOSITION),
                class_size))
        print(f'  signal n={class_size}: {power_replicates} replicates',
              file=sys.stderr, flush=True)

    return (summarise(pd.DataFrame(null_records), 'flag_rate', results, 'null_flag_rates.csv'),
            summarise(pd.DataFrame(signal_records), 'detection_rate', results, 'detection.csv'))


def bimodal_lengths(rng, count, length):
    """Half the sequences full length, half of them half length.

    The 75th length percentile is the full length, which only half the class
    reaches: the case where zero-fill turns length into composition.
    """
    return np.where(rng.random(count) < 0.5, length // 2, length)


def fixed_lengths(rng, count, length):
    return np.full(count, length)


def shift_composition(composition, base_index, delta):
    """Raise one base's frequency by `delta`, taking it from the others in proportion."""
    shifted = composition.copy()
    shifted[base_index] += delta
    others = np.arange(len(composition)) != base_index
    shifted[others] -= delta * composition[others] / composition[others].sum()
    if shifted.min() < 0 or shifted.max() > 1:
        raise ValueError(f'delta {delta} is not attainable from {composition}')
    return shifted / shifted.sum()


def position_scenarios():
    """The three per-position configurations (closed form: see scoring_rules.py)."""
    flat = np.tile(COMPOSITION, (POSITION_LENGTH, 1))
    at_rich = np.tile(AT_RICH_COMPOSITION, (POSITION_LENGTH, 1))

    signal = flat.copy()
    signal[POSITION_LENGTH // 2] = shift_composition(COMPOSITION, 0,
                                                     2 * (POSITION_TARGET - 0.5))

    return [
        # Criteria N and S: one length, one composition, no difference.
        # Not named `null`, which pandas reads back from a CSV as NaN.
        dict(scenario='null_fixed_length', family='no_difference',
             replicates=NULL_REPLICATES,
             lengths_1=fixed_lengths, lengths_2=fixed_lengths,
             probabilities_1=flat, probabilities_2=flat),
        # The zero-fill artefact: identical composition, different length spread.
        dict(scenario='null_lengths_differ', family='no_difference',
             replicates=NULL_REPLICATES,
             lengths_1=fixed_lengths, lengths_2=bimodal_lengths,
             probabilities_1=at_rich, probabilities_2=at_rich),
        # Criterion P: a difference at one coordinate.
        dict(scenario='signal_one_position', family='difference',
             replicates=POWER_REPLICATES,
             lengths_1=fixed_lengths, lengths_2=fixed_lengths,
             probabilities_1=flat, probabilities_2=signal),
    ]


def run_one_position_replicate(rng, scenario, class_size):
    """Draw one pair of classes and score it under every rule."""
    lengths_1 = scenario['lengths_1'](rng, class_size, POSITION_LENGTH)
    lengths_2 = scenario['lengths_2'](rng, class_size, POSITION_LENGTH)

    cohort_1 = coverage_counts(lengths_1, POSITION_LENGTH)
    cohort_2 = coverage_counts(lengths_2, POSITION_LENGTH)

    # Counts among the sequences reaching each position. The rules share these
    # numerators and differ only in denominator, so they are compared paired.
    counts_1 = rng.multinomial(cohort_1, scenario['probabilities_1'])
    counts_2 = rng.multinomial(cohort_2, scenario['probabilities_2'])

    rows = []
    for rule in RULES:
        window = min(window_end(lengths_1, rule.window), window_end(lengths_2, rule.window))
        outcome = score_feature(counts_1[:window], counts_2[:window],
                                cohort_1[:window], cohort_2[:window],
                                class_size, class_size, rule)
        rows.append(dict(rule=rule.name, window=window, **outcome))
    return rows


def cell_seed(scenario_name, class_size):
    """A reproducible seed for one (scenario, class size) cell.

    CRC32, not `hash()`: Python salts string hashes per process, so `hash()` would
    give a different simulation on every run.
    """
    return zlib.crc32(f'{scenario_name}|{class_size}'.encode()) & 0xFFFFFFFF


def run_per_position(results, replicates, power_replicates):
    """The per-position check under both scoring rules, across the same class sizes."""
    scenarios = position_scenarios()
    for scenario in scenarios:
        scenario['replicates'] = (replicates if scenario['family'] == 'no_difference'
                                  else power_replicates)

    records = []
    started = time.time()
    for scenario in scenarios:
        for class_size in CLASS_SIZES:
            rng = np.random.default_rng(cell_seed(scenario['scenario'], class_size))
            for _ in range(scenario['replicates']):
                for row in run_one_position_replicate(rng, scenario, class_size):
                    records.append(dict(scenario=scenario['scenario'],
                                        family=scenario['family'],
                                        class_size=class_size, **row))
            print(f"  {scenario['scenario']} n={class_size}: "
                  f"{scenario['replicates']} replicates "
                  f"({time.time() - started:.0f}s)", file=sys.stderr, flush=True)

    frame = pd.DataFrame(records)
    frame['flagged'] = frame['flag'].isin(['Warning', 'Fail'])
    frame['unknown'] = frame['flag'] == 'Unknown'
    summary = (frame.groupby(['scenario', 'family', 'rule', 'class_size'], as_index=False)
               .agg(replicates=('flag', 'count'),
                    flag_rate=('flagged', 'mean'),
                    unknown_rate=('unknown', 'mean'),
                    median_window=('window', 'median'),
                    median_positions_scored=('positions_scored', 'median')))
    summary.to_csv(results / 'position_scoring.csv', index=False)
    return summary


def run_floor_sweep(results, null_rates, position_null, real_scale_csv):
    """Every candidate floor priced against what it prevents.

    Prevents: the worst false-alarm rate over all five checks at class size f
    (which check is worst is a result, not an input). Costs: the share of audited
    comparisons whose smaller class is below f.
    """
    scale = pd.read_csv(real_scale_csv)
    scored = scale[scale['n_smaller_class'].notna()]

    unguarded = position_null[(position_null['scenario'] == 'null_fixed_length')
                              & (position_null['rule'] == 'unguarded')]
    # reset_index: with duplicate row labels, .loc[idxmax()] would select every
    # row sharing the winner's label.
    rates = pd.concat([
        null_rates[['check', 'class_size', 'flag_rate']],
        unguarded[['class_size', 'flag_rate']].assign(check=POSITION_CHECK),
    ]).reset_index(drop=True)

    records = []
    for floor in sorted(set(CANDIDATE_FLOORS) | {SHIPPED_FLOOR}):
        at_floor = rates[rates['class_size'] == floor]
        if at_floor.empty:
            sys.exit(f'candidate floor {floor} is not a simulated class size; '
                     f'the sweep would have to interpolate a rate no replicate produced')
        worst = at_floor.loc[at_floor['flag_rate'].idxmax()]
        below = scored[scored['n_smaller_class'] < floor]
        records.append({
            'candidate_floor': floor,
            # So the figure reads the shipped floor rather than typing it.
            'is_shipped_floor': floor == SHIPPED_FLOOR,
            'worst_check': worst['check'],
            'worst_flag_rate': float(worst['flag_rate']),
            'meets_tolerance': bool(worst['flag_rate'] <= TOLERANCE),
            'comparisons': int(len(scored)),
            'suppressed': int(len(below)),
            'suppressed_fraction': len(below) / len(scored),
            # Keyed on (collection, name): two collections may share a dataset name.
            'datasets_affected': int(len(below[['collection', 'dataset_name']].drop_duplicates())),
        })

    frame = pd.DataFrame(records)
    frame.to_csv(results / 'floor_sweep.csv', index=False)
    return frame


def report(null_rates, detection, position_null, sweep):
    """The four criteria, read off the tables, whichever way they come out."""
    print(f'\n=== The floor under test: {SHIPPED_FLOOR} sequences per class ===',
          file=sys.stderr)
    print(f'    tolerance {TOLERANCE:.0%}, coverage floor {MIN_COVERAGE:.0%} of the class',
          file=sys.stderr)

    sweep_at_floor = sweep[sweep['is_shipped_floor']].iloc[0]
    below = sweep[sweep['candidate_floor'] < SHIPPED_FLOOR]

    print('\n--- N  necessary: what the floor prevents ---', file=sys.stderr)
    for _, row in below.iterrows():
        print(f"    a floor of {row['candidate_floor']:>4} would admit classes whose worst "
              f"check ({row['worst_check']}) flags {row['worst_flag_rate']:.1%} "
              f"of identical pairs", file=sys.stderr)

    # S is read over every admitted size, to catch a rate that rises again.
    print('\n--- S  sufficient: every check at and above the floor ---', file=sys.stderr)
    admitted = null_rates[null_rates['class_size'] >= SHIPPED_FLOOR]
    position_admitted = position_null[(position_null['scenario'] == 'null_fixed_length')
                                      & (position_null['rule'] == 'unguarded')
                                      & (position_null['class_size'] >= SHIPPED_FLOOR)]
    for name, rows in list(admitted.groupby('check')) + [(POSITION_CHECK, position_admitted)]:
        if rows.empty:
            continue
        worst_row = rows.loc[rows['flag_rate'].idxmax()]
        print(f"    {name:<35} worst {worst_row['flag_rate']:>6.1%} "
              f"at n={int(worst_row['class_size'])}", file=sys.stderr)
    print(f"    worst at the floor itself {sweep_at_floor['worst_flag_rate']:.1%} against a "
          f"{TOLERANCE:.0%} tolerance: "
          f"{'MET' if sweep_at_floor['meets_tolerance'] else 'NOT MET'}", file=sys.stderr)

    print('\n--- P  paid for: detection at the floor ---', file=sys.stderr)
    for _, row in detection[detection['class_size'] == SHIPPED_FLOOR].iterrows():
        # The difference is compositional, so Sequence lengths is a negative control.
        control = ' (negative control: the difference is compositional)' \
            if row['check'] == 'Sequence lengths' else ''
        print(f"    {row['check']:<35} {row['detection_rate']:>6.1%}{control}",
              file=sys.stderr)
    position_signal = position_null[(position_null['scenario'] == 'signal_one_position')
                                    & (position_null['rule'] == 'shipped')
                                    & (position_null['class_size'] == SHIPPED_FLOOR)]
    if not position_signal.empty:
        print(f"    {POSITION_CHECK:<35} "
              f"{position_signal.iloc[0]['flag_rate']:>6.1%}", file=sys.stderr)

    print('\n--- C  cheap: what it costs the audit ---', file=sys.stderr)
    print(f"    {sweep_at_floor['suppressed']} of {sweep_at_floor['comparisons']} comparisons "
          f"({sweep_at_floor['suppressed_fraction']:.1%}) across "
          f"{sweep_at_floor['datasets_affected']} datasets", file=sys.stderr)

    print('\n--- and why this floor rather than another ---', file=sys.stderr)
    print(sweep[['candidate_floor', 'worst_flag_rate', 'meets_tolerance',
                 'suppressed', 'suppressed_fraction']].to_string(index=False),
          file=sys.stderr)

    print('\n--- the alternative that is ruled out: zero-fill ---', file=sys.stderr)
    artefact = position_null[position_null['scenario'] == 'null_lengths_differ']
    for rule in ('legacy', 'shipped'):
        rows = artefact[artefact['rule'] == rule]
        if rows.empty:
            continue
        worst = rows['flag_rate'].max()
        print(f"    {rule:<10} flags identical classes in up to {worst:.1%} of replicates "
              f"when the two differ only in length", file=sys.stderr)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('real_scale_csv', type=Path,
                        help='real_dataset_scale.csv from extract_dataset_scale.py')
    parser.add_argument('output_dir', type=Path, help='directory to write the tables to')
    # Study-design quantities, not pipeline parameters: options for a smoke test,
    # defaults so a run cannot silently be under-powered.
    parser.add_argument('--null-replicates', type=int, default=NULL_REPLICATES,
                        help=f'replicates per null cell (default {NULL_REPLICATES})')
    parser.add_argument('--power-replicates', type=int, default=POWER_REPLICATES,
                        help=f'replicates per signal cell (default {POWER_REPLICATES})')
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if not args.real_scale_csv.exists():
        sys.exit(f'missing {args.real_scale_csv}; run extract_dataset_scale.py first')
    if SHIPPED_FLOOR != MIN_SEQUENCES_PER_CLASS:
        sys.exit(f'the installed package floors at {SHIPPED_FLOOR} and scoring_rules.py '
                 f'models {MIN_SEQUENCES_PER_CLASS}; the per-position arm would be '
                 f'measuring a rule the tool does not apply')
    results = args.output_dir
    results.mkdir(parents=True, exist_ok=True)

    print('=== Per-sequence AUROC checks, floor lifted ===', file=sys.stderr)
    null_rates, detection = run_per_sequence(results, args.null_replicates,
                                             args.power_replicates)

    print('=== Per-position nucleotide content, both scoring rules ===', file=sys.stderr)
    position_null = run_per_position(results, args.null_replicates, args.power_replicates)

    sweep = run_floor_sweep(results, null_rates, position_null, args.real_scale_csv)
    report(null_rates, detection, position_null, sweep)
    return 0


if __name__ == '__main__':
    sys.exit(main())
