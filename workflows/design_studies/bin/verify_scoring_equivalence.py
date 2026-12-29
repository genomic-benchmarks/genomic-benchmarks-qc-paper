#!/usr/bin/env python3
"""Check the fast scorer against the scorer genomic-benchmarks-qc actually ships.

The simulation computes per-position AUROC from the closed form for a binary
indicator over drawn base counts. This runs real sequences through
`genomic_benchmarks_qc.utils.testing` and checks that the closed form is exact at
every scored position, that the scored window and the worst-case aggregate match
the tool's, and that the floors scoring_rules.py copies are the package's.
Run before the simulation (the pipeline runs both in one process). Prints the
largest discrepancy; exits non-zero on any mismatch.

Usage:
    verify_scoring_equivalence.py
"""

import sys

import numpy as np

# GBQC_SRC may point at a checkout's src/ instead of the installed package;
# gbqc_compat absorbs API renames and prints the version imported.
from gbqc_compat import auroc, load_testing, report_version, score_position_features  # noqa: E402

_testing = load_testing()
report_version()

from genomic_benchmarks_qc.utils.seq_stats import SequenceStatistics  # noqa: E402

from scoring_rules import (  # noqa: E402
    MIN_COVERAGE, MIN_SEQUENCES_PER_CLASS,
    RULES_BY_NAME, coverage_counts, required_cohort, score_feature, window_end,
)

BASES = ['A', 'C', 'G', 'T']
TOLERANCE = 1e-9


def random_sequences(rng, count, lengths, probabilities):
    """Sequences of given lengths, each base drawn from `probabilities`."""
    return [''.join(rng.choice(BASES, size=length, p=probabilities))
            for length in np.broadcast_to(lengths, (count,))]


def counts_from_sequences(sequences, n_positions):
    """(positions, bases) counts among sequences reaching each position, and cohorts."""
    counts = np.zeros((n_positions, len(BASES)), dtype=int)
    cohort = np.zeros(n_positions, dtype=int)
    for sequence in sequences:
        for position in range(min(len(sequence), n_positions)):
            cohort[position] += 1
            base = sequence[position]
            if base in BASES:
                counts[position, BASES.index(base)] += 1
    return counts, cohort


def compare_case(rng, name, lengths_1, lengths_2, probabilities_1, probabilities_2, count=400):
    sequences_1 = random_sequences(rng, count, lengths_1, probabilities_1)
    sequences_2 = random_sequences(rng, count, lengths_2, probabilities_2)

    # The tool's own windows: reported (end_position) and scored
    # (scored_end_position, the positions allowed to set a flag).
    stats = []
    for index, sequences in enumerate([sequences_1, sequences_2]):
        statistics = SequenceStatistics(sequences=sequences, filename=f'{index}.fa',
                                        filepath=f'/{index}.fa', label=str(index))
        statistics.compute()
        stats.append(statistics)
    end_position = min(stats[0].end_position, stats[1].end_position)
    scored_end_position = min(
        getattr(statistics, 'scored_end_position', end_position) for statistics in stats
    )

    # Reference: the shipped scorer over its own window, so this tests the closed
    # form, not the window rule.
    reference = score_position_features(
        _testing, sequences_1, sequences_2, BASES,
        'Per position nucleotide content',
        end_position=end_position, scored_end_position=scored_end_position,
    )[0]

    # Fast path: closed form from per-position counts.
    counts_1, cohort_1 = counts_from_sequences(sequences_1, end_position)
    counts_2, cohort_2 = counts_from_sequences(sequences_2, end_position)
    rates_1 = counts_1 / np.maximum(cohort_1, 1)[:, None]
    rates_2 = counts_2 / np.maximum(cohort_2, 1)[:, None]
    fast = 0.5 + np.abs(rates_1 - rates_2) / 2

    worst = 0.0
    compared = 0
    for base_index, base in enumerate(BASES):
        for position in range(end_position):
            key = f'Per position nucleotide content - {base} position {position + 1}'
            expected = auroc(reference[key])
            if not np.isfinite(expected):
                # Unknown below the cohort floor: no AUROC to compare.
                continue
            worst = max(worst, abs(expected - fast[position, base_index]))
            compared += 1

    # Cohort counts must match the simulation's helper (arithmetic, so an assert).
    assert np.array_equal(cohort_1, coverage_counts(np.array([len(s) for s in sequences_1], dtype=int), end_position)), name

    # The modelled `shipped` window, where the cohort falls below
    # max(MIN_SEQUENCES_PER_CLASS, MIN_COVERAGE of the class), must be the tool's.
    rule_window = min(window_end(np.array([len(s) for s in sequences_1]), 'shipped'),
                      window_end(np.array([len(s) for s in sequences_2]), 'shipped'))
    windows_agree = scored_end_position == rule_window

    # The rule must also reproduce the shipped aggregate (worst case over the
    # scored positions), comparable only when the windows agree.
    aggregate_diff = None
    if windows_agree:
        rule = RULES_BY_NAME['shipped']
        # Truncated to the scored window, as the simulation calls it; over the
        # reported window the maximum would include positions the tool reports Unknown.
        aggregate = score_feature(counts_1[:rule_window], counts_2[:rule_window],
                                  cohort_1[:rule_window], cohort_2[:rule_window],
                                  len(sequences_1), len(sequences_2), rule)
        # Over the scored window, not end_position: the tool reports positions it
        # does not flag on. The two coincide only at fixed length.
        scores = [auroc(reference[f'Per position nucleotide content - {base} position {position + 1}'])
                  for base in BASES for position in range(scored_end_position)]
        reference_aggregate = max((score for score in scores if np.isfinite(score)),
                                  default=np.nan)
        if np.isfinite(reference_aggregate) and np.isfinite(aggregate['aggregate_auroc']):
            aggregate_diff = abs(reference_aggregate - aggregate['aggregate_auroc'])
            worst = max(worst, aggregate_diff)

    note = '' if windows_agree else '  (WINDOW MISMATCH)'
    print(f'  {name:<34} tool window {scored_end_position:>4}  rule window {rule_window:>4}  '
          f'tests {compared:>5}  max |diff| {worst:.2e}{note}')
    return worst, windows_agree


def check_constants():
    """Check that the two floors scoring_rules.py copies are the two the package applies."""
    from genomic_benchmarks_qc.utils.seq_stats import DEFAULT_MIN_COVERAGE
    from genomic_benchmarks_qc.utils.testing import MIN_SEQUENCES_PER_CLASS as shipped_floor

    problems = []
    if MIN_SEQUENCES_PER_CLASS != shipped_floor:
        problems.append(f'sequence floor: this module models {MIN_SEQUENCES_PER_CLASS}, '
                        f'the package applies {shipped_floor}')
    if MIN_COVERAGE != DEFAULT_MIN_COVERAGE:
        problems.append(f'coverage floor: this module models {MIN_COVERAGE}, '
                        f'the package applies {DEFAULT_MIN_COVERAGE}')
    if problems:
        print('FAILED: the rules modelled here are not the rules the package applies')
        for problem in problems:
            print(f'  {problem}')
        return False
    print(f'Floors match the installed package: {shipped_floor} sequences per class, '
          f'{DEFAULT_MIN_COVERAGE:.0%} coverage '
          f'(a class of 1,000 needs {required_cohort(1000)} behind a position).')
    return True


def main():
    if not check_constants():
        return 1
    rng = np.random.default_rng(20260818)
    uniform = [0.25, 0.25, 0.25, 0.25]
    skewed = [0.29, 0.21, 0.21, 0.29]

    print('Comparing the closed form against genomic_benchmarks_qc.utils.testing:')
    outcomes = [
        compare_case(rng, 'fixed length, uniform', 60, 60, uniform, uniform),
        compare_case(rng, 'fixed length, skewed composition', 60, 60, skewed, uniform),
        compare_case(rng, 'unequal fixed lengths', 60, 40, skewed, skewed),
        compare_case(rng, 'variable lengths, one class',
                     rng.integers(30, 61, 400), 60, skewed, skewed),
        compare_case(rng, 'variable lengths, both classes',
                     rng.integers(20, 61, 400), rng.integers(40, 81, 400), skewed, uniform),
    ]
    worst = max(discrepancy for discrepancy, _ in outcomes)
    windows_agree = all(agrees for _, agrees in outcomes)

    print(f'\nlargest discrepancy across all cases: {worst:.2e} (tolerance {TOLERANCE:.0e})')
    if worst > TOLERANCE:
        print('FAILED: the fast scorer does not reproduce the shipped scorer.')
        return 1
    print('PASSED: the closed form reproduces the shipped scorer exactly at every '
          'scored position.')

    if not windows_agree:
        print(
            "\nFAILED: the scored window this module computes is not the one the "
            "installed tool\n        computes, for the cases marked above. The "
            "per-position closed form is exact\n        either way - what is wrong is "
            "the rule it is being applied over, so every\n        per-position result "
            "would describe a window the tool does not score in.")
        return 1
    print('PASSED: the scored window matches the installed tool in every case, so the '
          'aggregate\n        is taken over the same positions the tool takes it over.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
