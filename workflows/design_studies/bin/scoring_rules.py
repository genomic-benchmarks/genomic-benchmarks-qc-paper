#!/usr/bin/env python3
"""The candidate per-position scoring rules, and a fast equivalent of the tool's scorer.

genomic-benchmarks-qc scores each position and base as a binary indicator, whose
AUROC has a closed form,

    AUROC = 0.5 + |p1 - p2| / 2,

with p1 and p2 the rates of the base at that position in the two classes. So the
simulation draws per-position base counts, not sequences, which keeps it
affordable. `verify_scoring_equivalence.py` checks this module against the
shipped scorer on real sequences.

The rules differ in scoring (a sequence too short to have the position counts as
"base absent" under `zero_fill`, and is left out under `conditional`), window
(how far along positions are scored) and acceptance (which scored positions may
set the feature's flag).
"""

from dataclasses import dataclass

import numpy as np

# The tool's flag boundaries on AUROC.
WARNING_THRESHOLD = 0.6
FAIL_THRESHOLD = 0.7

# The shipped rule's two floors: a position may set a flag only where its cohort
# clears both. Copied rather than imported, to keep this module free of the
# package; `verify_scoring_equivalence.py` asserts they match the installed one.
MIN_SEQUENCES_PER_CLASS = 250
MIN_COVERAGE = 0.25

# The percentile the earlier behaviour ended its window at.
LEGACY_PERCENTILE = 75


def flag_on_score(score: float) -> str:
    """The tool's flag from an AUROC, including its Unknown for a missing score."""
    if score is None or not np.isfinite(score):
        return 'Unknown'
    if score > FAIL_THRESHOLD:
        return 'Fail'
    if score > WARNING_THRESHOLD:
        return 'Warning'
    return 'Pass'


@dataclass(frozen=True)
class Rule:
    """One candidate way of turning per-position counts into a feature-level flag.

    `min_cohort`: positions with fewer sequences than this in either class are
    reported as Unknown rather than scored.
    """
    name: str
    label: str
    scoring: str
    window: str
    min_cohort: int


# `shipped` needs no `min_cohort`: its window already ends where the cohort falls
# below the floor, and cohorts only shrink with position (as in the package).
RULES = [
    Rule('shipped', 'Conditional, cohort floor', 'conditional', 'shipped', 0),
    # The same scoring with no floor: the only way to see what the floor prevents.
    Rule('unguarded', 'Conditional, no floor', 'conditional', 'full', 0),
    Rule('legacy', 'Zero-fill', 'zero_fill', 'legacy_p75', 0),
]

RULES_BY_NAME = {rule.name: rule for rule in RULES}


def required_cohort(count: int) -> int:
    """Sequences a position needs behind it to be flagged: both floors, rounded up."""
    return max(MIN_SEQUENCES_PER_CLASS, int(np.ceil(MIN_COVERAGE * count)))


def window_end(lengths: np.ndarray, window: str) -> int:
    """Last position a rule scores, 1-based and inclusive, for one class.

    As in the tool, the caller takes the smaller of the two classes' windows.
    """
    if len(lengths) == 0:
        return 0
    if window == 'full':
        # Every position any sequence reaches: the check with its guard removed.
        return int(max(lengths))
    if window == 'shipped':
        # The package's rule: a position is reached by at least k sequences exactly
        # when it is no further out than the kth longest. A class smaller than k
        # has no scorable position.
        required = required_cohort(len(lengths))
        if len(lengths) < required:
            return 0
        return int(np.sort(lengths)[-required])
    if window == 'legacy_p75':
        return int(np.round(np.percentile(lengths, LEGACY_PERCENTILE)))
    raise ValueError(f'unknown window rule: {window}')


def coverage_counts(lengths: np.ndarray, n_positions: int) -> np.ndarray:
    """Number of sequences reaching each 0-based position 0..n_positions-1."""
    return np.array([int(np.sum(lengths > position)) for position in range(n_positions)])


def score_feature(counts_1, counts_2, cohort_1, cohort_2, total_1, total_2, rule):
    """Score one per-position feature and reduce it to the tool's worst-case flag.

    Args:
        counts_1, counts_2: (positions, bases) base counts among the sequences
            that reach each position, per class.
        cohort_1, cohort_2: (positions,) number of sequences reaching each
            position, per class.
        total_1, total_2: class sizes, the denominators the zero-fill scoring uses.
        rule: The `Rule` to apply.

    Returns:
        Dict with the aggregate AUROC and flag, the positions scored (not
        Unknown), the positions flagged, and the position attaining the aggregate.
    """
    if rule.scoring == 'zero_fill':
        # A sequence that stops short adds 0 to every base: same counts, and the
        # full class size as denominator.
        rates_1 = counts_1 / total_1
        rates_2 = counts_2 / total_2
        effective_1 = np.full(counts_1.shape[0], total_1)
        effective_2 = np.full(counts_2.shape[0], total_2)
    elif rule.scoring == 'conditional':
        # Positions no sequence reaches have no rate; guard the division and let
        # the cohort test below mark them Unknown.
        effective_1, effective_2 = cohort_1, cohort_2
        rates_1 = np.divide(counts_1, np.maximum(cohort_1, 1)[:, None])
        rates_2 = np.divide(counts_2, np.maximum(cohort_2, 1)[:, None])
    else:
        raise ValueError(f'unknown scoring: {rule.scoring}')

    auroc = 0.5 + np.abs(rates_1 - rates_2) / 2

    # A position is scorable only when both classes have enough sequences at it.
    scorable = (np.minimum(effective_1, effective_2) >= max(rule.min_cohort, 1))
    usable = np.where(scorable[:, None], auroc, np.nan)


    if np.all(np.isnan(usable)):
        return {
            'aggregate_auroc': np.nan,
            'flag': 'Unknown',
            'positions_scored': 0,
            'positions_flagged': 0,
            'argmax_position': -1,
        }

    aggregate = float(np.nanmax(usable))
    flat_index = int(np.nanargmax(usable))
    return {
        'aggregate_auroc': aggregate,
        'flag': flag_on_score(aggregate),
        'positions_scored': int(scorable.sum()),
        'positions_flagged': int(np.nansum(usable > WARNING_THRESHOLD)),
        # 1-based, to match how the tool names positions in its reports.
        'argmax_position': flat_index // counts_1.shape[1] + 1,
    }
