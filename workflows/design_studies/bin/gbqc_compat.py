#!/usr/bin/env python3
"""Importing genomic-benchmarks-qc across its versions.

The size-floor scripts call the shipped scorers, so they depend on an internal
API that changed between earlier states and 1.0.0, the release the audit used:

  metric key      `AUROC` became `AU-ROC`; `auroc()` reads either.
  scored window   `_score_position_features` gained a required
                  `scored_end_position`: the positions allowed to set a flag,
                  as distinct from the positions reported.
                  `score_position_features()` passes it when the signature asks.
                  A change of behaviour, not a rename: 1.0.0 ends the scored
                  window where the cohort falls below max(250, 25% of the class).

Renames are absorbed here. A change of behaviour is left for the caller to
report, since that is what these analyses measure.
"""

import inspect
import os
import sys

AUROC_KEYS = ('AU-ROC', 'AUROC')


def load_testing():
    """Import `genomic_benchmarks_qc.utils.testing`, or exit with a usable message.

    GBQC_SRC, if set, points at a checkout's `src/` to use instead of the
    installed release.
    """
    if os.environ.get('GBQC_SRC'):
        sys.path.insert(0, os.environ['GBQC_SRC'])
    try:
        from genomic_benchmarks_qc.utils import testing
    except ImportError as exc:  # pragma: no cover - environment problem, not logic
        sys.exit(
            f'cannot import genomic-benchmarks-qc ({exc}). Install it into this '
            'environment (it is pinned in ../envs/design-studies-env.yml), or point '
            'GBQC_SRC at the src/ directory of a checkout.'
        )
    return testing


def report_version(stream=sys.stderr):
    """Print the version actually imported, and return it."""
    import genomic_benchmarks_qc as gbqc
    version = getattr(gbqc, '__version__', 'unknown')
    print(f'genomic-benchmarks-qc {version}', file=stream)
    return version


def auroc(metrics):
    """The AUROC out of one scorer result, under either spelling of the key."""
    for key in AUROC_KEYS:
        if key in metrics:
            return metrics[key]
    raise KeyError(
        f'no AUROC in scorer result; got {sorted(metrics)}. Expected one of '
        f'{AUROC_KEYS} - genomic-benchmarks-qc has renamed it again.'
    )


def score_position_features(testing, sequences_1, sequences_2, bases, prefix,
                            end_position, scored_end_position=None):
    """Call `_score_position_features` with or without its 1.0.0 `scored_end_position`.

    Without a separate scored window, `end_position` is passed for both, as the
    older signature meant.
    """
    parameters = inspect.signature(testing._score_position_features).parameters
    if 'scored_end_position' in parameters:
        return testing._score_position_features(
            sequences_1, sequences_2, bases, prefix,
            end_position=end_position,
            scored_end_position=(end_position if scored_end_position is None
                                 else scored_end_position),
        )
    return testing._score_position_features(
        sequences_1, sequences_2, bases, prefix, end_position=end_position,
    )
