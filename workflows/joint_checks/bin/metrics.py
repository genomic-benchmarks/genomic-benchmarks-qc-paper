"""Held-out metrics, and the interval around the one that gets reported.

Each metric is one call to scikit-learn or SciPy; only the bootstrap is more.
"""

from __future__ import annotations

import numpy as np

# 2000 draws, not 10000: the interval is reported at two decimals and the
# smallest held-out split in the corpus is a few hundred sequences.
N_BOOTSTRAP = 2000


def auroc(labels, scores) -> float:
    """AUROC, or NaN when the split has only one class in it.

    Not an exception: a held-out split with one class is a fact about a dataset
    and belongs in the results table rather than stopping the run.
    """
    from sklearn.metrics import roc_auc_score

    labels = np.asarray(labels)
    if np.unique(labels).size < 2:
        return float("nan")
    return float(roc_auc_score(labels, np.asarray(scores, dtype=float)))


def aupr(labels, scores) -> float:
    """Average precision, the same choice the tool makes.

    Rather than the trapezoidal area, because trapezoidal interpolation fills the
    gap between two curve points with a line no classifier achieves.
    """
    from sklearn.metrics import average_precision_score

    labels = np.asarray(labels)
    if np.unique(labels).size < 2:
        return float("nan")
    return float(average_precision_score(labels, np.asarray(scores, dtype=float)))


def spearman(values, scores) -> float:
    """Rank correlation of the score against a continuous target.

    Only the regression datasets have one. It says whether a median-split AUROC is
    a monotone trend across the whole target or an artefact of where the cut fell.
    """
    from scipy.stats import spearmanr

    values = np.asarray(values, dtype=float)
    scores = np.asarray(scores, dtype=float)
    usable = np.isfinite(values) & np.isfinite(scores)
    if usable.sum() < 3:
        return float("nan")
    return float(spearmanr(values[usable], scores[usable]).statistic)


def pearson(values, scores) -> float:
    """Linear correlation of a prediction with the raw target."""
    values = np.asarray(values, dtype=float)
    scores = np.asarray(scores, dtype=float)
    usable = np.isfinite(values) & np.isfinite(scores)
    if usable.sum() < 3:
        return float("nan")
    values, scores = values[usable], scores[usable]
    if values.std() == 0 or scores.std() == 0:
        return float("nan")
    return float(np.corrcoef(values, scores)[0, 1])


def regression_errors(values, predictions) -> tuple[float, float]:
    """`(rmse, r2)` against the raw target.

    R^2 as the coefficient of determination, `1 - SS_res/SS_tot`, which is
    comparable across targets on wildly different scales and goes negative for a
    model worse than predicting the mean. That is a real outcome for an untuned
    baseline and is reported as it comes rather than clipped at zero.
    """
    values = np.asarray(values, dtype=float)
    predictions = np.asarray(predictions, dtype=float)
    usable = np.isfinite(values) & np.isfinite(predictions)
    if usable.sum() < 2:
        return float("nan"), float("nan")
    values, predictions = values[usable], predictions[usable]
    residual = float(np.sum((values - predictions) ** 2))
    total = float(np.sum((values - values.mean()) ** 2))
    rmse = float(np.sqrt(residual / len(values)))
    return rmse, (1.0 - residual / total if total > 0 else float("nan"))


def bootstrap_auroc(labels, scores, n_boot: int = N_BOOTSTRAP, seed: int = 0):
    """Percentile interval for AUROC, resampling held-out sequences.

    For a deterministic learner the uncertainty that matters is over which
    sequences ended up in the held-out split, not over training runs. The interval
    is a resample of the split, stratified within each class so that a draw cannot
    come back with a single class in it and no AUROC to report.

    Returns:
        `(low, high)` at the 2.5th and 97.5th percentiles, or `(nan, nan)`.
    """
    from sklearn.metrics import roc_auc_score

    labels = np.asarray(labels)
    scores = np.asarray(scores, dtype=float)
    if np.unique(labels).size < 2:
        return float("nan"), float("nan")

    rng = np.random.default_rng(seed)
    positives = np.flatnonzero(labels == 1)
    negatives = np.flatnonzero(labels != 1)
    draws = np.empty(n_boot)
    for i in range(n_boot):
        take = np.concatenate([
            rng.choice(positives, positives.size, replace=True),
            rng.choice(negatives, negatives.size, replace=True),
        ])
        draws[i] = roc_auc_score(labels[take], scores[take])
    return float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5))
