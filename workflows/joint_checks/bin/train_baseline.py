#!/usr/bin/env python
"""One dataset: fit the QC-feature baseline and score every held-out split.

The learner is XGBoost on `hist`, with the fixed settings of SHARED_PARAMS and no
hyperparameter search of any kind. The claim this run supports is *the tool's own
features already get this far*, and an untuned model makes it strictly stronger:
whatever a search would have found sits on top of what is reported here. A
per-dataset search would also make 92 numbers that are each the maximum of a
search, a different and much less readable quantity.

## Two arms on a regression dataset

A binary dataset gets one model. A regression dataset gets **two**, both reported:

  - **`classifier`** - the target cut at the median, fitted as a binary model.
    Cutting at the median is what the tool itself does to a regression target
    (`_regression_labels`), so this is the only arm whose AUROC and the audit's
    `max_probe_auroc` are the same kind of number, and the only one that can share
    an axis with the 74 classification datasets.
  - **`regressor`** - squared error on the raw continuous target. The model of the
    actual task, keeping what the median cut throws away.

Both get an AUROC against the *same* median-split labels - a regressor's output
ranks, so its AUROC is defined and directly comparable - and the regressor also
gets Spearman, Pearson, RMSE and R^2 against the raw target, so "which arm ranks
held-out sequences better" is answerable from the results table. Table 2 scores
the regressor on the Core Set's regression datasets; every other result reports
the classifier.

## The decisions in the rest of it

1. **The training pool is `train` + `val`**, where the collection ships a
   validation split: a baseline should have every sequence a benchmark user
   would hand it.
2. **The median threshold comes from the training pool** and is applied to test
   unchanged. The tool takes each split's own median because it never has to
   predict; a model does, so the test class balance is recorded rather than
   assumed to be 0.5.
3. **The pool is subsampled to a cell budget**, not a row cap: what costs memory
   is rows x columns, and a row cap tight enough for a 1000-position dataset
   throws away most of a 50-position one for nothing.
4. **The feature spec is resolved on the training pool and applied unchanged** to
   every held-out split, so an unseen base or an over-long sequence is handled by
   the training-time rule rather than by widening the matrix.
5. **10% of the pool is carved off for early stopping**, seeded on the dataset's
   name. Both arms share that one carve, so a difference between them is not a
   difference in what they were allowed to see. The test split is not read until
   the final prediction pass.
6. **Each arm is refitted on the whole pool** at the round early stopping chose:
   the carve is for choosing, not for spending data on.

## Without the per-position blocks

The model is fitted on length, GC and the mono- and dinucleotide frequencies
alone. The matrix is still built with all six blocks, so that the validation
checks every column against the tool, and the two per-position blocks are cut
before anything is fitted. What is left holds no position: a mono- or
dinucleotide frequency is an average over positions, as a mean-pooled embedding
is.

`--validate` is the check that the features really are the tool's, and it fails
the run rather than warning. `_validate` says which two conventions it holds
fixed for that to be a check on the features rather than on everything else.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

LEARNER = "qc_xgb"

# Untuned, and written here rather than inline so the manifest can record exactly
# what was fitted. `hist` is what makes a 5000-column matrix tractable and what
# QuantileDMatrix needs. The two arms differ *only* in objective and eval metric,
# so a difference between them is a difference between the two tasks, not between
# two sets of hyperparameters.
SHARED_PARAMS = {
    "tree_method": "hist",
    "learning_rate": 0.05,
    "max_depth": 6,
    "min_child_weight": 1,
    "subsample": 0.8,
    "colsample_bytree": 0.8,
    "reg_lambda": 1.0,
}
ARM_PARAMS = {
    "classifier": {"objective": "binary:logistic", "eval_metric": "auc"},
    "regressor": {"objective": "reg:squarederror", "eval_metric": "rmse"},
}
N_ROUNDS = 10000
EARLY_STOPPING = 50
FALLBACK_ROUNDS = 200

AUROC_TOLERANCE = 0.001


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collection", required=True)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--dataset-dir", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--qc-full-table", type=Path,
                        help="combined_classes_results_full.csv, for --validate")
    parser.add_argument("--reference-split", default="train",
                        help="the split the QC table's AUROCs are validated against")
    parser.add_argument("--max-positions", type=int, default=1000)
    parser.add_argument("--max-cells", type=float, default=4e8)
    parser.add_argument("--use-val-in-train", type=int, default=1)
    parser.add_argument("--validate", type=int, default=1)
    parser.add_argument("--refit", type=int, default=1)
    parser.add_argument("--regression-arm", type=int, default=1,
                        help="also fit a regressor on the raw target, where there is one")
    parser.add_argument("--n-bootstrap", type=int, default=2000)
    parser.add_argument("--nthread", type=int, default=4)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import gb_data  # noqa: E402
    import metrics as M  # noqa: E402
    import qc_features as QF  # noqa: E402
    import xgboost as xgb  # noqa: E402

    args.out_dir.mkdir(parents=True, exist_ok=True)
    stem = f"{args.collection}__{args.dataset}"
    spec = gb_data.load_specs(args.dataset_dir)[(args.collection, args.dataset)]
    task = "regression" if "regression" in spec.task_type.lower() else "binary"
    rng = np.random.default_rng(gb_data.dataset_seed(spec))

    manifest: dict = {
        "collection": args.collection,
        "dataset_name": args.dataset,
        "learner": LEARNER,
        "task": task,
        "task_type": spec.task_type,
        "seed": args.seed,
        "shared_params": SHARED_PARAMS,
        "n_rounds_cap": N_ROUNDS,
        "early_stopping_rounds": EARLY_STOPPING,
    }

    # ---- the training pool ------------------------------------------------

    pool_splits = ["train"]
    if args.use_val_in_train and "val" in spec.paths:
        pool_splits.append("val")
    held_out = [s for s in spec.paths if s not in pool_splits and s != "train"]
    if not held_out:
        raise SystemExit(f"{spec.name}: nothing held out once {'+'.join(pool_splits)} is taken")

    started = time.time()
    pool = pd.concat(
        [gb_data.read_split(spec, split, args.dataset_dir).assign(split=split)
         for split in pool_splits],
        ignore_index=True,
    )
    manifest["train_pool_splits"] = pool_splits
    manifest["held_out_splits"] = held_out
    manifest["n_train_pool_full"] = int(len(pool))

    pool["target"] = pd.to_numeric(pool["label"], errors="coerce")
    pool = pool.dropna(subset=["target"]).reset_index(drop=True)

    threshold = None
    if task == "regression":
        # `>= median` is 'high', which is the tool's own comparison, not `>`.
        threshold = float(pool["target"].median())
        manifest["regression_threshold"] = threshold
    pool["y"] = _binarise(pool["target"], threshold)
    if pool["y"].nunique() < 2:
        raise SystemExit(f"{spec.name}: training pool has a single class")

    arms = ["classifier"]
    if task == "regression" and args.regression_arm:
        arms.append("regressor")
    manifest["arms"] = arms

    # ---- the cell budget --------------------------------------------------
    #
    # Estimated from the pool's own lengths before any features are built, so a
    # matrix that would not fit is never allocated.
    lengths = pool["sequence"].str.len().to_numpy()
    alphabet = len(QF.alphabet_of(pool["sequence"]))
    directions = 1 if lengths.min() == lengths.max() else 2
    est_features = (2 + alphabet + alphabet ** 2
                    + min(int(lengths.max()), args.max_positions) * alphabet * directions)
    max_rows = max(1, int(args.max_cells // max(est_features, 1)))

    subsampled = len(pool) > max_rows
    if subsampled:
        pool = _stratified_sample(pool, max_rows, rng)
    manifest["n_train_pool"] = int(len(pool))
    manifest["subsampled"] = bool(subsampled)
    manifest["subsample_fraction"] = round(len(pool) / manifest["n_train_pool_full"], 6)
    manifest["max_cells"] = args.max_cells

    # ---- features ---------------------------------------------------------

    feature_started = time.time()
    features = QF.resolve_spec(pool["sequence"], pool["y"].to_numpy(), args.max_positions)
    blocks = features.blocks
    X = QF.build(features, pool["sequence"])
    manifest["features"] = features.summary()
    manifest["seconds_features"] = round(time.time() - feature_started, 2)

    manifest["validation"] = (
        _validate(QF, features, X, pool, args, subsampled, task)
        if args.validate and args.qc_full_table is not None
        else {"status": "not requested"}
    )
    if (manifest["validation"].get("worst_delta") or 0.0) > AUROC_TOLERANCE:
        raise SystemExit(
            f"{spec.name}: recomputed check {manifest['validation']['worst_check']!r} is "
            f"{manifest['validation']['worst_delta']:.5f} away from the AUROC the QC run "
            f"published. The feature definitions here no longer match the tool's; fix them "
            f"rather than reporting a baseline over a different feature set."
        )

    # ---- the columns the model is fitted on -------------------------------
    #
    # The two per-position blocks are the last columns of the matrix, so the fit
    # keeps the leading ones. They are cut after the validation, which checks every
    # column against the tool, and before anything is fitted.
    n_fitted = sum(block not in ("position", "position_reversed") for block in blocks)
    if n_fitted < len(blocks):
        X = np.ascontiguousarray(X[:, :n_fitted])
        blocks = blocks[:n_fitted]
    manifest["n_features_fitted"] = n_fitted

    # ---- one carve, shared by both arms -----------------------------------

    carve = np.zeros(len(pool), dtype=bool)
    carve[gb_data.internal_val_indices(spec, len(pool))] = True
    if carve.all() or not carve.any() or len(np.unique(pool["y"].to_numpy()[carve])) < 2:
        # Too small a pool for a carve to hold both classes: fit at a fixed round
        # count instead of early stopping on a set that cannot score.
        carve = np.zeros(len(pool), dtype=bool)
    manifest["n_carve"] = int(carve.sum())

    # ---- fit and score each arm -------------------------------------------

    held_out_frames = {split: _read_held_out(gb_data, spec, split, args.dataset_dir, threshold)
                       for split in held_out}

    rows, prediction_frames = [], []
    manifest["models"] = {}
    for arm in arms:
        target = (pool["target"] if arm == "regressor" else pool["y"]).to_numpy(dtype=float)
        booster, record = _fit(xgb, X, target, carve, arm, args)
        manifest["models"][arm] = record

        for split, frame in held_out_frames.items():
            scores = booster.predict(
                xgb.DMatrix(QF.build(features, frame["sequence"])[:, :n_fitted]),
                iteration_range=(0, record["best_rounds"]),
            )
            rows.append(_score(M, args, task, arm, split, frame, scores))
            prediction_frames.append(pd.DataFrame({
                "collection": args.collection,
                "dataset_name": args.dataset,
                "model": arm,
                "split": split,
                "seq_index": frame["seq_index"].to_numpy(),
                "label": frame["y"].to_numpy(),
                "target": frame["target"].to_numpy(),
                "score": scores,
            }))

    del X

    pd.concat(prediction_frames, ignore_index=True).to_csv(
        args.out_dir / f"{stem}__predictions.csv", index=False)
    pd.DataFrame(rows).to_csv(args.out_dir / f"{stem}__metrics.csv", index=False)

    manifest["seconds_total"] = round(time.time() - started, 2)
    manifest["metrics"] = rows
    # A metric that could not be computed comes back as NaN, and `json.dumps`
    # writes it as a bare `NaN` token: Python reads that back, but it is not JSON
    # and any other reader of these manifests chokes on it.
    (args.out_dir / f"{stem}__manifest.json").write_text(
        json.dumps(_jsonable(manifest), indent=2))

    for arm in arms:
        shown = ([r for r in rows if r["split"] == "test" and r["model"] == arm]
                 or [r for r in rows if r["model"] == arm])[0]
        extra = (f", Spearman {shown['spearman']:.3f}"
                 if np.isfinite(shown["spearman"]) else "")
        print(f"{spec.name} [{arm}]: {n_fitted} features, {len(pool):,} rows, "
              f"{manifest['models'][arm]['best_rounds']} rounds -> "
              f"{shown['split']} AUROC {shown['auroc']:.4f}{extra}")


def _read_held_out(gb_data, spec, split, dataset_dir, threshold) -> pd.DataFrame:
    """One held-out split with both labellings attached, read once for both arms."""
    frame = gb_data.read_split(spec, split, dataset_dir)
    frame["target"] = pd.to_numeric(frame["label"], errors="coerce")
    frame = frame.dropna(subset=["target"]).reset_index(drop=True)
    frame["y"] = _binarise(frame["target"], threshold)
    return frame


def _fit(xgb, X, target, carve, arm, args):
    """Fit one arm: early stopping on the shared carve, then a refit on the pool."""
    params = {**SHARED_PARAMS, **ARM_PARAMS[arm], "nthread": args.nthread, "seed": args.seed}
    started = time.time()
    record: dict = {"params": ARM_PARAMS[arm]}

    if carve.any():
        dtrain = xgb.QuantileDMatrix(X[~carve], label=target[~carve])
        dcarve = xgb.QuantileDMatrix(X[carve], label=target[carve], ref=dtrain)
        booster = xgb.train(params, dtrain, num_boost_round=N_ROUNDS,
                            evals=[(dcarve, "carve")],
                            early_stopping_rounds=EARLY_STOPPING, verbose_eval=False)
        best_rounds = int(booster.best_iteration) + 1
        record["carve_score"] = float(booster.best_score)
        # The cap, not early stopping, ended the fit when it used every round
        # allowed. Its best round can then be up to EARLY_STOPPING rounds short
        # of the cap, so the best round alone does not show it.
        at_cap = booster.num_boosted_rounds() >= N_ROUNDS
        del dtrain, dcarve
    else:
        best_rounds = FALLBACK_ROUNDS
        booster = None
        record["carve_score"] = None
        at_cap = False

    record["best_rounds"] = best_rounds
    record["rounds_at_cap"] = bool(at_cap)

    if args.refit or booster is None:
        dfull = xgb.QuantileDMatrix(X, label=target)
        booster = xgb.train(params, dfull, num_boost_round=best_rounds, verbose_eval=False)
        record["refit_on_full_pool"] = True
        del dfull
    else:
        record["refit_on_full_pool"] = False

    record["seconds_fit"] = round(time.time() - started, 2)
    return booster, record


def _score(M, args, task, arm, split, frame, scores) -> dict:
    """One row of the metrics table.

    Every arm gets an AUROC against the *same* median-split labels, the regressor
    included: its output ranks, so the AUROC is defined, and having it on both arms
    makes "which of the two ranks held-out sequences better" a like-for-like
    question.

    Spearman is a rank statistic, so it is meaningful for both arms. RMSE and R^2
    are not: they compare a prediction to the target on its own scale, and only the
    regressor produces one - the classifier's output is a probability, so its RMSE
    against a target in log-space would be a number about nothing.
    """
    labels = frame["y"].to_numpy()
    target = frame["target"].to_numpy()
    low, high = M.bootstrap_auroc(labels, scores, n_boot=args.n_bootstrap, seed=args.seed)
    row = {
        "collection": args.collection,
        "dataset_name": args.dataset,
        "task": task,
        "model": arm,
        "split": split,
        "n": int(len(frame)),
        "positive_rate": float(labels.mean()),
        "auroc": M.auroc(labels, scores),
        "auroc_lo": low,
        "auroc_hi": high,
        "aupr": M.aupr(labels, scores),
        "spearman": np.nan,
        "pearson": np.nan,
        "rmse": np.nan,
        "r2": np.nan,
    }
    if task == "regression":
        row["spearman"] = M.spearman(target, scores)
        if arm == "regressor":
            row["pearson"] = M.pearson(target, scores)
            row["rmse"], row["r2"] = M.regression_errors(target, scores)
    return row


def _jsonable(value):
    """Recursively replace non-finite floats with null, so the manifest is JSON."""
    if isinstance(value, dict):
        return {k: _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def _binarise(target, threshold):
    """0/1 per row: the label itself, or which side of the median it falls on.

    `>=` rather than `>`, because that is the side the tool puts the median on.
    """
    if threshold is None:
        return target.astype(np.int8)
    return (target >= threshold).astype(np.int8)


def _stratified_sample(pool: pd.DataFrame, max_rows: int, rng) -> pd.DataFrame:
    """Cut the pool to `max_rows`, keeping each class's share of it.

    Stratified because the alternative shifts the class balance on a skewed
    dataset, and a baseline whose prevalence differs from the benchmark's is not a
    baseline for that benchmark. Row order is restored afterwards so the internal
    carve, which indexes into the pool, does not depend on how the sample was
    concatenated.
    """
    keep = []
    for _, group in pool.groupby("y", sort=True):
        share = max(1, int(round(max_rows * len(group) / len(pool))))
        keep.append(group.index.to_numpy()[rng.permutation(len(group))[:min(share, len(group))]])
    return pool.loc[np.sort(np.concatenate(keep))].reset_index(drop=True)


def _validate(QF, features, X, pool, args, subsampled, task) -> dict:
    """Check the built matrix against the AUROCs the QC run published.

    This is a check on the *features*, so everything else has to be held at the
    tool's own convention, or a deliberate difference elsewhere shows up here as a
    feature mismatch and stops a run that is working correctly.

    Two things are held that way. Only the rows from the reference split are
    compared, because that is the split the tool scored. And on a regression
    dataset the labels are cut at **that split's own median**, which is what
    `_regression_labels` does, not at the training pool's: the pool median is the
    right threshold for a model that has to predict, and the wrong one for
    reproducing a number the tool computed inside a single split. On
    CRISPROnTarget the two differ by enough to move a dinucleotide AUROC by 0.0013,
    past the tolerance.

    The comparison is exact only if every row of the split is present - the AUROC
    of a subsample of a split is not the AUROC of the split - so a subsampled pool
    is not compared at all.
    """
    record: dict = {"reference_split": args.reference_split}
    if subsampled:
        record["status"] = "skipped: the training pool was subsampled to the cell budget"
        return record
    if args.reference_split not in set(pool["split"]):
        record["status"] = f"reference split {args.reference_split!r} not in the training pool"
        return record
    reference = (pool["split"] == args.reference_split).to_numpy()

    table = pd.read_csv(args.qc_full_table,
                        usecols=["collection", "dataset_name", "split", "check", "au_roc"])
    rows = table[(table["collection"] == args.collection)
                 & (table["dataset_name"] == args.dataset)
                 & (table["split"] == args.reference_split)].dropna(subset=["au_roc"])
    if rows.empty:
        record["status"] = "no scored rows in the QC table for this dataset and split"
        return record

    labels = pool["y"].to_numpy()[reference]
    if task == "regression":
        raw = pool.loc[reference, "target"]
        labels = (raw >= raw.median()).astype(np.int8).to_numpy()
        record["split_median"] = float(raw.median())

    compared, worst, which = QF.validate_against_tool(features, X[reference], labels, rows)
    record.update({"status": "compared", "n_checks": compared,
                   "worst_delta": worst, "worst_check": which})
    return record


if __name__ == "__main__":
    main()
