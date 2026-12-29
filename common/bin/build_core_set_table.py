#!/usr/bin/env python3
"""Build Table 2: the Core Set and the launch leaderboard.

    build_core_set_table.py              # check: score and reconcile, write nothing
    build_core_set_table.py --out DIR    # also write table_2_core_set.csv

One row per scoring split of the Core Set datasets: `test`, and `test_leftout`
where the dataset has one. The left half is the selection, from `core_set.csv` of
the published `core_set` run. The right half is the three launch baselines on the
leaderboard's public metric for the dataset (average precision on a binary task,
Spearman rho on a regression task), with its interval:

- **Random**, the leaderboard's random baseline, drawn as the leaderboard draws it
  (`scripts/make_random_baseline.py` in genomic-benchmarks-leaderboard): for seeds
  0, 1 and 2, `numpy.random.default_rng(seed).random(n)` in the split's row order,
  written to six places; its value is the mean of the three runs' metric.
- **QC-feature**, the QC-feature baseline, which reads no per-position feature (the
  regressor on a regression task), from the predictions of the published
  `joint_checks` run.
- **Agentic**, from the agentomics predictions in
  `runs/agentomics/published/inference/<collection>__<dataset>/<split>/`. A split
  with no predictions there gets empty agentic cells.

All three are scored here against the labels of the split files in `datasets/`,
with a copy of the leaderboard's metric and bootstrap (`gb_leaderboard.metrics` in
genomic-benchmarks-leaderboard): the sklearn or scipy call, 2,000 draws from seed
0, within each class on a binary task, in the split's row order; with several runs,
every run is scored on the same draw and the mean is resampled.

A prediction joined to the wrong row gives a plausible number and no error, so five
reconciliations must hold before anything is written:

1. every prediction file holds exactly the IDs of its split;
2. the agentic `prediction` column is the argmax of its two probabilities, so
   `probability_1` is the score of class 1;
3. the agentic AUROC or Spearman computed here equals the one in the run's own
   `predictions.metrics.json`;
4. the labels in the QC-feature prediction file equal the split file's, and its
   value computed here equals the one in `baseline_results.csv`;
5. where the leaderboard's `results/results.json` has a random-baseline row for
   the split, its metric, row count, draws, seed, value and interval equal the
   ones computed here. The file is read from a checkout of
   genomic-benchmarks-leaderboard beside this repository. A split the
   leaderboard's pin does not hold has no row and is drawn here only; without a
   checkout, every split is drawn here only, and the table is the same.

Runs in the `joint_checks` environment (`envs/corpus-arm-env.yml`), which pins
numpy, pandas, scipy and scikit-learn. It takes about twenty minutes on one CPU,
most of them reading and resampling the 324,171 `test` sequences of
`AGO2_eCLIP_Manakov2022`.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gb_data  # noqa: E402
import manuscript_items as M  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
CORE_SET = REPO / "runs/core_set/published/core_set/core_set.csv"
QC_FEATURE = REPO / "runs/joint_checks/published/corpus_arm"
AGENTIC = REPO / "runs/agentomics/published/inference"
LEADERBOARD = REPO.parent / "genomic-benchmarks-leaderboard/results/results.json"

KEY = "core_set_table"

SCORING_SPLITS = ("test", "test_leftout")
RANDOM_METHOD = "Random baseline"
# `SEEDS` and `PLACES` of the leaderboard's `scripts/make_random_baseline.py`.
RANDOM_SEEDS = (0, 1, 2)
RANDOM_PLACES = 6

# The leaderboard's task names and the public metric of each. The leaderboard
# reads the metric from the data package; reconciliation 5 checks they agree.
TASK = {"Binary classification": "binary_classification", "Regression": "regression"}
METRIC = {"binary_classification": "auprc", "regression": "spearman"}
QC_FEATURE_MODEL = {"binary_classification": "classifier", "regression": "regressor"}
QC_FEATURE_VALUE = {"auprc": "aupr", "spearman": "spearman"}

# `gb_leaderboard.metrics.N_BOOTSTRAP` and `BOOTSTRAP_SEED`.
N_BOOTSTRAP = 2000
BOOTSTRAP_SEED = 0

# Agreement for a value recomputed from the same predictions by the same call.
TOLERANCE = 1e-9


# ---------------------------------------------------------------------------
# The leaderboard's metrics and interval, copied from `gb_leaderboard.metrics`.
# ---------------------------------------------------------------------------

def auroc(labels, scores) -> float:
    from sklearn.metrics import roc_auc_score
    if np.unique(labels).size < 2:
        return math.nan
    return float(roc_auc_score(labels, scores))


def auprc(labels, scores) -> float:
    """Average precision, not the trapezoidal area under the PR curve."""
    from sklearn.metrics import average_precision_score
    if np.unique(labels).size < 2:
        return math.nan
    return float(average_precision_score(labels, scores))


def spearman(targets, predictions) -> float:
    from scipy.stats import spearmanr
    keep = np.isfinite(targets) & np.isfinite(predictions)
    if keep.sum() < 3:
        return math.nan
    return float(spearmanr(targets[keep], predictions[keep]).statistic)


FUNCTIONS = {"auroc": auroc, "auprc": auprc, "spearman": spearman}


def draw_indices(task: str, truth: np.ndarray):
    """One bootstrap draw at a time, positives then negatives, as the leaderboard draws.

    The order is part of the leaderboard's published record: a vectorised draw is
    statistically the same and numerically different.
    """
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    if task == "binary_classification":
        positives = np.flatnonzero(truth == 1)
        negatives = np.flatnonzero(truth != 1)
        if positives.size == 0 or negatives.size == 0:
            return
        for _ in range(N_BOOTSTRAP):
            yield np.concatenate([rng.choice(positives, positives.size, replace=True),
                                  rng.choice(negatives, negatives.size, replace=True)])
        return
    for _ in range(N_BOOTSTRAP):
        yield rng.choice(truth.size, truth.size, replace=True)


def bootstrap(task: str, truth: np.ndarray, runs: list[np.ndarray], metric: str):
    """The 2.5 and 97.5 percentiles over the draws of the mean of `metric` over `runs`.

    Every run is scored on the same resampled rows in a draw, as the leaderboard does.
    """
    function = FUNCTIONS[metric]
    values = np.asarray([np.mean([function(truth[take], run[take]) for run in runs])
                         for take in draw_indices(task, truth)], dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return math.nan, math.nan
    return float(np.percentile(values, 2.5)), float(np.percentile(values, 97.5))


# ---------------------------------------------------------------------------
# The three sources
# ---------------------------------------------------------------------------

def aligned(ids: pd.Series, scores: pd.Series, order: np.ndarray, what: str,
            problems: list[str]) -> np.ndarray | None:
    """`scores` in the split's row order, joined on the ID (reconciliation 1)."""
    if ids.duplicated().any():
        problems.append(f"{what}: {int(ids.duplicated().sum())} duplicated IDs")
        return None
    theirs, ours = set(ids), set(order)
    if theirs != ours:
        problems.append(f"{what}: {len(ours - theirs)} IDs of the split have no "
                        f"prediction, {len(theirs - ours)} predictions name no ID of it")
        return None
    return pd.Series(scores.to_numpy(dtype=float), index=ids.to_numpy()).loc[order].to_numpy()


def agentic(collection, dataset, split, task, order, truth, problems):
    """The agentomics run's score for every row, in row order."""
    where = AGENTIC / f"{collection}__{dataset}" / split
    what = f"agentic {collection}/{dataset} {split}"
    frame = pd.read_csv(where / "predictions.csv")
    if task == "binary_classification":
        # Reconciliation 2.
        argmax = (frame["probability_1"] > frame["probability_0"]).astype(int)
        if not (frame["prediction"].astype(int) == argmax).all():
            problems.append(f"{what}: `prediction` is not the argmax of the two "
                            f"probabilities, so `probability_1` may not be class 1")
        column = "probability_1"
    else:
        column = "prediction"
    scores = aligned(frame["id"], frame[column], order, what, problems)
    if scores is None:
        return None
    # Reconciliation 3, on AUROC for a binary task: the run's own AUPRC may be a
    # trapezoidal area, and AUROC has one definition.
    own = json.loads((where / "predictions.metrics.json").read_text())
    name = "auroc" if task == "binary_classification" else "spearman"
    ours = FUNCTIONS[name](truth, scores)
    if abs(ours - own[name.upper()]) > 1e-6:
        problems.append(f"{what}: {name} {ours:.6f} here, {own[name.upper()]:.6f} in "
                        f"predictions.metrics.json - the labels do not align")
    return scores


def qc_feature(collection, dataset, split, task, metric, truth, results, problems):
    """The baseline's score for every row in row order, and whether it is a lower bound."""
    model = QC_FEATURE_MODEL[task]
    what = f"QC-feature {collection}/{dataset} {split} ({model})"
    frame = pd.read_csv(QC_FEATURE / "predictions" / f"{collection}__{dataset}__predictions.csv")
    frame = frame[(frame["model"] == model) & (frame["split"] == split)]
    order = np.arange(truth.size)
    scores = aligned(frame["seq_index"], frame["score"], order, what, problems)
    if scores is None:
        return None, False
    # Reconciliation 4: the labels the fit was scored against, then its value.
    column = "label" if task == "binary_classification" else "target"
    theirs = pd.Series(frame[column].to_numpy(dtype=float),
                       index=frame["seq_index"].to_numpy()).loc[order].to_numpy()
    if not np.allclose(theirs, truth.astype(float), rtol=0, atol=1e-12):
        problems.append(f"{what}: its `{column}` column is not the split file's label")
    row = results[(collection, dataset, model, split)]
    published = float(row[QC_FEATURE_VALUE[metric]])
    ours = FUNCTIONS[metric](truth, scores)
    if abs(ours - published) > TOLERANCE:
        problems.append(f"{what}: {metric} {ours:.6f} here, {published:.6f} in "
                        f"baseline_results.csv")
    # A subsampled training pool makes the score a floor. The position window cap
    # does not: the baseline reads no per-position feature.
    return scores, row["subsampled"] == "True"


def random_runs(n: int) -> list[np.ndarray]:
    """The leaderboard's random baseline on a split of `n` rows, one array per seed.

    Each value as the submission file holds it, to six places, so that the ties
    are the leaderboard's too.
    """
    return [np.array([float(f"{value:.{RANDOM_PLACES}f}")
                      for value in np.random.default_rng(seed).random(n)])
            for seed in RANDOM_SEEDS]


def random_rows(path: Path) -> dict:
    if not path.exists():
        print(f"no {path}: no leaderboard checkout to compare the random baseline "
              f"with, so it is drawn here only (reconciliation 5 skipped)", flush=True)
        return {}
    rows = json.loads(path.read_text())["results"]
    return {(r["collection"], r["dataset_name"], r["scoring_split"]): r
            for r in rows if r["method_name"] == RANDOM_METHOD}


# ---------------------------------------------------------------------------
# The table
# ---------------------------------------------------------------------------

def build(problems: list[str]) -> list[dict]:
    specs = gb_data.load_specs(REPO / "datasets")
    with CORE_SET.open() as handle:
        core_set = list(csv.DictReader(handle))
    with (QC_FEATURE / "tables" / "baseline_results.csv").open() as handle:
        results = {(r["collection"], r["dataset_name"], r["model"], r["split"]): r
                   for r in csv.DictReader(handle)}
    random = random_rows(LEADERBOARD)

    rows = []
    for selected in core_set:
        collection, dataset = selected["collection"], selected["dataset_name"]
        spec = specs[(collection, dataset)]
        task = TASK[selected["task_type"]]
        metric = METRIC[task]
        for split in (s for s in SCORING_SPLITS if s in spec.paths):
            what = f"{collection}/{dataset} {split}"
            print(f"scoring {what} ({metric})", flush=True)
            frame = gb_data.read_split(spec, split, REPO / "datasets")
            order = frame["sequence_id"].to_numpy()
            truth = frame["label"].to_numpy(dtype=float)
            if task == "binary_classification" and not np.isin(truth, (0, 1)).all():
                problems.append(f"{what}: a binary label other than 0 and 1")
                continue

            random_scores = random_runs(truth.size)
            random_value = float(np.mean([FUNCTIONS[metric](truth, run)
                                          for run in random_scores]))
            random_lo, random_hi = bootstrap(task, truth, random_scores, metric)

            # Reconciliation 5.
            board = random.get((collection, dataset, split))
            if board is None:
                if LEADERBOARD.exists():
                    print(f"  {what}: no {RANDOM_METHOD} row in {LEADERBOARD.name}, "
                          f"drawn here only", flush=True)
            else:
                interval = board["confidence_interval"]
                theirs = (board["public_metric"], board["split_n_rows"],
                          interval["draws"], interval["seed"])
                ours = (metric, truth.size, N_BOOTSTRAP, BOOTSTRAP_SEED)
                values = ((board["public_value"], random_value),
                          (interval["low"], random_lo), (interval["high"], random_hi))
                if theirs != ours or any(abs(a - b) > TOLERANCE for a, b in values):
                    problems.append(f"{what}: the leaderboard's {RANDOM_METHOD} is "
                                    f"{theirs} {[a for a, _ in values]}, here "
                                    f"{ours} {[b for _, b in values]}")

            qc_scores, qc_capped = qc_feature(collection, dataset, split, task, metric,
                                              truth, results, problems)
            has_agentic = (AGENTIC / f"{collection}__{dataset}" / split).is_dir()
            if has_agentic:
                agent_scores = agentic(collection, dataset, split, task, order, truth,
                                       problems)
            else:
                print(f"  {what}: no agentic predictions in {AGENTIC}, "
                      f"its agentic cells are empty", flush=True)
            if qc_scores is None or (has_agentic and agent_scores is None):
                continue
            qc_lo, qc_hi = bootstrap(task, truth, [qc_scores], metric)
            agent_value = agent_lo = agent_hi = None
            if has_agentic:
                agent_value = FUNCTIONS[metric](truth, agent_scores)
                agent_lo, agent_hi = bootstrap(task, truth, [agent_scores], metric)

            rows.append({
                "selection_rank": int(selected["selection_rank"]),
                "collection": collection,
                "dataset_name": dataset,
                "scoring_split": split,
                "task_category": selected["task_category"],
                "molecular_level": selected["molecular_level"],
                "task_type": selected["task_type"],
                "species": selected["species"],
                "train_size": int(float(selected["train_size"])),
                "min_seq_length": int(float(selected["min_seq_length"])),
                "max_seq_length": int(float(selected["max_seq_length"])),
                "strongest_probe_auroc": float(selected["max_probe_auroc_any_split"]),
                "strongest_probe": selected["strongest_probe"],
                "joint_auroc": float(selected["joint_auroc"]),
                "joint_auroc_is_lower_bound": selected["joint_auroc_is_lower_bound"] == "True",
                "metric": metric,
                "n_scored": int(truth.size),
                "random": random_value,
                "random_lo": random_lo,
                "random_hi": random_hi,
                "qc_feature": FUNCTIONS[metric](truth, qc_scores),
                "qc_feature_lo": qc_lo,
                "qc_feature_hi": qc_hi,
                "qc_feature_is_lower_bound": qc_capped,
                "agentic": agent_value,
                "agentic_lo": agent_lo,
                "agentic_hi": agent_hi,
            })
    return rows


def number(value: float | None) -> str:
    return "" if value is None else f"{value:.3f}".replace("-", "−")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path,
                        help="write table_2_core_set.csv here (default: check only)")
    args = parser.parse_args()

    problems: list[str] = []
    rows = build(problems)
    if problems:
        print(f"\n{len(problems)} problem(s), nothing written:", file=sys.stderr)
        for problem in problems:
            print(f"  - {problem}", file=sys.stderr)
        return 1

    print(f"\n{'dataset':52} {'metric':8} {'random':>7} {'QC-feat':>7} {'agentic':>7}")
    for row in rows:
        print(f"{row['collection'] + '/' + row['dataset_name'] + ' ' + row['scoring_split']:52} "
              f"{row['metric']:8} {row['random']:7.3f} {row['qc_feature']:7.3f} "
              f"{number(row['agentic']):>7}")

    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        path = args.out / M.item(KEY).filename
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        print(f"\n{M.name(KEY):20} {len(rows):4} rows  {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
