#!/usr/bin/env python
"""The per-dataset outputs, joined into `baseline_results.csv` and `RESULTS.md`.

Every number `RESULTS.md` quotes is computed here and nowhere else, so the prose
and the table cannot come to disagree about what the run found.

The join that makes the table worth reading is against
`runs/dataset_audit/published/audit/dataset_level_summary.csv`: it carries
`max_probe_auroc` - the strongest *single* QC check on the same dataset - and
`overall_verdict`, the audit's Pass/Warning/Fail. The baseline's AUROC next to
`max_probe_auroc` is the whole point of the experiment, and it is a fair
comparison because both are computed over the same feature set on the same
sequences.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

HEADLINE_SPLIT = "test"

# The arm the report summarises: the classifier, the only one that exists for all
# 92 datasets and the only one whose AUROC is the same kind of number as the
# audit's `max_probe_auroc`. The regressor arm is in the table beside it, so the
# choice decides what the headline is, not what is reported.
HEADLINE_MODEL = "classifier"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metrics-dir", required=True, type=Path)
    parser.add_argument("--index", required=True, type=Path)
    parser.add_argument("--audit-summary", type=Path)
    parser.add_argument("--out-dir", required=True, type=Path,
                        help="where baseline_results.csv goes")
    parser.add_argument("--headline-model", default=HEADLINE_MODEL,
                        help="the arm the report summarises; every arm is "
                             "in the table regardless")
    parser.add_argument("--report", required=True, type=Path,
                        help="where RESULTS.md goes; separate from --out-dir because "
                             "the two are published to different places")
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)

    metrics = _concat(args.metrics_dir.glob("*__metrics.csv"), "metrics")
    manifests = pd.DataFrame([json.loads(p.read_text())
                              for p in sorted(args.metrics_dir.glob("*__manifest.json"))])

    index = pd.read_csv(args.index)
    provenance = _provenance(manifests)

    # One row per (dataset, arm, held-out split); `test` is the headline everywhere
    # and `test_leftout` rides along as an extra row rather than being averaged into
    # it, because a mean of two different held-out sets is a number about neither.
    results = (metrics
               .merge(provenance, on=["collection", "dataset_name", "model"], how="left")
               # `task` and `n_train_pool` are in both frames and the manifest's are
               # authoritative: the index held an estimate made before any sequence
               # was read. Dropped here rather than suffixed by the merge into an
               # `n_train_pool_x` nobody can interpret.
               .merge(index.drop(columns=["task", "n_train_pool"], errors="ignore"),
                      on=["collection", "dataset_name"], how="left"))

    if args.audit_summary is not None and args.audit_summary.exists():
        audit = pd.read_csv(args.audit_summary)
        # `task_category_grouped` as well as the raw category: the audit's own
        # grouping, with families under three datasets pooled, which Figure 2 names
        # its rows with. A figure drawn from this table that groups by task family
        # has to name the same rows, or two figures compare different populations.
        keep = ["collection", "dataset_name", "task_category", "task_category_grouped",
                "molecular_level",
                "overall_verdict", "max_probe_auroc", "strongest_probe",
                "max_leaked_test_pct"]
        results = results.merge(audit[[c for c in keep if c in audit.columns]],
                                on=["collection", "dataset_name"], how="left")
        results["auroc_over_probe"] = results["auroc"] - results["max_probe_auroc"]
        # How much of the headroom above chance the QC-feature baseline finds that
        # the strongest single check does not. Guarded, because it is undefined
        # where the single check already reaches 1.0, and the subtraction alone
        # makes a dataset at 0.99 look like a dataset at 0.55.
        headroom = 1.0 - results["max_probe_auroc"]
        results["share_of_headroom"] = np.where(
            headroom > 0.01, results["auroc_over_probe"] / headroom, np.nan)

    results = results.sort_values(["split", "auroc"], ascending=[True, False])
    # `baseline_results.csv` is a contract: `core_set` reads it as its joint gate,
    # `published_scores` and `common/bin/build_core_set_table.py` check their
    # recomputed values against it, `corpus_arm.nf` emits it by that name, and
    # `common/bin/build_supplementary_data.py` cuts Supplementary Data 3 from it.
    results.to_csv(args.out_dir / "baseline_results.csv", index=False)

    _write_report(args, results)
    print(f"{results.collection.nunique()} collections, "
          f"{results.groupby(['collection', 'dataset_name']).ngroups} datasets, "
          f"{len(results)} held-out splits -> {args.out_dir}")


def _concat(paths, what: str) -> pd.DataFrame:
    frames = [pd.read_csv(p) for p in sorted(paths)]
    if not frames:
        raise SystemExit(f"no {what} files found; did the training stage run?")
    return pd.concat(frames, ignore_index=True)


def _provenance(manifests: pd.DataFrame) -> pd.DataFrame:
    """The per-dataset facts a reader needs to discount a number, flattened.

    Everything here is a reason a particular AUROC might not mean what it looks
    like: the model saw a subsample of the training pool, or ran out of boosting
    rounds. They belong in the same table as the score, not in 92 JSON files nobody
    opens. The position fields describe the matrix that was built and validated;
    the model reads none of its per-position columns.

    One row per dataset and arm. Early stopping stops the two objectives at
    different rounds, so the round fields are the row's own arm's.
    """
    rows = []
    for record in manifests.to_dict("records"):
        features = record.get("features") or {}
        validation = record.get("validation") or {}
        for arm, model in (record.get("models") or {}).items():
          model = model or {}
          rows.append({
            "collection": record["collection"],
            "dataset_name": record["dataset_name"],
            "model": arm,
            "n_features": record.get("n_features_fitted", features.get("n_features")),
            "n_forward_positions": features.get("n_forward_positions"),
            "scored_end_position": features.get("scored_end_position"),
            "position_capped": features.get("position_capped"),
            "reversed_block_redundant": features.get("reversed_block_redundant"),
            "alphabet": features.get("alphabet"),
            "n_train_pool": record.get("n_train_pool"),
            "n_train_pool_full": record.get("n_train_pool_full"),
            "subsampled": record.get("subsampled"),
            "arms": ",".join(record.get("arms") or []),
            "best_rounds": model.get("best_rounds"),
            "rounds_at_cap": model.get("rounds_at_cap"),
            "carve_score": model.get("carve_score"),
            "regression_threshold": record.get("regression_threshold"),
            "validation_status": validation.get("status"),
            "validation_n_checks": validation.get("n_checks"),
            "validation_worst_delta": validation.get("worst_delta"),
            "seconds_total": record.get("seconds_total"),
          })
    return pd.DataFrame(rows)


def _write_report(args, results) -> None:
    """`RESULTS.md`: the median test AUROC that Section 2.4 quotes."""
    test = results[(results["split"] == HEADLINE_SPLIT)
                   & (results["model"] == args.headline_model)]
    quartiles = test["auroc"].quantile([0.25, 0.5, 0.75])
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(
        "# What the QC feature set alone scores\n\n"
        f"One XGBoost model per dataset over the features of the four probe checks "
        f"that read the whole sequence - length, GC, and mono- and dinucleotide "
        f"frequency - on {len(test)} datasets, held-out `test` AUROC, untuned.\n\n"
        f"- Median test AUROC **{test['auroc'].median():.3f}** "
        f"(IQR {quartiles[0.25]:.3f}-{quartiles[0.75]:.3f}).\n")


if __name__ == "__main__":
    main()
