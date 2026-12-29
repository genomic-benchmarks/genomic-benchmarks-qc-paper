#!/usr/bin/env python3
"""
Set the 40 models of GENEB beside the audit and the QC-feature baseline, on the
datasets whose test split GENEB shares with the corpus.

GENEB (Ledneva et al. 2026, arXiv 2606.04525) scores the frozen, mean-pooled
embeddings of 40 genomic foundation models with one logistic-regression probe per
task, averages five seeds, and reports MCC. Reads the confirmed GENEB MCC rows of
published_scores.csv, the baseline's test MCC from baseline_metrics.py, and the
audit's worst flag and strongest probe from the corpus arm's baseline_results.csv.
Writes the per-dataset table that plot_geneb.py draws as Figure 5, and the two
Spearman correlations of Section 2.5: the median model's MCC against the
baseline's MCC, and against the strongest probe's AUROC. Nothing is fitted.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd
from scipy import stats

SOURCE = "Ledneva et al. 2026 (GENEB)"
METRIC = "mcc"
SPLIT = "test"
FLAGS = ("Pass", "Warning", "Fail")
DATASET = ["collection", "dataset_name"]
# The audit's columns, as the corpus arm carries them, and the names they get here.
AUDIT = {
    "overall_verdict": "worst_flag",
    "max_probe_auroc": "strongest_probe_auroc",
}


def read_rows(published_scores, baseline_metrics, baseline_results):
    published = pd.read_csv(published_scores, dtype=str, keep_default_na=False)
    rows = published[(published["source"] == SOURCE) & (published["metric"] == METRIC)
                     & (published["split"] == SPLIT) & (published["confirmed"] == "yes")].copy()
    if rows.empty:
        return rows
    rows["published"] = rows["value"].astype(float) / rows["scale"].astype(float)
    outside = ~rows["published"].between(-1, 1)
    if outside.any():
        sys.exit("GENEB MCC values outside [-1, 1] - usually a wrong scale:\n"
                 + rows.loc[outside, DATASET + ["model", "value", "scale"]].to_string())
    duplicated = rows.duplicated(DATASET + ["model"], keep=False)
    if duplicated.any():
        sys.exit("The same GENEB value is recorded twice:\n"
                 + rows.loc[duplicated, DATASET + ["model", "value"]].to_string())

    ours = pd.read_csv(baseline_metrics)
    ours = ours[ours["split"] == SPLIT][DATASET + ["mcc"]].rename(columns={"mcc": "baseline"})
    rows = rows.merge(ours, on=DATASET, how="left", validate="many_to_one")
    if rows["baseline"].isna().any():
        sys.exit("GENEB rows with no test split in the corpus arm:\n"
                 + rows.loc[rows["baseline"].isna(), DATASET].drop_duplicates().to_string())

    audit = pd.read_csv(baseline_results)
    audit = audit[(audit["split"] == SPLIT) & (audit["model"] == "classifier")]
    audit = audit[DATASET + list(AUDIT)].rename(columns=AUDIT)
    rows = rows.merge(audit, on=DATASET, how="left", validate="many_to_one")
    if rows["worst_flag"].isna().any():
        sys.exit("GENEB rows with no audit row in baseline_results.csv:\n"
                 + rows.loc[rows["worst_flag"].isna(), DATASET].drop_duplicates().to_string())
    return rows


def by_dataset(rows):
    out = []
    for key, group in rows.groupby(DATASET, sort=True):
        first = group.iloc[0]
        out.append({
            **dict(zip(DATASET, key)),
            "worst_flag": first["worst_flag"],
            "strongest_probe_auroc": first["strongest_probe_auroc"],
            "baseline_mcc": first["baseline"],
            "models_median_mcc": group["published"].median(),
            "models_q25_mcc": group["published"].quantile(0.25),
            "models_q75_mcc": group["published"].quantile(0.75),
        })
    return pd.DataFrame(out)


def describe(rows, datasets):
    n_models = rows["model"].nunique()
    lines = [
        f"coverage: {len(datasets)} datasets, {n_models} models, {len(rows)} values; "
        f"every model on every dataset: {'yes' if len(rows) == len(datasets) * n_models else 'no'}",
        "worst flag of those datasets: " + ", ".join(
            f"{flag} {int((datasets['worst_flag'] == flag).sum())}" for flag in FLAGS),
        "",
        "Spearman across datasets, against the median model's MCC",
    ]
    for column, name in (("baseline_mcc", "baseline MCC"),
                         ("strongest_probe_auroc", "strongest probe AUROC")):
        test = stats.spearmanr(datasets[column], datasets["models_median_mcc"])
        lines.append(f"  {name:<24} rho = {test.statistic:.3f}, p = {test.pvalue:.2g}")
    return lines


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("published_scores", type=Path, help="the curated published_scores.csv")
    parser.add_argument("baseline_metrics", type=Path,
                        help="baseline_metrics.py's table for the joint_checks run's corpus_arm/")
    parser.add_argument("baseline_results", type=Path, help="the corpus arm's baseline_results.csv")
    parser.add_argument("out_dir", type=Path)
    args = parser.parse_args()

    rows = read_rows(args.published_scores, args.baseline_metrics, args.baseline_results)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    lines = ["GENEB against the audit and the QC-feature baseline",
             f"({METRIC.upper()}, split {SPLIT}, confirmed rows of {SOURCE} only)", ""]
    if rows.empty:
        datasets = pd.DataFrame()
        lines.append("no confirmed GENEB rows yet.")
    else:
        datasets = by_dataset(rows)
        lines += describe(rows, datasets)
    datasets.to_csv(args.out_dir / "geneb_by_dataset.csv", index=False)
    (args.out_dir / "geneb_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
