#!/usr/bin/env python3
"""
Build the dataset-level audit summary from the combined gb-qc result tables.

Pivots the long tables (dataset x split x check) to one row per dataset, joins the
annotations of `parse_dataset_annotations.py`, and writes the rollups the
manuscript quotes. Class checks are read on the reference split; datasets without
it stay in the dataset-level table but not in the rollups (`has_reference_split`).

Usage:
    build_audit_summary.py <combined_classes_csv> <combined_splits_csv> <output_dir>
                           [--annotations FILE [FILE ...]] [--reference-split train]

Outputs (in <output_dir>):
    dataset_level_summary.csv    one row per dataset: annotations, per-check flags,
                                 strongest probe, leakage, overall verdict
    summary_by_check.csv         Pass/Warning/Fail counts per check, and how many
                                 datasets it could not be scored on
    summary_by_collection.csv    verdict counts + severity per collection
    summary_by_task_category.csv verdict counts + severity per task category
    exclusion_summary.csv        curation exclusion reasons
    summary_defects_by_collection.csv  datasets with a defect Fail per collection,
                                 on the reference split and on any split
    audit_statistics.csv         every test statistic the Results quote
    audit_summary.txt            headline numbers, human-readable
"""

import sys
import argparse
from pathlib import Path

import pandas as pd
import numpy as np
from scipy import stats

from check_names import canonicalize


# Class-distribution checks, in report order. Must stay in sync with
# BASE_TARGET_STATISTICS in dataset_qc's combine_classes_results.py.
CLASS_CHECKS = [
    "Sequence lengths",
    "Per sequence GC content",
    "Per sequence nucleotide content",
    "Per sequence dinucleotide content",
    "Per position nucleotide content",
    "Per position reversed nucleotide content",
    "Unique bases",
    "Sequence Duplications within Labels",
    "Duplicate Sequences between Labels",
]

# The checks that report a single-feature probe AUROC.
PROBE_CHECKS = [
    "Sequence lengths",
    "Per sequence GC content",
    "Per sequence nucleotide content",
    "Per sequence dinucleotide content",
    "Per position nucleotide content",
    "Per position reversed nucleotide content",
]

LEAKAGE_STATISTIC_KEY = "Split leakage (percentage_of_leaked_queries)"
LEAKAGE_DISPLAY_NAME = "Split leakage"

# Defects: the checks whose Fail has no biological reading - contradictory labels,
# an alphabet one class does not share, and leakage.
DEFECT_CLASS_CHECKS = ["Duplicate Sequences between Labels", "Unique bases"]

FLAG_RANK = {"Pass": 0, "Warning": 1, "Fail": 2}
FLAG_ORDER = ["Pass", "Warning", "Fail"]

# gb-qc reports Unknown when there was too little data: a class under the
# 250-sequence floor, or a position reached by too small a share of it. It is not a
# verdict, so it is absent from FLAG_RANK, counted separately and kept out of
# every rate's denominator.
UNKNOWN_FLAG = "Unknown"

# Task categories with fewer than this many datasets are pooled into "Other".
MIN_CATEGORY_SIZE = 3
OTHER_CATEGORY = "Other"


def worst_flag(flags):
    """Worst verdict in `flags`; Unknown only if every flag is Unknown, NaN if none."""
    seen = [f for f in flags if isinstance(f, str)]
    verdicts = [f for f in seen if f in FLAG_RANK]
    if verdicts:
        return max(verdicts, key=lambda f: FLAG_RANK[f])
    if any(f == UNKNOWN_FLAG for f in seen):
        return UNKNOWN_FLAG
    return np.nan


def load_annotations(paths):
    """Concatenate per-collection annotation TSVs into one frame."""
    frames = [pd.read_csv(p, sep="\t", dtype={"excluded": str}) for p in paths]
    annotations = pd.concat(frames, ignore_index=True)
    annotations["excluded"] = annotations["excluded"].fillna("")
    return annotations


def collapse_small_categories(categories, min_size=MIN_CATEGORY_SIZE):
    """Pool task categories with < min_size datasets into a single 'Other' bin."""
    counts = categories.value_counts()
    small = set(counts[counts < min_size].index)
    return categories.apply(lambda c: OTHER_CATEGORY if (c in small or not c) else c)


def summarize_class_checks(classes, reference_split):
    """Per dataset on the reference split: `flag: <check>` columns, strongest probe, counts."""
    df = classes[classes["check"].isin(CLASS_CHECKS)].copy()

    # The requested split, else the dataset's first; recorded so the fallback shows.
    available = df.groupby(["collection", "dataset_name"])["split"].unique()
    reference = available.apply(
        lambda splits: reference_split if reference_split in splits else sorted(splits)[0]
    ).rename("reference_split")

    df = df.merge(reference, on=["collection", "dataset_name"])
    df = df[df["split"] == df["reference_split"]]

    flags = df.pivot_table(
        index=["collection", "dataset_name"], columns="check", values="flag",
        aggfunc="first",
    ).reindex(columns=CLASS_CHECKS)
    flags.columns = [f"flag: {c}" for c in CLASS_CHECKS]

    probes = df[df["check"].isin(PROBE_CHECKS) & df["au_roc"].notna()]
    strongest = probes.loc[probes.groupby(["collection", "dataset_name"])["au_roc"].idxmax()]
    strongest = strongest.set_index(["collection", "dataset_name"])[["check", "au_roc", "accuracy"]]
    strongest.columns = ["strongest_probe", "max_probe_auroc", "max_probe_accuracy"]

    counts = pd.DataFrame({
        "n_checks_failed": flags.eq("Fail").sum(axis=1),
        "n_checks_warning": flags.eq("Warning").sum(axis=1),
        "n_checks_unknown": flags.eq(UNKNOWN_FLAG).sum(axis=1),
        # Reported: the tool wrote a row. Scored: the row carries a verdict.
        "n_checks_reported": flags.notna().sum(axis=1),
        "n_checks_scored": flags.isin(FLAG_ORDER).sum(axis=1),
        "worst_class_flag": flags.apply(lambda row: worst_flag(row.values), axis=1),
    })

    return pd.concat([reference, flags, strongest, counts], axis=1)


def summarize_probe_by_split(classes):
    """Strongest probe AUROC per dataset and split, re-selected on each split."""
    probes = classes[classes["check"].isin(PROBE_CHECKS) & classes["au_roc"].notna()]
    by_split = probes.groupby(["collection", "dataset_name", "split"])["au_roc"].max().unstack()
    return by_split.rename(columns=lambda s: f"max_probe_auroc: {s}")


def summarize_strongest_by_split(classes, strongest_probe):
    """
    The reference split's strongest probe, read on every split.

    Unlike `max_probe_auroc: <split>`, nothing is re-selected on a held-out split,
    so the transfer claim cannot be flattered by it.
    """
    probes = classes[classes["check"].isin(PROBE_CHECKS) & classes["au_roc"].notna()]
    chosen = strongest_probe.dropna().rename("check").reset_index()
    kept = probes.merge(chosen, on=["collection", "dataset_name", "check"])
    by_split = kept.pivot_table(index=["collection", "dataset_name"], columns="split",
                                values="au_roc", aggfunc="first")
    return by_split.rename(columns=lambda s: f"strongest_probe_auroc: {s}")


def summarize_leakage(splits):
    """Per-dataset worst-case leakage across all train-vs-held-out comparisons."""
    pairs = splits[splits["check"] == "Data Leakage"].copy()
    for column in ["percentage_of_leaked_queries", "percentage_of_leaked_targets"]:
        pairs[column] = (
            pairs[column].astype(str).str.rstrip("%").replace({"nan": np.nan}).astype(float)
        )

    worst = pairs.loc[
        pairs.groupby(["collection", "dataset_name"])["percentage_of_leaked_queries"].idxmax()
    ].set_index(["collection", "dataset_name"])

    summary = pd.DataFrame({
        "max_leaked_test_pct": worst["percentage_of_leaked_queries"],
        "max_leaked_train_pct": worst["percentage_of_leaked_targets"],
        "worst_leakage_comparison": worst["train_split"] + " vs " + worst["test_split"],
        "n_split_comparisons": pairs.groupby(["collection", "dataset_name"]).size(),
    })

    # The worst-flag rows of combine_splits_results.py, so thresholds live in one place.
    precomputed = splits[splits["statistic"] == LEAKAGE_STATISTIC_KEY]
    summary["flag: Split leakage"] = precomputed.set_index(["collection", "dataset_name"])["flag"]
    return summary


def build_dataset_summary(classes, splits, annotations, reference_split):
    class_summary = summarize_class_checks(classes, reference_split)
    leakage = summarize_leakage(splits)
    by_split = summarize_probe_by_split(classes)
    same_probe = summarize_strongest_by_split(classes, class_summary["strongest_probe"])

    summary = (class_summary.join(leakage, how="outer").join(by_split, how="left")
               .join(same_probe, how="left"))
    summary = summary.reset_index()

    included = annotations[annotations["excluded"] == ""]
    annotation_columns = [
        "collection", "dataset_name", "task_category", "molecular_level", "task_type",
        "species", "n_species", "train_size", "total_size",
        "min_seq_length", "max_seq_length",
    ]
    summary = included[annotation_columns].merge(summary, on=["collection", "dataset_name"], how="outer")

    summary["task_category_grouped"] = collapse_small_categories(
        summary["task_category"].fillna("")
    )
    summary["has_reference_split"] = summary["reference_split"] == reference_split

    flag_columns = [f"flag: {c}" for c in CLASS_CHECKS] + [f"flag: {LEAKAGE_DISPLAY_NAME}"]
    summary["overall_verdict"] = summary[flag_columns].apply(
        lambda row: worst_flag(row.values), axis=1
    )

    ordered = annotation_columns + [
        "task_category_grouped", "reference_split", "has_reference_split",
        "overall_verdict", "worst_class_flag",
        "n_checks_failed", "n_checks_warning", "n_checks_unknown",
        "n_checks_reported", "n_checks_scored",
        "strongest_probe", "max_probe_auroc", "max_probe_accuracy",
        "max_leaked_test_pct", "max_leaked_train_pct",
        "worst_leakage_comparison", "n_split_comparisons",
    ] + flag_columns + [c for c in summary.columns
                        if c.startswith(("max_probe_auroc: ", "strongest_probe_auroc: "))]

    summary = summary[[c for c in ordered if c in summary.columns]]
    return summary.sort_values(["collection", "dataset_name"]).reset_index(drop=True)


def flag_breakdown(frame, group_column):
    """Verdict counts and percentages (of scored datasets) per group; probe/leakage severity."""
    grouped = frame.groupby(group_column)
    table = pd.DataFrame({
        "n_datasets": grouped.size(),
        "n_scored": grouped["overall_verdict"].apply(lambda s: s.isin(FLAG_ORDER).sum()),
        "n_unknown": grouped["overall_verdict"].apply(lambda s: (s == UNKNOWN_FLAG).sum()),
        **{
            f"n_{flag.lower()}": grouped["overall_verdict"].apply(lambda s, f=flag: (s == f).sum())
            for flag in FLAG_ORDER
        },
        "median_max_probe_auroc": grouped["max_probe_auroc"].median(),
        "max_max_probe_auroc": grouped["max_probe_auroc"].max(),
        "n_probe_auroc_gt_0.7": grouped["max_probe_auroc"].apply(lambda s: (s > 0.7).sum()),
        "median_max_leaked_test_pct": grouped["max_leaked_test_pct"].median(),
        "max_max_leaked_test_pct": grouped["max_leaked_test_pct"].max(),
        "n_datasets_with_leakage": grouped["max_leaked_test_pct"].apply(lambda s: (s > 0).sum()),
    })
    scored = table["n_scored"].replace(0, np.nan)
    for flag in FLAG_ORDER:
        table[f"pct_{flag.lower()}"] = 100 * table[f"n_{flag.lower()}"] / scored
    return table.reset_index()


def check_breakdown(frame):
    """Pass/Warning/Fail counts per QC check across datasets."""
    rows = []
    for check in CLASS_CHECKS + [LEAKAGE_DISPLAY_NAME]:
        reported = frame[f"flag: {check}"].dropna()
        if reported.empty:
            continue
        # Rates are over the datasets the check was scored on.
        scored = reported[reported.isin(FLAG_ORDER)]
        row = {
            "check": check,
            "n_datasets": len(reported),
            "n_scored": len(scored),
            "n_unknown": int((reported == UNKNOWN_FLAG).sum()),
        }
        for flag in FLAG_ORDER:
            row[f"n_{flag.lower()}"] = int((scored == flag).sum())
            row[f"pct_{flag.lower()}"] = 100 * (scored == flag).mean() if len(scored) else np.nan
        row["n_flagged"] = row["n_warning"] + row["n_fail"]
        row["pct_flagged"] = row["pct_warning"] + row["pct_fail"]
        rows.append(row)
    return pd.DataFrame(rows)


def defect_breakdown(analyzed, classes):
    """Datasets with a Fail on a defect check, per collection and over all of them.

    Class checks are read on the reference split, and on any split as the Core
    Set's no-Fail gate reads them. Leakage is one flag per dataset, shared by both.
    A dataset counts once however many defect checks it fails.
    """
    frame = analyzed.set_index(["collection", "dataset_name"])
    failed = classes[classes["check"].isin(DEFECT_CLASS_CHECKS) & classes["flag"].eq("Fail")]
    any_split = (
        failed.groupby(["collection", "dataset_name", "check"]).size().unstack()
        .reindex(index=frame.index, columns=DEFECT_CLASS_CHECKS).notna()
    )

    fails = pd.DataFrame(index=frame.index)
    reference_columns, any_split_columns = [], []
    for check in DEFECT_CLASS_CHECKS:
        column = "n_fail_" + check.lower().replace(" ", "_")
        fails[column] = frame[f"flag: {check}"].eq("Fail")
        fails[f"{column}_any_split"] = any_split[check]
        reference_columns.append(column)
        any_split_columns.append(f"{column}_any_split")
    fails["n_fail_split_leakage"] = frame[f"flag: {LEAKAGE_DISPLAY_NAME}"].eq("Fail")
    fails["n_defect_fail"] = fails[reference_columns + ["n_fail_split_leakage"]].any(axis=1)
    fails["n_defect_fail_any_split"] = fails[any_split_columns + ["n_fail_split_leakage"]].any(axis=1)

    table = fails.groupby(level="collection").sum()
    table.loc["All"] = fails.sum()
    table.insert(0, "n_datasets", fails.groupby(level="collection").size())
    table.loc["All", "n_datasets"] = len(fails)
    return table.astype(int).reset_index()


def exclusion_breakdown(annotations):
    excluded = annotations[annotations["excluded"] != ""]
    if excluded.empty:
        return pd.DataFrame(columns=["excluded", "n_datasets", "collections"])
    table = excluded.groupby("excluded").agg(
        n_datasets=("dataset_name", "size"),
        collections=("collection", lambda s: ", ".join(sorted(set(s)))),
    ).reset_index()
    return table.sort_values("n_datasets", ascending=False)


def test_statistics(analyzed, fail_boundary=0.7):
    """
    Every test statistic the Results quote, one row each. Spearman's rho and
    Mann-Whitney U (binary vs regression), both two-sided. Transfer is given with
    the training split's probe read on test (the claim) and with the probe
    re-selected on each split.
    """
    rows = []

    def row(statistic, n, value, test="", p_value=np.nan):
        rows.append({"statistic": statistic, "test": test, "n": int(n),
                     "value": value, "p_value": p_value})

    def spearman(statistic, x, y):
        pair = pd.concat([x, y], axis=1).dropna()
        rho, p = stats.spearmanr(pair.iloc[:, 0], pair.iloc[:, 1])
        row(statistic, len(pair), rho, "Spearman rho, two-sided", p)

    for reading, prefix in (("same probe", "strongest_probe_auroc: "),
                            ("re-selected probe", "max_probe_auroc: ")):
        train, test = f"{prefix}train", f"{prefix}test"
        if not {train, test} <= set(analyzed.columns):
            continue
        both = analyzed.dropna(subset=[train, test])
        spearman(f"transfer, {reading}: train vs test AUROC", both[train], both[test])
        change = both[test] - both[train]
        row(f"transfer, {reading}: median |test - train| AUROC", len(both), change.abs().median())
        row(f"transfer, {reading}: mean test - train AUROC", len(both), change.mean())
        failing = both[train] > fail_boundary
        row(f"transfer, {reading}: above {fail_boundary} on train", len(both), int(failing.sum()))
        row(f"transfer, {reading}: above {fail_boundary} on train and on test", len(both),
            int((failing & (both[test] > fail_boundary)).sum()))

    spearman("strongest-probe AUROC vs training-set size",
             analyzed["max_probe_auroc"], analyzed["train_size"])
    spearman("strongest-probe AUROC vs maximum sequence length",
             analyzed["max_probe_auroc"], analyzed["max_seq_length"])

    regression = analyzed["task_type"].eq("Regression")
    binary_auroc = analyzed.loc[~regression, "max_probe_auroc"].dropna()
    regression_auroc = analyzed.loc[regression, "max_probe_auroc"].dropna()
    row("strongest-probe AUROC, binary datasets: median", len(binary_auroc), binary_auroc.median())
    row("strongest-probe AUROC, regression datasets: median", len(regression_auroc),
        regression_auroc.median())
    u, p = stats.mannwhitneyu(binary_auroc, regression_auroc, alternative="two-sided")
    row("strongest-probe AUROC, binary vs regression datasets",
        len(binary_auroc) + len(regression_auroc), u, "Mann-Whitney U, two-sided", p)
    return pd.DataFrame(rows)


def write_text_summary(summary, by_check, defects, statistics, annotations, output_path,
                       reference_split):
    """Headline numbers, in the order the Results section reports them."""
    analyzed = summary[summary["has_reference_split"]]
    n = len(analyzed)
    probes = analyzed["max_probe_auroc"].dropna()
    leaks = analyzed["max_leaked_test_pct"].dropna()

    lines = ["=" * 78, "AUDIT SUMMARY", "=" * 78, ""]
    lines.append(f"Collections: {analyzed['collection'].nunique()}")
    lines.append(f"Curated dataset entries: {len(annotations)}")
    lines.append(f"  included in the audit: {(annotations['excluded'] == '').sum()}")
    lines.append(f"  excluded during curation: {(annotations['excluded'] != '').sum()}")
    lines.append(f"Datasets analyzed (with a '{reference_split}' split): {n}")
    lines.append(f"Datasets without it (reported but excluded from rollups): "
                 f"{(~summary['has_reference_split']).sum()}")
    lines.append("")

    # Rates over datasets with a verdict; all-Unknown ones get their own line.
    n_unscored = int((analyzed["overall_verdict"] == UNKNOWN_FLAG).sum())
    n_scored = int(analyzed["overall_verdict"].isin(FLAG_ORDER).sum())
    lines += ["-" * 78, "OVERALL VERDICT (worst flag over all checks incl. leakage)", "-" * 78]
    for flag in FLAG_ORDER:
        count = (analyzed["overall_verdict"] == flag).sum()
        share = f"{100 * count / n_scored:.1f}%" if n_scored else "n/a"
        lines.append(f"  {flag:8s}: {count:3d} ({share})")
    lines.append(f"  {UNKNOWN_FLAG:8s}: {n_unscored:3d} (no check could be scored; "
                 f"excluded from the rates above)")
    lines.append(f"  scored: {n_scored} of {n} analyzed datasets")
    clean = analyzed[analyzed["overall_verdict"] == "Pass"]
    lines.append("")
    lines.append("Datasets passing every check:")
    for _, row in clean.iterrows():
        lines.append(f"  {row['collection']}/{row['dataset_name']}")
    lines.append("")

    # A dataset counts in every family it failed in, so the counts overlap.
    failed = analyzed[analyzed["overall_verdict"] == "Fail"]
    families = {"probe checks": PROBE_CHECKS,
                "integrity checks": [c for c in CLASS_CHECKS if c not in PROBE_CHECKS],
                "leakage scan": [LEAKAGE_DISPLAY_NAME]}
    lines += ["-" * 78, "FAILS BY CHECK FAMILY (datasets with Fail as worst flag)", "-" * 78]
    for family, checks in families.items():
        count = failed[[f"flag: {check}" for check in checks]].eq("Fail").any(axis=1).sum()
        lines.append(f"  {family}: {count} of {len(failed)}")
    lines.append("")

    total = defects.set_index("collection").loc["All"]
    lines += ["-" * 78, f"DEFECT FAILS (on the '{reference_split}' split | on any split)", "-" * 78]
    for check in DEFECT_CLASS_CHECKS:
        column = "n_fail_" + check.lower().replace(" ", "_")
        lines.append(f"  {check}: {total[column]} | {total[f'{column}_any_split']}")
    lines.append(f"  {LEAKAGE_DISPLAY_NAME}: {total['n_fail_split_leakage']}")
    lines.append(f"  at least one of the three: {total['n_defect_fail']} | "
                 f"{total['n_defect_fail_any_split']} of {total['n_datasets']}")
    for _, row in defects[defects["collection"] != "All"].iterrows():
        lines.append(f"    {row['collection']}: {row['n_defect_fail']} | "
                     f"{row['n_defect_fail_any_split']} of {row['n_datasets']}")
    lines.append("")

    lines += ["-" * 78, "SINGLE-FEATURE PROBE SEPARABILITY (reference split)", "-" * 78]
    lines.append(f"  median strongest-probe AUROC: {probes.median():.3f}")
    for threshold in (0.6, 0.7, 0.8):
        count = (probes > threshold).sum()
        lines.append(f"  AUROC > {threshold}: {count:3d}/{len(probes)} ({100 * count / len(probes):.1f}%)")
    lines.append("  strongest feature, dataset counts:")
    for feature, count in analyzed["strongest_probe"].value_counts().items():
        lines.append(f"    {feature}: {count}")
    lines.append("  most separable datasets:")
    for _, row in analyzed.nlargest(10, "max_probe_auroc").iterrows():
        lines.append(f"    {row['collection']}/{row['dataset_name']}: "
                     f"AUROC {row['max_probe_auroc']:.3f} ({row['strongest_probe']})")
    lines.append("")

    lines += ["-" * 78, "TEST STATISTICS (audit_statistics.csv)", "-" * 78]
    for _, row in statistics.iterrows():
        line = f"  {row['statistic']}: {row['value']:.4g} (n = {row['n']})"
        if pd.notna(row["p_value"]):
            line += f", p = {row['p_value']:.2g}, {row['test']}"
        lines.append(line)
    lines.append("")

    lines += ["-" * 78, "TRAIN-TEST LEAKAGE", "-" * 78]
    lines.append(f"  datasets with any leaked test sequence: "
                 f"{(leaks > 0).sum()}/{len(leaks)} ({100 * (leaks > 0).mean():.1f}%)")
    lines.append(f"  median worst-case leaked test fraction: {leaks.median():.2f}%")
    for threshold in (2, 10, 25, 50):
        lines.append(f"  > {threshold}%: {(leaks > threshold).sum()} datasets")
    lines.append("  most leaked datasets:")
    for _, row in analyzed.nlargest(10, "max_leaked_test_pct").iterrows():
        lines.append(f"    {row['collection']}/{row['dataset_name']}: "
                     f"{row['max_leaked_test_pct']:.2f}% ({row['worst_leakage_comparison']})")
    lines.append("")

    lines += ["-" * 78, "PER-CHECK FLAG RATES (over the datasets each check was scored on)", "-" * 78]
    for _, row in by_check.iterrows():
        line = (f"  {row['check']}: Pass {row['n_pass']} ({row['pct_pass']:.1f}%), "
                f"Warning {row['n_warning']} ({row['pct_warning']:.1f}%), "
                f"Fail {row['n_fail']} ({row['pct_fail']:.1f}%)")
        if row["n_unknown"]:
            line += f"  [not scored on {row['n_unknown']} of {row['n_datasets']}]"
        lines.append(line)

    output_path.write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(
        description="Build the dataset-level audit summary from combined QC results",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("combined_classes_csv", help="Path to combined_classes_results.csv")
    parser.add_argument("combined_splits_csv", help="Path to combined_splits_results.csv")
    parser.add_argument("output_dir", help="Directory to write summary tables into")
    parser.add_argument("--annotations", nargs="+", required=True,
                        help="One or more {collection}_annotations.tsv files")
    parser.add_argument("--reference-split", default="train",
                        help="Split the class checks are summarized on (default: train)")
    args = parser.parse_args()

    output_path = Path(args.output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    classes = canonicalize(pd.read_csv(args.combined_classes_csv))
    splits = canonicalize(pd.read_csv(args.combined_splits_csv))
    annotations = load_annotations(args.annotations)
    print(f"Loaded {len(classes)} class rows, {len(splits)} split rows, "
          f"{len(annotations)} annotated dataset entries", file=sys.stderr)

    summary = build_dataset_summary(classes, splits, annotations, args.reference_split)
    summary.to_csv(output_path / "dataset_level_summary.csv", index=False)

    analyzed = summary[summary["has_reference_split"]]
    by_check = check_breakdown(analyzed)
    by_check.to_csv(output_path / "summary_by_check.csv", index=False)
    flag_breakdown(analyzed, "collection").to_csv(output_path / "summary_by_collection.csv", index=False)
    flag_breakdown(analyzed, "task_category_grouped").to_csv(
        output_path / "summary_by_task_category.csv", index=False)
    exclusion_breakdown(annotations).to_csv(output_path / "exclusion_summary.csv", index=False)
    defects = defect_breakdown(analyzed, classes)
    defects.to_csv(output_path / "summary_defects_by_collection.csv", index=False)
    statistics = test_statistics(analyzed)
    statistics.to_csv(output_path / "audit_statistics.csv", index=False)

    write_text_summary(summary, by_check, defects, statistics, annotations,
                       output_path / "audit_summary.txt", args.reference_split)

    print(f"Wrote {len(summary)} dataset rows and 7 summary tables to {output_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
