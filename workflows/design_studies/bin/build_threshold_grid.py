#!/usr/bin/env python3
"""How much of the audit's headline depends on the numbers we chose?

Re-decides the flags of the published dataset-level table over a grid of probe
boundaries (0.6/0.7 shipped) and leakage Fail shares (2% shipped), and over
subsets without mRNABench, whose splits come from its splitting function. It
re-thresholds already-computed AUROC and leakage values; no check is re-run.
Write-up: ../docs/threshold_sensitivity.md.

DECISION CRITERION, stated before the results were read
  H1  almost no dataset in the corpus passes every check, and
  H2  most datasets contain a held-out sequence with a near-identical match
      in training,
are robust if, across the whole threshold grid and under every subsetting of
the generated splits:
  C1  the number of datasets passing every check stays at or below 10% of the
      datasets in scope, and
  C2  the share of datasets with any detected leakage stays above 50%.
A grid cell violating either is reported, not dropped.

Varied: probe Warning/Fail pairs from 0.55/0.65 to 0.70/0.80; leakage Fail
share 0.5%, 1%, 2%, 5%. All six probes share one pair of boundaries, so the
strongest probe's flag is the family's.
Held fixed: the three integrity checks' flags, so the Pass count cannot exceed
the datasets they leave unflagged.
Also reported: datasets within 0.01, 0.02 and 0.03 AUROC of a flag boundary.

Usage:
    build_threshold_grid.py <dataset_level_summary_csv> <output_dir>

Outputs (in <output_dir>):
    threshold_grid.csv          Pass/Warning/Fail counts at each of the 16 settings
    split_provenance_sensitivity.csv  headline statistics with mRNABench kept,
                                removed, and only its random-split datasets removed
    boundary_proximity.csv      per dataset, distance to the nearest flag boundary
    supplementary_table_threshold_sensitivity.csv  the decision table
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Shipped thresholds. audit_style.py owns them but would pull in matplotlib;
# plot_threshold_sensitivity.py checks this copy against it.
SHIPPED_PROBE = (0.60, 0.70)
SHIPPED_LEAKAGE = 2.0

PROBE_GRID = [(0.55, 0.65), (0.60, 0.70), (0.65, 0.75), (0.70, 0.80)]
LEAKAGE_GRID = [0.5, 1.0, 2.0, 5.0]

INTEGRITY_FLAGS = [
    "flag: Unique bases",
    "flag: Sequence Duplications within Labels",
    "flag: Duplicate Sequences between Labels",
]

# The collection that defines its splits by code rather than by file.
GENERATED_SPLIT_COLLECTION = "mRNABench"

# Catalogue split type `default`: the package's splitter splits them at random.
MRNABENCH_RANDOM_SPLIT = [
    "mrl-sample-mcherry",
    "mrl-sample-egfp-unmod",
    "mrl-sample-egfp-pseudo",
    "mrl-sample-egfp-m1pseudo",
    "mrl-sample-designed",
    "mrl-sample-varying",
]

PASS_FRACTION_CEILING = 0.10   # C1
LEAKAGE_PREVALENCE_FLOOR = 50.0  # C2, per cent


def load(summary_csv: Path) -> pd.DataFrame:
    df = pd.read_csv(summary_csv)
    missing = [column for column in
               ["has_reference_split", "collection", "dataset_name", "max_probe_auroc",
                "max_leaked_test_pct", "strongest_probe", *INTEGRITY_FLAGS]
               if column not in df.columns]
    if missing:
        sys.exit(f"{summary_csv} is missing required columns: {', '.join(missing)}. "
                 "It must be dataset_level_summary.csv as the dataset_audit pipeline "
                 "publishes it.")
    df = df[df["has_reference_split"].astype(str).str.lower().isin({"true", "1", "yes"})]
    df = df.copy()
    df["max_probe_auroc"] = df["max_probe_auroc"].astype(float)
    df["max_leaked_test_pct"] = df["max_leaked_test_pct"].astype(float)
    return df


def worst_flag(flags) -> str:
    for level in ("Fail", "Warning"):
        if level in flags:
            return level
    return "Pass"


def probe_flag(auroc: float, warning: float, fail: float) -> str:
    if auroc > fail:
        return "Fail"
    if auroc > warning:
        return "Warning"
    return "Pass"


def leakage_flag(pct: float, fail: float) -> str:
    if pct >= fail:
        return "Fail"
    if pct > 0:
        return "Warning"
    return "Pass"


def verdicts(df: pd.DataFrame, probe: tuple[float, float], leak_fail: float) -> pd.Series:
    out = []
    for _, row in df.iterrows():
        flags = [row[c] for c in INTEGRITY_FLAGS]
        flags.append(probe_flag(row["max_probe_auroc"], *probe))
        flags.append(leakage_flag(row["max_leaked_test_pct"], leak_fail))
        out.append(worst_flag(flags))
    return pd.Series(out, index=df.index)


def threshold_grid(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    n = len(df)
    for probe in PROBE_GRID:
        for leak_fail in LEAKAGE_GRID:
            v = verdicts(df, probe, leak_fail)
            counts = v.value_counts()
            n_pass = int(counts.get("Pass", 0))
            rows.append({
                "probe_warning": probe[0],
                "probe_fail": probe[1],
                "leakage_fail_pct": leak_fail,
                "is_shipped": probe == SHIPPED_PROBE and leak_fail == SHIPPED_LEAKAGE,
                "n_datasets": n,
                "n_pass": n_pass,
                "n_warning": int(counts.get("Warning", 0)),
                "n_fail": int(counts.get("Fail", 0)),
                "pass_pct": round(100 * n_pass / n, 1),
                "meets_C1": n_pass <= PASS_FRACTION_CEILING * n,
            })
    return pd.DataFrame(rows)


def subset_table(df: pd.DataFrame) -> pd.DataFrame:
    subsets = {
        "all datasets": df,
        f"excluding {GENERATED_SPLIT_COLLECTION} (splits generated from its own splitter)":
            df[df["collection"] != GENERATED_SPLIT_COLLECTION],
        f"excluding the six random-split {GENERATED_SPLIT_COLLECTION} datasets": df[
            ~df["dataset_name"].isin(MRNABENCH_RANDOM_SPLIT)
        ],
    }
    rows = []
    for label, sub in subsets.items():
        leak = sub["max_leaked_test_pct"]
        auroc = sub["max_probe_auroc"]
        v = verdicts(sub, SHIPPED_PROBE, SHIPPED_LEAKAGE)
        any_leak = int((leak > 0).sum())
        rows.append({
            "subset": label,
            "n_datasets": len(sub),
            "n_pass_every_check": int((v == "Pass").sum()),
            "median_strongest_probe_auroc": round(float(auroc.median()), 3),
            "n_probe_auroc_gt_0.7": int((auroc > 0.7).sum()),
            "n_any_leakage": any_leak,
            "pct_any_leakage": round(100 * any_leak / len(sub), 1),
            "median_leaked_test_pct": round(float(leak.median()), 2),
            "n_leak_ge_2pct": int((leak >= 2).sum()),
            "n_leak_gt_10pct": int((leak > 10).sum()),
            "n_leak_gt_50pct": int((leak > 50).sum()),
            "meets_C2": 100 * any_leak / len(sub) > LEAKAGE_PREVALENCE_FLOOR,
        })
    return pd.DataFrame(rows)


def boundary_proximity(df: pd.DataFrame) -> pd.DataFrame:
    boundaries = np.array(SHIPPED_PROBE)
    dist = df["max_probe_auroc"].apply(lambda a: float(np.min(np.abs(boundaries - a))))
    # Panel b ranks datasets by leakage, so that column travels with this table.
    out = df[["collection", "dataset_name", "max_probe_auroc", "strongest_probe",
              "max_leaked_test_pct"]].copy()
    out["distance_to_nearest_boundary"] = dist.round(4)
    for eps in (0.01, 0.02, 0.03):
        out[f"within_{eps}"] = dist <= eps
    return out.sort_values(
        ["distance_to_nearest_boundary", "collection", "dataset_name"],
        kind="mergesort",
    )


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("summary_csv", type=Path,
                        help="dataset_level_summary.csv published by dataset_audit")
    parser.add_argument("output_dir", type=Path, help="directory to write the tables to")
    return parser.parse_args(argv)


def main(argv=None) -> None:
    args = parse_args(argv)
    if not args.summary_csv.exists():
        sys.exit(f"missing {args.summary_csv}; run the dataset_audit pipeline first")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    df = load(args.summary_csv)

    grid = threshold_grid(df)
    grid.to_csv(args.output_dir / "threshold_grid.csv", index=False)

    subsets = subset_table(df)
    subsets.to_csv(args.output_dir / "split_provenance_sensitivity.csv", index=False)

    prox = boundary_proximity(df)
    prox.to_csv(args.output_dir / "boundary_proximity.csv", index=False)

    # The decision table: one row per criterion, with the range observed.
    decision = pd.DataFrame([
        {
            "criterion": "C1 datasets passing every check stay at or below 10% of the corpus",
            "observed": f"{grid['n_pass'].min()}-{grid['n_pass'].max()} of {len(df)} "
                        f"({grid['pass_pct'].min()}-{grid['pass_pct'].max()}%) over "
                        f"{len(grid)} threshold settings",
            "met": bool(grid["meets_C1"].all()),
        },
        {
            "criterion": "C2 share of datasets with any detected leakage stays above 50%",
            "observed": f"{subsets['pct_any_leakage'].min()}-{subsets['pct_any_leakage'].max()}% "
                        f"over {len(subsets)} subsets of the generated splits",
            "met": bool(subsets["meets_C2"].all()),
        },
        {
            "criterion": "reference: datasets receiving at least one Fail, over the grid",
            "observed": f"{grid['n_fail'].min()}-{grid['n_fail'].max()} of {len(df)}",
            "met": "n/a",
        },
        {
            "criterion": "reference: datasets within 0.02 AUROC of a probe flag boundary",
            "observed": f"{int(prox['within_0.02'].sum())} of {len(df)}",
            "met": "n/a",
        },
    ])
    decision.to_csv(args.output_dir / "supplementary_table_threshold_sensitivity.csv",
                    index=False)

    print(grid.to_string(index=False))
    print()
    print(subsets.to_string(index=False))
    print()
    print(decision.to_string(index=False))
    print()
    for eps in (0.01, 0.02, 0.03):
        print(f"within {eps} of a boundary: {int(prox[f'within_{eps}'].sum())} of {len(df)}")


if __name__ == "__main__":
    main()
