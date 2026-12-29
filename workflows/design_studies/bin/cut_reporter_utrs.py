#!/usr/bin/env python3
"""Cut the six mRNABench `mrl-sample-*` reporter libraries down to their variable UTR.

Each sequence (Sample et al., 2019) is a constant 25-nt leader, a variable 5' UTR
and a constant 780 nt of reporter from its start codon. In the five fixed-length
datasets 805 of 855 nt are shared, so any two sequences are at least 94%
identical and every held-out sequence clears the 90% leakage threshold, whether
or not its UTR is reused.

Writes, per dataset and split, a CSV whose `sequence` column is the UTR alone,
for `evaluate-splits`, and counts per held-out split the UTRs found in training
exactly or one substitution away. Stops if any sequence differs from the others
in its first 25 or last 780 nt, or if the 780 nt do not begin with ATG.
"""

from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path

LEADER = 25   # constant 5' leader
TAIL = 780    # constant reporter, from its start codon
DATASETS = (
    "mrl-sample-egfp-unmod", "mrl-sample-egfp-pseudo", "mrl-sample-egfp-m1pseudo",
    "mrl-sample-mcherry", "mrl-sample-designed", "mrl-sample-varying",
)
SPLITS = ("train", "val", "test")
HELD_OUT = ("val", "test")


def one_substitution_away(utr: str, train: set[str]) -> bool:
    """Whether some single-base substitution of `utr` is a training UTR."""
    for i, base in enumerate(utr):
        for other in "ACGT":
            if other != base and utr[:i] + other + utr[i + 1:] in train:
                return True
    return False


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets-dir", type=Path, required=True,
                    help="the curated split files, holding mRNABench/<dataset>_<split>.csv.gz")
    ap.add_argument("--utr-out", type=Path, required=True,
                    help="where to write <dataset>_<split>.csv, the UTRs alone")
    ap.add_argument("--table", type=Path, required=True, help="the per-split table to write")
    args = ap.parse_args()

    args.utr_out.mkdir(parents=True, exist_ok=True)
    rows = []
    for ds in DATASETS:
        seqs = {}
        for sp in SPLITS:
            with gzip.open(args.datasets_dir / "mRNABench" / f"{ds}_{sp}.csv.gz", "rt") as fh:
                seqs[sp] = [r["sequence"] for r in csv.DictReader(fh)]

        every = [s for sp in SPLITS for s in seqs[sp]]
        leaders = {s[:LEADER] for s in every}
        tails = {s[-TAIL:] for s in every}
        if len(leaders) != 1 or len(tails) != 1:
            raise SystemExit(f"{ds}: {len(leaders)} distinct leaders and {len(tails)} distinct "
                             f"tails across its splits; the cut assumes one of each")
        if not next(iter(tails)).startswith("ATG"):
            raise SystemExit(f"{ds}: the constant {TAIL} nt do not begin with ATG")

        utrs = {sp: [s[LEADER:len(s) - TAIL] for s in seqs[sp]] for sp in SPLITS}
        train = set(utrs["train"])
        for sp in SPLITS:
            with (args.utr_out / f"{ds}_{sp}.csv").open("w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["sequence"])
                w.writerows([u] for u in utrs[sp])
        for sp in HELD_OUT:
            exact = sum(u in train for u in utrs[sp])
            near = sum(u not in train and one_substitution_away(u, train) for u in utrs[sp])
            n = len(utrs[sp])
            rows.append({
                "dataset_name": ds,
                "held_out_split": sp,
                "held_out_n": n,
                "train_n": len(utrs["train"]),
                "constant_nt": LEADER + TAIL,
                "utr_nt_min": min(map(len, utrs[sp])),
                "utr_nt_max": max(map(len, utrs[sp])),
                "utr_in_train_n": exact,
                "utr_one_substitution_from_train_n": near,
                "utr_one_substitution_from_train_pct": 100.0 * near / n,
            })

    with args.table.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
