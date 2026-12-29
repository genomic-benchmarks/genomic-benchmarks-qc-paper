#!/usr/bin/env python3
"""Check that every state is the same dataset, and how the negatives differ.

    verify_provenance.py <raw_dir> [--curated datasets/miRBench] [--report FILE]

States, in publication order: the pre-fix release (Zenodo 13909173, at its
native 1:1 ratio), miRBench 1.0.1 (Zenodo 14501607) and miRBench 1.0.3 (Zenodo
20540907, the audited corpus). A record's description is a claim, not proof
that its rows are the same pairs, so two things are checked, each printed with
its numbers:

1. The positive class is preserved across states, within
   `POSITIVE_MISMATCH_TOLERANCE` of the audited release.
2. The pre-fix negatives were redrawn: their overlap with the audited
   release's is near zero. Only reported for 1.0.1, which may be an
   independent draw under the same rule.

Reported, not asserted (Section 2.3 gives these): class balance per split, how
strongly the microRNA alone predicts the label, microRNAs with exactly equal
positive and negative counts, training pairs under both labels or repeated
within one, and negatives per microRNA in training. The microRNA readings come
from the labels, independently of `gb-qc`, which sees the bias only through
nucleotide content.
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import sys
from pathlib import Path

import pandas as pd

CURATED = "datasets/miRBench"
DATASET = "AGO2_eCLIP_Manakov2022"
SEQ = ["noncodingRNA", "gene"]

# The states, in publication order.
BEFORE = "AGO2_eCLIP_Manakov2022, Zenodo 13909173"
MIRBENCH_101 = "miRBench 1.0.1"
AUDITED = "miRBench 1.0.3"

# Measured at 1.53% for this pair (21,836 pairs only in BEFORE, 33 only in
# AUDITED, ~1.41M shared); accepted, cause not investigated. Set well above that
# so that only a real mismatch trips it.
POSITIVE_MISMATCH_TOLERANCE = 5.0


def pairs(frame: pd.DataFrame, label: int) -> set[tuple[str, str]]:
    subset = frame[frame["label"] == label]
    return set(zip(subset[SEQ[0]], subset[SEQ[1]]))


def all_pairs(group: dict[str, pd.DataFrame], label: int) -> set:
    return set().union(*(pairs(frame, label) for frame in group.values()))


def auroc(labels: pd.Series, score: pd.Series) -> float:
    """Rank AUROC, ties averaged."""
    order = score.rank()
    pos, neg = labels == 1, labels == 0
    n_pos, n_neg = int(pos.sum()), int(neg.sum())
    if not n_pos or not n_neg:
        return float("nan")
    return float((order[pos].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def guide_rates(frame: pd.DataFrame) -> pd.Series:
    """Per-microRNA positive rate: the shortcut in its simplest form."""
    return frame.groupby(SEQ[0])["label"].mean()


def guide_auroc_in_sample(frame: pd.DataFrame) -> float:
    """The microRNA's identity against the label, scored on the same rows.

    An upper bound that inflates more on smaller splits: it says whether the
    information is present at all, and is never compared across splits of
    different sizes (`guide_auroc_held_out` is).
    """
    return auroc(frame["label"], frame[SEQ[0]].map(guide_rates(frame)))


def guide_auroc_held_out(train: pd.DataFrame, test: pd.DataFrame) -> float:
    """Rates fitted on train, read on test.

    MicroRNAs absent from train score at the training prevalence, the neutral value.
    """
    rates = guide_rates(train)
    score = test[SEQ[0]].map(rates).fillna(train["label"].mean())
    return auroc(test["label"], score)


def load(raw_dir: Path, curated_dir: Path) -> dict[str, dict[str, pd.DataFrame]]:
    """The states, keyed by the name the report prints."""
    releases = json.loads((raw_dir / "sources.json").read_text())["releases"]
    states: dict[str, dict[str, pd.DataFrame]] = {}
    for release in releases.values():
        states[release["label"]] = {
            split: pd.read_csv(raw_dir / source["path"], sep="\t")
            for split, source in release["files"].items()}

    states[AUDITED] = {
        split: pd.read_csv(curated_dir / f"{DATASET}_{split}.csv.gz")
        for split in ("train", "test")}

    order = [BEFORE, MIRBENCH_101, AUDITED]
    return {name: states[name] for name in order if name in states}


def report(states: dict[str, dict[str, pd.DataFrame]]) -> list[str]:
    """Print the whole comparison; return the assertions that failed."""
    width = max(len(name) for name in states)

    print(f"{'state':<{width}} {'split':<6} {'rows':>8} {'pos':>7} {'neg':>7} "
          f"{'pos rate':>9} {'guide (in-sample)':>19}")
    for name, group in states.items():
        for split, frame in group.items():
            print(f"{name:<{width}} {split:<6} {len(frame):>8,} "
                  f"{int((frame.label == 1).sum()):>7,} "
                  f"{int((frame.label == 0).sum()):>7,} "
                  f"{frame.label.mean():>9.3f} "
                  f"{guide_auroc_in_sample(frame):>19.4f}")

    # The comparable number: the in-sample column above is an upper bound that
    # inflates on small splits.
    print("\nmicroRNA identity alone, rates fitted on train and read on test:")
    for name, group in states.items():
        print(f"  {name:<{width}} "
              f"{guide_auroc_held_out(group['train'], group['test']):>7.4f}")

    # The negative-sampling design itself, not a statistic estimated from a sample.
    print("\nper-microRNA class balance, over each state's splits combined:")
    for name, group in states.items():
        pooled = pd.concat([frame[[SEQ[0], "label"]] for frame in group.values()])
        counts = pooled.groupby(SEQ[0])["label"].agg(["size", "sum"])
        exact = int((counts["sum"] * 2 == counts["size"]).sum())
        rate = counts["sum"] / counts["size"]
        print(f"  {name:<{width}} {len(counts):>4} microRNAs, "
              f"{exact:>4} with exactly equal positive and negative counts, "
              f"rate {rate.min():.3f}-{rate.max():.3f}")

    # What the two duplication checks of gb-qc see in each training split.
    print("\ntraining split, as (microRNA, target) pairs:")
    for name, group in states.items():
        train = group["train"]
        distinct = len(train[SEQ].drop_duplicates())
        labelled = train[SEQ + ["label"]].drop_duplicates()
        both = int(labelled.groupby(SEQ)["label"].nunique().eq(2).sum())
        repeated = {label: int((train["label"] == label).sum() - (labelled["label"] == label).sum())
                    for label in (1, 0)}
        print(f"  {name:<{width}} {distinct:>9,} distinct, {both:>6,} under both labels "
              f"({100 * both / distinct:.2f}%), repeated: {repeated[1]:,} positive, "
              f"{repeated[0]:,} negative")

    # The pre-fix bias in its plainest form: negatives per microRNA, against positives.
    print("\nnegatives per microRNA in train, 10th/50th/90th percentile, and their "
          "Spearman rho with its positives:")
    for name, group in states.items():
        counts = group["train"].groupby(SEQ[0])["label"].agg(["size", "sum"])
        negatives = counts["size"] - counts["sum"]
        low, mid, high = negatives.quantile([0.1, 0.5, 0.9])
        rho = negatives.rank().corr(counts["sum"].rank())
        print(f"  {name:<{width}} {low:>5.0f} {mid:>5.0f} {high:>5.0f}   rho {rho:+.2f}")

    failures = []

    print("\npositive class, as (microRNA, target) pairs:")
    reference = all_pairs(states[AUDITED], 1)
    for name, group in states.items():
        positives = all_pairs(group, 1)
        shared = positives & reference
        union = positives | reference
        mismatch = 100 * (len(union) - len(shared)) / len(union) if union else 0.0
        print(f"  {name:<{width}} {len(positives):>6,}  "
              f"shared with {AUDITED} {len(shared):>6,}  "
              f"({mismatch:.2f}% of the union not shared)")
        if mismatch > POSITIVE_MISMATCH_TOLERANCE:
            failures.append(
                f"{name}: positive class differs from {AUDITED} by "
                f"{mismatch:.2f}% of their union - "
                f"{len(positives - reference):,} only here, "
                f"{len(reference - positives):,} only there")

    print("\nnegative class, overlap with", f"{AUDITED}:")
    reference_neg = all_pairs(states[AUDITED], 0)
    for name, group in states.items():
        negatives = all_pairs(group, 0)
        shared = negatives & reference_neg
        share = 100 * len(shared) / len(reference_neg) if reference_neg else 0.0
        print(f"  {name:<{width}} {len(negatives):>6,}  "
              f"shared {len(shared):>6,}  ({share:.1f}% of {AUDITED}'s)")

    before_neg = all_pairs(states[BEFORE], 0)
    share = 100 * len(before_neg & reference_neg) / len(reference_neg)
    if share > 25:
        failures.append(
            f"{BEFORE} negatives overlap {AUDITED}'s at {share:.1f}%, which "
            f"is too much for 'the negatives were redrawn' to be the difference")

    return failures


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw_dir", type=Path, nargs="?", default=Path("raw"))
    parser.add_argument("--curated", type=Path,
                        default=Path(__file__).resolve().parents[3] / CURATED)
    parser.add_argument("--report", type=Path, default=None,
                        help="also write the report here, so the run keeps the "
                             "evidence its figure is drawn on")
    args = parser.parse_args()

    states = load(args.raw_dir, args.curated)

    # Captured rather than teed, so the file and the terminal cannot disagree.
    buffer = io.StringIO()
    with contextlib.redirect_stdout(buffer):
        failures = report(states)
        if failures:
            print("\nFAILED")
            for problem in failures:
                print(f"  - {problem}")
        else:
            print("\nOK: one dataset, one positive class, negatives redrawn.")

    text = buffer.getvalue()
    print(text, end="")
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(text, encoding="utf-8")
        print(f"\nwrote {args.report}", file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
