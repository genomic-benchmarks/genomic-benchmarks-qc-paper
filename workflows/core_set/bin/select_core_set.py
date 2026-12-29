#!/usr/bin/env python3
"""
Select the Core Set: a small, diverse subset of audited datasets that no check
flagged Fail and that no model over the checks' own features solves.

THE RULE, AND WHICH HALF OF IT PREDATES THE RESULTS
---------------------------------------------------
A dataset is *eligible* when two things hold. genomic-benchmarks-qc returned no
`Fail` on any of the ten checks, in any split it defines (the nine
class-distribution checks) or any train-versus-held-out split pair (the leakage
scan), and no `Warning` on `Sequence Duplications within Labels` either; and a
model handed the features of the four per-sequence probe checks at once still does
not recover the label, at a held-out AUROC below --max-joint-auroc.

`Warning` is otherwise tolerated: demanding Pass everywhere leaves a pool too
small and too lopsided to cover the corpus (see the funnel table this script
writes). The exception is the one integrity check with a Warning band - `Unique
bases` and `Duplicate Sequences between Labels` return only Pass or Fail - where
a Warning means that some sequence occurs twice within a class at all. Requiring
Pass on it lets the set be described as holding no duplicated sequence, within a
class or between classes.

The second half is not a refinement of the first. Each check is a single feature
read on its own, so a dataset can pass all ten and still be separated by two of
them together - a benchmark whose score says nothing about the biology it names.

**The two halves were fixed at different times, and it matters which.** The
ten-check half was written before any result was read, per the convention in
../design_studies/README.md, with two exceptions: requiring Pass on `Sequence
Duplications within Labels`, and the stopping rule of the selection (SELECTION
AMONG THE ELIGIBLE). The joint half is an amendment, added after the audit and
the corpus-arm run that depends on it: on this corpus three datasets clear the
first half of the rule and are recovered jointly at 0.80 or above, one at 0.882.
A threshold chosen after seeing the values it is applied to deserves to be
distrusted, so THE JOINT GATE below sets out what this one was chosen to do.

The gates are applied in this order, so that each dataset's exclusion reason is
the first rule it broke rather than an unordered set:

  1. evaluable     - defines the reference split and was scanned for leakage.
                     Without both, the remaining gates cannot be tested at all,
                     and an untested dataset must not pass by default.
  2. integrity     - no Fail on `Unique bases` or `Duplicate Sequences between
                     Labels`, defects that admit no biological reading, and a
                     Pass on `Sequence Duplications within Labels`: no sequence
                     occurs twice within a class.
  3. leakage       - no Fail on the leakage scan (< 2% of held-out sequences
                     with a >=90%-identity match in training).
  4. separability  - no Fail on any of the six single-feature probes, i.e. the
                     strongest probe recovers the label at AUROC <=
                     --max-probe-auroc (default 0.7, the tool's Fail threshold)
                     in every split.
  5. joint         - the joint QC-feature model recovers the label at held-out
                     AUROC < --max-joint-auroc (default 0.80) on every held-out
                     split. The number is read, not computed here, from
                     joint_checks's corpus arm
                     (corpus_arm/tables/baseline_results.csv), which fits one
                     gradient-boosted model per dataset over the features of the
                     four per-sequence probe checks - length, GC, and mono- and
                     dinucleotide frequency - and nothing else.

Checks are read across *every* split, not only the reference one: a Core Set has
to hold at evaluation time too, so a Fail anywhere disqualifies.

`Unknown` is not a Fail and does not disqualify - the check could not be scored,
usually because a class sits under the tool's sequence floor. The count is
carried into the output tables so an unscored check is never mistaken for a
passed one.

THE JOINT GATE, AND THE FOUR THINGS ABOUT IT THAT ARE EASY TO GET WRONG
----------------------------------------------------------------------
**Where 0.80 comes from.** It is the audited corpus's median joint AUROC under a
fit that also read the two per-position blocks (0.798), rounded - not the median
of this fit, which is 0.738 over the 92 datasets the baseline models. It is a
fixed ceiling, chosen after the values were known. At 0.75 the eligible pool is
22 datasets over six collections and at 0.70 it is 13 over five, against 25 over
six at 0.80.

Two of the seven collections are the authors' own, so the direction the threshold
favours is worth stating. Both author-owned datasets in the set clear 0.80 -
`AGO2_eCLIP_Manakov2022` at 0.671 and `drosophila_enhancers_stark` at 0.697 - and
both also clear 0.70. `AGO2_CLASH_Hejret2023` (0.734) is eligible at 0.80 and 0.75
but not at 0.70.

**The comparison is strict, where the probe gate's is not.** 0.7 is the tool's own
Fail boundary and the tool calls a probe AUROC of exactly 0.7 a Pass, so the
separability gate admits it. The joint requirement is to be *below* 0.80, so a
dataset sitting exactly on it is excluded. No dataset in this corpus sits on
either boundary; the conventions are written down because a later corpus may.

**A subsampled joint value is a lower bound, and for admission a lower bound is
the anticonservative direction.** The corpus arm subsamples a training pool that
would exceed its cell budget, which can only cost AUROC, so what it reports is a
floor. Its position window cap does not: the model reads no per-position feature,
and length and composition are counted over the whole sequence. A dataset
admitted on a floor of 0.79 might be a 0.83, so the affected values are marked in
every table this script writes. The same floor is sound evidence for *exclusion*,
which can only get stronger.

**The gate is skipped, loudly, when no joint table is supplied - and the pipeline
never supplies nothing.** workflows/core_set requires the corpus arm's
`corpus_arm/tables/baseline_results.csv` and refuses to start without it. This
script is more permissive on purpose: run by hand with no --joint-baseline it
still writes a Core Set, and the funnel row, the text summary and a line on
stderr all say that the joint gate was not applied.

SELECTION AMONG THE ELIGIBLE
----------------------------
Eligibility is a filter, not a ranking, so the choice between eligible datasets is
about coverage. Datasets are picked one at a time, each time taking the one that
adds most to the spread of the set over the eight facets in FACETS (task category,
molecule, task type, collection x task category, size stratum, sequence-length
stratum, collection, species). The gain is a diminishing return - `weight / (1 + n
already selected sharing that facet value)` - rather than a "new value or not"
indicator, so a facet the set already covers still pulls, just less.

--target-size is an upper limit: the selection stops early when the pick it would
make next holds no facet value the set lacks. On the published inputs that does
not bind - the tenth pick adds a species the set lacks.

Ties are broken on the fewest checks flagged on the reference split, then on the
larger test split, then on the lower leakage, and finally on name, so the
selection is deterministic (see tie_break_key for why these terms). At most
--max-per-collection datasets are taken from any one collection, which stops the
largest collection from filling the set with near-duplicates.

Usage:
    select_core_set.py <dataset_level_summary_csv> <combined_classes_csv>
                       <combined_splits_csv> <output_dir>
                       [--joint-baseline baseline_results.csv]
                       [--target-size 10] [--max-per-collection 2]
                       [--max-probe-auroc 0.7] [--max-joint-auroc 0.8]
                       [--reference-split train]

Outputs (in <output_dir>):
    core_set.csv                 the selected (collection, dataset) pairs, in
                                 selection order, with the numbers behind each
    core_set_candidates.csv      every audited dataset with each gate's verdict
                                 and, where it was dropped, the gate that did it
    core_set_criteria.csv        the funnel: datasets in, removed, out per gate
    core_set_selection_trace.csv one row per pick: gain, facets it added
    core_set_summary.txt         the same, human-readable
"""

import sys
import argparse
from pathlib import Path

import pandas as pd
import numpy as np

from check_names import canonicalize


# The three checks that assert something no biological reading can excuse: a
# sequence carrying two labels, an alphabet only one class uses, a class padded
# out with copies of the same sequence.
INTEGRITY_CHECKS = [
    "Unique bases",
    "Duplicate Sequences between Labels",
    "Sequence Duplications within Labels",
]

# The six checks that train a single-feature classifier and report an AUROC.
# Must stay in sync with PROBE_CHECKS in build_audit_summary.py.
PROBE_CHECKS = [
    "Sequence lengths",
    "Per sequence GC content",
    "Per sequence nucleotide content",
    "Per sequence dinucleotide content",
    "Per position nucleotide content",
    "Per position reversed nucleotide content",
]

LEAKAGE_CHECK = "Data Leakage"
LEAKAGE_DISPLAY_NAME = "Split leakage"

# Which fitted arm of the corpus arm's results the joint gate reads. A regression
# dataset is modelled there both ways, and the regressor arm's AUROC is a
# different quantity from the one the probe checks report.
JOINT_ARM = "classifier"

# What makes a joint AUROC a floor rather than a measurement, and the words the
# tables give for it. A property of the fit, so it holds for every held-out split
# of a dataset at once.
JOINT_LOWER_BOUND_REASONS = {
    "subsampled": "training pool subsampled",
}

# Written for every audited dataset whether or not a joint table was supplied: a
# reader tests whether they hold a number, never whether they exist.
JOINT_COLUMNS = [
    "joint_auroc", "joint_auroc_lo", "joint_auroc_hi", "joint_auroc_split",
    "joint_n_held_out", "joint_auroc_is_lower_bound", "joint_auroc_caveat",
    "n_test", "joint_auroc_test",
]

# The split whose size the tie-break reads: every dataset the corpus arm models
# has one, and a leaderboard score is reported on it.
TEST_SPLIT = "test"

FLAG_RANK = {"Pass": 0, "Warning": 1, "Fail": 2}
FLAG_ORDER = ["Pass", "Warning", "Fail"]
UNKNOWN_FLAG = "Unknown"

# Gates, in the order they are applied. The first one a dataset breaks is the
# reason recorded for it, so the funnel adds up: every excluded dataset is
# counted against exactly one gate.
GATES = [
    ("evaluable", "Defines the reference split and was scanned for leakage"),
    ("integrity", "No Fail on unique bases or duplicates between labels; no duplicate within a label"),
    ("leakage", "No Fail on the train-test leakage scan"),
    ("separability", "No Fail on any single-feature probe"),
    ("joint", "The QC features jointly do not recover the label"),
]

# Facets the selection spreads over, with the weight each carries in the gain.
# Task category leads because it is the axis a benchmark suite is read along;
# molecule and task type decide which models can be run at all; size and length
# decide what a run costs; collection and species broaden a tie.
FACETS = [
    ("task_category", 3.0),
    ("molecular_level", 2.0),
    ("task_type", 2.0),
    # Collection and task category as one value. Two datasets sharing both were
    # almost always built by the same procedure, so a second adds far less than
    # its separate facet values suggest; faceting on the pair lets the diminishing
    # return say so, without a special-case rule for siblings.
    ("task_family", 1.5),
    ("size_stratum", 1.5),
    ("length_stratum", 1.5),
    ("collection", 1.0),
    ("species", 1.0),
]

# Training-set size bands, cut at powers of ten rather than at quantiles of this
# corpus, so a dataset's band does not move when the corpus grows.
SIZE_BANDS = [
    (10_000, "small (<10k)"),
    (100_000, "medium (10k-100k)"),
    (np.inf, "large (>=100k)"),
]

# Sequence-length bands, on the longest sequence in the dataset. 200 nt fits any
# architecture; 1 kb is where context windows start to bind.
LENGTH_BANDS = [
    (200, "short (<=200 nt)"),
    (1_000, "medium (201-1,000 nt)"),
    (np.inf, "long (>1,000 nt)"),
]

MISSING_FACET = "unspecified"

# Columns dataset_level_summary.csv computes on the reference split only. This
# script recomputes each over every split, so the reference-split copy is dropped
# on the way in rather than left under a near-identical name.
RECOMPUTED_COLUMNS = [
    "strongest_probe",
    "max_leaked_test_pct",
    "max_leaked_train_pct",
    "worst_leakage_comparison",
    "n_split_comparisons",
]


def band(value, bands):
    """Label of the first band whose upper bound `value` falls under."""
    if pd.isna(value):
        return MISSING_FACET
    for upper, label in bands:
        if value < upper:
            return label
    return bands[-1][1]


def per_dataset_check_flags(classes):
    """Worst flag each dataset received on each check, over every split it defines.

    The audit rollups summarize class checks on the reference split and the Core
    Set rule is over all of them, so this is computed here. Unknown never
    outranks a verdict, matching `worst_flag` in build_audit_summary.py.
    """
    def worst(flags):
        verdicts = [f for f in flags if f in FLAG_RANK]
        if verdicts:
            return max(verdicts, key=lambda f: FLAG_RANK[f])
        return UNKNOWN_FLAG if any(f == UNKNOWN_FLAG for f in flags) else np.nan

    worst_flags = (
        classes.groupby(["collection", "dataset_name", "check"])["flag"]
        .apply(lambda s: worst(list(s)))
        .unstack()
    )
    return worst_flags


def per_dataset_probe(classes):
    """Strongest single-feature probe per dataset, over every split and check."""
    probes = classes[classes["check"].isin(PROBE_CHECKS) & classes["au_roc"].notna()]
    if probes.empty:
        return pd.DataFrame(columns=["max_probe_auroc_any_split", "strongest_probe",
                                     "strongest_probe_split"])
    strongest = probes.loc[probes.groupby(["collection", "dataset_name"])["au_roc"].idxmax()]
    strongest = strongest.set_index(["collection", "dataset_name"])[["au_roc", "check", "split"]]
    strongest.columns = ["max_probe_auroc_any_split", "strongest_probe", "strongest_probe_split"]
    return strongest


def per_dataset_leakage(splits):
    """Worst leakage flag and percentage per dataset, over every split pair."""
    pairs = splits[splits["check"] == LEAKAGE_CHECK].copy()
    if pairs.empty:
        return pd.DataFrame(columns=["leakage_flag", "max_leaked_test_pct",
                                     "n_split_comparisons"])
    pairs["percentage_of_leaked_queries"] = (
        pairs["percentage_of_leaked_queries"].astype(str).str.rstrip("%")
        .replace({"nan": np.nan}).astype(float)
    )
    grouped = pairs.groupby(["collection", "dataset_name"])
    return pd.DataFrame({
        "leakage_flag": grouped["flag"].apply(
            lambda s: max((f for f in s if f in FLAG_RANK),
                          key=lambda f: FLAG_RANK[f], default=UNKNOWN_FLAG)),
        "max_leaked_test_pct": grouped["percentage_of_leaked_queries"].max(),
        "n_split_comparisons": grouped.size(),
    })


def per_dataset_joint(baseline):
    """Joint QC-feature AUROC per dataset, and whether the value is a lower bound.

    Read from the corpus arm's `baseline_results.csv` rather than recomputed:
    fitting the model is CPU-hours per dataset and it already ran. The value taken
    is the *highest* over the dataset's held-out splits - worst case over every
    split, the convention every other gate here uses.
    """
    rows = baseline[(baseline["model"] == JOINT_ARM) & baseline["auroc"].notna()]
    if rows.empty:
        return pd.DataFrame(columns=JOINT_COLUMNS)

    grouped = rows.groupby(["collection", "dataset_name"])
    hardest = rows.loc[grouped["auroc"].idxmax()].set_index(["collection", "dataset_name"])
    joint = pd.DataFrame({
        "joint_auroc": hardest["auroc"],
        "joint_auroc_lo": hardest["auroc_lo"],
        "joint_auroc_hi": hardest["auroc_hi"],
        "joint_auroc_split": hardest["split"],
        "joint_n_held_out": hardest["n"],
    })

    reasons = pd.DataFrame({
        phrase: grouped[column].any()
        for column, phrase in JOINT_LOWER_BOUND_REASONS.items()
        if column in rows.columns
    })
    joint["joint_auroc_caveat"] = (
        reasons.apply(lambda row: "; ".join(phrase for phrase, hit in row.items() if hit),
                      axis=1)
        if not reasons.empty else "")
    joint["joint_auroc_is_lower_bound"] = joint["joint_auroc_caveat"].ne("")
    # Test-split sequences the arm scored, for the tie-break. Only the training
    # pool is ever subsampled, so this is the whole split.
    test_rows = rows[rows["split"] == TEST_SPLIT].set_index(["collection", "dataset_name"])
    joint["n_test"] = test_rows["n"].reindex(joint.index)
    # The test split's own AUROC, read by the summary's median over the selected
    # datasets; `joint_auroc` is the highest over every held-out split.
    joint["joint_auroc_test"] = test_rows["auroc"].reindex(joint.index)
    return joint[JOINT_COLUMNS]


def build_candidates(summary, classes, splits, joint, reference_split, max_probe_auroc,
                     max_joint_auroc):
    """One row per audited dataset: facets, measurements, each gate's verdict and
    the gate that excluded it.

    Restricted to the datasets in `summary`, so running the audit on a subset of
    collections selects from that subset rather than from whatever the combined QC
    tables happen to contain.
    """
    audited = summary.set_index(["collection", "dataset_name"]).index
    classes = classes[
        pd.MultiIndex.from_frame(classes[["collection", "dataset_name"]]).isin(audited)
    ]
    splits = splits[
        pd.MultiIndex.from_frame(splits[["collection", "dataset_name"]]).isin(audited)
    ]

    flags = per_dataset_check_flags(classes).reindex(audited)
    probe = per_dataset_probe(classes).reindex(audited)
    leakage = per_dataset_leakage(splits).reindex(audited)

    candidates = summary.set_index(["collection", "dataset_name"]).copy()
    # Recomputed above over every split; the reference-split copies are dropped
    # rather than left alongside under a near-identical name.
    candidates = candidates.drop(columns=[c for c in RECOMPUTED_COLUMNS
                                          if c in candidates.columns])
    candidates = candidates.join(probe).join(leakage)

    # Reindexed rather than joined, so a dataset the corpus arm never modelled gets
    # an empty cell instead of vanishing, and the columns exist in the same order
    # whether or not a table was supplied.
    for column in JOINT_COLUMNS:
        candidates[column] = (joint[column].reindex(candidates.index)
                              if joint is not None and column in joint.columns else np.nan)
    # Re-derived from the caveat rather than kept from the reindex, which leaves
    # NaN where the corpus arm never modelled a dataset: "not a lower bound" is the
    # true statement about a dataset with no value to bound.
    candidates["joint_auroc_caveat"] = candidates["joint_auroc_caveat"].fillna("")
    candidates["joint_auroc_is_lower_bound"] = candidates["joint_auroc_caveat"].ne("")

    for check in INTEGRITY_CHECKS + PROBE_CHECKS:
        column = f"flag(any split): {check}"
        candidates[column] = flags[check] if check in flags.columns else np.nan
    candidates[f"flag(any split): {LEAKAGE_DISPLAY_NAME}"] = candidates["leakage_flag"]

    all_flag_columns = [f"flag(any split): {c}"
                        for c in INTEGRITY_CHECKS + PROBE_CHECKS + [LEAKAGE_DISPLAY_NAME]]
    candidates["n_checks_failed_any_split"] = candidates[all_flag_columns].eq("Fail").sum(axis=1)
    candidates["n_checks_flagged_any_split"] = (
        candidates[all_flag_columns].isin(["Warning", "Fail"]).sum(axis=1))
    candidates["n_checks_unknown_any_split"] = (
        candidates[all_flag_columns].eq(UNKNOWN_FLAG).sum(axis=1))
    # The same count on the reference split alone, from dataset_level_summary.csv,
    # whose leakage flag is already the worst over every train-versus-held-out pair.
    # The tie-break reads this one (tie_break_key).
    reference_flag_columns = [f"flag: {c}"
                              for c in INTEGRITY_CHECKS + PROBE_CHECKS + [LEAKAGE_DISPLAY_NAME]]
    candidates["n_checks_flagged_reference"] = (
        candidates[reference_flag_columns].isin(["Warning", "Fail"]).sum(axis=1))
    candidates["failed_checks"] = candidates[all_flag_columns].apply(
        lambda row: "; ".join(
            column.split(": ", 1)[1] for column, flag in row.items() if flag == "Fail"),
        axis=1,
    )

    candidates["size_stratum"] = candidates["train_size"].apply(band, bands=SIZE_BANDS)
    candidates["length_stratum"] = candidates["max_seq_length"].apply(band, bands=LENGTH_BANDS)
    candidates = candidates.reset_index()
    candidates["task_family"] = (
        candidates["collection"] + " / " + candidates["task_category"].fillna(MISSING_FACET))
    candidates = candidates.set_index(["collection", "dataset_name"])
    for facet, _ in FACETS:
        if facet in candidates.columns:
            candidates[facet] = candidates[facet].fillna(MISSING_FACET).replace("", MISSING_FACET)

    integrity_columns = [f"flag(any split): {c}" for c in INTEGRITY_CHECKS]
    probe_columns = [f"flag(any split): {c}" for c in PROBE_CHECKS]

    candidates["gate: evaluable"] = (
        candidates["reference_split"].eq(reference_split)
        & candidates["leakage_flag"].notna()
    )
    candidates["gate: integrity"] = (
        ~candidates[integrity_columns].eq("Fail").any(axis=1)
        & candidates["flag(any split): Sequence Duplications within Labels"].eq("Pass")
    )
    candidates["gate: leakage"] = ~candidates["leakage_flag"].eq("Fail")
    # Both halves of the same statement: the tool's own Fail flag, and the AUROC
    # ceiling it was set from. A tightened --max-probe-auroc acts on the second.
    candidates["gate: separability"] = (
        ~candidates[probe_columns].eq("Fail").any(axis=1)
        & ~candidates["max_probe_auroc_any_split"].gt(max_probe_auroc)
    )

    # Strict, unlike the probe gate above: 0.7 is the tool's Fail boundary and a
    # probe at exactly 0.7 is a Pass, while the joint requirement is to stay below
    # its ceiling. A dataset the QC-feature baseline was never fit on fails here
    # rather than passing by default, as under `evaluable`.
    #
    # When no joint table was supplied the gate cannot be tested at all, so it
    # passes everything and says so everywhere it is written.
    candidates["gate: joint"] = (
        candidates["joint_auroc"].lt(max_joint_auroc)
        if candidates["joint_auroc"].notna().any() else True
    )

    gate_columns = [f"gate: {name}" for name, _ in GATES]
    candidates["eligible"] = candidates[gate_columns].all(axis=1)
    candidates["excluded_by"] = candidates[gate_columns].apply(
        lambda row: next((name for name, _ in GATES if not row[f"gate: {name}"]), ""),
        axis=1,
    )
    return candidates.reset_index()


def tie_break_key(row):
    """Tie-break among equally eligible datasets: fewest checks flagged on the
    reference split, then the larger test split, then the lower leakage, then name.

    Flags are counted on the reference split because every dataset is scored
    there. A held-out split with a class under the tool's sequence floor returns
    Unknown, so a count over every split would favour the dataset whose held-out
    splits went unscored. The test-split size comes next because a larger test
    split narrows the interval on any score reported on it. The first pick is
    decided here alone: every facet value is new to an empty set, so every
    candidate has the same gain.

    Deliberately not a function of the joint AUROC, the sharpest difficulty
    measure available here. Ordering the survivors by how hard they are would turn
    the Core Set into a difficulty ranking, and would do it invisibly.
    """
    return (
        int(row["n_checks_flagged_reference"]),
        -float(row["n_test"]) if pd.notna(row["n_test"]) else 0.0,
        float(row["max_leaked_test_pct"]) if pd.notna(row["max_leaked_test_pct"]) else 100.0,
        str(row["collection"]),
        str(row["dataset_name"]),
    )


def facet_gain(row, coverage):
    """How much spread this dataset adds, and which facet values it is first on.

    Diminishing returns: a facet value already held by k selected datasets is
    worth weight / (1 + k) rather than nothing, so coverage keeps steering the
    choice after every value has been hit once.
    """
    gain, new_values = 0.0, []
    for facet, weight in FACETS:
        value = row.get(facet, MISSING_FACET)
        held = coverage[facet].get(value, 0)
        gain += weight / (1 + held)
        if held == 0:
            new_values.append(f"{facet}={value}")
    return round(gain, 9), new_values


def select_core_set(candidates, target_size, max_per_collection):
    """Greedy facet-coverage selection over the eligible datasets.

    Returns (selected rows in pick order, trace rows).
    """
    pool = candidates[candidates["eligible"]].copy()
    capacity = max_per_collection * pool["collection"].nunique()
    if target_size > capacity:
        raise SystemExit(
            f"Cannot select {target_size} datasets: {pool['collection'].nunique()} "
            f"collections have eligible datasets and at most {max_per_collection} may be "
            f"taken from each, so the ceiling is {capacity}. Raise --max-per-collection "
            f"or lower --target-size."
        )

    coverage = {facet: {} for facet, _ in FACETS}
    per_collection = {}
    selected, trace = [], []
    stopped_on_coverage = False

    while len(selected) < target_size:
        room = pool[
            ~pool.index.isin([row.name for row in selected])
            & pool["collection"].map(lambda c: per_collection.get(c, 0) < max_per_collection)
        ]
        if room.empty:
            break

        scored = []
        for _, row in room.iterrows():
            gain, new_values = facet_gain(row, coverage)
            scored.append((-gain, tie_break_key(row), row.name, gain, new_values))
        scored.sort(key=lambda entry: (entry[0], entry[1]))
        _, _, index, gain, new_values = scored[0]
        # Coverage is the only reason a dataset is picked, so a pick holding no facet
        # value the set lacks is not made and the set stops short of target_size.
        if not new_values:
            stopped_on_coverage = True
            break
        # The best candidate not taken, so the trace shows what the pick was made
        # against.
        runner_up = pool.loc[scored[1][2]] if len(scored) > 1 else None

        row = pool.loc[index]
        selected.append(row)
        per_collection[row["collection"]] = per_collection.get(row["collection"], 0) + 1
        for facet, _ in FACETS:
            value = row.get(facet, MISSING_FACET)
            coverage[facet][value] = coverage[facet].get(value, 0) + 1

        trace.append({
            "step": len(selected),
            "collection": row["collection"],
            "dataset_name": row["dataset_name"],
            "facet_gain": round(gain, 3),
            "n_facets_first_covered": len(new_values),
            "facets_first_covered": "; ".join(new_values),
            # The tie-break's terms, in its order (tie_break_key).
            "n_checks_flagged_reference": row["n_checks_flagged_reference"],
            "n_test": row["n_test"],
            "max_leaked_test_pct": row["max_leaked_test_pct"],
            "runner_up": (f"{runner_up['collection']}/{runner_up['dataset_name']}"
                          if runner_up is not None else ""),
            "runner_up_gain": round(-scored[1][0], 3) if len(scored) > 1 else np.nan,
        })

    if stopped_on_coverage:
        print(f"Stopped at {len(selected)} of at most {target_size}: the next pick would "
              f"hold no facet value the set lacks", file=sys.stderr)
    elif len(selected) < target_size:
        print(f"Warning: asked for {target_size} datasets, the eligible pool and the "
              f"per-collection cap allow only {len(selected)}", file=sys.stderr)

    return pd.DataFrame(selected), pd.DataFrame(trace)


def joint_gate_applied(candidates):
    """Whether any joint AUROC was supplied for the gate to be tested against."""
    return bool(candidates["joint_auroc"].notna().any())


def build_criteria_table(candidates, reference_split, max_probe_auroc, max_joint_auroc,
                         target_size, max_per_collection):
    """The funnel: how many datasets each gate removed, in the order applied."""
    applied = joint_gate_applied(candidates)
    descriptions = dict(GATES)
    thresholds = {
        "evaluable": f"reference split = '{reference_split}', leakage scan present",
        "integrity": "flag != Fail in any split; within labels flag == Pass",
        "leakage": "flag != Fail in any split pair (< 2% of held-out sequences)",
        "separability": f"strongest-probe AUROC <= {max_probe_auroc} in every split",
        "joint": (f"joint QC-feature AUROC < {max_joint_auroc} on every held-out split"
                  if applied else "NOT APPLIED: no corpus-arm results supplied"),
    }

    rows, surviving = [], candidates.copy()
    for name, _ in GATES:
        removed = surviving[~surviving[f"gate: {name}"]]
        surviving = surviving[surviving[f"gate: {name}"]]
        rows.append({
            "step": len(rows) + 1,
            "criterion": name,
            "requirement": descriptions[name],
            "threshold": thresholds[name],
            "n_in": len(removed) + len(surviving),
            "n_removed": len(removed),
            "n_out": len(surviving),
            "note": "",
        })
    n_selected = int(candidates["selected"].sum())
    rows.append({
        "step": len(rows) + 1,
        "criterion": "diversity selection",
        "requirement": f"greedy facet coverage, at most {max_per_collection} per collection",
        "threshold": f"at most {target_size}; stop when a pick adds no new facet value",
        "n_in": len(surviving),
        "n_removed": len(surviving) - n_selected,
        "n_out": n_selected,
        "note": "",
    })

    criteria = pd.DataFrame(rows)
    criteria.loc[criteria["criterion"] == "joint", "note"] = joint_gate_note(
        candidates, applied)
    return criteria


def joint_gate_note(candidates, applied):
    """The caveat the joint gate carries into the funnel file.

    A floor admitted is a floor believed, so the count of admitted lower bounds
    goes where the criterion is recorded.
    """
    if not applied:
        return ("Re-run with --joint-baseline pointed at the corpus arm's "
                "tables/baseline_results.csv: this Core Set was selected on the ten "
                "checks read one at a time, which is the criterion the joint gate "
                "exists to retire. workflows/core_set passes it always; only a "
                "by-hand run can land here.")

    modelled = candidates[candidates["joint_auroc"].notna()]
    admitted = candidates[candidates["eligible"]]
    note = (
        f"{int(admitted['joint_auroc_is_lower_bound'].sum())} of the {len(admitted)} "
        f"admitted joint values are lower bounds (training pool subsampled), which "
        f"for admission is the anticonservative direction; "
        f"{int(modelled['joint_auroc_is_lower_bound'].sum())} of the {len(modelled)} "
        f"modelled datasets carry one."
    )
    # Counted among the datasets that reach this gate, not among all audited ones:
    # one skipped because it was never evaluable is already out at step 1, and
    # reporting it here would credit this gate with another's exclusion.
    reached = candidates[[f"gate: {name}" for name, _ in GATES if name != "joint"]].all(axis=1)
    untested = int((reached & candidates["joint_auroc"].isna()).sum())
    if untested:
        note += (f" {untested} dataset{'s' if untested != 1 else ''} clean on the ten checks "
                 f"{'have' if untested != 1 else 'has'} no joint QC-feature AUROC at all and "
                 f"{'are' if untested != 1 else 'is'} excluded here rather than admitted "
                 f"untested.")
    return note


CORE_SET_COLUMNS = [
    "selection_rank", "collection", "dataset_name",
    "task_category", "molecular_level", "task_type", "species",
    "train_size", "total_size", "min_seq_length", "max_seq_length",
    "size_stratum", "length_stratum",
    "max_probe_auroc_any_split", "strongest_probe", "strongest_probe_split",
    "joint_auroc", "joint_auroc_lo", "joint_auroc_hi", "joint_n_held_out",
    "joint_auroc_is_lower_bound", "joint_auroc_caveat", "n_test",
    "max_leaked_test_pct", "n_split_comparisons",
    "n_checks_flagged_any_split", "n_checks_unknown_any_split",
    "n_checks_flagged_reference",
]


def write_text_summary(candidates, selected, criteria, trace, path, reference_split,
                       max_probe_auroc, max_joint_auroc, target_size, max_per_collection):
    applied = joint_gate_applied(candidates)
    lines = ["=" * 78, "CORE SET", "=" * 78, ""]
    lines.append("A dataset is eligible when genomic-benchmarks-qc returned no Fail on any")
    lines.append("of the ten checks, in any split, and no Warning on within-label")
    lines.append("duplication, AND a model over those same features jointly does not")
    lines.append("recover the label on any held-out split. Warning is otherwise")
    lines.append("tolerated. Among the eligible, datasets are picked to spread the set over")
    lines.append("task category, molecule, task type, size, sequence length, collection and")
    lines.append("species.")
    lines.append("")
    lines.append(f"  reference split      : {reference_split}")
    lines.append(f"  probe AUROC ceiling  : {max_probe_auroc} (inclusive: the tool's Fail boundary)")
    lines.append(f"  joint AUROC ceiling  : "
                 + (f"{max_joint_auroc} (strict), on the fit without "
                    f"per-position features" if applied
                    else "NOT APPLIED - no corpus-arm results were supplied"))
    lines.append(f"  target size          : at most {target_size}, until a pick adds no new facet value")
    lines.append(f"  max per collection   : {max_per_collection}")
    lines.append("")
    if not applied:
        lines.append("  !! This set was selected on the ten checks read one at a time, which is")
        lines.append("  !! the criterion the joint gate exists to retire. Re-run with")
        lines.append("  !! --joint-baseline, or run workflows/core_set, which requires it.")
        lines.append("")

    lines += ["-" * 78, "FUNNEL", "-" * 78]
    for _, row in criteria.iterrows():
        lines.append(f"  {row['step']}. {row['criterion']:<20s} "
                     f"{row['n_in']:3d} -> {row['n_out']:3d}  (removed {row['n_removed']})")
        lines.append(f"     {row['requirement']}")
    lines.append("")

    excluded = candidates[~candidates["eligible"]]
    if not excluded.empty:
        lines += ["-" * 78, "WHY DATASETS WERE EXCLUDED (first gate broken)", "-" * 78]
        for name, count in excluded["excluded_by"].value_counts().items():
            lines.append(f"  {name:<20s}: {count:3d}")
            if name == "integrity":
                # In two parts: a Fail on any of the three integrity checks, and
                # otherwise the flag that kept within-label duplication off Pass.
                broken = excluded[excluded["excluded_by"] == "integrity"]
                failed = broken[[f"flag(any split): {c}" for c in INTEGRITY_CHECKS]].eq(
                    "Fail").any(axis=1)
                lines.append(f"      {int(failed.sum())} with a Fail on an integrity check")
                within = broken.loc[~failed, "flag(any split): Sequence Duplications within Labels"]
                for flag, n in within.fillna("no flag").value_counts().items():
                    lines.append(f"      {n} with a {flag} on within-label duplication "
                                 f"and no Fail")
        lines.append("")

    if applied:
        flag_gates = [f"gate: {name}" for name, _ in GATES if name != "joint"]
        clean = candidates[candidates[flag_gates].all(axis=1)]
        gated = clean[~clean["gate: joint"]].sort_values("joint_auroc", ascending=False)
        lines += ["-" * 78,
                  f"CLEAN ON ALL TEN CHECKS, REMOVED BY THE JOINT GATE ({len(gated)})",
                  "-" * 78]
        lines.append("No single-feature flag catches these: the checks pass one at a time and")
        lines.append("the features together recover the label anyway.")
        lines.append("")
        for _, row in gated.iterrows():
            bound = " (lower bound: " + row["joint_auroc_caveat"] + ")" \
                if row["joint_auroc_is_lower_bound"] else ""
            auroc = (f"{row['joint_auroc']:.3f}" if pd.notna(row["joint_auroc"])
                     else "not modelled")
            lines.append(f"  {auroc}  {row['collection']}/{row['dataset_name']}")
            lines.append(f"          {row['task_category']}, "
                         f"strongest single probe {row['max_probe_auroc_any_split']:.3f}{bound}")
        # A task category the joint gate empties is a finding about the corpus, not
        # a gap in this selection, so it is stated rather than left to be noticed as
        # an absence in the coverage block below.
        lost = sorted(set(clean["task_category"].dropna())
                      - set(candidates[candidates["eligible"]]["task_category"].dropna()))
        if lost:
            lines.append("")
            for category in lost:
                had = int((clean["task_category"] == category).sum())
                total = int((candidates["task_category"] == category).sum())
                lines.append(f"  {category} is emptied by this gate: {had} of its {total}")
                lines.append(f"  audited datasets {'were' if had != 1 else 'was'} clean on the "
                             f"ten checks and none clears the")
                lines.append(f"  joint ceiling, so this corpus holds no benchmark of that "
                             f"category")
                lines.append(f"  that the audit's own features cannot recover.")
        lines.append("")

    lines += ["-" * 78, f"SELECTED ({len(selected)})", "-" * 78]
    for _, row in selected.iterrows():
        lines.append(f"  {row['collection']}/{row['dataset_name']}")
        lines.append(f"      {row['task_category']} | {row['molecular_level']} | "
                     f"{row['task_type']} | {row['species']}")
        auroc = row["max_probe_auroc_any_split"]
        leak = row["max_leaked_test_pct"]
        lines.append(f"      train n={row['train_size']:,.0f}, length<={row['max_seq_length']:,.0f} nt, "
                     f"strongest probe AUROC {auroc:.3f} ({row['strongest_probe']}), "
                     f"leakage {leak:.2f}%")
        if pd.notna(row["joint_auroc"]):
            bound = " lower bound, " + row["joint_auroc_caveat"] + "; " \
                if row["joint_auroc_is_lower_bound"] else ""
            lines.append(f"      joint QC-feature AUROC {row['joint_auroc']:.3f} "
                         f"({bound}{row['joint_auroc_lo']:.3f}-{row['joint_auroc_hi']:.3f}, "
                         f"n={row['joint_n_held_out']:,.0f})")
    if len(selected) and selected["joint_auroc_test"].notna().any():
        test = selected["joint_auroc_test"].dropna()
        lines.append("")
        lines.append(f"  Median joint QC-feature AUROC on the test split: {test.median():.3f} "
                     f"over {len(test)} datasets")
    lines.append("")

    lines += ["-" * 78, "COVERAGE (selected / eligible pool / audited corpus)", "-" * 78]
    pool = candidates[candidates["eligible"]]
    for facet, _ in FACETS:
        lines.append(f"  {facet}:")
        for value in sorted(candidates[facet].dropna().unique()):
            in_set = int((selected[facet] == value).sum()) if len(selected) else 0
            in_pool = int((pool[facet] == value).sum())
            in_corpus = int((candidates[facet] == value).sum())
            marker = " " if in_set else ("." if in_pool else "x")
            lines.append(f"    {marker} {value:<36s} {in_set:2d} / {in_pool:2d} / {in_corpus:2d}")
        lines.append("")
    lines.append("  x = present in the corpus but no eligible dataset; "
                 ". = eligible but not selected")
    lines.append("")

    lines += ["-" * 78, "SELECTION TRACE", "-" * 78]
    for _, row in trace.iterrows():
        lines.append(f"  {row['step']:2d}. {row['collection']}/{row['dataset_name']}  "
                     f"(gain {row['facet_gain']:.2f})")
        if row["facets_first_covered"]:
            lines.append(f"      first to cover: {row['facets_first_covered']}")

    Path(path).write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(
        description="Select the Core Set from the audited datasets",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("dataset_summary_csv", help="audit/dataset_level_summary.csv")
    parser.add_argument("combined_classes_csv", help="combined_classes_results.csv")
    parser.add_argument("combined_splits_csv", help="combined_splits_results.csv")
    parser.add_argument("output_dir", help="Directory to write the tables into")
    parser.add_argument("--joint-baseline",
                        help="the corpus arm's corpus_arm/tables/baseline_results.csv, the joint "
                             "QC-feature model's held-out scores. workflows/core_set "
                             "always passes it; omitting it is for exploring a corpus "
                             "the corpus arm has not run on yet, and the joint gate is then "
                             "not applied and every output says so.")
    parser.add_argument("--target-size", type=int, default=10,
                        help="Most datasets to select; fewer when a pick would add no new facet value (default: 10)")
    parser.add_argument("--max-per-collection", type=int, default=2,
                        help="Cap on datasets taken from one collection (default: 2)")
    parser.add_argument("--max-probe-auroc", type=float, default=0.7,
                        help="Strongest-probe AUROC a dataset may reach in any split "
                             "(default: 0.7, the tool's Fail threshold)")
    parser.add_argument("--max-joint-auroc", type=float, default=0.80,
                        help="Held-out AUROC the joint QC-feature model must stay under, "
                             "strictly, on every held-out split (default: 0.80)")
    parser.add_argument("--reference-split", default="train",
                        help="Split a candidate must define (default: train)")
    args = parser.parse_args()

    output_path = Path(args.output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    summary = pd.read_csv(args.dataset_summary_csv)
    classes = canonicalize(pd.read_csv(args.combined_classes_csv))
    splits = canonicalize(pd.read_csv(args.combined_splits_csv))

    joint = pd.read_csv(args.joint_baseline) if args.joint_baseline else None
    if joint is not None:
        joint = per_dataset_joint(joint)

    candidates = build_candidates(summary, classes, splits, joint,
                                  args.reference_split, args.max_probe_auroc,
                                  args.max_joint_auroc)
    if not joint_gate_applied(candidates):
        # Loud on stderr as well as in the files: this is the one run whose output
        # must not be mistaken for a finished Core Set.
        print("WARNING: no joint QC-feature scores supplied, so the joint gate was NOT "
              "applied. This Core Set was selected on the ten checks read one feature at "
              "a time. Re-run with --joint-baseline, or run workflows/core_set, which "
              "requires it.", file=sys.stderr)
    print(f"{len(candidates)} audited datasets, "
          f"{int(candidates['eligible'].sum())} eligible", file=sys.stderr)

    selected, trace = select_core_set(candidates, args.target_size, args.max_per_collection)

    chosen = set(zip(selected["collection"], selected["dataset_name"])) if len(selected) else set()
    ranks = {(row["collection"], row["dataset_name"]): index + 1
             for index, (_, row) in enumerate(selected.iterrows())} if len(selected) else {}
    candidates["selected"] = [
        (collection, dataset) in chosen
        for collection, dataset in zip(candidates["collection"], candidates["dataset_name"])
    ]
    candidates["selection_rank"] = [
        ranks.get((collection, dataset), "")
        for collection, dataset in zip(candidates["collection"], candidates["dataset_name"])
    ]

    if len(selected):
        selected = selected.copy()
        selected["selection_rank"] = range(1, len(selected) + 1)
        core = selected[[c for c in CORE_SET_COLUMNS if c in selected.columns]]
    else:
        core = pd.DataFrame(columns=CORE_SET_COLUMNS)

    criteria = build_criteria_table(candidates, args.reference_split, args.max_probe_auroc,
                                    args.max_joint_auroc, args.target_size,
                                    args.max_per_collection)

    core.to_csv(output_path / "core_set.csv", index=False)
    candidates.to_csv(output_path / "core_set_candidates.csv", index=False)
    criteria.to_csv(output_path / "core_set_criteria.csv", index=False)
    trace.to_csv(output_path / "core_set_selection_trace.csv", index=False)
    write_text_summary(candidates, selected, criteria, trace,
                       output_path / "core_set_summary.txt",
                       args.reference_split, args.max_probe_auroc, args.max_joint_auroc,
                       args.target_size, args.max_per_collection)

    print(f"Selected {len(core)} datasets -> {output_path}/core_set.csv", file=sys.stderr)


if __name__ == "__main__":
    main()
