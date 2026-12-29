#!/usr/bin/env python3
"""Build the three tables that describe the corpus rather than a result.

Table 1, Supplementary Table 1 and the corpus table of Supplementary Data 1: how
many prediction tasks the seven collections define, which were excluded and why,
and what the retained 93 contain. They are counted from
`datasets/*/*_metadata.json`, the released metadata record, not typed, so a change
to the corpus changes the tables. The corpus table is written as
`curated_corpus.csv`, which `build_supplementary_data.py` turns into the
Supplementary Data 1 workbook.

    build_corpus_tables.py                 # check: recompute and reconcile, write nothing
    build_corpus_tables.py --out DIR       # write the three CSVs

**What is computed and what is declared.** Every number, and the DOI, is read from
the metadata. Three things are declared in this file, marked as such: how the paper
*groups* the tool's exclusion reasons into criteria, the author-year form of each
collection's citation, and how each collection was retrieved.

**The species rule is a decision, not a count.** The 93 retained entries carry 17
distinct species strings. Sixteen name one organism each; the seventeenth,
`Homo sapiens|Caenorhabditis elegans`, names two, and splitting it adds only
*C. elegans*. So the paper's 17 species and the 17 strings are the same number
reached two ways. `SPECIES_CANONICAL` below encodes the split, and the
reconciliation prints strings, organisms and species so the choice stays visible.
They agree because the metadata spells each species one way. Normalising the field
to NCBI taxonomy identifiers would be the fix; this is not it.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import manuscript_items as M  # noqa: E402

REPO = Path(__file__).resolve().parents[2]

# ---------------------------------------------------------------------------
# DECLARED, not computed: how the paper presents what the metadata records.
# ---------------------------------------------------------------------------

# The collections in the manuscript's order, and the name it prints (spaces where
# the metadata keys have underscores).
COLLECTIONS = [
    ("BEACON", "BEACON"),
    ("GUE_v2", "GUE v2"),
    ("OmniGenBench", "OmniGenBench"),
    ("genomic-benchmarks", "genomic-benchmarks"),
    ("mRNABench", "mRNABench"),
    ("miRBench", "miRBench"),
    ("nucleotide_benchmarks", "nucleotide benchmarks"),
]

# Author-year, for the citation in the CSV; the DOI beside it is read from the
# metadata's `collection_doi`.
REFERENCE = {
    "BEACON": "Ren et al., 2024",
    "GUE_v2": "Zhou et al., 2023",
    "OmniGenBench": "Yang et al., 2025",
    "genomic-benchmarks": "Grešová et al., 2023",
    "mRNABench": "Shi et al., 2025",
    "miRBench": "Sammut et al., 2025",
    "nucleotide_benchmarks": "Dalla-Torre et al., 2024",
}

# How each collection was obtained, and in what format. Not in the metadata: the
# per-split `dataset_url` names the *harmonised* copy (this repository's Hugging
# Face org for most of the corpus), not the original route.
RETRIEVED_FROM = {
    "BEACON": "Google Drive (CSV, JSON)",
    "GUE_v2": "Google Drive (CSV)",
    "OmniGenBench": "Hugging Face (JSON Lines)",
    "genomic-benchmarks": "Hugging Face, Zenodo",
    "mRNABench": "`mrna_bench` package (v 1.3.0)",
    "miRBench": "`miRBench` package (v 1.0.3)",
    "nucleotide_benchmarks": "Hugging Face",
}

# Appended, after a comma, to a collection's derived split layout.
SPLITS_NOTE = {
    "mRNABench": "from the package's splitter",
}

# The paper's taxonomy of the curation's exclusion reasons. The criterion is what
# Supplementary Table 1 groups by; the sub-criterion is the indented row beneath
# it, or None. Supplementary Data 1 names each excluded entry's criterion the same
# way, sub-criterion in parentheses.
#
# Sub-row names, keyed by `task_type`, for the one criterion whose reason string is
# coarser than its entries. A shape missing here is an error, like an unmapped
# reason string.
BY_TASK_TYPE = {
    "Multi-label classification (nucleotide-level)":
        "nucleotide-level multi-label classification",
    "Multi-class classification":
        "nucleotide-level multi-class classification",
    "Regression (nucleotide-level)":
        "nucleotide-level regression",
}

EXCLUSION_CRITERIA = {
    "Multi-label classification data format is not supported by our framework.":
        ("Target is not a single binary label or scalar", "multi-label classification"),
    "Multi-class classification data format is not supported by our framework.":
        ("Target is not a single binary label or scalar", "multi-class classification"),
    "Multi-variable regression data format is not supported by our framework.":
        ("Target is not a single binary label or scalar", "multi-variable regression"),
    "Multi-label regression data format is not supported by our framework.":
        ("Target is not a single binary label or scalar", "multi-label regression"),
    # The one reason string that covers several shapes: all five entries with it
    # are BEACON's nucleotide-level targets, but only SpliceAI is multi-class. So
    # the sub-row comes from `task_type`, a controlled vocabulary; every other
    # reason string names one shape.
    "Multi-class classification (nucleotide-level) data format is not supported by "
    "our framework.":
        ("Target is per nucleotide, not per sequence", BY_TASK_TYPE),
    "Token classification data format is not supported by our framework.":
        ("Target is per nucleotide, not per sequence", "token classification"),
    "Token regression data format is not supported by our framework.":
        ("Target is per nucleotide, not per sequence", "token regression"),
    "Data format is not supported by our framework.":
        ("Label is not a function of the sequence column alone", None),
    # One spelling each: safe because the field comes from
    # `curation/_mappings/dataset_excluded_harmonised_mapping.csv`, which has one
    # form per criterion. A second spelling (`considered; for` against
    # `considered. For`) would need a second key; `variant_spellings` notices one.
    "Dataset is too small to be considered; for binary classification tasks, the "
    "train set must contain at least 500 examples in both classes.":
        ("Training split below 500 examples per class", None),
    "Dataset is too small to be considered; for regression tasks, the train set "
    "must yield at least 500 examples in both groups after binarizing labels at "
    "the median.":
        ("Training split below 500 examples per class", None),
    "Dataset includes multiple prediction tasks, of which some contain only a "
    "single class.":
        ("Subtask represented by a single class", None),
    "Dataset license does not allow for redistribution; processing from raw data "
    "is infeasible.":
        ("Licence does not permit redistribution", None),
}

# Criterion order in Supplementary Table 1, and sub-criterion order within each.
CRITERION_ORDER = [
    "Target is not a single binary label or scalar",
    "Target is per nucleotide, not per sequence",
    "Label is not a function of the sequence column alone",
    "Training split below 500 examples per class",
    "Subtask represented by a single class",
    "Licence does not permit redistribution",
]
SUBCRITERION_ORDER = [
    "multi-label classification", "multi-class classification",
    "multi-variable regression", "multi-label regression",
    "nucleotide-level multi-label classification",
    "nucleotide-level multi-class classification",
    "nucleotide-level regression",
    "token classification", "token regression",
]

# The species field is transcribed from each collection, in its vocabulary. This
# maps a string to the species the paper counts; one entry names two organisms. No
# collection spells one species two ways, so nothing is folded; a spelling fix
# belongs at the source.
SPECIES_CANONICAL = {
    "Homo sapiens|Caenorhabditis elegans": ("Homo sapiens", "Caenorhabditis elegans"),
}

# Identical to the map above, as the metadata has no subspecies to fold. Separate
# because the two counts are separate decisions: `Oryza sativa japonica` would be
# one species and two organisms.
ORGANISM_CANONICAL = {
    "Homo sapiens|Caenorhabditis elegans": ("Homo sapiens", "Caenorhabditis elegans"),
}

# The two task types the audit is defined over, matched case-insensitively: an
# exact match would drop a `Binary Classification`. The schema enumerates the
# eleven canonical values, so this guards rather than repairs.
BINARY_TYPES = {"binary classification"}
REGRESSION_TYPES = {"regression"}

# ---------------------------------------------------------------------------
# Computed from here down.
# ---------------------------------------------------------------------------


def load(datasets_dir: Path) -> list[dict]:
    """Every dataset entry, with its collection attached."""
    entries = []
    for key, label in COLLECTIONS:
        path = datasets_dir / key / f"{key}_metadata.json"
        record = json.loads(path.read_text())
        for entry in record["datasets"]:
            entries.append({**entry, "collection_key": key, "collection": label,
                            "collection_doi": record.get("collection_doi")})
    return entries


def canonical(value, mapping) -> tuple[str, ...]:
    if not value:
        return ()
    return mapping.get(value, (value,))


def kind(entry) -> str:
    """The entry's task type, case-folded - a guard, not a repair.

    The metadata has one spelling of each value; folding keeps a
    `Binary Classification` from silently leaving the corpus.
    """
    return (entry.get("task_type") or "").strip().lower()


def _fold(value: str) -> str:
    """Case, whitespace and punctuation removed - what two spellings share."""
    return "".join(c for c in str(value).lower() if c.isalnum())


def variant_spellings(entries) -> dict[str, list[str]]:
    """Values that differ only in case, spacing or punctuation, per field.

    Should return nothing. A `task_type` variant is folded in these tables but
    wrong for any consumer grouping on the raw string; a second spelling of an
    `excluded` reason stops `exclusions_table`. Listed, not corrected: the fix
    belongs in the metadata. It cannot relate two names for one thing
    (`Oryza sativa L. ssp. japonica` against `Oryza sativa japonica`); that is
    `SPECIES_CANONICAL`'s job, and the case for taxonomy identifiers.
    """
    found = {}
    for field in ("task_type", "molecular_level", "task_category", "species",
                  "excluded"):
        groups = defaultdict(set)
        for entry in entries:
            value = entry.get(field)
            if value:
                groups[_fold(value)].add(str(value))
        clashes = sorted(v for group in groups.values() if len(group) > 1
                         for v in group)
        if clashes:
            found[field] = clashes
    return found


def sequences(entry) -> int:
    """Every sequence in every split of one entry."""
    return sum(split.get("dataset_size") or 0
               for split in (entry.get("split_metadata") or {}).values())


def split_layout(entries) -> str:
    """The split names the retained datasets of one collection use.

    Counted, e.g. `train/test (19), train/val/test (2)`; a single layout prints
    without a count.
    """
    shapes = Counter("/".join(e.get("splits") or []) for e in entries)
    if len(shapes) == 1:
        return next(iter(shapes))
    return ", ".join(f"{shape} ({n})"
                     for shape, n in sorted(shapes.items(), key=lambda kv: -kv[1]))


def criterion_of(entry) -> tuple[str, str | None]:
    """The criterion an excluded entry falls under, and its sub-criterion or None."""
    criterion, sub = EXCLUSION_CRITERIA[entry["excluded"]]
    if isinstance(sub, dict):
        shape = (entry.get("task_type") or "").strip()
        if shape not in sub:
            raise SystemExit(
                f"{entry['collection']}/{entry.get('dataset_name')} is excluded under "
                f"{criterion!r} with task_type {shape!r}, which BY_TASK_TYPE "
                f"has no sub-row for")
        sub = sub[shape]
    return criterion, sub


def exclusion_label(entry) -> str:
    """The criterion as Supplementary Table 1 words it, sub-criterion in parentheses.

    Empty for a retained entry.
    """
    if not entry.get("excluded"):
        return ""
    criterion, sub = criterion_of(entry)
    return f"{criterion} ({sub})" if sub else criterion


def exclusions_table(entries) -> list[dict]:
    """Supplementary Table 1: datasets excluded during curation, by criterion."""
    unknown = {e["excluded"] for e in entries
               if e.get("excluded") and e["excluded"] not in EXCLUSION_CRITERIA}
    if unknown:
        raise SystemExit("exclusion reasons this table has no criterion for:\n  "
                         + "\n  ".join(sorted(unknown)))

    by_criterion = defaultdict(list)
    by_sub = defaultdict(list)
    for entry in entries:
        if not entry.get("excluded"):
            continue
        criterion, sub = criterion_of(entry)
        by_criterion[criterion].append(entry)
        if sub:
            by_sub[(criterion, sub)].append(entry)

    def collections_of(group):
        return ", ".join(sorted({e["collection"] for e in group}))

    rows = []
    for criterion in CRITERION_ORDER:
        group = by_criterion[criterion]
        rows.append({"criterion": criterion, "indent": 0, "datasets": len(group),
                     "collections": collections_of(group)})
        subs = [s for s in SUBCRITERION_ORDER if (criterion, s) in by_sub]
        for sub in subs:
            sub_group = by_sub[(criterion, sub)]
            rows.append({"criterion": sub, "indent": 1, "datasets": len(sub_group),
                         "collections": collections_of(sub_group)})

    excluded = [e for e in entries if e.get("excluded")]
    retained = [e for e in entries if not e.get("excluded")]
    rows.append({"criterion": "Excluded", "indent": 0, "datasets": len(excluded),
                 "collections": ""})
    rows.append({"criterion": "Retained", "indent": 0, "datasets": len(retained),
                 "collections": "all seven"})
    return rows


def collections_table(entries) -> list[dict]:
    """Table 1: the seven curated collections."""
    rows = []
    for key, label in COLLECTIONS:
        mine = [e for e in entries if e["collection_key"] == key]
        kept = [e for e in mine if not e.get("excluded")]
        species = {s for e in kept for s in canonical(e.get("species"), SPECIES_CANONICAL)}
        rows.append({
            "collection": label,
            "reference": REFERENCE[key],
            "reference_doi": mine[0]["collection_doi"] or "",
            "retrieved_from": RETRIEVED_FROM[key],
            "entries": len(mine),
            "retained": len(kept),
            "binary": sum(kind(e) in BINARY_TYPES for e in kept),
            "regression": sum(kind(e) in REGRESSION_TYPES for e in kept),
            "dna": sum(e.get("molecular_level") == "DNA" for e in kept),
            "rna": sum(e.get("molecular_level") == "RNA" for e in kept),
            "species": len(species),
            "sequences": sum(sequences(e) for e in kept),
            "splits": ", ".join(filter(None, [split_layout(kept),
                                              SPLITS_NOTE.get(key, "")])),
        })

    kept_all = [e for e in entries if not e.get("excluded")]
    rows.append({
        "collection": "Total", "reference": "", "reference_doi": "",
        "retrieved_from": "",
        "entries": len(entries), "retained": len(kept_all),
        "binary": sum(r["binary"] for r in rows),
        "regression": sum(r["regression"] for r in rows),
        "dna": sum(r["dna"] for r in rows),
        "rna": sum(r["rna"] for r in rows),
        "species": len({s for e in kept_all
                        for s in canonical(e.get("species"), SPECIES_CANONICAL)}),
        "sequences": sum(r["sequences"] for r in rows),
        "splits": "",
    })
    return rows


# Every split name in the corpus, in reading order: one column block per split
# keeps the flattened table rectangular.
SPLIT_ORDER = ["train", "val", "test", "test_leftout"]


def corpus_table(entries) -> list[dict]:
    """The full curated corpus, one row per dataset entry, splits flattened."""
    rows = []
    for entry in entries:
        row = {
            "collection": entry["collection"],
            "dataset_name": entry.get("dataset_name"),
            "task_description": entry.get("task_description"),
            "dataset_doi": entry.get("dataset_doi"),
            "species": entry.get("species"),
            "molecular_level": entry.get("molecular_level"),
            "task_type": entry.get("task_type"),
            "task_category": entry.get("task_category"),
            "seq_col": "; ".join(entry.get("seq_col") or []),
            "label_col": entry.get("label_col"),
            "label_categories": "; ".join(str(c) for c in
                                          (entry.get("label_categories") or [])),
            "excluded": exclusion_label(entry),
            "splits": "/".join(entry.get("splits") or []),
            "sequences": sequences(entry) or "",
        }
        meta = entry.get("split_metadata") or {}
        for split in SPLIT_ORDER:
            info = meta.get(split) or {}
            lengths = info.get("seq_length") or {}
            row[f"{split}_n"] = info.get("dataset_size", "")
            row[f"{split}_class_ratio"] = info.get("class_ratio") or ""
            row[f"{split}_seq_length"] = "; ".join(
                f"{col}:{v.get('min')}-{v.get('median')}-{v.get('max')}"
                for col, v in lengths.items())
            row[f"{split}_alphabet"] = "; ".join(
                f"{col}:{''.join(sorted(letters or []))}"
                for col, letters in (info.get("seq_alphabet") or {}).items())
            row[f"{split}_path"] = info.get("dataset_path", "")
        rows.append(row)
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--datasets", type=Path, default=REPO / "datasets")
    parser.add_argument("--out", type=Path,
                        help="write the three CSVs here (default: check only)")
    args = parser.parse_args()

    entries = load(args.datasets)
    exclusions = exclusions_table(entries)
    collections = collections_table(entries)
    corpus = corpus_table(entries)
    total = collections[-1]

    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        # The corpus table is a workbook's data, not an item, so it takes the
        # companion name the registry gives it.
        for key, rows, name in (
                ("exclusions_table", exclusions, M.item("exclusions_table").filename),
                ("collections_table", collections, M.item("collections_table").filename),
                ("corpus_table", corpus, Path(M.item("corpus_table").companions[0]).name)):
            path = args.out / name
            with path.open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
            print(f"{M.name(key):20} {len(rows):4} rows  {path}")

    # --- reconciliation, printed either way ---
    kept = [e for e in entries if not e.get("excluded")]
    strings = {e.get("species") for e in kept if e.get("species")}
    organisms = {o for s in strings for o in canonical(s, ORGANISM_CANONICAL)}
    species = {s for v in strings for s in canonical(v, SPECIES_CANONICAL)}
    print(f"\nentries {total['entries']}, retained {total['retained']}, "
          f"excluded {total['entries'] - total['retained']}")
    print(f"binary/regression {total['binary']}/{total['regression']}, "
          f"DNA/RNA {total['dna']}/{total['rna']}")
    print(f"sequences {total['sequences']:,}")
    print(f"species field: {len(strings)} distinct strings -> "
          f"{len(organisms)} organisms -> {len(species)} species (what the paper counts)")
    print(f"task categories {len({e.get('task_category') for e in kept})}")

    variants = variant_spellings(entries)
    if variants:
        print(f"\n{len(variants)} metadata field(s) carrying more than one spelling "
              f"of one value - counted as one here, and worth fixing at the source:")
        for field, values in variants.items():
            print(f"  {field}:")
            for value in values:
                print(f"    {value!r}")

    problems = []

    if total["binary"] + total["regression"] != total["retained"]:
        problems.append(f"{total['retained']} retained but "
                        f"{total['binary'] + total['regression']} are binary or "
                        f"regression - some task_type is neither")
    if total["dna"] + total["rna"] != total["retained"]:
        problems.append(f"{total['retained']} retained but "
                        f"{total['dna'] + total['rna']} are DNA or RNA")
    if sum(r["datasets"] for r in exclusions if r["indent"] == 0
           and r["criterion"] in CRITERION_ORDER) != total["entries"] - total["retained"]:
        problems.append(f"{M.name('exclusions_table')}'s criteria do not sum to the "
                        f"excluded count")
    if len(corpus) != total["entries"]:
        problems.append(f"{M.name('corpus_table')} has {len(corpus)} rows for "
                        f"{total['entries']} entries")
    if problems:
        print(f"\n{len(problems)} problem(s):", file=sys.stderr)
        for problem in problems:
            print(f"  - {problem}", file=sys.stderr)
        return 1
    print("\nEvery total reconciles against the metadata.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
