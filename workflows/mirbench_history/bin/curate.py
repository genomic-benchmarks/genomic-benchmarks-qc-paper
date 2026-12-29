#!/usr/bin/env python3
"""Curate the superseded releases of AGO2_eCLIP_Manakov2022 as their own corpus.

    curate.py <raw_dir> <dataset_root>

Writes `<dataset_root>/miRBench_history/`, frozen split files and one
collection metadata document, in the format `dataset_qc` reads and with the
curation notebooks' helpers (`curation/utils.py`).

Not under the repo-root `datasets/`: the audit's counts (147 entries, 93 in
scope, 92 with a training split), `build_corpus_tables.py`, the data package,
the Zenodo deposition and the leaderboard all enumerate that directory, and a
superseded release is not a benchmark anyone is asked to use. `dataset_qc`
reads this root through its launcher's `DATASET_DIR`, `RUN_LABEL` and
`COLLECTIONS` overrides.

Two datasets: `..._zenodo13909173`, the earliest release at its native 1:1
ratio, and `..._miRBench_1.0.1`, the first corrected release, whose class
balance `verify_provenance.py` measures rather than assumes. The third state,
miRBench 1.0.3, is the audited corpus and is not rebuilt here.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT / "curation"))
import utils  # noqa: E402

COLLECTION = "miRBench_history"
TASK_TYPE = "Binary classification"
SEQ_COL = ["gene", "noncodingRNA"]
LABEL_COL = "label"
MAJOR_VERSION = "v1"

DATASET = "AGO2_eCLIP_Manakov2022"
BEFORE = f"{DATASET}_zenodo13909173"
MIRBENCH_101 = f"{DATASET}_miRBench_1.0.1"

LICENCE = {
    "name": "CC BY 4.0",
    "url": "https://creativecommons.org/licenses/by/4.0/",
    "redistribution": "permitted",
    "note": ("Both records record cc-by-4.0, as the record the audited corpus "
             "was built from does. Attribution is required; the dataset DOI "
             "carries it."),
}

COLLECTION_HEADER = {
    "schema_version": "1.0",
    "collection": COLLECTION,
    # The miRBench paper, which every release here carries as its collection DOI.
    "collection_doi": "https://doi.org/10.1093/bioinformatics/btaf233",
    "licence": LICENCE,
}

DESCRIPTIONS = {
    BEFORE: (
        "Prediction of miRNA binding site. AGO2 eCLIP, Manakov et al. 2022, "
        "as miRBench released it in Zenodo record 13909173 - a version whose "
        "own record description states that it carries the miRNA frequency "
        "class bias later corrected in the releases that followed. The 1:1 "
        "negative-sampling ratio, matching the audited release's own class "
        "balance."
    ),
    MIRBENCH_101: (
        "Prediction of miRNA binding site. AGO2 eCLIP, Manakov et al. 2022, "
        "as the miRBench collection released it in Zenodo record 14501607 - "
        "the release the record's own description says was recreated to "
        "eliminate the class bias. Superseded at 1.0.3 by record 20540907, "
        "which is the release the audited corpus holds."
    ),
}

DOIS = {
    BEFORE: "https://doi.org/10.5281/zenodo.13909173",
    MIRBENCH_101: "https://doi.org/10.5281/zenodo.14501607",
}
LICENCES = {BEFORE: LICENCE, MIRBENCH_101: LICENCE}


def read_release(path: Path) -> pd.DataFrame:
    """One published table, with the column order the curated release uses.

    `gb-qc` concatenates the sequence columns into its `merged` view, so swapped
    columns would make every per-position number incomparable. Both releases
    serve tab-separated text, plain or gzipped.
    """
    frame = pd.read_csv(path, sep="\t")
    missing = [c for c in (*SEQ_COL, LABEL_COL) if c not in frame.columns]
    if missing:
        raise SystemExit(f"{path.name}: missing columns {missing}")
    return frame[[*SEQ_COL, LABEL_COL]].reset_index(drop=True)


def curate_split(frame: pd.DataFrame, dataset: str, split: str,
                 out_dir: Path, source: dict) -> dict:
    """Freeze one split and return its metadata entry."""
    path = out_dir / f"{dataset}_{split}.csv.gz"
    frozen = utils.write_split(frame, path, COLLECTION, dataset, split,
                               major_version=MAJOR_VERSION)
    entry = utils.compute_metadata(frozen, SEQ_COL, LABEL_COL, TASK_TYPE)
    entry["dataset_path"] = f"./{COLLECTION}/{path.name}"
    entry["dataset_url"] = source["url"]
    entry["sha256"] = source["sha256"]
    print(f"  {dataset}/{split:<5} {len(frozen):>7,} rows  "
          f"pos {frozen[LABEL_COL].mean():.3f}  -> {path.name}")
    return entry


def dataset_entry(name: str, splits: dict) -> dict:
    return {
        "dataset_name": name,
        "major_version": MAJOR_VERSION,
        "task_description": DESCRIPTIONS[name],
        "dataset_doi": DOIS[name],
        "licence": LICENCES[name],
        "species": "Homo sapiens",
        "task_type": TASK_TYPE,
        "seq_col": list(SEQ_COL),
        "label_col": LABEL_COL,
        "label_categories": {"0": "negative", "1": "positive"},
        "splits": list(splits),
        "excluded": None,
        "split_metadata": splits,
        "task_category": "Molecular Interaction Prediction",
        "molecular_level": "RNA",
    }


def main() -> int:
    raw_dir = Path(sys.argv[1] if len(sys.argv) > 1 else "raw")
    root = Path(sys.argv[2] if len(sys.argv) > 2 else "datasets")
    out_dir = root / COLLECTION
    out_dir.mkdir(parents=True, exist_ok=True)

    releases = json.loads((raw_dir / "sources.json").read_text())["releases"]
    curated: dict[str, dict] = {}

    before = releases["manakov2022_biased"]
    print(f"manakov2022_biased @ Zenodo {before['record']}")
    for split, source in before["files"].items():
        frame = read_release(raw_dir / source["path"])
        curated.setdefault(BEFORE, {})[split] = curate_split(
            frame, BEFORE, split, out_dir, source)

    published = releases["manakov2022_1.0.1"]
    print(f"\nmanakov2022_1.0.1 @ Zenodo {published['record']}")
    for split, source in published["files"].items():
        frame = read_release(raw_dir / source["path"])
        curated.setdefault(MIRBENCH_101, {})[split] = curate_split(
            frame, MIRBENCH_101, split, out_dir, source)

    document = dict(COLLECTION_HEADER)
    document["datasets"] = [dataset_entry(name, curated[name])
                            for name in (BEFORE, MIRBENCH_101)]
    meta_path = out_dir / f"{COLLECTION}_metadata.json"
    meta_path.write_text(json.dumps(document, indent=4) + "\n",
                         encoding="utf-8")
    print(f"\nwrote {meta_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
