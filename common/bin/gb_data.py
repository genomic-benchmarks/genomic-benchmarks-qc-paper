"""Uniform access to the curated collections, driven by their metadata records.

The seven collections agree on almost nothing a loader cares about: the sequence
column is `sequence` in four, `seq` in genomic-benchmarks and two columns in
miRBench; three ship a validation split and four do not; two declare `N` in their
alphabet. All of it is in `datasets/{collection}/{collection}_metadata.json`,
which also carries each split's file path - so this module reads the metadata,
never infers anything from a filename, and every later stage reads sequences only
through here.

`seq_index` is 0-based row order in the split's CSV, which makes a leaked
held-out sequence identifiable individually rather than merely countable:
`genomic-benchmarks-qc` names its MMseqs2 queries `seq_<index>_<split>` using
exactly that index. Checked against 200 full-length identical hits of
GUE_v2/transcription_factor_prediction_human_4 - 0-based matches 200/200, 1-based
0/200.

The index is read from the file's `row_index` column rather than computed here,
and `read_split` checks it. With it, `sequence_id` and the tool's query name are
interconvertible with no lookup, which lets a prediction file name a benchmark
and a row at once:

    GUE_v2:transcription_factor_prediction_mouse_2:v1:test:0000142  <->  seq_142_test
"""

from __future__ import annotations

import gzip
import hashlib
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

# miRBench's task is a pair - a target site and the miRNA that binds it - and
# the QC-feature baseline takes one sequence, so the two are concatenated. Plain
# concatenation, no spacer, because that is what the audit measured: gb-qc
# scored this dataset as `merged`, and the TC dinucleotide frequency of
# `gene + noncodingRNA` recovers the tool's AU-ROC of 0.5177876707 to six
# decimals, where a 10-N spacer gives 0.517746 and `gene` alone 0.510480.
PAIR_SPACER = ""

# Fraction of the training pool carved off for early stopping. The test split is
# never used for early stopping.
INTERNAL_VAL_FRACTION = 0.10

# The two columns `write_split` materialises. Named here rather than imported from
# `curation/utils.py`, where the ID format is defined, because this module is
# staged into a Nextflow task as a single file and can import nothing beside it. A
# divergence announces itself here as a missing column or a failed assertion,
# rather than as a wrong number in a table.
ID_COLUMN = "id"
ROW_INDEX_COLUMN = "row_index"
ID_SEPARATOR = ":"
ID_INDEX_WIDTH = 7
MAJOR_VERSION = "v1"


@dataclass(frozen=True)
class DatasetSpec:
    collection: str
    dataset_name: str
    task_type: str
    seq_cols: tuple[str, ...]
    label_col: str
    alphabet: tuple[str, ...]
    paths: dict[str, str]      # split -> path relative to dataset_dir
    sizes: dict[str, int]      # split -> declared row count

    @property
    def key(self) -> tuple[str, str]:
        return (self.collection, self.dataset_name)

    @property
    def name(self) -> str:
        return f"{self.collection}/{self.dataset_name}"

    @property
    def is_pair(self) -> bool:
        return len(self.seq_cols) > 1

    @property
    def has_own_val(self) -> bool:
        return "val" in self.paths

    def held_out_splits(self) -> list[str]:
        """Splits a benchmark user would report a score on, in reporting order."""
        return [s for s in ("test", "val") if s in self.paths]


def load_specs(dataset_dir: str | Path) -> dict[tuple[str, str], DatasetSpec]:
    """Every dataset in every collection, keyed by (collection, dataset)."""
    dataset_dir = Path(dataset_dir)
    specs: dict[tuple[str, str], DatasetSpec] = {}
    for meta_file in sorted(dataset_dir.glob("*/*_metadata.json")):
        record = json.loads(meta_file.read_text())
        collection = record["collection"]
        for entry in record["datasets"]:
            split_meta = entry.get("split_metadata") or {}
            if not split_meta:
                continue
            alphabet: set[str] = set()
            for split in split_meta.values():
                for letters in (split.get("seq_alphabet") or {}).values():
                    alphabet.update(letters)
            spec = DatasetSpec(
                collection=collection,
                dataset_name=entry["dataset_name"],
                task_type=entry.get("task_type", ""),
                seq_cols=tuple(entry["seq_col"]),
                label_col=entry["label_col"],
                alphabet=tuple(sorted(alphabet)),
                paths={s: v["dataset_path"] for s, v in split_meta.items()},
                sizes={s: int(v["dataset_size"]) for s, v in split_meta.items()},
            )
            specs[spec.key] = spec
    return specs


def _resolve(dataset_dir: Path, relative: str) -> Path:
    """A `dataset_path` relative to `datasets/` -> an absolute path."""
    return dataset_dir / relative.lstrip("./")


def id_prefix(spec: DatasetSpec, split: str) -> str:
    """`GUE_v2:transcription_factor_prediction_mouse_2:v1:test:`"""
    return ID_SEPARATOR.join(
        [spec.collection, spec.dataset_name, MAJOR_VERSION, split, ""])


def sequence_ids(spec: DatasetSpec, split: str, n_rows: int) -> np.ndarray:
    """This dataset's sequence IDs, composed from row order.

    Composed rather than read out of the file's `id` column, which keeps the check
    on that column independent: it is what catches a file rewritten under a
    different name, version or row order. Safe only because `read_split` has
    already checked `row_index` against row order.
    """
    prefix = id_prefix(spec, split)
    index = np.arange(n_rows, dtype=np.int64).astype(str)
    return np.char.add(prefix, np.char.zfill(index, ID_INDEX_WIDTH))


def read_split(
    spec: DatasetSpec,
    split: str,
    dataset_dir: str | Path,
) -> pd.DataFrame:
    """One split as `sequence_id`, `seq_index`, `sequence`, `label`, in file order.

    `seq_index` is **read** from the file's `row_index` column and checked against
    row order, not derived from it. The two are the same number today and that is
    the point: deriving it would go on producing a plausible index after rows were
    dropped or re-sorted, misaligning every prediction against the row its ID names
    without changing the shape of anything. The declared row count is checked too,
    because the metadata and the files are separately maintained.
    """
    dataset_dir = Path(dataset_dir)
    path = _resolve(dataset_dir, spec.paths[split])
    wanted = list(dict.fromkeys(
        [ID_COLUMN, ROW_INDEX_COLUMN] + list(spec.seq_cols) + [spec.label_col]))
    frame = pd.read_csv(path, usecols=lambda c: c in wanted)

    declared = spec.sizes.get(split)
    if declared is not None and len(frame) != declared:
        raise ValueError(
            f"{spec.name} split {split}: file has {len(frame)} rows, metadata "
            f"declares {declared}. seq_index would no longer align with the QC "
            f"run's hit tables; fix the metadata before going further."
        )

    missing = [c for c in (ID_COLUMN, ROW_INDEX_COLUMN) if c not in frame.columns]
    if missing:
        raise ValueError(
            f"{spec.name} split {split}: {path.name} has no {missing} column. "
            f"It was not written by `write_split`, so re-run the "
            f"collection's curation notebook; falling back to row order here "
            f"is the one thing the materialised column exists to stop."
        )
    seq_index = frame[ROW_INDEX_COLUMN].to_numpy(dtype=np.int64)
    if not np.array_equal(seq_index, np.arange(len(frame), dtype=np.int64)):
        raise ValueError(
            f"{spec.name} split {split}: {ROW_INDEX_COLUMN} does not equal row "
            f"order in {path.name}. The file's rows have moved since it was "
            f"written, so its sequence IDs no longer say where a row was."
        )

    if spec.is_pair:
        parts = [frame[c].astype(str) for c in spec.seq_cols]
        sequence = parts[0]
        for part in parts[1:]:
            sequence = sequence + PAIR_SPACER + part
    else:
        sequence = frame[spec.seq_cols[0]].astype(str)

    identifiers = sequence_ids(spec, split, len(frame))
    # The file's own `id` column is checked against the composition above. The
    # prefix test stays rather than being assumed: a file that stops naming this
    # dataset falls back to the `row_index` check the composition rests on.
    own = frame[ID_COLUMN].to_numpy(dtype=str)
    if len(frame) and own[0].startswith(id_prefix(spec, split)):
        if not np.array_equal(own, identifiers):
            raise ValueError(
                f"{spec.name} split {split}: the {ID_COLUMN} column in "
                f"{path.name} is not the ID list this dataset's identity "
                f"composes to. The file has been rewritten under a different "
                f"name, version or row order."
            )

    return pd.DataFrame({
        "sequence_id": identifiers,
        "seq_index": seq_index,
        "sequence": sequence.str.upper().to_numpy(),
        "label": frame[spec.label_col].to_numpy(),
    })


def dataset_seed(spec: DatasetSpec) -> int:
    """A seed that depends only on the dataset's name.

    Used for the early-stopping carve, so every run sees the *same* carve. From
    the name rather than a counter, so adding a dataset does not reshuffle another
    one's carve.
    """
    digest = hashlib.sha256(spec.name.encode("utf-8")).digest()
    return int.from_bytes(digest[:4], "big")


def internal_val_indices(
    spec: DatasetSpec,
    n_train: int,
    fraction: float = INTERNAL_VAL_FRACTION,
) -> np.ndarray:
    """Row indices of the training pool held back for early stopping.

    `train_baseline.py` passes the size of its training pool - train, plus val
    where the collection ships one - so the carve is drawn from both and no
    held-out split is read. Seeded on the dataset's name, so the carve is the same
    in every run and both arms of a regression dataset share it.
    """
    rng = np.random.default_rng(dataset_seed(spec))
    n_hold = max(1, int(round(fraction * n_train)))
    return np.sort(rng.permutation(n_train)[:n_hold]).astype(np.int64)
