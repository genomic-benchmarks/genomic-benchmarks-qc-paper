import gzip
import io
from pathlib import Path

import numpy as np
import pandas as pd

BINARY_CLASSIFICATION_DATASET_TOO_SMALL_EXCLUSION_REASON = "Dataset is too small. For binary classification tasks, the train set must contain at least 500 examples in both classes."
REGRESSION_DATASET_TOO_SMALL_EXCLUSION_REASON = "Dataset is too small. For regression tasks, the train set must yield at least 500 examples in both groups after binarizing labels at the median."

# ---------------------------------------------------------------------------
# Sequence IDs
#
# Written into the split file rather than derived on reading, so a row stays
# identifiable individually after rows are dropped or re-sorted:
#
#     <collection>:<dataset>:<major version>:<split>:<zero-padded index>
#     GUE_v2:transcription_factor_prediction_mouse_2:v1:test:0000142
#
# `genomic-benchmarks-qc` names its MMseqs2 queries `seq_<index>_<split>` with
# this same index, so the two convert by string operations alone.
# ---------------------------------------------------------------------------

# `row_index` is the materialised index that `gb_data.read_split` checks against
# row order before it returns a row.
ID_COLUMN = "id"
ROW_INDEX_COLUMN = "row_index"

# IDs are parsed by splitting on this, so no name may contain it (none of the
# 147 entries does); `assert_id_safe_name` enforces it when a name is minted.
ID_SEPARATOR = ":"

# Fixed globally: the largest split, miRBench/AGO2_eCLIP_Manakov2022 train, has
# 2,495,535 rows, and a constant width makes IDs sort across datasets.
ID_INDEX_WIDTH = 7

# The ID carries the major version only: the part whose change invalidates
# existing results. Indices restart at zero at each major version.
DEFAULT_MAJOR_VERSION = "v1"


def assert_id_safe_name(name, what="name"):
    """Reject a name that would make an ID unparseable; called as a name is minted."""
    if ID_SEPARATOR in str(name):
        raise ValueError(
            f"{what} {name!r} contains {ID_SEPARATOR!r}, which is the sequence "
            f"ID separator. IDs are parsed by splitting on it, so this name "
            f"would produce IDs that cannot be read back. Rename it."
        )
    return str(name)


def id_prefix(collection, dataset_name, split, major_version=DEFAULT_MAJOR_VERSION):
    """Everything in a sequence ID up to and including the last separator.

    A literal prefix of every ID in the split, so a validator can reject a file
    for the wrong benchmark or a stale version by string comparison alone.
    """
    assert_id_safe_name(collection, "collection")
    assert_id_safe_name(dataset_name, "dataset_name")
    assert_id_safe_name(split, "split")
    assert_id_safe_name(major_version, "major_version")
    return ID_SEPARATOR.join(
        [str(collection), str(dataset_name), str(major_version), str(split), ""]
    )


def sequence_ids(collection, dataset_name, split, n_rows,
                 major_version=DEFAULT_MAJOR_VERSION):
    """The IDs of a split of `n_rows`, in row order, as a pandas Series."""
    if n_rows < 0:
        raise ValueError(f"n_rows must not be negative, got {n_rows}")
    limit = 10 ** ID_INDEX_WIDTH
    if n_rows > limit:
        raise ValueError(
            f"{collection}/{dataset_name} split {split} has {n_rows} rows, "
            f"which does not fit in ID_INDEX_WIDTH={ID_INDEX_WIDTH} digits "
            f"(limit {limit}). Widening it renumbers every ID in the corpus, "
            f"so it is a major version bump for every dataset, not a patch."
        )
    prefix = id_prefix(collection, dataset_name, split, major_version)
    index = pd.Series(np.arange(n_rows, dtype=np.int64), dtype="int64")
    return prefix + index.astype(str).str.zfill(ID_INDEX_WIDTH)


def parse_sequence_id(identifier):
    """`GUE_v2:tf_mouse_2:v1:test:0000142` -> (collection, dataset, version, split, 142)."""
    parts = str(identifier).split(ID_SEPARATOR)
    if len(parts) != 5:
        raise ValueError(
            f"sequence ID {identifier!r} has {len(parts)} fields, expected 5: "
            f"<collection>:<dataset>:<major version>:<split>:<index>"
        )
    collection, dataset_name, major_version, split, index = parts
    if len(index) != ID_INDEX_WIDTH or not index.isdigit():
        raise ValueError(
            f"sequence ID {identifier!r} ends in {index!r}, which is not "
            f"{ID_INDEX_WIDTH} digits"
        )
    return collection, dataset_name, major_version, split, int(index)


def assign_sequence_ids(df, collection, dataset_name, split,
                        major_version=DEFAULT_MAJOR_VERSION):
    """Return `df` with `id` and `row_index` as its first two columns.

    Idempotent: existing columns are renumbered from the current row order, so
    rewriting an unchanged file reproduces it. Asserts that the index equals
    row order.
    """
    out = df.drop(columns=[c for c in (ID_COLUMN, ROW_INDEX_COLUMN)
                           if c in df.columns]).reset_index(drop=True)

    row_index = pd.Series(np.arange(len(out), dtype=np.int64))
    identifiers = sequence_ids(collection, dataset_name, split, len(out),
                               major_version)

    out.insert(0, ROW_INDEX_COLUMN, row_index)
    out.insert(0, ID_COLUMN, identifiers)

    expected = np.arange(len(out), dtype=np.int64)
    if not np.array_equal(out[ROW_INDEX_COLUMN].to_numpy(), expected):
        raise AssertionError(
            f"{collection}/{dataset_name} split {split}: {ROW_INDEX_COLUMN} "
            f"does not equal row order"
        )
    if len(out):
        parsed = np.array([parse_sequence_id(i)[4] for i in out[ID_COLUMN]])
        if not np.array_equal(parsed, expected):
            raise AssertionError(
                f"{collection}/{dataset_name} split {split}: the index parsed "
                f"back out of {ID_COLUMN} does not equal row order"
            )
    return out


def write_split(df, out_path, collection, dataset_name, split,
                major_version=DEFAULT_MAJOR_VERSION, *, name=None):
    """Assign sequence IDs and write the split. Returns the frame as written.

    The bytes depend only on the rows and `name`, so a checksum does not change
    between runs: the gzip header's mtime is pinned to 0, and its file name is
    `name`, by default the file name of `out_path`. A caller that writes to a
    temporary file and renames it passes the final name as `name`.
    """
    out = assign_sequence_ids(df, collection, dataset_name, split,
                              major_version)
    stem = name or Path(out_path).name
    if stem.endswith(".gz"):
        stem = stem[: -len(".gz")]

    with open(out_path, "wb") as raw:
        # Pinned too: a checksum should not move because a standard library did.
        with gzip.GzipFile(filename=stem, mode="wb", fileobj=raw,
                           mtime=0, compresslevel=9) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8",
                                  newline="") as text:
                out.to_csv(text, index=False, lineterminator="\n")
    return out


def get_dataset_size(df):
    return int(df.shape[0])

def get_class_ratio(df, col, task_type):
    if task_type == "Regression":
        return float('nan')
    else:
        counts = df[col].value_counts(normalize=True).sort_index()
        return {int(k): round(float(v), 2) for k, v in counts.items()}

def get_column_list(df):
    return df.columns.tolist()

def get_unique_labels(df, label_col, task_type):
    if task_type == "Regression":
        return {
            "min": float(df[label_col].min()),
            "max": float(df[label_col].max()),
            "median": float(df[label_col].median())
        }
    else:
        return sorted(df[label_col].unique().tolist())

def get_alphabets(df, seq_col):
    alphabets = {}
    for col in seq_col:
        chars = set("".join(df[col].astype(str).unique()))
        alphabets[col] = sorted(chars)
    return alphabets

def get_seq_length(df, seq_col):
    seq_lengths = {}
    for col in seq_col:
        lengths = df[col].astype(str).apply(len)
        seq_lengths[col] = {
            "min": int(lengths.min()),
            "max": int(lengths.max()),
            "median": int(lengths.median())
        }
    return seq_lengths

def compute_metadata(df, seq_col, label_col, task_type):
    return {
        "seq_length": get_seq_length(df, seq_col),
        "seq_alphabet": get_alphabets(df, seq_col),
        "labels": get_unique_labels(df, label_col, task_type),
        "dataset_size": get_dataset_size(df),
        "class_ratio": get_class_ratio(df, label_col, task_type),
        "all_columns": get_column_list(df),
    }

def merge_metadata(a, b):
    return {**a, "split_metadata": b}

def get_labels_for_size_check(df, label_col, task_type):
    if task_type == "Regression":
        threshold = df[label_col].median()
        labels = df[label_col].apply(lambda x: "high" if x >= threshold else "low")
        return labels, threshold

    return df[label_col], None

def get_dataset_size_check(df, label_col, task_type, min_examples=500):
    labels, threshold = get_labels_for_size_check(df, label_col, task_type)
    class_counts = labels.value_counts()
    meets_criteria = len(class_counts) == 2 and bool((class_counts >= min_examples).all())

    return {
        "meets_criteria": meets_criteria,
        "class_counts": class_counts.to_dict(),
        "threshold": threshold,
    }

def get_dataset_size_exclusion_reason(size_check, task_type):
    if size_check["meets_criteria"]:
        return None

    if task_type == "Regression":
        return REGRESSION_DATASET_TOO_SMALL_EXCLUSION_REASON

    return BINARY_CLASSIFICATION_DATASET_TOO_SMALL_EXCLUSION_REASON

def unify_split_name(split_name):
    split_name_map = {
        "train": "train",
        "dev": "val",
        "val": "val",
        "valid": "val",
        "leftout": "test_leftout",
        "test": "test",
    }
    return split_name_map.get(split_name, split_name)

def replace_empty_and_nan_with_none(obj):
    if not isinstance(obj, (dict, list)) and pd.isna(obj):
        return None

    if isinstance(obj, dict):
        for key, value in obj.items():
            obj[key] = replace_empty_and_nan_with_none(value)
        return None if len(obj) == 0 else obj

    if isinstance(obj, list):
        for idx, value in enumerate(obj):
            obj[idx] = replace_empty_and_nan_with_none(value)
        return None if len(obj) == 0 else obj

    return obj

def unify_collection_split_names(collection_metadata):
    for dataset in collection_metadata.get("datasets", []):
        splits = dataset.get("splits")
        split_metadata = dataset.get("split_metadata")

        if splits is None:
            continue

        if isinstance(splits, (list, tuple)):
            unified_splits = []
            seen = set()
            for split in splits:
                normalized_split = unify_split_name(split)
                if normalized_split not in seen:
                    unified_splits.append(normalized_split)
                    seen.add(normalized_split)
            dataset["splits"] = unified_splits

        if isinstance(split_metadata, dict):
            unified_split_metadata = {}
            for split_name, metadata in split_metadata.items():
                normalized_split = unify_split_name(split_name)
                if normalized_split in unified_split_metadata:
                    raise ValueError(
                        f"Duplicate normalized split '{normalized_split}' in dataset "
                        f"'{dataset.get('dataset_name', 'unknown')}'."
                    )
                unified_split_metadata[normalized_split] = metadata
            dataset["split_metadata"] = unified_split_metadata

    return collection_metadata

def clean_whitespace(df, seq_col, label_col):
    seq_cols = [seq_col] if isinstance(seq_col, str) else list(seq_col)
    label_cols = [label_col] if isinstance(label_col, str) else list(label_col)
    for col in seq_cols + label_cols:
        df[col] = df[col].apply(lambda x: x.strip() if isinstance(x, str) else x)
    return df
