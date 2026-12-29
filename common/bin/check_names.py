#!/usr/bin/env python3
"""One spelling per check and per key column, whichever tool version wrote the table.

genomic-benchmarks-qc renamed two things the audit reads by name: the check "Per
reverse position nucleotide content" is now "Per position reversed nucleotide
content", and the dataset column of the three combined tables is now
`dataset_name`, not `dataset`. Tables from before and after each rename exist, so
every reader normalises here instead of forking its constants, labels and columns.

A renamed key column is the dangerous one: a `KeyError` in one script and a wrong
join in another. This normalises *forward*, to `dataset_name`, the spelling of the
tool, the collection metadata and the deposited tables (the corpus run on Zenodo).
"""

# Old name -> current name. Add a line per rename; nothing else changes.
CHECK_ALIASES = {
    "Per reverse position nucleotide content": "Per position reversed nucleotide content",
}

# Column spelling -> the one every reader downstream uses; `dataset` is only found
# in a table written before the rename.
COLUMN_ALIASES = {
    "dataset": "dataset_name",
}


def canonical_check(name):
    """Current name for one check, passing anything unrecognised through."""
    return CHECK_ALIASES.get(name, name)


def canonicalize_checks(table, column="check"):
    """Rename checks in place in a long-format QC table, and return it.

    Does nothing when the column is absent, so it applies to any combined table.
    """
    if column in table.columns:
        table[column] = table[column].map(canonical_check)
    return table


def canonicalize_columns(table):
    """Rename aliased key columns in a QC table, and return it.

    Raises when both spellings are present: silently picking one would drop rows
    on the next join.
    """
    collisions = [old for old, new in COLUMN_ALIASES.items()
                  if old in table.columns and new in table.columns]
    if collisions:
        raise SystemExit(
            f"QC table carries both spellings of the same key column: "
            f"{', '.join(f'{c} and {COLUMN_ALIASES[c]}' for c in collisions)}. "
            "One of them is stale; drop it before reading the table.")
    return table.rename(columns=COLUMN_ALIASES)


def canonicalize(table, column="check"):
    """Both renames at once - what a reader of a combined QC table wants."""
    return canonicalize_checks(canonicalize_columns(table), column)


def canonical_row_key(row, column="dataset_name"):
    """`row[column]` from a csv.DictReader row, under either spelling.

    For the one reader that uses the standard library; the pandas readers use
    `canonicalize_columns`.
    """
    if column in row:
        return row[column]
    for old, new in COLUMN_ALIASES.items():
        if new == column and old in row:
            return row[old]
    raise KeyError(column)
