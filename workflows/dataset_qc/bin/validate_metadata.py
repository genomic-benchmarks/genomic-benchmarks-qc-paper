#!/usr/bin/env python3
# pyright: reportMissingImports=false

import argparse
import json
import math
from pathlib import Path
from jsonschema import Draft202012Validator  # type: ignore[import-not-found]


def _parse_constant(value: str):
    # Convert non-standard JSON constants (NaN/Infinity) into null-equivalents.
    if value in {"NaN", "Infinity", "-Infinity"}:
        return None
    raise ValueError(f"Invalid JSON constant: {value}")

def load_json(path: Path):
    with path.open("r", encoding="utf-8") as handle:
        data = json.load(handle, parse_constant=_parse_constant)
    return data

def _json_path(path_parts):
    return "$" if not path_parts else "$." + ".".join(str(p) for p in path_parts)

def _iter_detailed_errors(error, depth=0):
    indent = "  " * depth
    yield f"{indent}- {_json_path(list(error.absolute_path))}: {error.message}"

    # Expand nested branch failures (eg oneOf/anyOf/allOf) for actionable diagnostics.
    children = sorted(error.context, key=lambda e: (list(e.absolute_path), e.message))
    for child in children:
        yield from _iter_detailed_errors(child, depth + 1)


def _count_detailed_errors(errors):
    total = 0
    stack = list(errors)
    while stack:
        current = stack.pop()
        total += 1
        stack.extend(current.context)
    return total


# The substring the schema's label_categories rule matches on, exactly and
# case-sensitively, so both rules cover the same datasets: the schema requires a
# retained classification dataset to name at least two classes, this check that
# they are the right ones.
CLASSIFICATION_MARKER = "classification"


def _json_label_key(value):
    """Spell an observed label the way a JSON object key spells it (`0` -> `"0"`).

    An integral float loses its `.0`, since int or float depends on the dtype
    pandas inferred, not on the dataset. A null is spelled `null`, as the file
    writes it; no category key can match one.
    """
    if value is None:
        return "null"
    if isinstance(value, float) and value.is_integer():
        return str(int(value))
    return str(value)


def _class_key_errors(metadata):
    """Check that the classes named are the classes the splits actually contain.

    JSON Schema cannot cross-reference `label_categories` against
    `split_metadata.<split>.labels`, so nothing else catches a dataset naming "0"
    and "1" whose split contains a 2, leaving the leaderboard a prediction it has
    no name for. Equality is required both ways: a label with no name cannot be
    reported, and a name with no label in a binary split means a class is absent,
    which leaves accuracy and AUROC undefined. All 184 retained classification
    splits of the corpus are exactly equal.
    """
    errors = []

    for index, dataset in enumerate(metadata.get("datasets") or []):
        if not isinstance(dataset, dict) or dataset.get("excluded") is not None:
            continue
        task_type = dataset.get("task_type")
        if not isinstance(task_type, str) or CLASSIFICATION_MARKER not in task_type:
            continue

        categories = dataset.get("label_categories")
        splits = dataset.get("split_metadata")
        if not isinstance(categories, dict) or not isinstance(splits, dict):
            # Unreachable from main(), whose documents passed the schema; kept so
            # the function is safe to call on its own.
            continue

        name = dataset.get("dataset_name", "<unnamed>")
        named = set(categories)

        for split in sorted(splits):
            split_meta = splits.get(split)
            if not isinstance(split_meta, dict):
                continue
            anchor = f"$.datasets[{index}].split_metadata.{split}"

            labels = split_meta.get("labels")
            if not isinstance(labels, list):
                # Reported, not skipped: otherwise deleting the labels would
                # silence a real mismatch.
                found = "is null" if labels is None else f"is not a list of labels ({labels!r})"
                errors.append(
                    f"{anchor}.labels: {name} is {task_type}, so its labels are the "
                    f"list of classes observed in the split, but the value {found}; "
                    "label_categories cannot be checked against this split"
                )
            else:
                observed = {_json_label_key(value) for value in labels}
                unnamed = sorted(observed - named)
                unobserved = sorted(named - observed)
                if unnamed:
                    errors.append(
                        f"{anchor}.labels: {name} contains label(s) {unnamed} that "
                        f"label_categories does not name; it names {sorted(named)}"
                    )
                if unobserved:
                    errors.append(
                        f"{anchor}.labels: label_categories names class(es) "
                        f"{unobserved} that this split does not contain; it contains "
                        f"{sorted(observed)}"
                    )

            ratio = split_meta.get("class_ratio")
            if isinstance(ratio, dict) and set(ratio) != named:
                errors.append(
                    f"{anchor}.class_ratio: keyed by {sorted(ratio)} but "
                    f"label_categories names {sorted(named)}; a proportion and a "
                    "class name that disagree cannot both be reported"
                )

    return errors


def main():
    parser = argparse.ArgumentParser(description="Validate collection metadata JSON against schema")
    parser.add_argument("--metadata", required=True, help="Path to collection metadata JSON file")
    parser.add_argument("--schema", required=True, help="Path to JSON schema file")
    parser.add_argument("--collection", required=True, help="Collection name used for report text")
    parser.add_argument("--report", required=True, help="Path to write validation report")
    parser.add_argument(
        "--status-file",
        required=False,
        help="Optional status output file containing PASSED or FAILED",
    )
    parser.add_argument(
        "--no-fail",
        action="store_true",
        help="Do not return non-zero exit code when validation fails",
    )
    args = parser.parse_args()

    metadata_path = Path(args.metadata)
    schema_path = Path(args.schema)
    report_path = Path(args.report)

    if not metadata_path.exists():
        raise SystemExit(f"Metadata file not found: {metadata_path}")
    if not schema_path.exists():
        raise SystemExit(f"Schema file not found: {schema_path}")

    schema = load_json(schema_path)
    metadata = load_json(metadata_path)

    validator = Draft202012Validator(schema)
    errors = sorted(validator.iter_errors(metadata), key=lambda e: list(e.absolute_path))

    # Cross-reference only a schema-valid document; on an invalid one this check
    # repeats the schema's errors more loudly. The report says when it did not
    # run, since a silently skipped check looks like one that passed.
    class_key_errors = [] if errors else _class_key_errors(metadata)

    with report_path.open("w", encoding="utf-8") as report:
        report.write(f"Collection: {args.collection}\n")
        report.write(f"Metadata: {metadata_path}\n")
        report.write(f"Schema: {schema_path}\n\n")

        if errors or class_key_errors:
            detailed_count = _count_detailed_errors(errors)
            counts = (
                f"{len(errors)} top-level schema errors, {detailed_count} detailed "
                "errors including nested branches"
                if errors
                else f"{len(class_key_errors)} class-key "
                + ("error" if len(class_key_errors) == 1 else "errors")
            )
            report.write(f"Status: FAILED ({counts})\n")
            if errors:
                report.write("\nSchema errors:\n")
                for err in errors:
                    for line in _iter_detailed_errors(err):
                        report.write(line + "\n")
            if class_key_errors:
                report.write("\nClass-key errors (label_categories vs the splits):\n")
                for line in class_key_errors:
                    report.write(f"- {line}\n")
            else:
                report.write(
                    "\nClass-key check: not run. It cross-references "
                    "label_categories against split_metadata.<split>.labels, which "
                    "is only meaningful once the schema errors above are fixed.\n"
                )
        else:
            report.write("Status: PASSED\n")

    if errors or class_key_errors:
        # No status file on failure: main.nf reads the flag file's presence as PASS.
        if args.no_fail:
            return

        raise SystemExit(
            "Metadata validation failed for "
            f"{args.collection}. See report: {report_path}"
        )

    if args.status_file:
        Path(args.status_file).write_text("PASSED\n", encoding="utf-8")


if __name__ == "__main__":
    main()
