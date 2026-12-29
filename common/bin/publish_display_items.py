#!/usr/bin/env python3
"""Copy the paper's display items out of the pipelines and into `manuscript/figures/`.

    publish_display_items.py             # check only; exit 1 if anything is wrong
    publish_display_items.py --copy      # do the copy, then check

The pipelines write into gitignored results directories. This copies each
registered item to `manuscript/figures/`, the one directory that ships, under the
registry's name.

One deliberate command, not a `publishDir` in five `main.nf` files: a pipeline can
be re-run with `--results_dir` elsewhere, and one that published on every run would
silently overwrite the paper's figure with the last exploratory run. The registry's
`source_path` names *which* run is published. Run this when a figure is meant to
change.

Checked either way: every registered item exists at its source, the published copy
is byte-identical to it, and nothing sits in `manuscript/figures/` that the registry
does not know. Items nothing produces yet (`pending()`) are reported as open, not as
failures. So is `superseded`: a run directory still holding an item under an
*older* number, which a re-run after renumbering does not remove.
"""

from __future__ import annotations

import argparse
import hashlib
import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_shared_pins as P  # noqa: E402
import manuscript_items as M  # noqa: E402

# The environment whose matplotlib should have drawn each pipeline's figures.
FIGURE_ENV = {
    "dataset_audit": "workflows/dataset_audit/envs/audit-env.yml",
    "design_studies": "workflows/design_studies/envs/design-studies-env.yml",
    "qc_runtime": "workflows/qc_runtime/envs/qc_runtime_env.yml",
    # `published_scores` and `mirbench_history` draw Figures 5 and 4 in the audit's environment.
    "published_scores": P.REFERENCE,
    "mirbench_history": P.REFERENCE,
    # `none`: written by `common/bin/`, so held to the reference environment.
    "none": P.REFERENCE,
}

# Matplotlib writes its version into every PDF (not the PNG). It is the only way to
# catch a pin bump: the figures on disk are still the old stack's, and with
# unchanged inputs neither a file date nor a checksum moves.
PDF_PRODUCER = re.compile(rb"/Producer \(Matplotlib pdf backend v([0-9][0-9.]*)\)")


def drawn_by(path: Path) -> str | None:
    """The matplotlib version that wrote this PDF, or None if it does not say."""
    match = PDF_PRODUCER.search(path.read_bytes())
    return match.group(1).decode() if match else None

# A stem carries its item's number, so a re-run after renumbering writes the new
# name beside the old one. This splits a stem around the number, to find the same
# item under another number.
NUMBERED = re.compile(r"^((?:supplement_)?(?:figure|table)_)(\d+)(_.+)$")


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()[:12]


def plan(root: Path) -> list[dict]:
    """Every file to publish: one row per item per extension, plus companions."""
    rows = []
    for entry in M.publishable():
        for ext in entry.extensions:
            rows.append({
                "item": M.name(entry.key),
                "key": entry.key,
                "source": root / Path(entry.source_path).with_suffix(f".{ext}"),
                "target": root / M.published(entry.key, ext),
                "companion_of": None,
            })
        for companion in entry.companions:
            source = root / companion
            rows.append({
                "item": f"{M.name(entry.key)} (companion)",
                "key": entry.key,
                "source": source,
                "target": root / M.PUBLISHED_DIR / source.name,
                "companion_of": entry.key,
            })
    return rows


def superseded(root: Path, rows: list[dict]) -> list[str]:
    """Files in the run directories that are this item under an older number.

    A re-run writes the current name and deletes nothing, so both sit side by
    side. `manuscript/figures/` is held to the registry exactly; the run
    directories are not. Reported, never deleted: they are the archive a data
    deposit is cut from.
    """
    stale = []
    for row in rows:
        source = row["source"]
        if source.parent.resolve() == (root / M.PUBLISHED_DIR).resolve():
            continue
        parts = NUMBERED.match(source.stem)
        if not parts:
            continue
        prefix, number, tail = parts.groups()
        for sibling in sorted(source.parent.glob(f"{prefix}*{tail}{source.suffix}")):
            other = NUMBERED.match(sibling.stem)
            if other and other.group(2) != number:
                stale.append(f"{sibling.relative_to(root)} is {row['item']} under "
                             f"its old number, beside {source.name}")
    return sorted(set(stale))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--copy", action="store_true",
                        help="copy the items; without it, only report")
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2],
                        help="repository root (default: inferred from this file)")
    args = parser.parse_args()
    root: Path = args.root

    problems: list[str] = []
    notes: list[str] = []
    rows = plan(root)

    # --- the registry has to be self-consistent before anything is copied ---
    problems += M.verify()

    published_dir = root / M.PUBLISHED_DIR
    if args.copy:
        published_dir.mkdir(parents=True, exist_ok=True)

    print(f"{'item':32} {'state':10} {M.PUBLISHED_DIR}/…")
    print("-" * 96)
    copied = fresh = 0
    for row in rows:
        source, target = row["source"], row["target"]
        in_place = source.resolve() == target.resolve()
        if not source.exists():
            writer = M.item(row["key"]).writer
            problems.append(f"{row['item']}: no source at {source.relative_to(root)}"
                            + (f" - run {Path(writer).name} --out {M.PUBLISHED_DIR}"
                               if in_place and writer else ""))
            state = "NO SOURCE"
        else:
            # An item no pipeline produces is written or edited here, so source and
            # target are one file, and copying a file onto itself raises.
            if args.copy and not in_place and (not target.exists()
                                               or digest(target) != digest(source)):
                shutil.copy2(source, target)
                copied += 1
            if not target.exists():
                problems.append(f"{row['item']}: not published ({target.name})")
                state = "MISSING"
            elif digest(target) != digest(source):
                problems.append(f"{row['item']}: published copy differs from "
                                f"{source.relative_to(root)}")
                state = "STALE"
            else:
                fresh += 1
                state = "in place" if in_place else "ok"
        print(f"{row['item']:32} {state:10} {target.name}")

    # --- was each figure drawn by the matplotlib its pipeline now pins? ---
    for row in rows:
        target = row["target"]
        if target.suffix != ".pdf" or not target.exists():
            continue
        env = FIGURE_ENV.get(M.item(row["key"]).pipeline)
        if not env:
            continue
        pinned = P.read_pins(env).get("matplotlib")
        actual = drawn_by(target)
        if pinned and actual and pinned != actual:
            problems.append(f"{row['item']}: drawn by matplotlib {actual}, but "
                            f"{env} now pins {pinned} - re-render it")

    # --- anything in the directory the registry does not account for ---
    # Files only: a subdirectory is a working set, such as a re-render to compare.
    expected = {row["target"].name for row in rows}
    if published_dir.exists():
        for stray in sorted(published_dir.iterdir()):
            if stray.is_dir():
                continue
            if stray.name not in expected and stray.name != "README.md":
                problems.append(f"unregistered file in {M.PUBLISHED_DIR}/: {stray.name}")

    print(f"{fresh}/{len(rows)} published files current"
          + (f", {copied} copied" if args.copy else ""))

    # Not a failure and not this script's to clean up - see `superseded`.
    notes += superseded(root, rows)

    still_open = M.pending()
    if still_open:
        print(f"\nStill open, not a failure - {len(still_open)} registered item(s) "
              f"nothing produces:")
        for entry in still_open:
            print(f"  {M.name(entry.key):22} {entry.stem:40} cited in "
                  f"{entry.section or 'the manuscript'}")

    if notes:
        print(f"\n{len(notes)} note(s):")
        for note in notes:
            print(f"  - {note}")

    if problems:
        print(f"\n{len(problems)} problem(s):", file=sys.stderr)
        for problem in problems:
            print(f"  - {problem}", file=sys.stderr)
        return 1
    print("\nEvery display item is published and current.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
