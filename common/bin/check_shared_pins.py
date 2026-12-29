#!/usr/bin/env python3
"""Check that the environments drawing figures through `audit_style` agree.

`audit_style` lays figures out at final printed size and places labels by
*measuring text with the real font renderer* (`text_width_inches`). A matplotlib
that measures differently moves panel edges, so one figure family drawn under two
matplotlibs is a silent layout bug. The reference is
`workflows/dataset_audit/envs/audit-env.yml`, whose pipeline's README sets the
layout standard.

Only *declared* divergence passes: an `EXCEPTIONS` entry naming which keys differ
and why. Any other key that drifts still fails.

    python common/bin/check_shared_pins.py          # exit 1 on undeclared drift
    python common/bin/check_shared_pins.py --show   # print the table either way

`--measure` reports what *this* interpreter's matplotlib measures for the strings
the layout is tightest around. Run it under each environment and compare, to
justify a declared divergence, and again before either pin moves.

    .conda_cache/<audit-env>/bin/python common/bin/check_shared_pins.py --measure
    .conda_cache/<design-studies-env>/bin/python common/bin/check_shared_pins.py --measure

No dependencies: the env files are parsed with a regex, so the check runs under any
interpreter, even before an environment is solved.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]

# The reference, and every environment that imports `audit_style`.
REFERENCE = "workflows/dataset_audit/envs/audit-env.yml"
CONSUMERS = [
    "workflows/design_studies/envs/design-studies-env.yml",
    "workflows/qc_runtime/envs/qc_runtime_env.yml",
]

# What has to agree. `matplotlib-base` is `matplotlib` without the GUI backends,
# which a figure written to file never loads, so they compare as one key.
KEYS = ("python", "matplotlib", "pandas", "numpy")
ALIASES = {"matplotlib-base": "matplotlib"}

# Known, deliberate, evidenced divergence: each entry names the keys that may
# differ and why. Empty: every environment in scope lands on the same interpreter.
# Add an entry only when a pin cannot move, and measure first.
EXCEPTIONS: dict[str, dict] = {}

# Pipelines that draw a paper figure *without* `audit_style`, so outside this
# check; listed so the omission is on the record. Empty: every environment either
# imports `audit_style` and is checked above, or uses the audit's own environment
# file for its figure processes.
OUT_OF_SCOPE: dict[str, str] = {}

# Strings the layout has least room for, each at its size: two collection names
# in measured gutters, the widest value inside a mark, the longest axis label, the
# longest check name in a tick column, and the longest title-size string (a
# supplement panel naming the command it measured). If two matplotlibs agree on
# these, they agree where it counts.
#
# The sizes are `audit_style`'s FONT_TICK, FONT_LABEL and FONT_TITLE, as literals
# because this module imports nothing. If those move, move these too.
PROBES = (
    ("Hejret2023", 8.0),
    ("genomic-benchmarks", 8.0),
    ("max_probe_auroc", 8.0),
    ("Dinucleotide frequency", 9.0),
    ("Per sequence dinucleotide content", 8.0),
    ("evaluate-classes  (1 thread)", 10.0),
)


def measure() -> int:
    """Report this interpreter's text metrics, for comparison against another's."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        import matplotlib
        matplotlib.use("Agg")
        import audit_style
    except ImportError as exc:
        print(f"FAIL cannot measure: {exc}\n"
              f"Run this under an environment that has matplotlib - the point is to "
              f"compare one interpreter against another.", file=sys.stderr)
        return 1
    audit_style.apply_style()
    print(f"matplotlib {matplotlib.__version__}  python {sys.version.split()[0]}")
    for text, size in PROBES:
        print(f"  {size:>4} pt  {audit_style.text_width_inches(text, size):.6f} in  {text!r}")
    print("\nIdentical output under two environments is what licenses a declared "
          "divergence in their pins.")
    return 0


_DEP = re.compile(r"^\s*-\s*([A-Za-z0-9_.\-]+)\s*=+\s*([A-Za-z0-9_.*]+)\s*$")
_BARE = re.compile(r"^\s*-\s*([A-Za-z0-9_.\-]+)\s*$")


def read_pins(rel: str) -> dict[str, str]:
    """The pinned versions in one env file, keyed by canonical package name.

    A dependency without a version reads as "unpinned", not skipped: an unpinned
    matplotlib is exactly the drift this check exists for.
    """
    path = REPO / rel
    if not path.exists():
        raise SystemExit(f"no such environment file: {rel}")
    pins: dict[str, str] = {}
    for line in path.read_text().splitlines():
        if line.lstrip().startswith("#"):
            continue
        m = _DEP.match(line)
        if m:
            name, version = m.group(1), m.group(2)
        else:
            m = _BARE.match(line)
            if not m or ":" in line:
                continue
            name, version = m.group(1), "unpinned"
        name = ALIASES.get(name, name)
        if name in KEYS:
            pins[name] = version
    return pins


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--show", action="store_true",
                    help="print the pin table even when everything agrees")
    ap.add_argument("--measure", action="store_true",
                    help="report this interpreter's text metrics instead of checking pins")
    args = ap.parse_args()

    if args.measure:
        return measure()

    ref = read_pins(REFERENCE)
    missing = [k for k in KEYS if k not in ref]
    if missing:
        print(f"FAIL {REFERENCE} is the reference but pins no "
              f"{', '.join(missing)}", file=sys.stderr)
        return 1

    rows = [(REFERENCE, ref, "reference")]
    failures: list[str] = []

    for rel in CONSUMERS:
        pins = read_pins(rel)
        allowed = EXCEPTIONS.get(rel, {}).get("keys", set())
        differs = {k for k in KEYS if pins.get(k) != ref[k]}
        undeclared = sorted(differs - allowed)
        if undeclared:
            failures.append(rel)
            detail = ", ".join(
                f"{k}: {pins.get(k, 'absent')} against the audit's {ref[k]}"
                for k in undeclared
            )
            rows.append((rel, pins, f"UNDECLARED - {detail}"))
        elif differs:
            rows.append((rel, pins, f"declared divergence in {', '.join(sorted(differs))}"))
        else:
            rows.append((rel, pins, "matches"))

    if failures or args.show:
        width = max(len(r) for r, _, _ in rows)
        print(f"{'environment'.ljust(width)}  " +
              "  ".join(k.ljust(11) for k in KEYS))
        for rel, pins, note in rows:
            print(f"{rel.ljust(width)}  " +
                  "  ".join(pins.get(k, '-').ljust(11) for k in KEYS) +
                  f"  {note}")
        print()
        for rel, exc in EXCEPTIONS.items():
            print(f"declared: {rel}\n  why: {exc['why']}\n  evidence: {exc['evidence']}\n")
        for rel, why in OUT_OF_SCOPE.items():
            print(f"out of scope: {rel}\n  {why}\n")

    if failures:
        print(f"FAIL {len(failures)} environment(s) diverge from {REFERENCE} without a "
              f"declaration.\nEither restore the pin, or add an EXCEPTIONS entry in "
              f"{Path(__file__).name} naming the keys and the reason - and measure "
              f"`audit_style.text_width_inches` under both before you do.",
              file=sys.stderr)
        return 1

    print(f"OK {len(CONSUMERS)} environment(s) agree with {REFERENCE} or declare why not.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
