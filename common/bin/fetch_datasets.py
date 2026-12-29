#!/usr/bin/env python3
"""Download the published split files into `datasets/`, and check each against its SHA-256.

`datasets/` is not in git. Each split in `datasets/*/*_metadata.json` names its file
three ways: `dataset_path`, where this repository reads it; `dataset_url`; and
`sha256`, of the file at that URL. Where the licence permits redistribution, the URL
is the published copy, byte-identical to what the curation notebook writes, so a
download replaces the notebook. Otherwise (`denied` or `unknown`) the URL is the
upstream source file, to which the local file adds `id` and `row_index` columns:
only the notebook can make it, so those splits are listed with their notebook.

    fetch_datasets.py                              # check only; download nothing
    fetch_datasets.py --download                   # download the missing files
    fetch_datasets.py --download --collections BEACON,miRBench

A file on disk that does not match its checksum is reported and left alone; delete it
and run with `--download` again. Standard library only, so it runs before any
environment exists. Exits non-zero if a published file is missing or does not match.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CHUNK = 1 << 20


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(CHUNK), b""):
            digest.update(block)
    return digest.hexdigest()


def splits(datasets_dir: Path, collections: set[str] | None):
    """(collection, redistribution, dataset_path, dataset_url, sha256) for every split file."""
    for meta_file in sorted(datasets_dir.glob("*/*_metadata.json")):
        record = json.loads(meta_file.read_text())
        collection = record["collection"]
        if collections and collection not in collections:
            continue
        default = (record.get("licence") or {}).get("redistribution")
        for entry in record["datasets"]:
            # A dataset's own licence wins over its collection's.
            redistribution = (entry.get("licence") or {}).get("redistribution") or default
            for split in (entry.get("split_metadata") or {}).values():
                yield (collection, redistribution, split["dataset_path"],
                       split["dataset_url"], split["sha256"])


def download(url: str, dest: Path, expected: str) -> bool:
    """Fetch `url` beside `dest`, and move it into place only if its checksum matches."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    request = urllib.request.Request(url, headers={"User-Agent": "fetch_datasets.py"})
    with urllib.request.urlopen(request, timeout=120) as response, part.open("wb") as out:
        shutil.copyfileobj(response, out, CHUNK)
    if sha256(part) != expected:
        part.unlink()
        return False
    part.replace(dest)
    return True


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--datasets-dir", type=Path, default=ROOT / "datasets",
                        help="the folder that holds <collection>/<collection>_metadata.json")
    parser.add_argument("--collections",
                        help="comma-separated collections to check; all by default")
    parser.add_argument("--download", action="store_true",
                        help="download the published files that are missing")
    args = parser.parse_args()
    collections = set(args.collections.split(",")) if args.collections else None

    counts = {"ok": 0, "downloaded": 0, "notebook": 0}
    problems = []
    notebooks = {}
    for collection, redistribution, path, url, expected in splits(args.datasets_dir, collections):
        dest = args.datasets_dir / path.lstrip("./")
        if redistribution != "permitted":
            counts["notebook"] += 1
            notebooks.setdefault(collection, []).append(dest)
            continue
        if dest.exists():
            if sha256(dest) == expected:
                counts["ok"] += 1
            else:
                problems.append(f"DIFFERS   {dest}: not the file the metadata names")
            continue
        if not args.download:
            problems.append(f"MISSING   {dest}")
            continue
        print(f"download  {url}", file=sys.stderr)
        if download(url, dest, expected):
            counts["downloaded"] += 1
        else:
            problems.append(f"BAD       {url}: the download does not match its sha256")

    for collection, files in notebooks.items():
        missing = sum(1 for dest in files if not dest.exists())
        print(f"notebook  {collection}: {len(files)} files ({missing} missing) are made only by "
              f"curation/{collection}/{collection}.ipynb (REPRODUCE.md step 2)")
    for line in problems:
        print(line)
    print(f"{counts['ok']} published files match their sha256, {counts['downloaded']} downloaded, "
          f"{len(problems)} problems; {counts['notebook']} files come from a notebook.")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
