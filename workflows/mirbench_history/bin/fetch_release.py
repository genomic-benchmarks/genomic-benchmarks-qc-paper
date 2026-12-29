#!/usr/bin/env python3
"""Download every earlier release of AGO2_eCLIP_Manakov2022 that was published.

    fetch_release.py <raw_dir>

`manakov2022_biased`: Zenodo record 13909173, the earliest public deposition,
whose record description says it "contains the miRNA frequency class bias". It
ships three negative-sampling ratios (`_1_`, `_10_`, `_100_`); only `_1_` is
fetched, the audited release's 1:1 balance.

`manakov2022_1.0.1`: Zenodo record 14501607, miRBench 1.0.1, the first
corrected release. Its `AGO2_eCLIP_Manakov2022_leftout.tsv.gz` is `test_leftout`
in the audited collection, curated from the same file at record 20540907.
Record 13909173 has no such file, so that state's `test_leftout` is reported as
unmeasured.

miRBench 1.0.3 (record 20540907), the audited corpus, is not fetched: the
corpus-wide run measures it, read from `datasets/miRBench`.

The only step that needs the network. Every file is pinned to its record and to
the SHA-256 of the file the published figure was made from; a download that
differs stops the run.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
from urllib.request import urlopen

RELEASES = {
    "manakov2022_biased": {
        "label": "AGO2_eCLIP_Manakov2022, Zenodo 13909173",
        "record": "13909173",
        "files": {"train": "AGO2_eCLIP_Manakov2022_1_train_dataset.tsv",
                  "test": "AGO2_eCLIP_Manakov2022_1_test_dataset.tsv"},
    },
    "manakov2022_1.0.1": {
        "label": "miRBench 1.0.1",
        "record": "14501607",
        "files": {"train": "AGO2_eCLIP_Manakov2022_train.tsv.gz",
                  "test": "AGO2_eCLIP_Manakov2022_test.tsv.gz",
                  "test_leftout": "AGO2_eCLIP_Manakov2022_leftout.tsv.gz"},
    },
}


# The files the published figure was made from, as `raw/sources.json` records them.
SHA256 = {
    "AGO2_eCLIP_Manakov2022_1_train_dataset.tsv":
        "e63c34e68239575a0eba067594bd7125e3b65fdac9567a5ee5dde40b9ddf353e",
    "AGO2_eCLIP_Manakov2022_1_test_dataset.tsv":
        "26779c4f834b326e25eac48385917dea8fa8a17deddeebc44d6f0ca90fad393b",
    "AGO2_eCLIP_Manakov2022_train.tsv.gz":
        "048ea281760808380e8c727ad1cccc6c85f5f10fd0f0ed1b0aa5aa67d5c1ff3b",
    "AGO2_eCLIP_Manakov2022_test.tsv.gz":
        "1c6d898d7c3682841ab302956e3e8076513bf191b4b21881b1f051519af1c107",
    "AGO2_eCLIP_Manakov2022_leftout.tsv.gz":
        "b6d9d1275a24b35f68249bfedfc281bd0926b30061af36c9ffa5032f5e26daa6",
}


def download(url: str, target: Path) -> tuple[int, str]:
    digest = hashlib.sha256()
    size = 0
    target.parent.mkdir(parents=True, exist_ok=True)
    with urlopen(url, timeout=300) as response, target.open("wb") as handle:
        while chunk := response.read(1 << 20):
            handle.write(chunk)
            digest.update(chunk)
            size += len(chunk)
    return size, digest.hexdigest()


def fetch(release: str, raw_dir: Path, record: str, files: dict[str, str]) -> dict:
    """Download one release into its own subdirectory of `raw_dir`."""
    result = {}
    for split, name in files.items():
        target = raw_dir / release / name
        url = f"https://zenodo.org/records/{record}/files/{name}?download=1"
        size, sha = download(url, target)
        if sha != SHA256[name]:
            raise SystemExit(f"{url}: SHA-256 {sha}, but the published figure was made "
                             f"from {SHA256[name]}")
        result[split] = {"name": name, "path": f"{release}/{name}",
                         "url": url, "bytes": size, "sha256": sha}
        print(f"  {split:<5} {name:<45} {size:>12,} B  {sha[:16]}...")
    return result


def main() -> int:
    raw_dir = Path(sys.argv[1] if len(sys.argv) > 1 else "raw")
    raw_dir.mkdir(parents=True, exist_ok=True)

    releases = {}
    for name, spec in RELEASES.items():
        print(f"{name}: Zenodo record {spec['record']}")
        releases[name] = {
            "label": spec["label"],
            "kind": "zenodo",
            "record": spec["record"],
            "doi": f"10.5281/zenodo.{spec['record']}",
            "files": fetch(name, raw_dir, spec["record"], spec["files"]),
        }
        print()

    (raw_dir / "sources.json").write_text(
        json.dumps({"releases": releases}, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {raw_dir / 'sources.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
