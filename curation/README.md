# `curation/` — how `datasets/` was built

Seven upstream collections, one directory and one `uv` environment each: the
seven loaders do not co-exist in one dependency set. Each directory's notebook
writes that collection's split files and metadata record under `datasets/`.

| Step | What runs | What it writes |
|---|---|---|
| 1 | `<collection>/<collection>.ipynb` — seven of them, in any order; they do not read each other | `datasets/<collection>/`: the split files, and the collection's metadata record |
| 2 | `_scripts/add_dataset_annotations.py`, then `_scripts/harmonise_excluded_field.py` | the metadata fields no single notebook can decide |

These are steps 2 and 3 of [REPRODUCE.md](../REPRODUCE.md), the runbook for the
whole paper. 202 of the corpus's 234 split files are published, byte-identical;
`dataset_url` and `sha256` in each collection's metadata name the published
file, and [`common/bin/fetch_datasets.py`](../common/bin/fetch_datasets.py)
downloads them and checks each against its checksum.

`utils.py` is imported by all seven notebooks; its `write_split` settles each
row's `id` and each file's exact bytes. `_mappings/` holds the two CSVs step 2
reads.

## 1. The seven notebooks

1. Install [uv](https://docs.astral.sh/uv/getting-started/installation/).
2. In the collection's directory, `uv sync` creates `.venv/` from its
   `pyproject.toml` and `uv.lock`; then `source .venv/bin/activate`.
3. Open the folder in VS Code (`code .`), select that `.venv` as the notebook's
   kernel, and run the notebook.

The notebooks cache the upstream downloads outside the checkout. Once all seven
have run, that cache is obsolete:

```bash
rm -rf ../raw_data
rm -rf ~/.cache/huggingface/datasets
rm -rf ~/.miRBench/datasets
```

## 2. Annotate the metadata

`task_category`, `molecular_level`, `positive_label`, `scoring_splits` and
`scoring_metric` are decided across collections, and `excluded` arrives spelled
differently in each. The two scripts read `_mappings/` and rewrite every
`datasets/<collection>/<collection>_metadata.json` in place. Their paths are
relative to their own directory, so run them from there:

```bash
cd _scripts
python add_dataset_annotations.py
python harmonise_excluded_field.py
```

## Sequence IDs, and what a re-run costs

`write_split` writes each row's `id` and `row_index` into the split file as it
creates it, and the notebook writes the dataset's `major_version` into the
metadata from the same `DEFAULT_MAJOR_VERSION` that stamps the IDs:

    <collection>:<dataset>:<major version>:<split>:<zero-padded index>
    GUE_v2:transcription_factor_prediction_mouse_2:v1:test:0000142

It also pins the gzip header's modification time and file name and the
compression level, so the same rows produce the same file on every run, and a
published split's SHA-256 is a fact about its rows.

Before re-running a notebook:

- **Sequence IDs are immutable within a major version.** A re-run that changes
  which rows a split holds, or their order, makes every result computed against
  the old indices about different sequences: bump that dataset's major version
  and archive its existing results. The 94 prediction files `joint_checks`
  writes are keyed to these indices.
- **mRNABench re-splits on load.** Its eleven datasets have no upstream split:
  `get_splits` recomputes train/val/test at load time from a seed and a ratio,
  randomly for some datasets and by homology cluster for others, so a different
  `mrna_bench` or scikit-learn can silently produce a different split. The seed
  and the pinned environment in `mRNABench/uv.lock` hold it still.

## What may be republished

Whether a split's file may be published is read from `licence.redistribution` in
each collection's metadata, per collection and per dataset where a collection
mixes them. A `permitted` split is published, and `dataset_url` and `sha256`
name that copy; `denied` and `unknown` leave it to be fetched from its original
source, with `dataset_url` and `sha256` naming that one. `nucleotide_benchmarks`
is `denied` — InstaDeep were asked in September 2026 and declined permission to
re-upload.
