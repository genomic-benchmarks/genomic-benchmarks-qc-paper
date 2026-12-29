# Dataset QC Pipeline

Runs [`genomic-benchmarks-qc`](https://github.com/genomic-benchmarks/genomic-benchmarks-qc)
(`gb-qc`) over the curated dataset collections: validates the collection metadata,
parses the dataset/split entries, runs the class and split evaluations, and combines
every report into three tables.

It stops at the measurements. Interpreting them is the job of
[dataset_audit](../dataset_audit), which reads the tables published here (or an
archived copy) and never re-runs the QC: a full QC run is tens of CPU-hours, the audit
a couple of minutes.

## Prerequisites

- **Java** 17 or later on `PATH` (Nextflow requires Java).
- **Nextflow** >=25.10.0 (see `nextflow.config`), in a conda environment named
  `nextflow`, which the launcher expects:

  ```bash
  conda create -n nextflow -c conda-forge -c bioconda nextflow
  conda activate nextflow
  ```

- **Conda / Mamba.** Each process builds its environment from `envs/`, cached in
  `../../.conda_cache` (outside the disposable `work/`).
- **Network.** MMseqs2 need not be installed: `EVALUATE_SPLITS` downloads the pinned
  release in each task and verifies its checksum.

| Environment (`envs/`) | Used by |
|---|---|
| `gb-qc-env.yml` | `EVALUATE_CLASSES`, `EVALUATE_SPLITS`: `genomic-benchmarks-qc`, pinned |
| `utils-env.yml` | `VALIDATE_METADATA`, `PARSE_METADATA`, `COMBINE_*`, `DERIVE_DATA4AGENTS_RECORD`: one environment for all plain-Python steps |
| `archive-env.yml` | `PREPARE_ZENODO_ARCHIVE`: `zip`/`unzip` |

The `conda` directives use `${projectDir}/envs/...` because Nextflow resolves a
relative conda path against the launch directory; `nextflow lint`'s warning about
`projectDir` is meant for input files.

## How to run

```bash
./run_pipeline.sh
```

or explicitly:

```bash
nextflow run main.nf \
    --dataset_dir /path/to/datasets \
    --results_dir /path/to/results \
    --metadata_schema /path/to/metadata.schema.json \
    --max_labels 2 \
    -profile conda,slurm
```

`run_pipeline.sh` reads from the environment:

- `PROFILE`, default `conda,local`, so a fresh clone runs without a scheduler. It is a
  variable because Nextflow refuses a second `-profile`.
- `RUN_LABEL`: the run publishes to `../../runs/dataset_qc/<today>_<label>/` (default
  `unlabelled`). `RESULTS_DIR` overrides the whole path, `DATASET_DIR` the input root.
- `COLLECTIONS` (or `--collections`): a comma-separated subset:

  ```bash
  ./run_pipeline.sh --collections BEACON,OmniGenBench
  COLLECTIONS=BEACON,OmniGenBench ./run_pipeline.sh
  ```

  Only the listed collections run (default: `params.collections`); none is discovered
  from `--dataset_dir`, and a listed one missing there fails the run with
  `Metadata file not found: .../{collection}/{collection}_metadata.json`.
- `RESUME_SESSION` pins `-resume` to a session id. A bare `-resume` takes the latest
  entry in `.nextflow/history`, which can be a `-preview` run with no task cache, and
  silently recomputes `EVALUATE_SPLITS`. `RESUME_SESSION=''` starts fresh, as a new
  `gb-qc` version needs: every task hash changes anyway.

On a cluster, submit the same launcher:

```bash
PROFILE=conda,slurm COLLECTIONS=BEACON RUN_LABEL=beacon \
  sbatch --export=ALL slurm_job.sh
```

`slurm_job.sh` is an untracked wrapper that sets up the site and `exec`s the launcher.
`#SBATCH` lines take no variables, so it holds one cluster's absolute paths; write
your own.

Resources are parameters in [nextflow.config](nextflow.config)
(`class_default_cpus/memory/time`, `split_default_cpus/memory/time`). The local
executor aborts a task that asks for more CPUs than the machine has, so scale them
down for a local run, e.g. `--class_default_cpus 2 --split_default_cpus 2`.

## The per-position window (`end_position`, `min_coverage`)

Both are set in [nextflow.config](nextflow.config), one place for every way of
launching. They decide how far the per-position checks scan in from the 5′ and 3′
ends, and how much of that scan may be flagged:

- `end_position = null` (default): `gb-qc` scans to the last position that at least 50
  sequences of each class reach. A number is a hard cap on top, clamped to the longest
  sequence; a fixed 200 cannot see positional separability beyond the first and last
  200 nt of the longer datasets.
- `min_coverage = null` (default): the tool's 0.25. A position is flagged only if at
  least 25% of each class reaches it, on top of the 250 sequences every compared
  position needs; past that it is `Unknown`.

Omitting `--end-position` is not the same as passing a large number, so
[modules/evaluate_classes.nf](modules/evaluate_classes.nf) drops each flag when its
parameter is null. `evaluate-splits` has no window.

**`Unknown` is not `Pass`:** the comparison was not made (fewer than 250 sequences in
a class, or a position too little of the class reaches). The combined tables carry
these rows unchanged. A rollup takes the worst verdict and is `Unknown` only when
every position is; the tool applies this to its aggregate rows, and
[dataset_audit](../dataset_audit/) again per dataset and per collection.

## Pinned versions

[envs/gb-qc-env.yml](envs/gb-qc-env.yml) pins `genomic-benchmarks-qc==1.0.0` from PyPI,
and Python and every pip package at the versions that made the published run (only
conda's system libraries are left to the solver). Flags are thresholds on a computed
score, so a version bump can move them: bump deliberately and note it alongside the
results it changes. Each task's `command.log` records the `gb-qc` version that ran and
the exact command line. `params.mmseqs_version` / `params.mmseqs_sha256` pin the
aligner to the release the tool is tested against: a different aligner would change
every leakage number. Nothing in this repository compares two runs.

## Inputs

- `{collection}/{collection}_metadata.json` under `--dataset_dir`, per collection.
- The schema, by default `${baseDir}/../../datasets/metadata.schema.json`
  (`--metadata_schema`). It pins each collection file's `schema_version` with `const`,
  so a schema change edits the `const` and all seven collection files in one commit;
  a file left behind fails with `$.schema_version: '1.0' was expected`. See
  `datasets/metadata_schema_docs.md`.

## Outputs

In `../../runs/dataset_qc/<date>_<label>/` (`--results_dir`).
`runs/dataset_qc/published` links the run the paper reports, which `core_set`,
`dataset_audit`, `design_studies`, `joint_checks` and `mirbench_history` read by
default. Results are archived to Zenodo, not kept in git.

- `validation/{collection}_metadata_validation.txt`: schema errors, then class-key
  errors (the classes `label_categories` names against the classes the splits contain,
  which JSON Schema cannot check; run only on a schema-clean collection, and the
  report says when it was not). A failing collection is skipped; if all fail, the
  pipeline aborts with the list.
- `metadata/{collection}_metadata.tsv`: the dataset/split entries the QC ran on.
- `datasets/{collection}/{dataset}/{split}/class/…`: the `evaluate-classes` tree as the
  tool wrote it, one directory per sequence column and one per comparison inside it,
  each with `gb-qc-report.csv`, `gb-qc-report.html`, `plots/` and (where there are
  any) `gb-qc-duplicates.txt`; `command.log` beside it.
- `datasets/{collection}/{dataset}/splits/{train}_vs_{test}/split/…`: the same for
  `evaluate-splits`.
- `combined_classes_results.csv`: every dataset × split × aggregate check.
- `combined_classes_results_full.csv`: the same plus the per-position and per-k-mer
  breakdowns.
- `combined_splits_results.csv`: leakage per split pair, plus one synthetic worst-case
  row per dataset.
- `zenodo/{collection}-{dataset}.zip`: one dataset's HTML reports (see
  [Publishable archives](#publishable-archives-zenodo)).
- `data4agents/`: the tables and archives without the test splits (see
  [The data4agents record](#the-data4agents-record)).
- `pipeline_info/`: Nextflow's trace, timeline, report and DAG, stamped with the start
  time so that a `-resume` that only republishes cannot replace the trace with
  all-`CACHED` rows. `bin/summarise_task_times.py` reads the median time of each
  command off the trace: the "about 14 s" of the Introduction (14.0 s for
  `evaluate-classes`, 14.3 s for `evaluate-splits` in the published run).

The tables name a dataset by `collection` and `dataset_name`, as the metadata does, so
they join without renaming a column. With several sequence columns `gb-qc` also writes
a `merged` report over all of them concatenated; that is the one the combined tables
carry ([main.nf](main.nf) picks it by directory name).

Each split task deletes MMseqs2's working files (the hit table and the two FASTAs it
searched): 207.5 of the 209.7 GB a full run writes. Without them a run publishes about
2 GB. Nothing reads the hits; the leakage percentages are in the reports and the
combined table.

## What a reader may rely on

These read a finished run, and none of them re-runs it:

| Reader | What it reads |
|---|---|
| `core_set` | `combined_classes_results.csv` and `combined_splits_results.csv`, because its rule is over every split and the audit summarises only the reference one |
| `dataset_audit` | the three combined tables, by name, at the root |
| `design_studies` | `datasets/…/class/*/*/gb-qc-report.html` — the per-comparison class sizes, which are in the reports and not in the tables — and `combined_splits_results.csv`, for the reporter-library study |
| `joint_checks` | `combined_classes_results_full.csv`, to validate its feature set against the AUROCs the tool published |
| `mirbench_history` | as its `after_run`: the class and split reports of `AGO2_eCLIP_Manakov2022` under `datasets/`, and `combined_splits_results.csv` |
| a reader who unpacked the Zenodo archive | all of the above |
| `genomic-benchmarks-data4agents` | `data4agents/`, through its own Zenodo record |

No shared import holds these paths, so a rename in one pipeline is a silent wrong
answer in another: `combine_splits_results.py` and `build_audit_summary.py` each spell
out `Split leakage (percentage_of_leaked_queries)`, and the audit selects rows on it.
[`bin/check_results_contract.py`](bin/check_results_contract.py) checks the contract:
the tables and their columns, a report behind every row and an HTML beside every class
report, one leakage rollup per dataset, one archive per measured dataset, and nothing
about a test split in `data4agents/`. `run_pipeline.sh` runs it after publishing. It
takes any results directory or unpacked archive, needs only the standard library, and
writes nothing:

```bash
python3 bin/check_results_contract.py ../../runs/dataset_qc/published
```

## Publishable archives (`zenodo/`)

`PREPARE_ZENODO_ARCHIVE` runs once every report exists and writes one zip per dataset:

```
<collection>-<dataset>/
├── split/
│   ├── train_val.html
│   └── train_test.html
└── class/
    ├── train/
    │   ├── <seq_col>.html      # one per sequence column, plus merged.html
    │   └── ...
    ├── val/
    └── test/
```

Nothing is recomputed: the reports are renamed so the path, not four directory levels
around a `gb-qc-report.html`, says what each is about.

- Only the HTML goes in: `gb-qc` inlines every plot, so a report renders standalone.
  The CSVs are in the combined tables.
- Column names come from the metadata, because `gb-qc` lower-cases its directory names
  (miRBench's `noncodingRNA` becomes `class/noncodingrna/`).
- Split reports are `train` against each other split: `train_val.html`,
  `train_test.html`, and `train_test_leftout.html` where that split exists. There is
  no `val_test.html`.

## The data4agents record

One run is deposited as two Zenodo records, one per data package. Both packages fetch
the same file names, each from its own record:

| Record | Read by | Files |
|---|---|---|
| `data` | `genomic-benchmarks-data` | the run's three tables and `zenodo/*.zip` |
| `data4agents` | `genomic-benchmarks-data4agents` | the same files in `data4agents/`, without the test splits |

The agents package gives an agent only the train and val splits, and the QC of `test`
and `test_leftout` is information about those splits. So `DERIVE_DATA4AGENTS_RECORD`
keeps the class rows on train and val, the train/val comparison, and the reports in
`class/train/`, `class/val/` and `split/train_val.html`, byte for byte. It recomputes
each leakage rollup from the train/val comparison, since the run's is the worst flag
over all pairs. A dataset with no visible split gets no archive. For a finished run
(seconds, no QC re-run):

```bash
python3 bin/derive_data4agents_record.py ../../runs/dataset_qc/published
python3 bin/check_results_contract.py ../../runs/dataset_qc/published
```

Tests: `python3 bin/test_data4agents_record.py` (8 tests: what the record keeps, and
that the contract check fails a record with a test row, a copied rollup or a test
report).

## Troubleshooting

- `Metadata file not found`: a requested collection is not under `--dataset_dir`.
- Datasets outside the repository layout: point `--metadata_schema` at the right
  `metadata.schema.json`.
- Slurm: check that the `clusterOptions` in `nextflow.config` suit your cluster (e.g.
  localtmp settings).
- `work/` is kept on purpose (`cleanup = false`): `EVALUATE_SPLITS` costs tens of
  CPU-hours, and `-resume` can reuse it only while `work/` survives. Reclaim space with
  `nextflow clean` on dead sessions (`-n` to list first, `-but <session>` to spare the
  live one).
