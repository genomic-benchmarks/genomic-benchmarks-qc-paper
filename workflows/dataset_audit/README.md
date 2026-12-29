# Dataset Audit Pipeline

Reads the combined tables of a [dataset_qc](../dataset_qc) run and writes the
audit tables that Section 2.2 quotes numbers from, Figure 2 (audit overview),
Figure 3 (positional anchors) and Supplementary Figure 3 (positional profiles).

It never re-runs QC. The QC takes hours of CPU per collection and the audit takes
minutes, so re-run it whenever a threshold, a grouping or a figure changes.

The Core Set is selected in [core_set](../core_set), not here: its last gate needs
the joint QC-feature scores of [joint_checks](../joint_checks), which reads this
pipeline's `audit/dataset_level_summary.csv`. The chain is dataset_qc,
dataset_audit, joint_checks, core_set.

## Inputs

From `--qc_results_dir` (`run_pipeline.sh` passes `QC_RESULTS_DIR`, default
`../../runs/dataset_qc/published/`; any run under `runs/dataset_qc/` or an unpacked
Zenodo archive), all three written by dataset_qc:

- `combined_classes_results.csv`: class checks, one row per dataset × split × check
- `combined_classes_results_full.csv`: the same plus the per-position and per-k-mer
  breakdowns, for the positional profiles
- `combined_splits_results.csv`: leakage per split pair

From `--dataset_dir`, for each audited collection:

- `{collection}/{collection}_metadata.json`: task category, molecular level,
  species, sizes, sequence length and curation exclusion reason, which the QC
  tables do not carry
- the only sequence files the audit opens: the reference split of each dataset
  with a Fail on `Duplicate Sequences between Labels` or `Unique bases` on that
  split (to count the rows the Fail rests on), and every split of each dataset
  whose examples are sequence pairs (to count reuse of one sequence of a pair)

## Run

```bash
./run_pipeline.sh
```

or explicitly:

```bash
nextflow run main.nf \
    --qc_results_dir ../../runs/dataset_qc/published \
    --dataset_dir /path/to/datasets \
    --results_dir ../../runs/dataset_audit/<date>_<label> \
    -profile conda,local
```

The launcher runs locally; `PROFILE=conda,slurm` submits instead (an environment
variable, because Nextflow refuses a second `-profile`).

Run on a subset of collections with a comma-separated string:

```bash
./run_pipeline.sh --collections BEACON,OmniGenBench
```

The rollup percentages are then over the audited collections only, not the whole
corpus.

## Outputs

Under `--results_dir` (default `../../runs/dataset_audit/<date>_unlabelled/`;
`run_pipeline.sh` sets the label from `RUN_LABEL`):

- `metadata/{collection}_annotations.tsv`: one row per dataset entry, excluded
  entries included, so it also tabulates exclusion criteria.
- `audit/dataset_level_summary.csv`: one row per dataset: annotations, per-check
  flags, strongest probe, leakage, overall verdict. `max_probe_auroc: <split>` is
  the strongest probe re-selected on each split; `strongest_probe_auroc: <split>`
  is the reference split's strongest probe read on each split.
- `audit/summary_by_check.csv`, `summary_by_collection.csv`,
  `summary_by_task_category.csv`, `exclusion_summary.csv`,
  `summary_defects_by_collection.csv`: the rollups.
- `audit/defect_sizes.csv`: for each Fail on `Duplicate Sequences between
  Labels` or `Unique bases` on the reference split, the rows it rests on, the
  highest accuracy any model can reach there, the characters only one class has,
  and the rows made only of those characters.
- `audit/duplication_rates.csv`: for each dataset flagged on `Sequence Duplications
  within Labels` on the reference split, the share of rows that repeat the
  sequence and label of an earlier row, highest first.
- `audit/paired_sequence_reuse.csv`: for each dataset with more than one sequence
  column and each held-out split, the rows that reuse a column's sequence from the
  reference split, and how many of those carry the label that sequence has there.
- `audit/shifted_copies.csv`: for the six GUE v2 enhancer–promoter datasets, per
  held-out split and label, the rows with a shifted copy in the reference split
  (one of the two contains the central 40 nt of the other's sequence, in both
  columns).
- `audit/audit_statistics.csv`: every test statistic the paper quotes from the
  audit, one row each: transfer of the strongest probe from train to test, its
  correlation with training-set size and sequence length, and binary against
  regression datasets.
- `audit/audit_summary.txt`: the headline numbers, human-readable.
- `audit/flag_matrix.csv`: the full per-dataset flag table, the data of
  Supplementary Data 2.
- `plots/figure_2_audit_overview.{png,pdf}`: Figure 2, panels a–f in reading order.
- `plots/figure_3_positional_anchors.{png,pdf}`: Figure 3, per-position probe AUROC
  of the flagged datasets whose signal sits on the coordinate their window was cut
  on.
- `plots/supplement_figure_3_positional_profiles.{png,pdf}`: Supplementary
  Figure 3, the per-position profile of every dataset flagged on the per-position
  check.
- `pipeline_info/`: Nextflow trace, timeline, report and DAG, stamped with the
  run's start time so a re-run cannot overwrite them.

## Environment

All processes share [envs/audit-env.yml](envs/audit-env.yml). Its versions are
pinned because the figures are laid out at final printed size: a matplotlib that
measures text differently moves every panel edge. Built environments are cached in
`../../.conda_cache`. The `conda` directives use `${projectDir}`, because Nextflow
resolves a relative conda path against the launch directory.

## What each stage does

- **`PARSE_ANNOTATIONS`** ([bin/parse_dataset_annotations.py](bin/parse_dataset_annotations.py))
  writes one row per dataset entry of each `{collection}_metadata.json`.

- **`ANALYZE_AUDIT`** ([modules/analyze_audit.nf](modules/analyze_audit.nf)) runs
  five scripts:
  - [bin/build_audit_summary.py](bin/build_audit_summary.py) pivots the combined
    tables to one row per dataset and writes the rollups and
    `audit_statistics.csv`. Class checks are summarised on `--reference_split`
    (default `train`, the split a model is fit on, so a bias there is one it can
    learn). Datasets without that split stay in the per-dataset table but are left
    out of the rollups (`has_reference_split`).

    `Unknown` is not a verdict: one `Fail` and five `Unknown`s is a `Fail`, and a
    rollup is `Unknown` only when every flag under it is. `Unknown` is also kept
    out of every denominator and counted in `n_checks_unknown`, so a dataset too
    small to measure never reads as clean.

    The train-to-test transfer is given two ways: the probe the training split
    selected, read on test (the claim), and the strongest probe re-selected on
    each split.
  - [bin/measure_defect_sizes.py](bin/measure_defect_sizes.py) counts, under the
    tool's own rules, the training rows each Fail on `Duplicate Sequences between
    Labels` or `Unique bases` rests on.
  - [bin/measure_pair_reuse.py](bin/measure_pair_reuse.py) counts held-out pairs
    that reuse one of their two sequences from training, per column, and how often
    the label follows the sequence (only then is reuse leakage). `gb-qc
    evaluate-splits` joins a pair into one sequence before it searches, so its
    scan does not count this.
  - [bin/plot_audit_overview.py](bin/plot_audit_overview.py) draws Figure 2: worst
    flag per dataset and per-check flag rates (a, b), separability and leakage
    with one dot per dataset on panel a's rows (c, d), the strongest probe's
    transfer from train to test and per-task-category flag rates (e, f). A Fail on
    an integrity check or the leakage scan is hatched in a and b.
  - [bin/build_flag_table.py](bin/build_flag_table.py) writes
    `audit/flag_matrix.csv`: every audited dataset × every check, with the check
    order and names of Figure 2, grouped by collection and worst-first within it.
    It includes the datasets the rollups drop; `Reference split` says which split
    a row's class checks were read on, and a check that could not run reads `n/a`.
    It is a table rather than a figure because its 100 rows do not fit one page
    at 8 pt.

- **`PLOT_POSITIONAL_PROFILES`** ([bin/plot_positional_profiles.py](bin/plot_positional_profiles.py))
  draws Supplementary Figure 3, probe AUROC at every position, one panel per
  dataset, and Figure 3 from the same profiles.
  - The panels are every dataset flagged `Warning` or `Fail` on the per-position
    nucleotide content check, read from `combined_classes_results.csv`; the
    breakdown alone cannot say which are flagged.
  - Each panel's peak must equal the aggregate the flag was set from (the tool
    takes the maximum over all position, base pairs); otherwise the two tables
    are from different runs and the script stops.
  - Only the 5′ scan is drawn. At constant length the 3′ scan is the same tests
    read from the other end (verified identical); where lengths vary only the 5′
    scan has absolute coordinates. Every dataset flagged on either per-position
    check is flagged on the 5′ one.
  - A panel ends at the last scored position: a position is scored only on the
    sequences reaching it, and the scan stops at the 75th percentile of length in
    the more restrictive class. Datasets scanned only part-way are marked `*`
    (`human_enhancers_ensembl`, to position 361 of 573), because an unscanned
    region is not evidence of no signal.
  - A dataset with several sequence columns is refused (`n_seq_columns`): the
    tool numbers positions continuously across the columns.
  - Panels are grouped by collection, then dataset name, so datasets built the
    same way sit side by side.

`audit/dataset_level_summary.csv` is also read by [core_set](../core_set), to
choose the Core Set, and by [joint_checks](../joint_checks), for
`max_probe_auroc` and the verdict.

## Conventions

- Figure file stems come from
  [../../common/bin/manuscript_items.py](../../common/bin/manuscript_items.py),
  the one place a display item's number and stem are written. Renumbering the
  paper needs no edit here.
- [../../common/bin/audit_style.py](../../common/bin/audit_style.py) (symlinked as
  `bin/audit_style.py`, shared with five other pipelines) holds the
  colorblind-validated palette, the flag-threshold labels and the symlog leakage
  axis.
- Figures are drawn at final printed size, 183 mm wide. `audit_style` fixes the
  point sizes (`FONT_TITLE` 10 pt down to `FONT_SMALL` 8 pt, the publisher's
  floor), the line weights and `savefig.bbox = None`. So:
  - ink outside the rectangle a panel is given is clipped; `save_figure` reports
    ink past the canvas, and `AUDIT_STYLE_STRICT=1` makes that an error;
  - text does not shrink with its panel. A margin that holds the longest label is
    measured with the real font renderer (`text_width_inches`), not estimated.
- PDFs embed text as TrueType (`pdf.fonttype = 42`); several publishers reject
  matplotlib's Type 3 default.
- [../../common/bin/check_names.py](../../common/bin/check_names.py) (symlinked as
  `bin/check_names.py`) maps check names that genomic-benchmarks-qc renamed onto
  their current spelling as the tables are read, so archived and fresh runs are
  audited by the same code. [core_set](../core_set) reads the same tables through
  it.

## Running a single script

Every script runs standalone against an existing results directory, so a figure
can be redrawn without Nextflow:

```bash
conda env create -f envs/audit-env.yml   # once
conda activate gb-qc-audit

# Read from finished runs; write to a new one. Never write into `published`:
# it is the run the manuscript cites and nothing under runs/ is in git.
QC=../../runs/dataset_qc/published
AUDIT=../../runs/dataset_audit/published
OUT=../../runs/dataset_audit/$(date +%F)_manual

python bin/build_audit_summary.py \
    $QC/combined_classes_results.csv \
    $QC/combined_splits_results.csv \
    $OUT/audit \
    --annotations $AUDIT/metadata/*_annotations.tsv
python bin/plot_audit_overview.py $OUT/audit $OUT/plots
python bin/build_flag_table.py $OUT/audit $OUT/audit
python bin/plot_positional_profiles.py \
    $QC/combined_classes_results.csv \
    $QC/combined_classes_results_full.csv $OUT/plots \
    --annotations $AUDIT/metadata/*_annotations.tsv
```

`metadata/` is the one input none of these scripts writes (`PARSE_ANNOTATIONS`
does), so it is read from a finished audit run.
