# What do the features of the audit's probe checks recover *together*?

`dataset_qc` and `dataset_audit` read each check on its own, and a dataset's
headline number is the strongest of them, so neither can say what the probe
checks carry jointly. This pipeline fits the QC-feature baseline of Section 2.4
and Methods 4.5: one gradient-boosted model per dataset over the features of the
four probe checks that read the whole sequence, scored on each held-out split.

Nothing here writes to `dataset_qc`, `dataset_audit` or `datasets`. Point
`--qc_results_dir` at an unpacked Zenodo archive and the baseline refits without
rerunning any QC.

## The baseline

One gradient-boosted model per dataset over the audit's own features — length, GC
content, and mono- and dinucleotide frequency — on **all 92** datasets that define
a training split. The two per-position blocks the tool also scores are left out,
so every feature the model reads is an average over the sequence, as a mean-pooled
embedding is. No k-mer past k = 2, no pretraining, no biology.

Its headline table, `corpus_arm/tables/baseline_results.csv`, is the source of
Supplementary Data 3: `common/bin/build_supplementary_data.py` keeps the 39
columns the paper defines and writes the workbook, so a renumbering of the paper
never touches this pipeline. `corpus_arm/RESULTS.md` gives the median test AUROC
and its interquartile range that Section 2.4 quotes, and
`common/bin/build_core_set_table.py` scores the predictions in
`corpus_arm/predictions/` for Table 2.

**It is also a gate.** `corpus_arm/tables/baseline_results.csv` is read by
[core_set](../core_set), which admits a dataset only where the QC-feature baseline
stays strictly below 0.80 on every held-out split. The chain is `dataset_qc →
dataset_audit → joint_checks → core_set`, and each arrow points one way. The
baseline needs no GPU, which is the point: a gate whose input needs a GPU
allocation is a gate nobody recomputes.

## What is built, and what it is checked against

**The recomputed features reproduce the tool's AU-ROC.** Every check the QC run
scored on the reference split is recomputed from this pipeline's own matrix, and
a disagreement past 0.001 fails the task (`validate_features`). A mismatch means
the model is over a different feature set than the one it claims: never turn it
off to get a run through.

The validation also fixes two conventions: positions in a per-position feature
name are **1-based**, and a probe check's reported AU-ROC is **max(a, 1 − a)** —
direction discarded.

## Running it

One pipeline, one command, no GPU.

```bash
PROFILE=conda,slurm sbatch slurm_job.sh   # the cluster
./run_pipeline.sh                         # here, one machine
```

| Stage | What | Tasks | Where |
|---|---|---:|---|
| index | the 92, their size class and predicted matrix width | 1 | CPU |
| fit | one gradient-boosted model per dataset, without the per-position blocks | 92 | CPU, set by `AGO2_eCLIP_Manakov2022` |
| collect | `baseline_results.csv` and `RESULTS.md` | 1 | CPU |

**Without the per-position blocks.** The feature matrix is built and validated
with all six blocks, so every column is checked against the tool, and the two
per-position blocks are cut before anything is fitted.

`slurm_job.sh` is this site's `#SBATCH` header and nothing else: it sets the
environment up and `exec`s the launcher, so the two entry points cannot drift. It
is untracked, because `#SBATCH` lines take no variables and hold one cluster's
absolute paths.

`run_pipeline.sh` refuses to start while a conda build is in progress in the
shared cache, strips a virtualenv off `PATH` before launching, and passes
timestamped trace/report/timeline names so a `-resume` cannot overwrite a
finished run's measured runtimes with a file of `CACHED` rows.

## Results layout

```
runs/joint_checks/<date>_<label>/
  corpus_arm/
    index/       dataset_index.csv      the 92, their size class and predicted width
                 excluded_datasets.csv  the one that cannot be trained, and why
    models/      one manifest per dataset
    predictions/ one row per held-out sequence: split, seq_index, label, score
    tables/      baseline_results.csv   the headline table, and core_set's gate
    RESULTS.md   the median test AUROC that Section 2.4 quotes
  pipeline_info/ trace, report and timeline, timestamped per run
```

## The 92

**92 of the 93 curated datasets.** `miRBench/AGO2_eCLIP_Klimentova2022` ships a
test split and nothing else — it is meant to be scored by a model trained on one
of the other two miRBench datasets — so it goes to
`corpus_arm/index/excluded_datasets.csv` with that reason rather than being
dropped where nobody sees it.

### The 18 regression datasets are fitted twice

Both arms are reported, because they answer different questions.

| Arm | Fitted on | Why it is here |
|---|---|---|
| `classifier` | the target cut at its median | Cutting at the median is what the tool does to a regression target (`_regression_labels`), so this is the only arm whose AUROC is the same kind of number as `max_probe_auroc` and can share an axis with the other 74 datasets. |
| `regressor` | the raw continuous target, squared error | The model of the actual task, keeping what the median cut throws away. Table 2 scores it on the Core Set's regression datasets. |

They share the same features, training pool and early-stopping carve and differ
**only** in objective and early-stopping metric, so a difference between them is
a difference between the two tasks, not between two sets of hyperparameters.

Both are scored by **AUROC against the same median-split labels** — a regressor's
output ranks, so its AUROC is defined and directly comparable — and by **Spearman
ρ against the raw target**. The regressor also gets Pearson r, RMSE and R².
`baseline_results.csv` holds a row per dataset and arm.

One deviation from the tool: the median threshold comes from the **training
pool**, not from each split's own median, because a model has to commit before it
sees test. The feature validation still uses the split's own median — it is a
check on the features, so every other convention has to be held at the tool's.

The summary numbers use the **classifier** arm, the only one that exists for all
92 datasets. `--headline_model` switches that without re-running any training.

### `val` goes into the training pool

A baseline should have every sequence a benchmark user would hand it, so where a
collection ships a validation split it is folded into training. Early stopping
reads a random 10% of that pool, seeded on the dataset's name, and the model is
then refitted on the whole pool at the round it chose.

`corpus-arm-env.yml` pins Python 3.14.8, XGBoost 3.4.1 and scikit-learn 1.9.0,
the versions of the published run; the feature validation asserts against the QC
run's published AUROCs.

## Files

| File | What it is |
|---|---|
| `bin/build_index.py` | The 92, their size class and predicted matrix width |
| `bin/qc_features.py` | The audit's own feature set, and the assertion that it reproduces the tool's AU-ROC |
| `bin/metrics.py` | AUROC, AU-PR and the bootstrap the arm reports |
| `bin/train_baseline.py` | One gradient-boosted model per dataset, both arms on the 18 regression datasets |
| `bin/collect_results.py` | `baseline_results.csv` and `RESULTS.md` |
| `bin/gb_data.py` | Uniform loader driven by the collection metadata records — a link to `common/bin/`, so every pipeline reads the collections the same way |
| `main.nf` | The three stages, and the two input tables it fails on rather than discovering later |
| `modules/corpus_arm.nf` | Index, one model per dataset, the tables |
| `envs/corpus-arm-env.yml` | The environment: XGBoost and the pins the arm's assertions hold |
