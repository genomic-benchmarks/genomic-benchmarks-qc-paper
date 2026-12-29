# Core Set Pipeline

Chooses the subset of the corpus the paper recommends, and writes down why. One
stage, seconds, one CPU: it reads four tables three other pipelines already wrote
and selects the datasets clean enough to recommend, chosen to span the corpus.
`core_set/core_set.csv` is the data of Table 2, read by
`common/bin/build_core_set_table.py`.

It is its own pipeline because the rule is a conjunction over both halves of the
QC evidence, from [dataset_audit](../dataset_audit) and from
[joint_checks](../joint_checks), and the corpus arm of joint_checks already reads
`dataset_audit`'s `audit/dataset_level_summary.csv`. Selecting here keeps every
arrow pointing one way, and keeps `dataset_audit` cheap to re-run whenever a
figure changes:

```
dataset_qc  ->  dataset_audit  ->  joint_checks  ->  core_set
(CPU-hours)      (minutes)        (20 minutes)      (seconds)
```

Nothing here reads a sequence file or writes outside its own run directory. Every
number it uses was computed upstream and is quoted, not recomputed.

## Inputs

From `--audit_results_dir`, a [dataset_audit](../dataset_audit) run:

- `audit/dataset_level_summary.csv`: one row per dataset — annotations, per-check
  flags on the reference split, strongest single probe, leakage, overall verdict.

From `--qc_results_dir`, a [dataset_qc](../dataset_qc) run or an unpacked archive
of one:

- `combined_classes_results.csv`: the class checks per dataset **and split**.
- `combined_splits_results.csv`: the between-split overlap checks.

  Both are read long rather than taken from the audit's rollup, which summarizes
  class checks on the reference split alone while this rule is over every split. A
  dataset clean on train and flagged on test is not one to put in the set.

From `--corpus_arm_results_dir`, a [joint_checks](../joint_checks) run:

- `tables/baseline_results.csv`: the joint QC-feature model's held-out AUROC per
  dataset and held-out split, the last gate. Also the data of Supplementary
  Data 3.

`main.nf` checks all four before scheduling anything and names the pipeline that
writes each one it cannot find.

## Run

```bash
./run_pipeline.sh
```

Each input defaults to that pipeline's `published` run, so straight after step 6
of [REPRODUCE.md](../../REPRODUCE.md) that is the whole command. Point one at a
dated run to select against it instead, without touching any `published` symlink:

```bash
CORPUS_ARM_RESULTS_DIR=../../runs/joint_checks/<date>_<label>/corpus_arm ./run_pipeline.sh
```

or explicitly:

```bash
nextflow run main.nf \
    --audit_results_dir ../../runs/dataset_audit/published \
    --qc_results_dir ../../runs/dataset_qc/published \
    --corpus_arm_results_dir ../../runs/joint_checks/published/corpus_arm \
    --results_dir ../../runs/core_set/<date>_<label> \
    -profile conda,local
```

The launcher runs locally; `PROFILE=conda,slurm` submits instead (an environment
variable, because Nextflow refuses a second `-profile`).

## Outputs

Published to `runs/core_set/<date>_<label>/core_set/`:

- `core_set.csv`: the selected `(collection, dataset)` pairs in selection order,
  with the annotations and QC numbers behind each, including the joint QC-feature
  AUROC and whether that value is a lower bound.
- `core_set_candidates.csv`: every audited dataset with each gate's verdict, the
  gate that excluded it, and its per-check flags over all splits.
- `core_set_criteria.csv`, `core_set_selection_trace.csv`: the funnel, and one row
  per pick.
- `core_set_summary.txt`: the same, human-readable.

The `core_set/` prefix inside the run directory is kept rather than stripped:
`core_set/core_set.csv` is the path REPRODUCE.md and
`common/bin/build_core_set_table.py` read.

## The stage

**`SELECT_CORE_SET`** ([modules/select_core_set.nf](modules/select_core_set.nf))
runs [bin/select_core_set.py](bin/select_core_set.py), which applies the rule: a
dataset is eligible when genomic-benchmarks-qc returned no `Fail` on any of the
ten checks, in any split it defines or any train-versus-held-out split pair, and
no `Warning` on `Sequence Duplications within Labels`, **and** the joint
QC-feature model, over the features of the four per-sequence probe checks, does
not recover the label on any held-out split. `Warning` is otherwise tolerated:
requiring `Pass` everywhere leaves 4 datasets, all from one collection. The
exception is the one integrity check with a Warning band, where a Warning means a
sequence occurs twice within a class at all; with it, the set holds no duplicated
sequence within a class or between classes. The script's docstring states the rule
in full and records which parts of it predate the results.

The joint gate is the one criterion the ten checks cannot express: each reads a
single feature, so a dataset can pass all ten and still be separated by two of
them together — on this corpus three do, `enhancer_promoter_interaction_HeLa_S3`
at joint AUROC 0.882 behind a strongest single probe of 0.581. Three details of it
are stated where they are implemented: the ceiling is a fixed 0.80, not this fit's
median (0.738); the comparison is strict where the probe gate's is inclusive,
because one is a ceiling to stay under and the other is the tool's own `Fail`
boundary; and a subsampled fit reports a *floor*, sound evidence for exclusion and
the anticonservative direction for admission, so admitted floors are counted in
`core_set_criteria.csv`.

Two traps. The rule reads checks across *every* split, not the reference one. And
`Unknown` is not a `Fail` and does not disqualify — it means the check could not
be scored, and the count travels into the output tables so it is never read as a
pass.

The pipeline requires the joint scores; the script does not. Run by hand with no
`--joint-baseline`, it selects on the ten checks read one feature at a time and
records in `core_set_criteria.csv` and `core_set_summary.txt` that the gate was
not applied.

Eligibility is a filter, not a ranking, so the choice among eligible datasets is
about coverage. They are added one at a time, each time taking the one whose
facets (task category, molecule, task type, collection × task category, size band,
length band, collection, species) add most to the spread of the set. The gain is a
diminishing return, `weight / (1 + already selected sharing that value)`, rather
than a new-value-or-not indicator, so coverage keeps steering the choice after
every value has been hit once. Ties go to the fewest checks flagged on the
reference split, where every dataset is scored, then to the larger test split,
which narrows the interval on any score reported on it, then to the lower leakage
and the alphabetically first name — deterministic, and deliberately not on the
joint AUROC, which would turn the set into a difficulty ranking. `--target-size`
is an upper limit: the selection stops early when its next pick would hold no
facet value the set lacks. `--target-size`, `--max-per-collection`,
`--max-probe-auroc` and `--max-joint-auroc` are exposed as `params.core_set_*`.

The `collection × task category` facet is what stops the set spending two of ten
slots on sibling datasets — two mRNABench RNA-half-life sets differing only in
species — without a special-case rule for siblings.

## Conventions

`bin/check_names.py` is a symlink into [../../common/bin](../../common/bin), not a
copy: it maps check names that genomic-benchmarks-qc has renamed onto their
current spelling as the tables are read, and `dataset_audit` reads the same two QC
tables through the same module. Two copies of an alias table are two chances to
canonicalize a corpus into two different sets of check names.

The conda environment is [dataset_audit's own
file](../dataset_audit/envs/audit-env.yml), named directly rather than copied:
this pipeline reads tables with the same pandas and numpy as the audit, and draws
nothing.

## Running the script alone

```bash
conda env create -f ../dataset_audit/envs/audit-env.yml   # once
conda activate gb-qc-audit

# Read from finished runs; write to a new one. Never write into `published`:
# it is the run the manuscript cites and nothing under runs/ is in git.
QC=../../runs/dataset_qc/published
AUDIT=../../runs/dataset_audit/published
BASELINE=../../runs/joint_checks/published/corpus_arm
OUT=../../runs/core_set/$(date +%F)_manual

python bin/select_core_set.py \
    $AUDIT/audit/dataset_level_summary.csv \
    $QC/combined_classes_results.csv \
    $QC/combined_splits_results.csv \
    $OUT/core_set \
    --joint-baseline $BASELINE/tables/baseline_results.csv
```

The script imports `check_names` from beside it in `bin/`, and Python finds it
there with nothing on `PYTHONPATH`.
