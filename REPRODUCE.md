# Reproducing this paper

Every step, in the order you run it. Commands run from the repository root unless
a step says otherwise.

You need not start at the beginning. Step 4 is the expensive one, and its output
is Zenodo record 23324188. Steps 5, 6 and 7 read only three of its tables, so a
download of those replaces step 4 for them; step 6 also reads the curated
sequences of step 2, which the record does not hold. The miRBench case study and
the size-floor study of step 11 read more of a QC run than the record holds, so
they need step 4. Step 9 runs Agentomics from the pinned public data packages.

1. [Clone, and see what is already here](#1-clone-and-see-what-is-already-here) — seconds
2. [Curate the seven collections](#2-curate-the-seven-collections) — hours, seven notebooks
3. [Annotate the metadata](#3-annotate-the-metadata) — seconds
4. [Measure: `dataset_qc`](#4-measure-dataset_qc) — tens of CPU-hours
5. [Interpret: `dataset_audit`](#5-interpret-dataset_audit) — minutes
6. [The joint QC-feature model](#6-the-joint-qc-feature-model) — about twenty minutes on a cluster, CPU only
7. [Choose the Core Set: `core_set`](#7-choose-the-core-set-core_set) — seconds
8. [Generate the data-package metadata](#8-generate-the-data-package-metadata) — seconds
9. [Develop and evaluate Core Set models: `agentomics`](#9-develop-and-evaluate-core-set-models-agentomics) — model-dependent compute and Codex usage
10. [How the tool scales: `qc_runtime`](#10-how-the-tool-scales-qc_runtime) — CPU-hours
11. [The three method-design studies: `design_studies`](#11-the-three-method-design-studies-design_studies) — minutes
12. [Build the display items](#12-build-the-display-items) — minutes, plus three environments
13. [Verify](#13-verify) — seconds

Steps 5, 6 and 7 run in this order: step 6 joins the verdicts of step 5 to its own
results, and the last gate of step 7 is a value that only step 6 makes. Each one
refuses to start until the one before it has run.

A pipeline reads an earlier result through `runs/<pipeline>/published`, a link to
the run it should read. A clone has no such links (`runs/` is not tracked), so
when a step has finished, link the run it made:

```bash
ln -sn <date>_<label> runs/<pipeline>/published
```

The target is relative to `runs/<pipeline>/`. Without `-f`, `ln` does not replace
an existing link; use `ln -sfn` when you mean to replace it.

The Nextflow steps (4 to 7, 10 and 11) run locally by default; see
[Running on a cluster](#running-on-a-cluster). They need Nextflow 25.10 or later,
which their manifests check; every published run used 25.10.4. Agentomics uses
its own Python wrappers and Docker.

---

## 1. Clone, and see what is already here

Every display item of the paper is committed in `manuscript/figures/`.

```bash
git clone <this repo> && cd genomic-benchmarks-qc-paper
python3 common/bin/publish_display_items.py
```

Without a flag it only checks. It fails if an item is missing, if a copy differs
from its source, if a file in `manuscript/figures/` is not registered, or if a
figure was drawn by a matplotlib other than the one its pipeline pins. In a fresh
clone it reports every pipeline figure as having no source, because there is no
`runs/`: that is expected.

## 2. Curate the seven collections

*Skippable* if you want only the audit. This step builds `datasets/` from the
upstream collections. 202 of its 234 split files are published, byte-identical,
and the committed metadata gives the URL and SHA-256 of each, so one command
downloads and checks them:

```bash
python3 common/bin/fetch_datasets.py --download
```

The other 32, of `nucleotide_benchmarks`, may not be redistributed and come only
from their notebook. Step 5 reads only splits among the 202 (the training splits
of the 21 datasets with a Fail on `Duplicate Sequences between Labels` or `Unique
bases`, and every split of the eight datasets of sequence pairs), so for step 5,
download them and the QC record (step 4). Steps 6, 7 and 11 need this step.

Each collection has its own `uv` environment, because the seven upstream loaders
do not fit in one dependency set. [curation/README.md](curation/README.md) gives
the details, the download caches to delete afterwards, and the cost of a re-run:

```bash
cd curation/BEACON        # and each of the other six
uv sync && source .venv/bin/activate
# run BEACON.ipynb, selecting that .venv as the kernel
```

The seven run in any order: `BEACON`, `GUE_v2`, `OmniGenBench`,
`genomic-benchmarks`, `mRNABench`, `miRBench`, `nucleotide_benchmarks`.

## 3. Annotate the metadata

Two scripts add the fields that no single notebook can decide, from the mappings
in `curation/_mappings/`.

```bash
cd curation/_scripts
python add_dataset_annotations.py      # task_category, molecular_level, positive_label, scoring_splits, scoring_metric
python harmonise_excluded_field.py     # one spelling for the exclusion reasons
```

## 4. Measure: `dataset_qc`

*Skippable* for steps 5, 6 and 7: they read only the three combined tables of
Zenodo record [10.5281/zenodo.23324188](https://doi.org/10.5281/zenodo.23324188).
Download those:

```bash
QC_RECORD="$PWD/runs/dataset_qc/zenodo_23324188"
mkdir -p "$QC_RECORD"
for f in combined_classes_results.csv combined_classes_results_full.csv combined_splits_results.csv; do
    curl -fsSL -o "$QC_RECORD/$f" "https://zenodo.org/records/23324188/files/$f"
done
md5sum -c - <<EOF
8341bde4fe37d30293d867e2ffbe152c  $QC_RECORD/combined_classes_results.csv
28cf462d2a206329956580ab8c8e4690  $QC_RECORD/combined_classes_results_full.csv
5225d013cea9a0525542674f512b377a  $QC_RECORD/combined_splits_results.csv
EOF
```

About 360 MB, nearly all `combined_classes_results_full.csv`. The checksums are
the ones Zenodo lists for the record, so a mismatch is a broken download. Then
link it:

```bash
ln -sn zenodo_23324188 runs/dataset_qc/published
```

The record also holds one zip of HTML reports per dataset, which no step reads.
The companion record
[10.5281/zenodo.23324492](https://doi.org/10.5281/zenodo.23324492) is the same run
without the test splits, for `genomic-benchmarks-data4agents`; it cannot stand in
here, because the audit and the Core Set read the test splits.

Run the step to get the per-comparison report tree under `datasets/`, which the
miRBench case study and the size-floor study of step 11 read:

```bash
cd workflows/dataset_qc
./run_pipeline.sh
```

Tens of CPU-hours, mostly the MMseqs2 search of the leakage scan. `work/` is kept
(`cleanup = false`), so that `-resume` can reuse `EVALUATE_SPLITS`. To run one
collection into its own run directory:

```bash
COLLECTIONS=BEACON RUN_LABEL=beacon ./run_pipeline.sh
```

That writes `runs/dataset_qc/<today>_beacon/`. Every launcher names its run with
`RUN_LABEL`; without it the run is `<today>_unlabelled`.

A full run publishes about 2 GB. Each split task deletes the MMseqs2 hit tables
(207.5 GB in all), because the reports and `combined_splits_results.csv` already
hold the leakage values and no step reads the hits. The launcher ends by checking
the published tree against what steps 5, 6, 7 and 11 read. To check any results
directory:

```bash
python3 workflows/dataset_qc/bin/check_results_contract.py <results-dir>
```

It fails on the Zenodo download, which is only part of a results directory; the
checksums above check that download.

Nothing here uploads anything, and no Zenodo account or token is needed.

## 5. Interpret: `dataset_audit`

Minutes, one CPU. `QC_RESULTS_DIR` defaults to `runs/dataset_qc/published`:

```bash
cd workflows/dataset_audit && ./run_pipeline.sh
```

From the QC run it reads only `combined_classes_results.csv`,
`combined_classes_results_full.csv` and `combined_splits_results.csv` (`main.nf`
names any that is absent). It also reads the committed metadata, the training
splits of the datasets with a Fail on `Duplicate Sequences between Labels` or
`Unique bases` (to count the rows behind each Fail), and every split of the
datasets of sequence pairs (to count the reuse of one sequence of a pair). So it
needs only downloads, not the curation of step 2.

Steps 6 and 7 read its `audit/dataset_level_summary.csv`. Point
`runs/dataset_audit/published` at the run before step 6.

### The miRBench history case study: `mirbench_history`

Figure 4 and Section 2.3: the QC of the two superseded public releases of
`AGO2_eCLIP_Manakov2022`, beside the release that step 4 measured. It reads the
per-comparison reports under the `datasets/` of a full step-4 run, which the
Zenodo record does not hold. If `runs/dataset_qc/published` points at the record,
name a full run with `AFTER_RUN=<run> ./run_comparison.sh`.

```bash
cd workflows/mirbench_history
./run_pipeline.sh                   # minutes, needs the network once (~540 MB)
PROFILE=conda,slurm ./run_qc.sh     # minutes; EVALUATE_SPLITS asks for 32 CPUs
./run_comparison.sh                 # seconds
```

`run_pipeline.sh` fetches and curates the two superseded releases into this
workflow's own `datasets/` (not the shared one, so the counts of step 2 do not
change), then checks that the three states are releases of one dataset.
`run_qc.sh` runs the pipeline of step 4 on them. `run_comparison.sh` reads that
run and `runs/dataset_qc/published`, and writes the figure, its table and the
HTML reports of the tool to `runs/mirbench_history/<date>_before-after/`. Point
`published` at that run before step 12.

## 6. The joint QC-feature model

The QC-feature baseline of Section 2.4: what the features of the audit's probe
checks recover when they are read together rather than one at a time. One
gradient-boosted model per dataset over the features of the four per-sequence
probe checks — length, GC, and mono- and dinucleotide frequency — on all 92
datasets that define a training split. Point `--qc_results_dir` at a `dataset_qc`
results directory or at the Zenodo download of step 4 and the whole arm refits.

**About twenty minutes on a cluster, and no GPU at any stage** — a gate whose
input needs a GPU allocation is a gate nobody recomputes. Most of the time is one
dataset, `AGO2_eCLIP_Manakov2022`, fitted on its full training pool of 2.5 million
sequences. It reads step 5's `audit/dataset_level_summary.csv` to put
`max_probe_auroc` and the audit verdict beside its own scores, and
`corpus_arm/tables/baseline_results.csv` then goes on to step 7 as the Core Set's
last gate.

```bash
cd workflows/joint_checks && ./run_pipeline.sh
```

It also reads the curated sequences under `datasets/`, which step 2 writes and
the record does not carry. Point `runs/joint_checks/published` at the run before
step 7.

## 7. Choose the Core Set: `core_set`

Seconds, one CPU. Reads four tables steps 4, 5 and 6 wrote and nothing else.

```bash
cd workflows/core_set && ./run_pipeline.sh
```

Each input defaults to that pipeline's `published` run, so straight after step 6
that is the whole command. To select against a dated run instead:

```bash
cd workflows/core_set
CORPUS_ARM_RESULTS_DIR=../../runs/joint_checks/<date>_<label>/corpus_arm ./run_pipeline.sh
```

A dataset is eligible when no check returned a `Fail` on any split, no sequence
occurs twice within a class, **and** the joint QC-feature model stays below a
held-out AUROC of 0.80 on every held-out split. The set takes at most ten eligible
datasets and stops earlier when the next pick would add no facet value the set
lacks. The joint half is why this is a separate step rather than the audit's last
stage: each of the ten checks reads one feature, so no table step 5 writes can
answer it, and step 6's corpus arm in turn reads step 5's output. `main.nf` checks
all four tables before scheduling anything and names the step that produces any it
cannot find.

`core_set/core_set_summary.txt` reads the funnel, the picks in order and the
coverage out as text. Step 12 builds Table 2 from `core_set/core_set.csv`: point
`runs/core_set/published` at the run before then.

### Against GENEB: `published_scores`

Figure 5 and Section 2.5: the 40 genomic foundation models that GENEB scores,
beside the audit's flags and the joint QC-feature model, on the 53 datasets whose
test split GENEB shares with the corpus. A minute on one CPU, and nothing is
trained. It re-scores the archived held-out predictions of step 6 in MCC, the
metric of GENEB, beside GENEB's values in
`workflows/published_scores/published_scores.csv` (curated by hand; each value
names the file of GENEB's repository that it came from).

```bash
cd workflows/published_scores && ./run_pipeline.sh
```

It reads step 6 through its `published` link, and only the rows of
`published_scores.csv` marked `confirmed` (the same sequences and labels in the
test split). `geneb/` holds the per-dataset table, the summary that Section 2.5
quotes and Figure 5; point `published` at the run before step 12. One script makes
the test-split comparison behind `confirmed` and checks the column against it. It
downloads the 56 test splits of GENEB and reads those of the corpus from step 2:

```bash
python3 workflows/published_scores/bin/match_geneb_tests.py
```

## 8. Generate the data-package metadata

When step 7 has chosen the Core Set, make the metadata of the two public data
packages from the collection metadata (which holds the `dataset_url` and `sha256`
of every split):

```bash
python curation/_scripts/build_metadata_for_data_packages.py \
  --core_set <path/to/core_set.csv>
```

The CSV needs `collection` and `dataset_name` columns; other columns are ignored.
It writes the seven collection files under
`datasets/metadata_for_data_packages/genomic-benchmarks-data/` and
`datasets/metadata_for_data_packages/genomic-benchmarks-data4agents/`. Both omit
the excluded datasets and the local `dataset_path` and `excluded` fields, and add
the `core_set` flag. The agent-facing copy also omits the `test` and
`test_leftout` splits, and drops a dataset with no split left. The
`metadata.schema.json` and `metadata_schema_docs.md` beside them are kept by hand;
this command does not write them.

## 9. Develop and evaluate Core Set models: `agentomics`

*Skippable* for the QC analyses; Table 2 leaves the agentic cells empty for a
dataset with no predictions. It uses the pinned public data packages, so steps 2
to 8 are not needed. Compute and Codex usage depend on the models developed, and
a rerun can give different models and scores. Setup (Python, Docker and
authenticated Codex) and options:
[workflows/agentomics/README.md](workflows/agentomics/README.md).

Develop models on the full Core Set:

```bash
AGENTOMICS_RUN="workflows/agentomics/work/runs/$(date -u +%Y-%m-%dT%H%M%SZ)_core"
python workflows/agentomics/bin/run_agentomics.py \
    --model gpt-6.1-sol \
    --iterations 1 \
    --results-dir "$AGENTOMICS_RUN" \
    --keep-going
```

Then evaluate the frozen models on all `test` and `test_leftout` splits:

```bash
python workflows/agentomics/bin/run_inference.py \
    --run-dir "$AGENTOMICS_RUN" \
    --keep-going
```

Add `--cpu-only` to both commands without a GPU. Each split gets
`predictions.csv` and `predictions.metrics.json` under
`$AGENTOMICS_RUN/inference/<collection>__<dataset>/<split>/`. Check that every
Core Set dataset completed: inference evaluates only the workspaces in the batch.
Step 12 reads `runs/agentomics/published/inference/`: copy the run's `inference/`
into `runs/agentomics/<date>_<label>/` and point `published` at it.

## 10. How the tool scales: `qc_runtime`

Synthetic data only, so it needs nothing from steps 2 to 7.

```bash
cd workflows/qc_runtime && ./run_pipeline.sh
```

Your runtimes will not be the published ones. Those were measured with the SLURM
executor on one CPU model (`--slurm_constraint=cascade-lake`, a Xeon Gold 6246 at
the MDC; the parameter is empty by default). A local rerun reproduces the shape of
the scaling, not the seconds.

## 11. The three method-design studies: `design_studies`

Supplementary Figures 2 and 4 and the reporter-library leakage of Section 2.2.4:
how the audit's headline depends on the flag thresholds, a test of the tool's
250-sequence size floor, and how much of the leakage in the six mRNABench reporter
libraries is the construct that every sequence carries.

The threshold study reads only the per-dataset table of step 5. The size-floor
study reads the per-comparison class reports under the `datasets/` of a full
step-4 run, named by `QC_RESULTS_DIR`; the Zenodo record is not enough, and
`main.nf` stops at once if `datasets/` is absent. The reporter-library study reads
the curated split files of the six libraries (step 2) from `DATASET_DIR` (the
repository's `datasets/` by default), cuts each sequence down to its variable UTR,
runs `evaluate-splits` on the UTRs, and sets the result beside the
`combined_splits_results.csv` of the step-4 run. A scanning task downloads the
MMseqs2 release that step 4 pins.

`manuscript/figures/` has both formats of Supplementary Figures 2 and 4; the
tables behind them are deposited nowhere, and this step makes them. Its dated
output directory cannot overwrite a run that the paper cites:

```bash
cd workflows/design_studies && RUN_LABEL=rerun ./run_pipeline.sh
```

All three use the `genomic-benchmarks-qc` release of the audit. The threshold
study re-decides published results and runs no check. The reporter-library study
uses the tool, aligner and threshold of step 4. The size-floor study runs in an
environment pinned to 1.0.0, reads its floor from that package, and seeds every
simulated cell. `runs/design_studies/published` is the run that the paper reports.

## 12. Build the display items

The first, third and fifth command run in the audit environment, the second in
the `joint_checks` environment, and the fourth in a virtual environment with only
`openpyxl`. Create the three by path, so that the commands can name them:

```bash
conda env create --prefix .conda_cache/gb-qc-audit \
                 --file workflows/dataset_audit/envs/audit-env.yml
conda env create --prefix .conda_cache/gb-qc-baseline \
                 --file workflows/joint_checks/envs/corpus-arm-env.yml
python3 -m venv .venv && .venv/bin/pip install openpyxl==3.1.5
```

Then run them in this order. The fifth copies the figures of the pipelines beside
the output of the first four and checks all of it:

```bash
export PYTHONPATH=common/bin
AUDIT=.conda_cache/gb-qc-audit/bin/python
BASELINE=.conda_cache/gb-qc-baseline/bin/python

$AUDIT common/bin/build_corpus_tables.py --out manuscript/figures      # Table 1, Supp Table 1
$BASELINE common/bin/build_core_set_table.py --out manuscript/figures  # Table 2
$AUDIT common/bin/draw_tool_overview.py                                # Figure 1
.venv/bin/python common/bin/build_supplementary_data.py \
    --out manuscript/figures                                           # Supp Data 1-4
$AUDIT common/bin/publish_display_items.py --copy                      # everything else
```

All five import `common/bin/manuscript_items.py`, the registry that numbers and
names every display item. The fifth also checks the drawings, so it needs the
pinned matplotlib of the audit environment: `common/bin/audit_style.py` measures
rendered text to place labels, and another version moves them. The second scores
the three baselines of Table 2, so it needs the numpy, pandas, scipy and
scikit-learn of the `joint_checks` environment. It reads the agentic run from
`runs/agentomics/published` and draws the random baseline as the leaderboard does;
with a checkout of genomic-benchmarks-leaderboard beside this one, it also checks
that baseline against the leaderboard's `results/results.json`. It takes about twenty
minutes on one CPU, most of them reading and resampling the 324,171 `test`
sequences of `AGO2_eCLIP_Manakov2022`. The fourth writes the four Supplementary
Data workbooks from the published runs and the corpus table of the first, then
reads each back and compares it with its source.

Figure 1 is a diagram of the tool, laid out in HTML under
`common/tool_overview/`. `draw_tool_overview.py` prints it with headless Chromium
(set `CHROME` if none is on `PATH`) and rasterises the PNG with poppler's
`pdftoppm`. Its fonts, Liberation Sans and DejaVu Sans Mono, are in
`common/fonts/`. Even without `AUDIT_STYLE_STRICT`, it fails on type outside the
lettering band, text over text, a box cut off at the page edge, a page past the
cap, and any Type 3 font.

Add `AUDIT_STYLE_STRICT=1` when you render for the paper: then a figure drawn past
its canvas is an error, not a warning. Ink outside the canvas is clipped, not
shrunk, because the figures are laid out at their printed size and saved with
`bbox=None`.

## 13. Verify

The check of step 1, now in the audit environment: everything that the paper
names is in place, has the paper's name, and was drawn by the pinned stack.

```bash
PYTHONPATH=common/bin .conda_cache/gb-qc-audit/bin/python \
  common/bin/publish_display_items.py
```

---

## Running on a cluster

For the Nextflow steps 4 to 7, 10 and 11; it changes no result. Every pipeline
runs locally by default, and each `nextflow.config` has a `slurm` profile. Select
it with the variable `PROFILE`, not with `-profile`: Nextflow refuses a second
`-profile`, so a fixed one could not be overridden.

```bash
PROFILE=conda,slurm ./run_pipeline.sh                  # submit the tasks to the queue
PROFILE=conda,slurm sbatch --export=ALL slurm_job.sh   # and the launcher with them
```

Each launcher takes its paths from the environment (`DATASET_DIR`, `RUN_LABEL`,
`RESULTS_DIR`, `QC_RESULTS_DIR`, `COLLECTIONS`, `RESUME_SESSION`, as the pipeline
needs): `RUN_LABEL` names the run inside `runs/<pipeline>/`, and `RESULTS_DIR`
replaces the path. No launcher has an `#SBATCH` header, because `#SBATCH` lines
expand no variables. For the second form, write a
`workflows/<pipeline>/slurm_job.sh` that sets up your site and `exec`s the
launcher; `workflows/*/slurm_job.sh` is gitignored.

`--export=ALL` carries the `PATH` of the submitting shell, virtualenv included,
into a job shell that loads no rc file. Every launcher sources
[`common/bin/launcher_env.sh`](common/bin/launcher_env.sh), which stops at launch
if another python shadows the environment's; otherwise a task fails with
`ModuleNotFoundError` for a package that the environment has.
`GB_ALLOW_SHADOWING_PYTHON=1` overrides the check, and `NEXTFLOW_ENV` names the
conda environment that holds `nextflow`.

`qc_runtime` has a `cluster` profile that must come after the executor
(`PROFILE=conda,slurm,cluster`); its `slurm` profile pins a CPU model when
`params.slurm_constraint` names one (empty by default). Check the
`clusterOptions` of each config against your cluster: `dataset_qc` asks for
`--gres=localtmp:5G`, which not every site has. No Nextflow pipeline needs a GPU.
Agentomics (step 9) can use one; `--cpu-only` on both wrappers runs without.
