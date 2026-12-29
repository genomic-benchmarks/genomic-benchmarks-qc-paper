# genomic-benchmarks-qc Runtime Benchmark

Measures how the runtime of `gb-qc evaluate-classes` and `gb-qc evaluate-splits`
changes with sequence length and number of sequences, on synthetic binary-class
datasets. The published run gives the numbers in Methods 4.2, Supplementary Figure 1
and Supplementary Data 4.

## What it does

- Generates one dataset per length/count/replicate (`dataset.csv`, `train.csv`,
  `test.csv`) from shared templates with graded mutation bands, so the split benchmark
  sees a more realistic similarity spectrum than pure random DNA.
- Assigns train/test at random within each label: rows cycle through the family
  templates, so the first N as train would give train and test different family
  mixes, which the split evaluator's runtime turns on.
- Runs `gb-qc evaluate-classes` on the full dataset and `gb-qc evaluate-splits` on
  train vs test.
- Records wall clock, measured startup, user/system time, peak RSS, CPU%, threads,
  hostname and CPU model per task; combines them into CSVs and plots.

## The runtime number

`runtime_net_seconds` is the wall clock of the `gb-qc` call minus that task's measured
interpreter startup (`startup_seconds`); the raw wall clock is `runtime_seconds`.
Startup (`gb-qc --help`: boot plus import, no work) costs ~1.5 s warm, ~28 s cold on
this filesystem and up to ~165 s when many tasks start at once, so each task warms the
environment before timing anything. `combined_runtime_results.csv` and
Supplementary Data 4 give what was subtracted from each run: a narrow band of a few
seconds means clean measurements; a second population up at 100 s means the grid
competed with itself.

`params.max_forks` caps concurrent tasks per stage: `4` by default, as in the published
run, low enough that each task's warm-up covers the remaining contention. `1` would
serialise the grid for nothing (each task is its own cgroup-pinned allocation) and
turn ~6 h into ~24 h. Raise it when only the shape of the curve is wanted.

## Failed grid points are recorded, not dropped

Each task stops itself 10 minutes before its Slurm time limit and writes its row with
a non-zero `status`; a task killed by the scheduler would lose the row and, with
`errorStrategy` at `finish`, the plotting step. An out-of-memory kill is also a
result, marking where 16 GB stops being enough, and is not retried. The plotting step
writes failures to `failed_runtime_points.csv` and leaves them out of the summary and
curves.

## Pinned software

The tool (`genomic-benchmarks-qc==1.0.0` in
[envs/qc_runtime_env.yml](envs/qc_runtime_env.yml)) and the aligner
(`params.mmseqs_version` / `params.mmseqs_sha256`) are pinned to the releases
[../dataset_qc](../dataset_qc) uses: a runtime series needs every point to measure the
same software. `FETCH_MMSEQS` downloads MMseqs2 once into
`../../.mmseqs_cache/<release>/` and every split task reuses it, so no download sits
inside the benchmark.

`gb-qc evaluate-splits` gets `--threads ${task.cpus}`; otherwise MMseqs2 sizes itself
from the machine (up to several hundred threads on a large node) while Slurm pins the
task to its cores, and runtime would depend on the node.

## Why the grid starts at 1000 sequences

`evaluate-classes` compares a position only once at least 250 sequences of each class
reach it. At 100 sequences (50 per class) every per-sequence and per-position check
reports `Unknown` and the comparison never runs, so that point measures the tool's
fixed cost on a different code path. The smallest default, `1000`, has 500 per class.
Adding `100` is a one-line override, but its `evaluate-classes` numbers are not part
of the same series (`evaluate-splits` has no such floor):

```bash
nextflow run main.nf --sequence_counts "100,1000,5000" -profile conda
```

## Laptop-class resources are the default

The paper claims the checks need no cluster, so the defaults in
[nextflow.config](nextflow.config) are the constrained values the published run was
measured under; `-profile cluster` raises the memory to 64 GB and runs up to
8 tasks at once.

- **16 GB per task.** Under Slurm, cgroups kill a task that exceeds it, so a point that
  would not fit on a laptop goes missing instead of quietly using 21.75 GB of a
  compute node, as an unconstrained run does at the top of the grid. The `local`
  executor reads `memory` only to decide how many tasks to start at once.
- **`evaluate-classes` on 1 core, `evaluate-splits` on 4**: core counts a normal
  laptop has (the `dataset_qc` split tasks ask for 32).
- **`split_memory_limit = '10G'`.** MMseqs2 sizes its buffers from this, not from the
  data: at `len5000/n500000` peak resident memory was 21.75 GB under 50G and 9.9 GB
  under 10G, at 28% more wall clock (3.37 h vs 4.31 h).
- **One CPU model** via `params.slurm_constraint`, applied by `-profile slurm`. The
  published run pinned every task to `cascade-lake`, a Xeon Gold 6246 @ 3.3 GHz at
  the MDC. Empty by default, as a feature name belongs to one cluster: list yours with
  `sinfo -h -N -o "%f|%C"` and pass `--slurm_constraint=<feature>`.

Over the grid, `evaluate-classes` peaked at 4.8 GB (500,000 sequences of 5,000 nt) and
`evaluate-splits` at 9.9 GB. Every `evaluate-splits` task holds 8.02 GB even at 1,000
sequences of 50 nt, under both limits: the leakage scan's fixed cost. So 16 GB runs the
whole grid with room to spare; an 8 GB machine cannot run `evaluate-splits` at any
size, while `evaluate-classes` runs on anything.

These are laptop-class *resources*, not laptop-class silicon: every task ran on a Xeon
Gold 6246 at 3.3 GHz and no laptop was measured, so the runtimes describe that
processor rather than a laptop's. The memory numbers carry over directly.

## Reproducing the published run

```bash
export PROFILE=conda,slurm
export RUN_LABEL=laptop
export RESUME=0
export EXTRA_ARGS=--slurm_constraint=cascade-lake
sbatch slurm_job.sh
```

`slurm_job.sh` is this site's untracked `#SBATCH` wrapper (`#SBATCH` lines take no
variables, so it holds one cluster's absolute paths) that `exec`s `run_pipeline.sh`.
`PROFILE=conda,slurm` makes every task its own Slurm job, so cgroups enforce the caps
and `slurm_constraint` applies; under the default `conda,local` nothing enforces the
caps. The published run took 6 h 44 min of wall clock and 84.7 CPU hours. A re-run
lands in `runs/qc_runtime/<date>_<label>/`, beside `runs/qc_runtime/published`.

The generous run:

```bash
export PROFILE=conda,slurm,cluster
export RUN_LABEL=cluster   # publishes to runs/qc_runtime/<today>_cluster/
export WORK_DIR="$PWD/work_cluster"   # submitting from this directory
export RESUME=0
export EXTRA_ARGS="--split_memory_limit 50G"
sbatch --time=2-00:00:00 slurm_job.sh
```

[run_pipeline.sh](run_pipeline.sh) reads `PROFILE`, `RUN_LABEL`, `RESULTS_DIR`,
`WORK_DIR`, `RESUME` and `EXTRA_ARGS` from the environment. Export them in the
submitting shell: `sbatch --export` splits on the comma in `PROFILE`.

- **Any change of resources, either way, needs `RESUME=0` and its own `WORK_DIR`.**
  A task's cache key does not cover its `cpus` and `memory`, so with `-resume` the new
  results directory fills with the previous run's numbers without a task executing.
- **`EXTRA_ARGS` sets workflow parameters**, such as `split_memory_limit`, which a
  profile cannot: `-profile cluster` raises the memory but not the aligner's ceiling.
  Never put them in a profile's `params {}` block: under `NXF_SYNTAX_PARSER=v2` it is
  discarded as soon as any `--param` is given (`--results_dir` always is), silently.
- **Synthetic datasets are cached** in `../../.synthetic_cache/<dataset_id>_seed<seed>/`
  (`storeDir`, ~28 GB for the default grid), reused across runs regardless of
  `-resume`. Only a changed seed is detected: after editing
  `bin/generate_synthetic_runtime_datasets.py`, delete the store by hand.

## Default benchmark grid

Defined in [nextflow.config](nextflow.config):

- `sequence_lengths`, `sequence_counts`: synthetic sequence lengths and dataset sizes
- `replicates`: repeats per length/count pair
- `train_fraction`: train/test split fraction for the split benchmark
- `similarity_threshold`: the split evaluator's threshold, not a data-generation setting
- `max_forks`: concurrent tasks per stage
- `class_memory` / `split_memory` / `class_cpus` / `split_cpus`: the laptop-class
  resources above; `-profile cluster` overrides the two memories
- `split_memory_limit`: MMseqs2's memory ceiling, passed to `evaluate-splits`
- `slurm_constraint`: Slurm feature pinning every task to one CPU model (`-profile
  slurm` only); empty by default, `cascade-lake` in the published run

## Run

```bash
./run_pipeline.sh
```

or with Nextflow directly:

```bash
nextflow run main.nf -profile conda
```

A list is one quoted argument, separated by commas or spaces; unquoted, only the first
token reaches the parameter:

```bash
nextflow run main.nf \
  --results_dir ../../runs/qc_runtime/<date>_<label> \
  --sequence_lengths "50,100,250,500" \
  --sequence_counts "1000,5000,10000" \
  --replicates 3 \
  -profile conda
```

The conda environment is cached in `../../.conda_cache` (shared with
[../dataset_qc](../dataset_qc)) and `cleanup` is off, so neither the environment nor
`work/` is rebuilt per run.

## Outputs

Under `--results_dir`, by default `../../runs/qc_runtime/<date>_unlabelled/`
(`run_pipeline.sh` sets it from `RUN_LABEL`):

- `synthetic/`: per-dataset manifest and generation log. The CSVs are not published:
  the manifest's seed determines them, and at n=500000 x 5000 bp they cost tens of GB.
- `classes/<dataset_id>/`: runtime TSV, command log, and `classes_results/`.
- `splits/<dataset_id>/`: runtime TSV, command log, and `splits_results/`.
- `plots/`: the combined runtime CSVs, the failed-point list, and
  `supplement_figure_1_runtime` (PNG and PDF): runtime against the number of
  sequences, a panel per tool, a line per sequence length, both axes logarithmic. The
  stem comes from the registry `common/bin/manuscript_items.py`.
- `pipeline_info/`: Nextflow trace, report and timeline.

gb-qc's report trees:

```
classes_results/class/<sequence-column>/<label_a>_vs_<label_b>/
    gb-qc-report.csv          # 'simple' report: Check,Flag,AU-ROC,AU-PR,Accuracy
    gb-qc-report.html
    gb-qc-duplicates.txt      # only when duplicates are found
    plots/*.png

splits_results/split/<sequence-column>/train_vs_test/
    gb-qc-report.csv          # Check,Flag,Percentage of leaked queries,...
    gb-qc-report.html
    plots/similarity_histograms.png
```

gb-qc's `splits_results/.../mmseqs/` (input FASTAs and a search result with full
alignment strings) is deleted after the timed run: at the top of the grid it is the
dataset twice over plus a hit table that scales with sequence length.

## Requirements

- Nextflow 25.10 or later, and conda: the `conda` profile builds
  [envs/qc_runtime_env.yml](envs/qc_runtime_env.yml), and `FETCH_MMSEQS` downloads
  the pinned MMseqs2.
