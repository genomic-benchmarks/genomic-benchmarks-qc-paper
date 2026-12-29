# Supplementary Analyses Pipeline

Three studies that test a design choice of `genomic-benchmarks-qc` rather than
measure the corpus. Each states its decision criterion before any result is read
and ends as a supplementary figure or as numbers in the text, with the table
behind it.

| Analysis | Question | Outcome | Figure |
|---|---|---|---|
| [threshold_sensitivity](docs/threshold_sensitivity.md) | How much of the audit's headline depends on the flag thresholds chosen here, and on the one collection that defines its splits by code rather than by file? | Neither. Over 16 threshold settings the datasets passing every check stay at 3–10 of 92 (one over the pre-stated 10% ceiling at the two looser probe settings), and removing that collection moves leakage prevalence from 80.4% to 81.5% and raises median separability. The thresholds do decide individual flags: 24 of 92 datasets sit within 0.02 AUROC of a boundary. | Supplementary Figure 2 |
| [size_floor](docs/size_floor.md) | Is 250 sequences per class the right size to stop scoring a statistical class check at? | Yes, on all four pre-stated criteria. Well below it the worst check flags identical classes far above the 5% tolerance; at and above it every check holds the tolerance (200 is the smallest candidate that does; 250 buys a factor of three in the worst false-alarm rate for four more silenced comparisons); detection of a Fail-level difference is already saturated there; and it silences 11 of 282 audited comparisons (3.9%), all on held-out splits, so no flag reported in Section 2.2 depends on it. | Supplementary Figure 4 |
| leakage_identity | How much of the leakage the audit reports in the six mRNABench reporter libraries is the construct that every sequence carries? | In five of the six, nearly all of it: on the variable UTRs alone, leakage drops below 2% in four of the five fixed-length libraries, and from 82.2% to 2.9% in `mrl-sample-varying`. In `mrl-sample-designed` it stays at 62.0%, and 52–53% of the held-out UTRs differ from a training UTR at a single base. | none (Section 2.2.4) |

## Inputs

- `--audit_results_dir`: a `dataset_audit` results directory. The threshold
  study reads only `audit/dataset_level_summary.csv` and re-decides its flags
  without re-running a check.
- `--qc_results_dir`: a full `dataset_qc` results directory, not the Zenodo
  record, which lacks `datasets/`. The size-floor study reads class sizes and
  length spreads from the per-comparison class reports under `datasets/` (the
  combined tables do not carry them). The reporter-library study reads the
  whole-sequence leakage from `combined_splits_results.csv`.
- `--datasets_dir`: the curated split files that step 2 of
  [REPRODUCE.md](../../REPRODUCE.md) builds. The reporter-library study reads
  `mRNABench/mrl-sample-*_{train,val,test}.csv.gz`.

## Run

```bash
./run_pipeline.sh
```

or explicitly:

```bash
nextflow run main.nf \
    --qc_results_dir ../../runs/dataset_qc/published \
    --audit_results_dir ../../runs/dataset_audit/published \
    --datasets_dir ../../datasets \
    --results_dir ../../runs/design_studies/<date>_<label> \
    -profile conda,local
```

The launcher runs locally; export `PROFILE=conda,slurm` to submit instead
(Nextflow refuses a second `-profile` on the command line). A full run
regenerates the size-floor simulation against `genomic-benchmarks-qc` 1.0.0,
the release the audit used.

## Outputs

Under `--results_dir`, by default `../../runs/design_studies/<date>_unlabelled/`
(`run_pipeline.sh` sets the label from `RUN_LABEL`):

| Path | Content |
|---|---|
| `threshold_sensitivity/threshold_grid.csv` | Pass/Warning/Fail counts at each of the 16 threshold settings, the shipped setting marked |
| `threshold_sensitivity/split_provenance_sensitivity.csv` | headline statistics with mRNABench kept, removed, and only its six random-split datasets removed |
| `threshold_sensitivity/boundary_proximity.csv` | per dataset: distance from its strongest-probe AUROC to the nearest flag boundary, and its leaked share |
| `size_floor/real_dataset_scale.csv` | per audited class comparison: the two class sizes, the length spread, whether lengths are fixed |
| `size_floor/null_flag_rates.csv` | false-alarm rate per check and class size, floor lifted, with the median and 95th percentile of the AUROC |
| `size_floor/detection.csv` | share of replicates detecting a difference planted at the tool's Fail boundary, per check and class size |
| `size_floor/position_scoring.csv` | the per-position check by rule (`shipped`; `unguarded`, the same scoring with no floor; `legacy`, zero-fill), scenario and class size |
| `size_floor/floor_sweep.csv` | per candidate floor: the worst check's false-alarm rate at that class size and the audited comparisons it suppresses; `is_shipped_floor` marks the floor the figure names |
| `leakage_identity_reporter_libraries/utr_leakage.csv` | per `mrl-sample-*` dataset and held-out split: the audited whole-sequence leakage, the leakage and flag on the UTR alone, and the held-out UTRs found in training exactly or one substitution away |
| `leakage_identity_reporter_libraries/scans/` | the `gb-qc` report and log of each of the twelve UTR scans |
| `*/supplementary_table_*.csv` | the two supplementary tables, one per analysis that has one |
| `plots/supplement_figure_{2_threshold_sensitivity,4_size_floor}.{png,pdf}` | Supplementary Figures 2 and 4 |
| `pipeline_info/` | Nextflow trace, timeline, report and DAG, stamped with the run's start time |

`runs/` is not tracked. `manuscript/figures/` holds the only tracked copy of the
figures, and the tables behind them are deposited nowhere, so a re-run is how to
get them.

## Environment

Every process uses [envs/design-studies-env.yml](envs/design-studies-env.yml).
It pins the same matplotlib, pandas and numpy as
[../dataset_audit/envs/audit-env.yml](../dataset_audit/envs/audit-env.yml),
because two versions lay the same panel out differently, and
`genomic-benchmarks-qc` 1.0.0, the release the audit used, because two scripts
import the shipped scorers; both print the version they imported.
[bin/gbqc_compat.py](bin/gbqc_compat.py) absorbs renames in the package's
internal API; a change in behaviour is left for the caller to report.

The `conda` directives name the file through `${projectDir}`, because Nextflow
resolves a relative conda path against the launch directory. Built environments
are cached in `../../.conda_cache`.

## What each stage does

- **`EXTRACT_DATASET_SCALE`** ([bin/extract_dataset_scale.py](bin/extract_dataset_scale.py))
  writes one row per audited class comparison: the two class sizes, the length
  spread, whether lengths are fixed. A comparison present in two report layouts
  is counted once.
- **`SIMULATE_SIZE_FLOOR`** ([modules/size_floor.nf](modules/size_floor.nf))
  runs two scripts in one process, so no simulation exists without its check.
  [bin/verify_scoring_equivalence.py](bin/verify_scoring_equivalence.py) runs
  real sequences through the installed package and exits non-zero unless the
  simulation's closed-form per-position AUROC (`0.5 + |p1 - p2| / 2`), scored
  window, worst-case aggregate and copied floors
  ([bin/scoring_rules.py](bin/scoring_rules.py)) match it.
  [bin/simulate_size_floor.py](bin/simulate_size_floor.py) then measures the five
  AUROC checks against the four criteria of [docs/size_floor.md](docs/size_floor.md).
  It imports the shipped scorers and floor (the floor has no parameter: it is
  under test), lifts the floor in the per-sequence arm (`min_class_size=0`), and
  seeds each per-position cell with `zlib.crc32` of its name, not `hash()`, which
  Python salts per process.
- **`PLOT_SIZE_FLOOR`** ([bin/plot_size_floor.py](bin/plot_size_floor.py))
  draws Supplementary Figure 4 and writes its table. The floor it names is read
  from `floor_sweep.csv`, not typed in the script.
- **`BUILD_THRESHOLD_GRID`** ([bin/build_threshold_grid.py](bin/build_threshold_grid.py))
  re-decides every flag over four probe Warning/Fail pairs crossed with four
  leakage Fail shares, and over three subsets of the collection whose splits are
  generated. It re-thresholds published values, so nothing upstream varies (such
  as the 90% identity threshold of the leakage search or the 98% boundary of the
  within-class duplication check), and the integrity-check flags are held fixed.
- **`PLOT_THRESHOLD_SENSITIVITY`** ([bin/plot_threshold_sensitivity.py](bin/plot_threshold_sensitivity.py))
  draws Supplementary Figure 2, after checking the grid's shipped row against
  `audit_style`: `build_threshold_grid.py` keeps its own copy of the thresholds
  so as not to import matplotlib.
- **`CUT_REPORTER_UTRS`** ([bin/cut_reporter_utrs.py](bin/cut_reporter_utrs.py))
  cuts the six `mrl-sample-*` libraries to their variable UTR, removing the
  25-nt leader and the 780 nt of reporter that every sequence carries (it stops
  if one does not), and counts the held-out UTRs found in training exactly or
  one substitution away.
- **`SCAN_REPORTER_UTRS`** runs `gb-qc evaluate-splits` on each held-out split's
  UTRs against its training split's, with the tool, MMseqs2 release, checksum
  and 90% threshold of the audit. **`SUMMARISE_REPORTER_SCANS`**
  ([bin/summarise_reporter_scans.py](bin/summarise_reporter_scans.py)) joins the
  twelve reports with those counts and with the audit's whole-sequence result.

## Conventions

- **State the decision criterion before reading the results**, in the script's
  own docstring. A criterion chosen afterwards cannot rule anything out.
- **Anchor on the audited datasets.** A study of a threshold also reports what
  it does to the audited corpus.
- **Verify shortcuts against the shipped code.** Any reimplementation of
  `genomic-benchmarks-qc` is checked against the installed package by a script.
- **Figures reuse [../../common/bin/audit_style.py](../../common/bin/audit_style.py)**
  (through the symlink [bin/audit_style.py](bin/audit_style.py)): one palette,
  type scale and set of flag colours, laid out at final printed size.
- **Every figure ships with the CSV behind it**, so a verdict is never left to
  colour alone.
- **Panel titles name the measured quantity; the claim goes in the caption.**

Each process stages the helper modules its scripts import, so editing one re-runs
the tasks that use it. Python imports them from `bin/` beside the script; see
[common/bin/README.md](../../common/bin/README.md#how-a-pipeline-reaches-them).

## Running a single script

Every script runs standalone against an existing results directory:

```bash
conda env create -f envs/design-studies-env.yml   # once
conda activate gb-qc-design-studies

# Read from finished runs; write to a new one. Never write into `published`:
# it is the run the manuscript cites and nothing under runs/ is in git.
QC=../../runs/dataset_qc/published
AUDIT=../../runs/dataset_audit/published
OUT=../../runs/design_studies/$(date +%F)_manual

python bin/extract_dataset_scale.py $QC \
    $OUT/size_floor/real_dataset_scale.csv
python bin/verify_scoring_equivalence.py
python bin/simulate_size_floor.py \
    $OUT/size_floor/real_dataset_scale.csv $OUT/size_floor
python bin/plot_size_floor.py $OUT/size_floor $OUT/plots

python bin/build_threshold_grid.py \
    $AUDIT/audit/dataset_level_summary.csv $OUT/threshold_sensitivity
python bin/plot_threshold_sensitivity.py \
    $OUT/threshold_sensitivity $OUT/plots
```

The simulation takes about half an hour at its shipped replicate counts, nearly all
of it in the per-sequence arm, which calls the shipped scorers.
`--null-replicates` and `--power-replicates` allow a smoke run; the pipeline
never passes them, so a pipeline run cannot come out under-powered.

The Core Set criteria are not here: they are a pipeline of their own,
[core_set](../core_set).
