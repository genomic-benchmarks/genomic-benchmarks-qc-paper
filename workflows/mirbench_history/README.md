# miRBench History

Runs `genomic-benchmarks-qc` over the released states of
`AGO2_eCLIP_Manakov2022` that came before the one the audit measured, and draws
them beside it: Figure 4 and the use case of Section 2.3.

| State | Zenodo record | Note |
|---|---|---|
| First deposition | [13909173](https://doi.org/10.5281/zenodo.13909173) | its record description says it "contains the miRNA frequency class bias" that a later release corrected |
| miRBench 1.0.1 | [14501607](https://doi.org/10.5281/zenodo.14501607) | the first corrected release: its datasets "were recreated via a series of post-processing pipelines to eliminate a bias between the positive and negative classes" |
| miRBench 1.0.3 | [20540907](https://doi.org/10.5281/zenodo.20540907) | the release the `mirbench` package pins, held by the audited corpus |

Record 13909173 ships three negative-sampling ratios (filename suffix
`_1_`/`_10_`/`_100_`); only `_1_` is curated. Both earlier records then hold the
audited release's 1:1 balance, so a difference between columns is a difference
in how the negatives were drawn, and no ratio-matched control is needed.

**This is not the audit corpus and must never become it.** The paper's 147
entries, 93 in scope and 92 with a training split are counts over the repo-root
`datasets/`, which `build_corpus_tables.py`, the data package, the Zenodo
deposition and the leaderboard all enumerate. The superseded states live in this
workflow's own `datasets/`.

Nothing here re-implements a check. `run_qc.sh` calls `dataset_qc` with three
environment overrides and no flags, so every state is measured by the same
pipeline, pinned `gb-qc` build and QC window.

`verify_provenance.py` checks that every state is a release of one dataset
before any of it is believed: the positive class is preserved (within a small
margin against the audited release), and the first deposition's negatives were
redrawn (only reported for 1.0.1, which may be an independent draw under the
same rule). Its report also prints the counts Section 2.3 gives: class balance
per split, how strongly the microRNA alone predicts the label, the microRNAs with
equal positive and negative counts, the training pairs under both labels or
repeated within one, and the negatives per microRNA in training.

## Running it

Each command is a Nextflow run through a launcher that sources
`common/bin/launcher_env.sh` and supports `-resume`.

```bash
./run_pipeline.sh                   # minutes, needs the network once (~540 MB)
PROFILE=conda,slurm ./run_qc.sh     # minutes; EVALUATE_SPLITS asks for 32 CPUs
./run_comparison.sh                 # seconds
```

- `run_pipeline.sh` fetches both pinned Zenodo records and stops if a file's
  SHA-256 is not the one the published figure was made from. The fetch is
  cached by `storeDir` in `raw/` (delete `raw/<release>/` to re-fetch). It then
  curates them with the curation notebooks' helpers and checks the provenance.
  Curation is a normal cached step, so `-resume` picks up edits to
  `bin/curate.py` or `curation/utils.py`.
- `run_qc.sh` publishes to `runs/dataset_qc/<date>_mirbench-history/`. The
  profile must be passed: the default `conda,local` on a 2-CPU login node
  refuses the 32-CPU `EVALUATE_SPLITS` rather than queueing it.
- `run_comparison.sh` compares the newest such run (or the one `BEFORE_RUN`
  names) with `runs/dataset_qc/published`, resolved through the symlink rather
  than by date so it cannot compare against a run the paper does not cite.

## Outputs

| Path | Content |
|---|---|
| `datasets/miRBench_history/` (here) | the curated earlier states, the QC run's input |
| `runs/mirbench_history/<date>_curation/` | the provenance report and the pins it was produced from |
| `runs/mirbench_history/<date>_before-after/` | `figure_4_mirbench_history.{png,pdf,csv}`, the figure and its table |
| `runs/mirbench_history/<date>_before-after/reports/` | the tool's HTML reports for each state; `index.html` carries panel b's two grids and links them |

The stem `figure_4_mirbench_history` comes from `common/bin/manuscript_items.py`,
like every display item. Panels c and d are redrawn from the frozen split files
rather than embedding the tool's PNG (published in `reports/`), whose type would
print at about 3 pt in the figure, under the 8 pt floor `audit_style` enforces.

## Not included

- The earlier states of `AGO2_CLASH_Hejret2023`, released with HybriDetector
  ([Hejret et al., 2023](https://doi.org/10.1038/s41598-023-49757-z)) and via
  record 14501607.
- The `_10_` and `_100_` ratio variants at record 13909173: they vary the
  evaluation prevalence, not the release.
- The `miRNA_real_seq_*` tables in the same upstream directory: a different
  negative construction, sharing only 57% of their positives with the release
  miRBench derives from, so a different dataset rather than another state.
