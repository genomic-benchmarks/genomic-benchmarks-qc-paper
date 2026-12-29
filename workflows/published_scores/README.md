# published_scores

Sets the 40 genomic foundation models that GENEB
([Ledneva et al. 2026](https://arxiv.org/abs/2606.04525v4)) scores beside the audit's
flags and the QC-feature baseline, on the 53 datasets whose test split GENEB shares
with the corpus: the paper's Section 2.5 and Figure 5. GENEB scores frozen,
mean-pooled embeddings with a logistic-regression probe, five seeds, and reports MCC.
The baseline is the joint QC-feature model that `joint_checks` fits; its archived
held-out predictions are only re-scored here, nothing is trained or tuned.

```
dataset_qc -> dataset_audit -> joint_checks -> published_scores
```

## Run

```bash
cd workflows/published_scores && ./run_pipeline.sh
```

About a minute on one CPU. The input defaults to the `published` run of
`joint_checks`; point it at a dated run instead:

```bash
CORPUS_ARM_RESULTS_DIR=../../runs/joint_checks/<date>_<label>/corpus_arm \
RUN_LABEL=<label> ./run_pipeline.sh
```

Scoring runs under `../joint_checks/envs/corpus-arm-env.yml` (the corpus arm's
scikit-learn pin), the GENEB comparison and figure under
`../dataset_audit/envs/audit-env.yml`.

## Inputs

| Input | From | Read for |
|---|---|---|
| `corpus_arm/predictions/` | `joint_checks` | the baseline's held-out predictions, one file per dataset |
| `corpus_arm/tables/baseline_results.csv` | `joint_checks` | the audit's columns, and the check: the AUROC and row count re-computed here must equal these |
| [`published_scores.csv`](published_scores.csv) | curated by hand, tracked here | GENEB's published values |

## `published_scores.csv`

One row for each MCC that GENEB reports: one dataset, one model. GENEB's accuracy
and macro F1 are not used.

| Column | Content |
|---|---|
| `collection`, `dataset_name`, `split` | the corpus names, exactly as in the corpus arm |
| `metric` | `mcc` |
| `model` | the model name as GENEB's repository gives it; `notes` gives the name GENEB's paper prints in Table 4 |
| `value`, `scale` | the number as given, and `100` if it is a percentage, else `1` |
| `reported_test_n` | the test size the source gives, or empty |
| `source`, `source_url`, `table` | the reference, its versioned arXiv URL, and the file and key of GENEB's repository the number is read from |
| `notes` | what matters for the match: seeds, probe, data revision |
| `confirmed` | `yes` when the test split has been checked to hold the same sequences and labels as ours; `no` when it does not, or for a model that is not in GENEB's paper |

**Only confirmed rows are read.** Compared as multisets of case-folded (sequence,
label) pairs, at the revision GENEB's benchmark specification pins, 53 of the 56
GENEB tasks that are corpus datasets match. The three plant lncRNA tasks hold the
corpus's test split and more, and are `no`; so is the one community submission,
which is not in the paper. [`bin/match_geneb_tests.py`](bin/match_geneb_tests.py)
repeats the comparison and fails if the column disagrees with it.

## What is computed

- `bin/baseline_metrics.py`: the classifier arm's MCC, from the score cut at 0.5
  (XGBoost's own `predict` rule, fixed in advance, never moved on the test split).
- `bin/geneb_comparison.py`: the per-dataset table and the two Spearman
  correlations of Section 2.5: the median model's MCC against the baseline's MCC
  (ρ = 0.80) and against the strongest probe's AUROC (ρ = 0.71).
- `bin/plot_geneb.py`: Figure 5 from that table. File name from
  `common/bin/manuscript_items.py`, layout from `common/bin/audit_style.py`.

## Results layout

```
runs/published_scores/<date>_<label>/
  baseline_metrics.csv        the baseline's test-split size and MCC, per dataset and split
  geneb/
    geneb_by_dataset.csv      per dataset: the audit's worst flag and strongest
                              probe's AUROC, the baseline's MCC, and the 40 models'
                              median and quartiles
    geneb_summary.txt         the statistics the section quotes
    figures/                  figure_5_geneb_comparison.png/.pdf
  pipeline_info/              trace, report and timeline, timestamped per run
```

## Limits

- The baseline trains on the training and validation splits together where a dataset
  has both; GENEB's probe trains on the training split alone. Neither side sees the
  test split.
- GENEB's scores are a mean over five seeds; the baseline is one fit.
- GENEB reads frozen embeddings with a logistic regression. A fine-tuned model can
  score higher, and this comparison says nothing about one.
