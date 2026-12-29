# Widespread predictability from simple sequence features and data leakage in genomic benchmarks

`genomic-benchmarks-qc` runs ten checks on a dataset before any model is trained
on it. There are six **probe checks**, each asking what one hand-crafted feature
(length, GC content, mono- or dinucleotide composition, per-position base
identity) recovers about the label on its own. There are three **integrity checks**:
duplicated sequences, identical sequences with contradictory labels, and
class-specific alphabets. The **leakage scan** searches training for a
near-identical match to each held-out sequence. Each check returns Pass, Warning
or Fail.

We curated 93 DNA and RNA datasets from seven collections into one metadata-rich
format and screened them. Only 4 of the 92 datasets with a training split pass
every check. A single feature separates the median dataset at AUROC 0.67. In 74
datasets, a held-out sequence matches training at ≥90% similarity. An untuned
classical model on the features of the four per-sequence probe checks (the
QC-feature baseline) reaches a median AUROC of 0.74.

## Genomic Benchmarks

### Quality-curated genomic benchmarks for fair and reproducible ML evaluation.

```bash
pip install genomic-benchmarks-qc
gb-qc evaluate-classes --input my_dataset.csv --label-column label --out-folder qc/
```

The tool writes one HTML report, with each flag beside the distribution it came
from, and a CSV. It takes seconds on a typical dataset.
**[genomic-benchmarks.github.io](https://genomic-benchmarks.github.io/)** has the
tool, the curated data package, the Core Set and the leaderboard;
**[github.com/genomic-benchmarks](https://github.com/genomic-benchmarks)** has the
source and issues.

## What is in this repository

| Directory | What it holds |
|---|---|
| [manuscript/](manuscript/) | Every figure and table of the paper, in `figures/`. |
| [datasets/](datasets/) | The metadata of each dataset (93 in scope, 54 out of scope with the reason) and its schema. |
| [curation/](curation/) | The notebooks that made `datasets/`, and the scripts that annotate the metadata and make the data-package metadata. |
| [workflows/dataset_qc/](workflows/dataset_qc/) | Runs `genomic-benchmarks-qc` on the corpus: one report per comparison and three combined tables. |
| [workflows/dataset_audit/](workflows/dataset_audit/) | The corpus summaries and figures, made from those tables without running QC again. |
| [workflows/mirbench_history/](workflows/mirbench_history/) | QC of the earlier releases of `AGO2_eCLIP_Manakov2022`: Section 2.3 and Figure 4. |
| [workflows/joint_checks/](workflows/joint_checks/) | The QC-feature baseline: one gradient-boosted model per dataset with a training split (92). CPU only, about twenty minutes on a cluster. |
| [workflows/core_set/](workflows/core_set/) | Picks the Core Set from `dataset_qc` and `joint_checks`: no check flagged `Fail`, no sequence repeated within a class, and a QC-feature AUROC below 0.80. |
| [workflows/published_scores/](workflows/published_scores/) | GENEB's published scores for 40 models beside the audit flags and the QC-feature baseline on the same test splits: Section 2.5 and Figure 5. Trains nothing. |
| [workflows/agentomics/](workflows/agentomics/) | Wrappers that run Agentomics-ML on the Core Set: the agentic baseline of Table 2. |
| [workflows/qc_runtime/](workflows/qc_runtime/) | The runtime of the tool against sequence length and dataset size. |
| [workflows/design_studies/](workflows/design_studies/) | Three method-design studies: Supplementary Figures 2 and 4, and the reporter-library leakage of Section 2.2.4. |
| [common/bin/](common/bin/) | What the pipelines share: the figure palette, the collection loader and the display-item registry. |

Each pipeline, `curation/` and `common/bin/` has its own README.

Each pipeline writes to `runs/<pipeline>/<date>_<label>/`, and the link
`published` names the run that the paper reports. `runs/` is not in git (one
`dataset_qc` run is about 2 GB); the QC results are on Zenodo. The only tracked
outputs are the display items, in [manuscript/figures/](manuscript/figures/).

## Reproducing it

**[REPRODUCE.md](REPRODUCE.md)** gives each step in order, from a clone to the
display items, with its cost and the steps that the published archive lets you
skip. Pipelines run locally by default.

## Licence

The code (the pipelines, the agentomics wrappers, `common/bin/` and the curation
notebooks) is under Apache-2.0; see [LICENSE](LICENSE) and [NOTICE](NOTICE). So
are `genomic-benchmarks-qc`, `genomic-benchmarks-data` and the leaderboard.

Four things here are not code, and Apache-2.0 does not apply to them:

- **The display items** in [manuscript/figures/](manuscript/figures/) are under
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). They are our own
  measurements and hold no sequence from an audited collection.
- **The benchmark datasets** are not in git (the split CSVs and `raw_data/` are
  ignored). They keep the terms of their collections, and not all are open:
  `nucleotide_benchmarks` is CC BY-NC-SA 4.0 and its licensor declined re-upload.
  Each entry in [datasets/](datasets/) gives the licence of its files and a
  `redistribution` verdict (`permitted`, `denied` or `unknown`); those fields, not
  this section, govern what may be republished. See
  [metadata_schema_docs.md](datasets/metadata_schema_docs.md).
- **The fonts** in [common/fonts/](common/fonts/) are Liberation Sans (SIL Open
  Font License 1.1) and DejaVu Sans Mono (Bitstream Vera licence); each licence is
  in the folder.
- **The GENEB scores** in
  [published_scores.csv](workflows/published_scores/published_scores.csv) are the
  MCC that GENEB (Ledneva et al., 2026) published for 40 models, taken from
  [its repository](https://github.com/darlednik/GENEB) (Apache-2.0); [NOTICE](NOTICE)
  carries the attribution.
