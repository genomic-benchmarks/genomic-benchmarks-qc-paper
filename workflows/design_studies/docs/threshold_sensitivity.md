# How much of the audit depends on the numbers we chose?

Supplementary Figure 2. Run with the pipeline in [../README.md](../README.md);
the tables are in `runs/design_studies/published/threshold_sensitivity/`.

## 1. The question

Section 2.2 of the manuscript reports that 4 of 92 datasets passed every check,
57 received at least one Fail, and 74 contain a held-out sequence with a
≥90%-identity match in training. Three inputs to those numbers are choices:

1. **The probe flag boundaries.** A probe check Warns above AUROC 0.6 and Fails
   above 0.7: round numbers chosen to be readable, not picked by the data.
2. **The leakage Fail share.** A leakage scan Warns on one leaked held-out
   sequence and Fails at 2% of the held-out split.
3. **The mRNABench splits.** mRNABench distributes a splitting function rather
   than fixed partitions, so the audited splits are what it returns at the
   package's own defaults: its default ratios and seed, and its catalogue's
   per-dataset split type. Six of its datasets leak 82–100% of their held-out
   split and are the six most leaked in the corpus.

## 2. Methods

### 2.1 Decision criterion, stated before the results were read

The audit's two headline claims are

- **H1** almost no dataset in the corpus passes every check, and
- **H2** most datasets contain a held-out sequence with a near-identical match
  in training,

and they are robust if, across the whole threshold grid and under every
subsetting of the generated splits:

- **C1** the number of datasets passing every check stays at or below 10% of the
  datasets in scope, and
- **C2** the share of datasets with any detected leakage stays above 50%.

C1 is recorded per grid cell and C2 per subset, so a violation is reported rather
than dropped.

### 2.2 What is varied

The probe Warning/Fail pair over 0.55/0.65, 0.60/0.70 (shipped), 0.65/0.75 and
0.70/0.80, crossed with the leakage Fail share over 0.5%, 1%, 2% (shipped) and
5%: sixteen settings. All six probes are thresholded identically, so
re-thresholding a dataset's strongest probe re-thresholds the family exactly. No
check is re-run: the flags are re-decided from the AUROC and leakage percentages
in `runs/dataset_audit/published/audit/dataset_level_summary.csv`.

### 2.3 What is held fixed

The three integrity checks. `Unique bases` and `Duplicate Sequences between
Labels` have no threshold to vary, and the one of `Sequence Duplications within
Labels` (98% surviving deduplication) is not what either headline claim rests
on. As 47 of the 92 datasets pass all three, no loosening of the other two
families can put the Pass count above 47; in practice it stops at 10.

### 2.4 The generated splits

Three subsets: all 92 datasets; the 81 left when every mRNABench dataset is
removed (the conservative one, which the manuscript quotes); and the 86 left
when only the six datasets its catalogue marks `default`, the setting under which
its function splits at random, are removed.

### 2.5 Boundary proximity

For each dataset, the distance from its strongest-probe AUROC to the nearer of
0.6 and 0.7. It bears on how a single dataset's flag should be read, which the
aggregate's robustness does not settle.

## 3. Results

### 3.1 The threshold grid (C1)

Datasets by worst flag (`threshold_grid.csv`; Supplementary Figure 2a):

| probe Warning/Fail | leakage Fail | Pass | Warning | Fail |
|---|---:|---:|---:|---:|
| 0.55 / 0.65 | 0.5% | 3 | 16 | 73 |
| 0.55 / 0.65 | 1% | 3 | 19 | 70 |
| 0.55 / 0.65 | 2% | 3 | 26 | 63 |
| 0.55 / 0.65 | 5% | 3 | 27 | 62 |
| **0.60 / 0.70** | 0.5% | 4 | 18 | 70 |
| **0.60 / 0.70** | 1% | 4 | 23 | 65 |
| **0.60 / 0.70 (shipped)** | **2%** | **4** | **31** | **57** |
| **0.60 / 0.70** | 5% | 4 | 35 | 53 |
| 0.65 / 0.75 | 0.5% | 10 | 15 | 67 |
| 0.65 / 0.75 | 1% | 10 | 23 | 59 |
| 0.65 / 0.75 | 2% | 10 | 32 | 50 |
| 0.65 / 0.75 | 5% | 10 | 36 | 46 |
| 0.70 / 0.80 | 0.5% | 10 | 17 | 65 |
| 0.70 / 0.80 | 1% | 10 | 29 | 53 |
| 0.70 / 0.80 | 2% | 10 | 39 | 43 |
| 0.70 / 0.80 | 5% | 10 | 43 | 39 |

**C1 is met at the shipped and the stricter probe pair, and missed by one dataset
at the two looser ones**: 3 to 10 of 92 (3.3–10.9%). At both looser probe
pairs 10 datasets pass every check, one more than the 10% ceiling of 9.2 allows.
Even at the loosest setting (probe Fail above 0.80, leakage Fail at 5%), 82 of 92
datasets are flagged.

The thresholds do move the line between "flagged" and "flagged severely" (Fails
run from 39 to 73), not the line between "flagged" and "clean". The manuscript's
counts of Fails should be read as counts under one stated setting; its count of
datasets passing everything should not.

### 3.2 The generated splits (C2)

`split_provenance_sensitivity.csv`, at the shipped thresholds:

| Subset | n | Pass every check | median strongest probe | any leakage | median leaked | ≥2% | >10% | >50% |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| all datasets | 92 | 4 | 0.666 | 74 (80.4%) | 0.82% | 23 | 12 | 6 |
| mRNABench removed | 81 | 4 | 0.689 | 66 (81.5%) | 0.80% | 16 | 5 | 0 |
| six random-split datasets removed | 86 | 4 | 0.675 | 68 (79.1%) | 0.77% | 17 | 6 | 0 |

**C2 is met under every subsetting** (79.1–81.5%). Removing the whole of
mRNABench raises leakage prevalence from 80.4% to 81.5% and raises median
separability, so neither headline is an artefact of that collection.

Those datasets do carry the tail: without them no dataset leaks more than half
its held-out split, and 5 rather than 12 leak more than 10%. The near-total
leakage therefore stands on those six datasets alone; Section 2.2.4 of the
manuscript traces it to the reporter construct that all their sequences share.

### 3.3 Where the thresholds do bite

Distance from a dataset's strongest-probe AUROC to the nearer flag boundary
(`boundary_proximity.csv`; Supplementary Figure 2c):

| within | datasets |
|---|---:|
| 0.01 | 10 of 92 |
| 0.02 | 24 of 92 |
| 0.03 | 38 of 92 |

A quarter of the corpus is within 0.02 of a boundary, so a quarter of the
individual flags would move if a boundary moved by 0.02, a shift well inside the
range §3.1 shows the aggregate to be indifferent to. This limits the reading of
one dataset's flag, not the aggregate.

## 4. Supplementary items

`runs/design_studies/published/plots/supplement_figure_2_threshold_sensitivity.pdf`
(PNG alongside), 183 × 118 mm at final printed size, with
`supplementary_table_threshold_sensitivity.csv` and the three result tables behind
it.

## 5. Limitations

- Everything upstream of `dataset_level_summary.csv` is fixed: the 90% identity
  threshold of the leakage search, the 98% boundary of the within-class
  duplication check, the 250-sequence floor and the per-position coverage
  window. Varying them means re-running the QC, hours of CPU per collection. The
  identity threshold is the one most worth varying next, since it decides
  leakage prevalence.
- The grid brackets the shipped setting but is not a search. The headline
  survives a factor-of-ten change in the leakage share and a 0.1 shift in the
  probe boundaries; that does not mean no setting breaks it (a probe Fail
  boundary above 0.9 would leave almost nothing flagged on separability), nor
  that 0.7 is *better* than 0.75, only that the conclusion does not turn on the
  difference.
- Boundary proximity uses point estimates. Without a confidence interval on each
  AUROC (which needs the per-sequence feature values this analysis does not
  read; a bootstrap inside the tool would provide it), "within 0.02 of a
  boundary" is a proxy for "threshold-sensitive", not a calibrated statement
  about how often the flag would change on a resample.
