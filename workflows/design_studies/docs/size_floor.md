# Is 250 sequences per class the right floor for `genomic-benchmarks-qc`'s class checks?

Supplementary Figure 4. Run with the pipeline in [../README.md](../README.md).

## 1. The question

`genomic-benchmarks-qc` reports `Unknown` instead of a flag for a statistical
class check when the smaller class holds fewer than `MIN_SEQUENCES_PER_CLASS`
sequences: **250** in 1.0.0, the release the audit used. The same number is the
per-position cohort floor: a position may set a flag only where the sequences
behind it clear `max(MIN_SEQUENCES_PER_CLASS, DEFAULT_MIN_COVERAGE × the class)`,
which is `max(250, 25%)`.

The study asks whether 250 is the right number. The floor is read out of the
installed package and has no parameter, so a run cannot report a verdict on a
floor the tool does not apply.

Set too low, a floor lets sampling noise through as flags; set too high, it
returns `Unknown` where a check could have answered correctly. Four criteria,
stated before any result was read:

| | Criterion | Read from |
|---|---|---|
| **N** | **Necessary.** Below the floor the checks flag identical classes at a rate above the 5% tolerance. | `null_flag_rates.csv`, `position_scoring.csv` |
| **S** | **Sufficient.** At and above the floor *every* AUROC check holds that tolerance — not on average, and not only the well-behaved ones. | the same, read over every admitted class size |
| **P** | **Paid for.** At the floor the checks still detect the difference they exist to catch. | `detection.csv` |
| **C** | **Cheap.** On the audited benchmarks it silences few comparisons, and what it silences is `Unknown`, not `Pass`. | `real_dataset_scale.csv` |

The 5% tolerance is not derived: it is the rate at which a reader would stop
believing a flag, fixed in advance.

To choose *250* over other floors, the criteria are read across candidate floors
(`floor_sweep.csv`): at a floor *f*, the worst false-alarm rate measured at class
size *f* against the share of audited comparisons whose smaller class is below
*f*. The choice is the smallest *f* that holds the first under the tolerance with
margin.

Not asked here: the integrity checks, which are not statistical comparisons, are
exempt from the floor and report a fact about the data however rare it is; and
the flag boundaries 0.6 and 0.7, which
[threshold_sensitivity](threshold_sensitivity.md) varies.

## 2. Methods

### 2.1 The null, and the difference

- **Null.** Both classes come from one generative process, so every flag is a
  false positive. Composition is 42% GC, near the median of the audited DNA
  benchmarks. For the per-sequence checks, lengths are uniform on 80–120 nt in
  both classes, so `Sequence lengths` has values to score but nothing to find.
- **Difference.** The detection arm shifts GC from 42% to 45.7%, which separates
  large classes at AUROC 0.70 on GC content: the tool's `Fail` boundary, the
  smallest difference it is built to insist on. The shift is compositional, so
  `Sequence lengths` is a negative control there.
- **Per-position arm.** Sequences of 400 nt, the window width of the
  OmniGenBench poly(A) and splicing datasets where the manuscript's
  single-coordinate positional finding sits. The planted difference is one
  coordinate at AUROC 0.69, the low end of the 0.689–0.821 that the manuscript
  reports at position 301 of the poly(A) windows.
- **Class sizes** 50, 100, 150, 200, 250, 300, 500, 1,000, 2,000 and 5,000 per
  class. Every candidate floor is one of them, so the sweep never interpolates a
  rate no replicate produced. 50 is below anything in the audited corpus and
  shows where the checks break.
- **Replicates.** 2,000 per null cell, which estimates a true 5% rate to within
  about ±1 percentage point, the resolution N and S are read at; 500 per
  detection cell.

### 2.2 The shipped tool is what is measured

The flag rules are imported from `genomic_benchmarks_qc`, and every run prints
the version it imported.

- **The per-sequence arm lifts the floor** (`min_class_size=0`). Otherwise
  criterion N is unmeasurable: a rule that refuses to score below the floor
  reports no false alarm there. In the figure, left of the dotted floor line the
  tool reports `Unknown` rather than any plotted curve.
- **The per-position arm does not call the shipped scorer,** which it cannot
  afford (400 positions by four bases per replicate, over three scenarios, three
  rules and ten class sizes). It computes the same AUROC from the closed form for
  a binary indicator, `0.5 + |p1 - p2| / 2`, over drawn per-position base counts.
  [verify_scoring_equivalence.py](../bin/verify_scoring_equivalence.py), run in
  the same process, asserts on real sequences that the closed form, the scored
  window, the worst-case aggregate and the floors
  [scoring_rules.py](../bin/scoring_rules.py) copies all match the installed
  package.

### 2.3 The one alternative that is ruled out

A per-position check must also decide what to do with a sequence too short to
reach the position, and no floor on the class size fixes that. Counting it as
"base absent" (zero-fill) turns a difference in length into an apparent
difference in composition: a class whose sequences stop early has a lower
apparent frequency of every base at every late position. The tool scores
conditionally instead, on the sequences that reach the position.

The null for this has two classes of identical composition that differ only in
how their lengths are distributed: one at a fixed 400 nt, the other with half its
sequences at 200. Composition is AT-rich (50% A), as in 3′ UTR and plant
intergenic benchmarks: the artefact scales with the frequency of the base, so the
most affected base crosses `Warning` on the artefact alone.

### 2.4 Anchoring on the audited benchmarks

Criterion C is read off the corpus:
[extract_dataset_scale.py](../bin/extract_dataset_scale.py) gives the class sizes
of every audited comparison.

## 3. Results

At 2,000 replicates per null cell and 500 per detection cell, against
`genomic-benchmarks-qc` 1.0.0.

### 3.1 N — every check breaks below the floor, in order of how many tests it aggregates

Identical classes flagged, floor lifted:

| Sequences per class | Sequence lengths (1) | GC content (1) | Nucleotide content (4) | Dinucleotide content (16) | Per position content (1,600) |
|---:|---:|---:|---:|---:|---:|
| 50 | 8.3% | 8.1% | 27.4% | 70.2% | 100% |
| 100 | 1.3% | 1.0% | 5.2% | 19.4% | 72.4% |
| 150 | 0.2% | 0.5% | 0.8% | 4.1% | 8.7% |
| 200 | 0.1% | 0.0% | 0.4% | 1.3% | 0.2% |
| 250 | 0.0% | 0.0% | 0.1% | 0.4% | 0.1% |
| 300 and above | 0.0% | 0.0% | 0.0% | 0.0% | ≤ 0.1% |

The ordering follows the number of tests each check reduces to its worst case:
the null distribution of a maximum over *m* tests drifts upward with *m*, and no
correction for *m* is applied. **N is met**: a floor of 150 would admit classes
on which the worst check flags 8.7% of identical pairs, and a floor of 100,
72.4%.

### 3.2 S — at the floor and above, every check holds the tolerance

The worst rate at any class size the floor admits is **0.4%**, dinucleotide
content at 250 itself; no rate rises again at larger sizes. **S is met.**

### 3.3 P — the floor costs no detection it should have kept

Against a difference planted at the tool's own `Fail` boundary, at 250 sequences
per class:

| Check | Detected |
|---|---:|
| Per sequence GC content | 100% |
| Per sequence nucleotide content | 98.8% |
| Per sequence dinucleotide content | 98.2% |
| Per position nucleotide content | 100% |
| Sequence lengths | 0.0% — negative control, the difference is compositional |

Detection is already saturated at the floor and at every size above it, so the
floor buys calibration without costing sensitivity. **P is met.**

### 3.4 C — what the floor costs the audit

11 of the 282 audited class comparisons (3.9%), across 7 datasets, are left
unscored. **All 11 are on held-out splits** (`test` or `val`), and the smallest
*training* class in the corpus holds 726 sequences, so no flag the manuscript
reports in Section 2.2 depends on the floor.

### 3.5 Why 250 and not another floor

| Candidate floor | Worst check's false alarms at that floor | Meets 5% | Comparisons suppressed |
|---:|---:|:--:|---:|
| 100 | 72.4% | no | 0 (0.0%) |
| 150 | 8.7% | no | 4 (1.4%) |
| 200 | 1.3% | yes | 7 (2.5%) |
| **250** | **0.4%** | **yes** | **11 (3.9%)** |
| 300 | 0.1% | yes | 15 (5.3%) |
| 500 | 0.0% | yes | 43 (15.2%) |

**200 is the smallest floor that meets the criterion**, so 250 is not uniquely
correct. Over 200 it buys a further factor of three in the worst check's
false-alarm rate (0.4% against 1.3%: an order of magnitude under the tolerance
rather than a factor of four) for four more suppressed comparisons, none on a
training split. Below 200 the worst check goes 1.3% → 8.7% → 72.4% as the floor
drops through 150 to 100, while the cost falls only 2.5% → 1.4% → 0.

### 3.6 The alternative that is ruled out

Identical composition (AT-rich), lengths distributed differently, rule names as
in `position_scoring.csv`:

| Sequences per class | Counted as base absent (`legacy`) | Left out, every position scored (`unguarded`) | Left out, window stops at the floor (`shipped`) |
|---:|---:|---:|---:|
| 50 | 100% | 100% | 0.0% |
| 100 | 100% | 99.8% | 0.0% |
| 150 | 100% | 67.2% | 0.0% |
| 200 | 100% | 20.4% | 0.0% |
| 250 | 100% | 6.1% | 0.2% |
| 300 | 100% | 1.4% | 0.0% |
| 500 and above | 100% | 0.0% | 0.0% |

Zero-fill flags **100% of replicates at every class size**, including 5,000 per
class: the artefact is not sampling noise, so more data measures it more
precisely rather than removing it. Conditional scoring removes the artefact but
alone still flags 6.1% at 250 per class, above the tolerance, because the late
positions are backed by half the class. Ending the scored window where the cohort
falls below the floor removes the rest, so the two defaults are one argument and
one figure.

## 4. The decision

**250 sequences per class is a defensible floor on all four criteria** (§3.1–3.4),
**but not the unique answer**: 200 also meets the tolerance, and the case for 250
is margin, bought for four comparisons on held-out splits (§3.5). **Conditional
per-position scoring is not optional, and the cohort floor applies to it too**
(§3.6): the shipped combination holds every case at 0.2% or under.

## 5. Supplementary items

`supplementary_table_size_floor.csv` is the grid behind the figure: per check and
class size, the false-alarm rate, the median and 95th percentile of the AUROC,
and the detection rate where the detection arm covers that size.
`floor_sweep.csv` is the decision table, one row per candidate floor.
Supplementary Figure 4 panels: **a** N and S, **b** P, **c** C, **d** the floor
sweep, **e** §2.3.

## 6. Limitations

- **One composition and two length distributions.** The null calibrates the
  checks against sampling noise; it does not bound how a benchmark whose classes
  differ in composition for another reason behaves.
- **One effect and one shape per arm:** a compositional shift at the `Fail`
  boundary, and a single-coordinate positional difference. A difference spread
  thinly over many coordinates is exactly what a worst-case aggregate cannot see,
  a limitation of the check rather than of the floor.
- **Only the first term of the floor is swept.** In `max(250, 25% of the class)`
  the 250 binds at 1,000 sequences per class and the 25% at 5,000; the sweep
  varies the first and holds the second at what the tool ships.
- **One window length.** The per-position arm uses 400 nt throughout. A benchmark
  of 50-nt sequences aggregates over one eighth as many tests, so its null sits
  lower for that reason alone.
