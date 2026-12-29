"""The whole feature set a `genomic-benchmarks-qc` probe check can be drawn from.

This module computes the features of every probe check as one matrix, because
the question here is what they do together.

The definitions are read out of `genomic_benchmarks_qc/utils/seq_stats.py`
(`_compute_per_sequence_statistics`) and `utils/testing.py`
(`_binary_feature_metrics`, `position_windows`) rather than inferred, and the
column names below are the tool's own check names verbatim - `Per sequence
dinucleotide content - CG`, `Per position nucleotide content - G position 5` -
so a column joins straight onto `combined_classes_results_full.csv` with no name
mapping in between.

Four conventions the tool fixes and this follows, all easy to get subtly wrong:

  - **GC content is a percentage**, not a fraction: the tool multiplies by 100.
  - **A dinucleotide frequency is over overlapping pairs**, divided by the
    sequence's own pair count, which is one fewer than its length. A
    non-overlapping count does not reproduce the tool's AUROC.
  - **A per-position check is a per-sequence 0/1 indicator.** The report plots a
    class-level frequency table, but `_binary_feature_metrics` scores the check
    in closed form as `(1 + |p1 - p2|)/2` over "does this sequence carry this
    base here", which is exactly a one-hot column. Positions are 1-based.
  - **A sequence too short to reach a position is not in that position's cohort**
    - the tool divides by `cohorts_1`, not by the class - so its cell here is
    **NaN, not 0**. XGBoost takes NaN natively and learns a default direction for
    it. Writing 0 would say "this sequence has some other base here", a false
    claim, and would stop `validate_against_tool` reproducing the tool on a
    variable-length dataset. Nothing is NaN in a fixed-length dataset.

`validate_against_tool` is what keeps all of that honest: it recomputes every
check the QC table scored for a dataset and refuses to agree unless the strongest
of them lands on the tool's own number.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass

import numpy as np

# Both constants are the tool's, and the window rule below is only the tool's
# rule for as long as they match it.
#   genomic_benchmarks_qc.utils.testing.MIN_SEQUENCES_PER_CLASS
#   genomic_benchmarks_qc.utils.seq_stats.DEFAULT_MIN_COVERAGE
MIN_SEQUENCES_PER_CLASS = 250
DEFAULT_MIN_COVERAGE = 0.25

LENGTH_CHECK = "Sequence lengths"
GC_CHECK = "Per sequence GC content"


def alphabet_of(sequences) -> tuple[str, ...]:
    """The tool's `Unique bases`: every character that occurs, sorted.

    Sorted matters beyond tidiness: the tool turns a character into a column with
    `searchsorted` over the code points, and the dinucleotide column order is
    `first * base_count + second` over this same list.
    """
    seen: set[str] = set()
    for sequence in sequences:
        seen.update(sequence)
    return tuple(sorted(seen))


def scored_window(lengths_by_class, min_coverage: float = DEFAULT_MIN_COVERAGE) -> int:
    """The last position the tool would allow itself to flag, 1-based.

    A position may be flagged only where a cohort of at least
    `max(MIN_SEQUENCES_PER_CLASS, ceil(min_coverage * n))` sequences reaches it
    *in each class* - `SequenceStatistics._scored_window` per class, `min` over
    the two in `testing.position_windows`. Because cohorts only shrink with
    position, the kth longest sequence of a class bounds its whole window.

    A class smaller than its own required cohort has no scorable position at all,
    and neither, then, does the comparison.

    Args:
        lengths_by_class: One array of sequence lengths per class.
        min_coverage: Share of a class a position's cohort must reach.

    Returns:
        Last 1-based position, or 0 when no position clears the floor.
    """
    window = None
    for lengths in lengths_by_class:
        lengths = np.asarray(lengths)
        count = len(lengths)
        required = max(MIN_SEQUENCES_PER_CLASS, math.ceil(min_coverage * count))
        if count < required:
            return 0
        reach = int(np.sort(lengths)[-required])
        window = reach if window is None else min(window, reach)
    return int(window or 0)


@dataclass(frozen=True)
class FeatureSpec:
    """Which columns a dataset's matrix has, and why it has that many.

    Resolved once from the training pool and applied unchanged to every split, so
    a test sequence with an unseen base, or a length past the training pool's
    window, is handled by the training-time rule rather than by silently widening
    the matrix.
    """

    alphabet: tuple[str, ...]
    n_forward: int
    """Forward positions kept, after the cap."""
    n_reverse: int
    """Reverse positions kept; 0 when the block is redundant or empty."""
    scored_end_position: int
    """The tool's window, before the cap - what `n_forward` would be uncapped."""
    min_length: int
    max_length: int
    max_positions: int
    """The cap that was offered, for the record."""

    @property
    def base_count(self) -> int:
        return len(self.alphabet)

    @property
    def position_capped(self) -> bool:
        return self.scored_end_position > self.n_forward

    @property
    def reversed_redundant(self) -> bool:
        """True when the reverse block was dropped because it repeats the forward one.

        With every sequence the same length, reverse position p *is* forward
        position L-p+1, the identical column under another name.
        """
        return self.min_length == self.max_length and self.scored_end_position > 0

    @property
    def dinucleotides(self) -> list[str]:
        return [a + b for a in self.alphabet for b in self.alphabet]

    @property
    def names(self) -> list[str]:
        """Column names, which are the tool's check names verbatim."""
        names = [LENGTH_CHECK, GC_CHECK]
        names += [f"Per sequence nucleotide content - {b}" for b in self.alphabet]
        names += [f"Per sequence dinucleotide content - {d}" for d in self.dinucleotides]
        for position in range(1, self.n_forward + 1):
            names += [f"Per position nucleotide content - {b} position {position}"
                      for b in self.alphabet]
        for position in range(1, self.n_reverse + 1):
            names += [f"Per position reversed nucleotide content - {b} position {position}"
                      for b in self.alphabet]
        return names

    @property
    def blocks(self) -> list[str]:
        """The block each column belongs to, parallel to `names`."""
        blocks = ["length", "gc"]
        blocks += ["mononucleotide"] * self.base_count
        blocks += ["dinucleotide"] * self.base_count ** 2
        blocks += ["position"] * (self.n_forward * self.base_count)
        blocks += ["position_reversed"] * (self.n_reverse * self.base_count)
        return blocks

    @property
    def n_features(self) -> int:
        return (2 + self.base_count + self.base_count ** 2
                + (self.n_forward + self.n_reverse) * self.base_count)

    def summary(self) -> dict:
        """The manifest's record of this spec: everything a reader needs to audit it."""
        return {
            "alphabet": "".join(self.alphabet),
            "n_features": self.n_features,
            "n_forward_positions": self.n_forward,
            "n_reverse_positions": self.n_reverse,
            "scored_end_position": self.scored_end_position,
            "position_capped": self.position_capped,
            "max_positions": self.max_positions,
            "reversed_block_redundant": self.reversed_redundant,
            "min_length": self.min_length,
            "max_length": self.max_length,
        }


def resolve_spec(sequences, labels, max_positions: int) -> FeatureSpec:
    """Work out a dataset's columns from its training pool.

    Args:
        sequences: The training pool's sequences, uppercased.
        labels: Their 0/1 labels; the position window is a per-class quantity.
        max_positions: Hard cap on the positions kept per direction. The tool's
            own window is used where it is smaller, so this only ever trims.
    """
    sequences = list(sequences)
    labels = np.asarray(labels)
    lengths = np.fromiter((len(s) for s in sequences), dtype=np.int64, count=len(sequences))

    window = scored_window([lengths[labels == value] for value in np.unique(labels)])
    n_forward = min(window, max_positions)

    spec = FeatureSpec(
        alphabet=alphabet_of(sequences),
        n_forward=n_forward,
        n_reverse=0,
        scored_end_position=window,
        min_length=int(lengths.min()) if len(lengths) else 0,
        max_length=int(lengths.max()) if len(lengths) else 0,
        max_positions=max_positions,
    )
    # Resolved in two steps because whether the reverse block is redundant is a
    # property of the lengths, which the spec already holds.
    if spec.reversed_redundant:
        return spec
    return dataclasses.replace(spec, n_reverse=n_forward)


def build(spec: FeatureSpec, sequences, dtype=np.float32, block_characters: int = 4_000_000):
    """The feature matrix for `sequences` under `spec`, `(n, spec.n_features)`.

    Vectorised the way the tool's own pass is: a block of sequences is joined into
    one string, read as an array of code points, and turned into one column index
    per character, after which every per-sequence count is a `bincount` over that
    array and every per-position indicator is a single scatter. Walking the
    characters in Python is what makes this expensive, and the matrix here is
    larger than anything the tool holds.

    A character outside `spec.alphabet` - one the training pool never showed - is
    dropped: it contributes to no count and lights no indicator, so its position
    reads as "none of the known bases". That is a different state from a position
    the sequence never reaches, which is NaN. Widening the alphabet at transform
    time would give test a column training never had.
    """
    sequences = list(sequences)
    count = len(sequences)
    base_count = spec.base_count
    out = np.zeros((count, spec.n_features), dtype=dtype)
    if count == 0 or base_count == 0:
        return out

    lengths = np.fromiter((len(s) for s in sequences), dtype=np.int64, count=count)
    codes = np.array([ord(base) for base in spec.alphabet], dtype=np.uint32)

    mono_at = 2
    di_at = mono_at + base_count
    fwd_at = di_at + base_count ** 2
    rev_at = fwd_at + spec.n_forward * base_count

    out[:, 0] = lengths
    gc_columns = [i for i, base in enumerate(spec.alphabet) if base in "GC"]

    for start, stop in _blocks(lengths, block_characters):
        rows = stop - start
        block_lengths = lengths[start:stop]
        text = "".join(sequences[start:stop])
        if not text:
            continue

        # UTF-32-LE is four bytes per code point whatever the code point, so the
        # array lines up with the string one cell per character. `searchsorted` then
        # places each character in the alphabet; `known` drops the ones that are not
        # in it, which `searchsorted` would otherwise fold onto a neighbour.
        raw = np.frombuffer(text.encode("utf-32-le"), dtype=np.uint32)
        column = np.searchsorted(codes, raw)
        np.clip(column, 0, base_count - 1, out=column)
        known = codes[column] == raw

        row = np.repeat(np.arange(rows), block_lengths)
        offsets = np.repeat(np.cumsum(block_lengths) - block_lengths, block_lengths)
        position = np.arange(len(column)) - offsets

        mono = np.bincount(
            (row * base_count + column)[known],
            minlength=rows * base_count,
        ).reshape(rows, base_count)
        out[start:stop, mono_at:mono_at + base_count] = _rates(mono, block_lengths)

        gc = mono[:, gc_columns].sum(axis=1) if gc_columns else np.zeros(rows)
        out[start:stop, 1] = _rates(gc, block_lengths) * 100

        # A pair straddling two sequences is exactly the one whose second
        # character sits at position 0, which is what `inside` removes. Both
        # characters have to be in the alphabet for the pair to be one.
        inside = (position[1:] > 0) & known[:-1] & known[1:]
        pairs = np.bincount(
            row[:-1][inside] * base_count ** 2
            + column[:-1][inside] * base_count + column[1:][inside],
            minlength=rows * base_count ** 2,
        ).reshape(rows, base_count ** 2)
        out[start:stop, di_at:di_at + base_count ** 2] = _rates(pairs, pairs.sum(axis=1))

        if spec.n_forward:
            _fill_positions(out[start:stop, fwd_at:fwd_at + spec.n_forward * base_count],
                            block_lengths, row, position, column, known,
                            spec.n_forward, base_count)
        if spec.n_reverse:
            reverse_position = np.repeat(block_lengths, block_lengths) - 1 - position
            _fill_positions(out[start:stop, rev_at:rev_at + spec.n_reverse * base_count],
                            block_lengths, row, reverse_position, column, known,
                            spec.n_reverse, base_count)

    return out


def _fill_positions(target, block_lengths, row, position, column, known,
                    n_positions, base_count):
    """One per-position block: an indicator per reached position, NaN past the end.

    Exactly one base occupies a position, so no two characters address the same
    cell and a plain assignment is enough - no `add.at`, an order of magnitude
    slower. The NaN pass runs only where some sequence is shorter than the window,
    which on a fixed-length dataset is never.
    """
    # Indexed in two dimensions rather than flattened: `target` is a column slice
    # of the output, so it is not contiguous, and `reshape` on it returns a copy -
    # a scatter into that copy silently writes nothing at all. Fancy indexing on
    # the view itself writes through.
    keep = known & (position < n_positions)
    target[row[keep], position[keep] * base_count + column[keep]] = 1.0

    if int(block_lengths.min()) >= n_positions:
        return
    # Both directions read the same cohort: a sequence has position p, from
    # either end, exactly when it is at least p long. The mask is per position and
    # every base of that position shares it.
    unreached = np.arange(n_positions)[None, :] >= block_lengths[:, None]
    target[np.repeat(unreached, base_count, axis=1)] = np.nan


def _rates(counts, totals):
    """Counts over their own totals, reading a zero total as zero.

    An empty sequence, and a sequence of one character asked for its pair count,
    have nothing to be a fraction of. The tool's `_as_frequencies` returns zero for
    both; so does this.
    """
    counts = np.asarray(counts, dtype=float)
    totals = np.asarray(totals, dtype=float)
    if counts.ndim == 2:
        totals = totals[:, None]
    return np.divide(counts, totals, out=np.zeros(counts.shape, dtype=float), where=totals > 0)


def _blocks(lengths, block_characters):
    """Index ranges whose joined text stays inside a character budget.

    The per-character index arrays are eight bytes each and there are four of them,
    so a class read in one pass costs more than the matrix it fills. A single
    sequence longer than the budget still forms a block of its own.
    """
    ends = np.cumsum(lengths)
    start = 0
    while start < len(lengths):
        consumed = ends[start - 1] if start else 0
        stop = int(np.searchsorted(ends, consumed + block_characters, side="right"))
        stop = min(max(stop, start + 1), len(lengths))
        yield start, stop
        start = stop


def validate_against_tool(spec, matrix, labels, qc_rows, tolerance: float = 0.001):
    """Check this module's columns against the AUROCs the tool published.

    The tool reports one AUROC per check on the reference split. Every one of those
    checks that this module has a column for is recomputed here under the tool's
    own convention - direction discarded, `max(a, 1 - a)` - and compared.

    Every shared check is compared and the worst disagreement returned. Verifying
    only the strongest would be weak: it is a composition scalar on most datasets,
    and a per-position block could be indexed off by one without one dataset
    noticing.

    Args:
        spec: The spec `matrix` was built under.
        matrix: The feature matrix for the reference split.
        labels: That split's 0/1 labels.
        qc_rows: The QC table's rows for this dataset and split, with `check`
            and `au_roc` columns.
        tolerance: Largest disagreement still counted as a match.

    Returns:
        `(n_compared, worst_delta, worst_check)`. A caller that wants the run to
        stop on a mismatch compares `worst_delta` to `tolerance` itself; this
        returns rather than raises so a validation report can list every dataset.
    """
    from sklearn.metrics import roc_auc_score

    index = {name: i for i, name in enumerate(spec.names)}
    labels = np.asarray(labels)
    compared = 0
    worst_delta = 0.0
    worst_check = ""
    for check, reported in zip(qc_rows["check"], qc_rows["au_roc"]):
        column = index.get(str(check))
        if column is None or not np.isfinite(reported):
            continue
        values = matrix[:, column]
        # NaN is "this sequence is not in the position's cohort", and the tool
        # divides by the cohort, so the comparison has to be made on it too.
        cohort = ~np.isnan(values)
        if cohort.sum() < 2 or np.unique(labels[cohort]).size < 2:
            continue
        values, cohort_labels = values[cohort], labels[cohort]
        if np.unique(values).size < 2:
            # The tool hands a single-valued feature its chance metrics rather
            # than an AUROC; there is nothing to compare.
            continue
        recomputed = roc_auc_score(cohort_labels, values)
        recomputed = max(recomputed, 1.0 - recomputed)
        delta = abs(recomputed - float(reported))
        compared += 1
        if delta > worst_delta:
            worst_delta, worst_check = delta, str(check)
    return compared, worst_delta, worst_check
