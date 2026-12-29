"""Every display item in the paper, named as the manuscript cites it.

A figure's number and its file name must agree, so both are written only here.
Every writer, in every pipeline, takes its file stem from `stem()`; the manuscript
cites the number and carries the caption. Renumbering is one edit here.

Each entry carries the number, the stem and `source_path`, where the producing
pipeline writes the file. `verify()` requires `source_path` to carry the
registry's stem: a writer that types its own name would leave the run directory
behind at the next renumbering.

`publish_display_items.py` copies every item, name for name, into
`PUBLISHED_DIR`, the one directory that ships (the run directories are
gitignored). The items no pipeline produces - Figure 1, both main tables, the
supplementary tables and the four Supplementary Data workbooks - are written
straight into `PUBLISHED_DIR`: by a script in `common/bin/`, or by hand for
Supplementary Tables 2 and 3, whose cells describe tools rather than results.
`pending()`, what nothing produces at all, is empty.

The section citing each item is a manuscript decision, recorded in `section` and
summarised by `renumbering_note()`; nothing downstream hardcodes an integer. The
notes cite other items as `{fig:key}`, `{n:key}` and `{stem:key}`, not by number.

**The numbering is the submitted manuscript's.** Figures 1-5 and Tables 1-2 in the
main text; Supplementary Figures 1-4 and Supplementary Tables 1-3, printed in the
Supplementary Information; Supplementary Data 1-4, one Excel workbook each, whose
README sheet defines every column. Each sequence is numbered in the order of its
first citation in the text, Methods included. The supplementary figures and tables
keep the shorter `supplement_` prefix in their file names.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

# Where the display items are collected, repo-relative: the one directory that
# ships. The copy is deliberate, not automatic; `publish_display_items.py` says why.
PUBLISHED_DIR = "manuscript/figures"


@dataclass(frozen=True)
class Item:
    """One numbered display item."""

    key: str            # how the code refers to it, stable across renumbering
    kind: str           # one of KIND_ORDER below
    number: int
    stem: str           # its file stem, without extension
    pipeline: str       # which pipeline produces it, or "none"
    title: str = ""     # the caption's bold opening sentence
    section: str = ""   # where the text cites it
    source: str = ""    # what it is drawn from, relative to the run directory
                        # of `pipeline`; a full runs/<pipeline>/published/...
                        # path when `pipeline` is "none"
    writer: str | None = None   # the script that writes it, repo-relative
    source_path: str | None = None  # where its pipeline writes it, repo-relative
    companions: tuple[str, ...] = ()  # cited beside it, carrying no number
    note: str = ""      # why an entry is incomplete, where it is

    @property
    def drifted(self) -> bool:
        """Whether the file the manuscript links is not named from this registry.

        Compares stems, which carry the number: the manuscript links the PNG and
        cites the PDF, so an extension is no disagreement.
        """
        return (self.source_path is not None
                and Path(self.source_path).stem != self.stem)

    @property
    def filename(self) -> str:
        return f"{self.stem}.{self.extensions[-1]}"

    @property
    def is_figure(self) -> bool:
        return "figure" in self.kind

    @property
    def extensions(self) -> tuple[str, ...]:
        """Every format this item ships in.

        A figure: PNG for a document, PDF for print. Supplementary Data: an Excel
        workbook, as the journal takes it. A table: CSV.
        """
        if self.is_figure:
            return ("png", "pdf")
        return ("xlsx",) if self.kind == "supplementary data" else ("csv",)

    @property
    def publishable(self) -> bool:
        """Whether a pipeline produces it, so the publish step has something to copy."""
        return self.source_path is not None


# Every kind of item, in the order the paper presents them.
KIND_ORDER = {"figure": 0, "table": 1, "supplementary figure": 2,
              "supplementary table": 3, "supplementary data": 4}


def _name(kind: str, number: int) -> str:
    pretty = {"figure": "Figure", "table": "Table",
              "supplementary figure": "Supplementary Figure",
              "supplementary table": "Supplementary Table",
              "supplementary data": "Supplementary Data"}[kind]
    return f"{pretty} {number}"


ITEMS: dict[str, Item] = {}


def _add(key, kind, number, stem, title="", section="", source="", *,
         pipeline, writer=None, source_path=None, note="",
         companions=()) -> None:
    ITEMS[key] = Item(key, kind, number, stem, pipeline, title, section, source,
                      writer, source_path, tuple(companions), note)


# ---------------------------------------------------------------------------
# The items. Number and name only: the captions are in the manuscript. A
# `source_path` whose file name differs from the stem is drift, which `verify()`
# reports. `publish_display_items.py` copies each file out under its registry name.
# ---------------------------------------------------------------------------

_add(
    key="tool_overview",
    kind="figure",
    number=1,
    stem="figure_1_tool_overview",
    title=("Two sub-commands of genomic-benchmarks-qc run ten checks in three families "
           "and assign each check a flag."),
    section="2.1",
    pipeline="none",
    writer="common/bin/draw_tool_overview.py",
    source="common/tool_overview/tool_overview.html",
    source_path="manuscript/figures/figure_1_tool_overview.png",
    note=("The one figure no pipeline draws and matplotlib does not render: a diagram "
          "of the tool, not a result, so it is laid out in HTML and printed to PDF by "
          "headless Chromium. Its writer holds it to `audit_style`'s lettering band, "
          "width and page cap and to the same text-over-text test, read back off the "
          "laid-out page. `pipeline` is `none` and `source_path` the published path "
          "itself, as for Table 1, there being no run to publish from; the PDF carries "
          "no matplotlib version, so the publish step's pin check passes over it. The "
          "flag boundaries it prints are genomic-benchmarks-qc 1.0.0's, typed into the "
          "page, and `audit_style`'s thresholds are the check on them."),
)

_add(
    key="audit_overview",
    kind="figure",
    number=2,
    stem="figure_2_audit_overview",
    title=("Single-feature separability, defects and train–test leakage are common "
           "across 92 genomic benchmark datasets."),
    section="2.2",
    pipeline="dataset_audit",
    writer="workflows/dataset_audit/bin/plot_audit_overview.py",
    source="combined/*.csv",
    source_path="runs/dataset_audit/published/plots/figure_2_audit_overview.png",
    note=("Reads its stem from here rather than typing one, which is this module's "
          "whole point in one item: the number is a manuscript decision, and a stem "
          "typed into a pipeline cannot follow it. Every panel is an audit result of Section "
          "2.2; panel f bands its columns into the three check families that "
          "{fig:tool_overview} introduces."),
)

_add(
    key="runtime",
    kind="supplementary figure",
    number=1,
    stem="supplement_figure_1_runtime",
    title=("The runtime of evaluate-classes depends mainly on the number of sequences, "
           "and that of evaluate-splits on the total number of nucleotides."),
    section="2.1",
    pipeline="qc_runtime",
    writer="workflows/qc_runtime/bin/plot_runtime_results.py",
    source="plots/runtime_summary.csv",
    source_path="runs/qc_runtime/published/plots/supplement_figure_1_runtime.png",
)

_add(
    key="flag_matrix",
    kind="supplementary data",
    number=2,
    stem="supplementary_data_2_flags",
    title="Per-dataset QC flags.",
    section="2.2",
    pipeline="none",
    writer="common/bin/build_supplementary_data.py",
    source=("runs/dataset_audit/published/audit/flag_matrix.csv, written by "
            "workflows/dataset_audit/bin/build_flag_table.py"),
    source_path="manuscript/figures/supplementary_data_2_flags.xlsx",
    note=("The flag each of the ten checks returned, one row per audited dataset, "
          "all 93 including the one without a training split. A workbook rather "
          "than a printed figure or table: a matrix's depth is its row count, 93 "
          "rows do not fit one page at the journal's 8 pt floor, and every cell is "
          "one of four categorical values, which a reader looks up rather than "
          "sees. The key stays `flag_matrix` because a key is stable across "
          "renumbering."),
)

_add(
    key="positional_profiles",
    kind="supplementary figure",
    number=3,
    stem="supplement_figure_3_positional_profiles",
    title=("Per-position probe AUROC along the sequence for the 27 datasets flagged "
           "by the 5′ per-position check."),
    section="2.2",
    pipeline="dataset_audit",
    writer="workflows/dataset_audit/bin/plot_positional_profiles.py",
    source="positional/*.csv",
    source_path="runs/dataset_audit/published/plots/supplement_figure_3_positional_profiles.png",
)

_add(
    key="positional_anchors",
    kind="figure",
    number=3,
    stem="figure_3_positional_anchors",
    title="Positional separability sits on the coordinate the window was cut on.",
    section="2.2",
    pipeline="dataset_audit",
    writer="workflows/dataset_audit/bin/plot_positional_profiles.py",
    source="combined/*.csv",
    source_path="runs/dataset_audit/published/plots/figure_3_positional_anchors.png",
    note=("Drawn by the same script as {stem:positional_profiles}, which is the "
          "point of it: this figure is two families read against each other and "
          "that one is the whole flagged set, so a disagreement between them about "
          "which datasets are flagged or where one of them peaks would be "
          "invisible from outside. The two families are named in the script "
          "rather than found, because 'the datasets whose peaks coincide' would be "
          "circular - the claim is that they share a construction - and every "
          "declared coincidence is asserted against the measurement before the "
          "figure is drawn."),
)

_add(
    key="threshold_sensitivity",
    kind="supplementary figure",
    number=2,
    stem="supplement_figure_2_threshold_sensitivity",
    title="Few datasets pass every check at any of 16 settings of the flag thresholds.",
    section="2.2, 4.4",
    pipeline="design_studies",
    writer="workflows/design_studies/bin/plot_threshold_sensitivity.py",
    source="threshold_sensitivity/*.csv",
    source_path="runs/design_studies/published/plots/supplement_figure_2_threshold_sensitivity.png",
)

_add(
    key="size_floor",
    kind="supplementary figure",
    number=4,
    stem="supplement_figure_4_size_floor",
    title=("A minimum class size of 250 sequences keeps false alarms of the probe "
           "checks rare."),
    section="4.1",
    pipeline="design_studies",
    writer="workflows/design_studies/bin/plot_size_floor.py",
    source="size_floor/*.csv",
    source_path="runs/design_studies/published/plots/supplement_figure_4_size_floor.png",
    note=("Tests the shipped floor against criteria fixed before the results. The "
          "per-position scoring rule is one panel of it rather than a figure of its own: "
          "panel e sets the shipped rule beside the alternatives it is chosen over."),
)

_add(
    key="mirbench_history",
    kind="figure",
    number=4,
    stem="figure_4_mirbench_history",
    title="The ten genomic-benchmarks-qc checks on three releases of one dataset.",
    section="2.3",
    pipeline="mirbench_history",
    writer="workflows/mirbench_history/bin/compare_runs.py",
    source="figure_4_mirbench_history.csv",
    source_path=("runs/mirbench_history/published/"
                 "figure_4_mirbench_history.png"),
    note=("The one item drawn from a QC run of datasets that are not in the audit "
          "corpus: superseded releases of `AGO2_eCLIP_Manakov2022`, held in that "
          "workflow's own `datasets/` so the corpus counts do not move. Its three "
          "states are measured by `dataset_qc` under environment overrides, so the "
          "pipeline, the pinned `gb-qc` build and the QC window are the audit's."),
)

_add(
    key="geneb_comparison",
    kind="figure",
    number=5,
    stem="figure_5_geneb_comparison",
    title=("Predictability from simple sequence features correlates with genomic "
           "foundation model performance."),
    section="2.5",
    pipeline="published_scores",
    writer="workflows/published_scores/bin/plot_geneb.py",
    source="geneb/geneb_by_dataset.csv",
    source_path=("runs/published_scores/published/geneb/figures/"
                 "figure_5_geneb_comparison.png"),
    note=("The one item drawn from scores this project did not produce: GENEB's "
          "published MCC for 40 models, on the 53 datasets whose test split matches "
          "the corpus's sequence for sequence. Only rows marked `confirmed` in "
          "`published_scores.csv` reach it."),
)

_add(
    key="exclusions_table",
    kind="supplementary table",
    number=1,
    stem="supplement_table_1_exclusions",
    title="Dataset entries excluded during curation, by criterion.",
    section="2.2, 4.3",
    pipeline="none",
    writer="common/bin/build_corpus_tables.py",
    source="datasets/*/*_metadata.json",
    source_path="manuscript/figures/supplement_table_1_exclusions.csv",
    note=("In the supplement because it documents the curation rather than the "
          "audit: every criterion in it is a task format, a size floor or a "
          "licence - none is a quality signal, which is the fact the Results have "
          "to carry and the fifteen rows do not. {n:corpus_table} holds all 147 "
          "entries with the criterion on each. `pipeline` is `none` because no pipeline "
          "produces it: it is a reading of the corpus metadata, and its "
          "`source_path` is the published path itself, there being no run to publish "
          "from. The paper's grouping of the curation's reason strings into criteria "
          "is declared in that script, not derived."),
)

_add(
    key="collections_table",
    kind="table",
    number=1,
    stem="table_1_collections",
    title="The seven curated collections.",
    section="2.2",
    pipeline="none",
    writer="common/bin/build_corpus_tables.py",
    source="datasets/*/*_metadata.json",
    source_path="manuscript/figures/table_1_collections.csv",
    note=("Every number in it is counted from "
          "the metadata; the author-year citation and the "
          "retrieval route are declared in the script, because neither is in the "
          "metadata - `collection_doi` is, and is read from it. Generating it rather "
          "than typing it is what makes an inconsistency in the metadata show up as "
          "a wrong number in a table instead of staying invisible."),
)

_add(
    key="corpus_table",
    kind="supplementary data",
    number=1,
    stem="supplementary_data_1_corpus",
    title="The curated corpus.",
    section="2.2, 4.3",
    pipeline="none",
    writer="common/bin/build_supplementary_data.py",
    source=("manuscript/figures/curated_corpus.csv, which build_corpus_tables.py "
            "flattens out of datasets/*/*_metadata.json"),
    source_path="manuscript/figures/supplementary_data_1_corpus.xlsx",
    companions=("manuscript/figures/curated_corpus.csv",),
    note=("One row per dataset entry, all 147 including the excluded, with each "
          "entry's splits flattened into a `<split>_` column block over the four "
          "split names the corpus uses, so the table is rectangular rather than "
          "ragged. Its `excluded` column names each entry's criterion as "
          "{n:exclusions_table} words it. The companion CSV holds the same rows: the "
          "workbook is read from it, and `design_studies` reads each split's size "
          "from it."),
)

_add(
    key="baseline_table",
    kind="supplementary data",
    number=3,
    stem="supplementary_data_3_baseline",
    title="QC-feature baseline results.",
    section="2.4",
    pipeline="none",
    writer="common/bin/build_supplementary_data.py",
    source=("runs/joint_checks/published/corpus_arm/tables/baseline_results.csv, "
            "written by workflows/joint_checks/bin/collect_results.py"),
    source_path="manuscript/figures/supplementary_data_3_baseline.xlsx",
    note=("Read from `baseline_results.csv`, the table `core_set` reads as its joint "
          "gate, and cut to the 39 columns the paper defines when the workbook is "
          "written. The cut is presentation, so the gate keeps every column, and "
          "`overall_verdict` is printed under the paper's name, `worst_flag`."),
)

_add(
    key="tool_comparison_table",
    kind="supplementary table",
    number=2,
    stem="supplement_table_2_tool_comparison",
    title=("Comparison of genomic-benchmarks-qc with tools and frameworks for "
           "splitting datasets, detecting train–test leakage and documenting "
           "datasets."),
    section="3",
    pipeline="none",
    source="the publication and the documentation of each tool",
    source_path="manuscript/figures/supplement_table_2_tool_comparison.csv",
    note=("No script writes it: its cells are read from the literature, not "
          "computed, so the CSV is edited by hand and is its own source, published "
          "in place as Table 1 is. Its tool names carry the manuscript's reference "
          "numbers as text, so a renumbering of the references has to edit the CSV "
          "too. Commands, which the paper sets in monospace, are in backticks."),
)

_add(
    key="check_definitions_table",
    kind="supplementary table",
    number=3,
    stem="supplement_table_3_check_definitions",
    title=("Definition and flag boundaries of the ten checks of "
           "genomic-benchmarks-qc 1.0.0."),
    section="4.1",
    pipeline="none",
    source="genomic-benchmarks-qc 1.0.0, its documentation and its defaults",
    source_path="manuscript/figures/supplement_table_3_check_definitions.csv",
    note=("Edited by hand, as {n:tool_comparison_table} is: every cell describes the "
          "tool rather than a result, so the CSV is its own source. The boundaries "
          "are the package defaults the audit used, the ones {fig:tool_overview} "
          "prints."),
)

_add(
    key="runtime_data",
    kind="supplementary data",
    number=4,
    stem="supplementary_data_4_runtime",
    title="Runtime measurements.",
    section="2.1",
    pipeline="none",
    writer="common/bin/build_supplementary_data.py",
    source=("runs/qc_runtime/published/plots/combined_runtime_results.csv and "
            "runtime_summary.csv, written by "
            "workflows/qc_runtime/bin/plot_runtime_results.py"),
    source_path="manuscript/figures/supplementary_data_4_runtime.xlsx",
    note=("Every timed run behind {fig:runtime}, and the grid summary that figure "
          "plots. The workbook renames the columns to the paper's units, converts "
          "memory to MB, rounds, and leaves out the host name of each node."),
)

_add(
    key="core_set_table",
    kind="table",
    number=2,
    stem="table_2_core_set",
    title="The Core Set and the launch leaderboard.",
    section="2.4",
    pipeline="none",
    writer="common/bin/build_core_set_table.py",
    source=("runs/core_set/published/core_set/core_set.csv for the selection and "
            "the two AUROCs; runs/joint_checks/published/corpus_arm/predictions and "
            "runs/agentomics/published/inference for the QC-feature and agentic "
            "baselines; all three baselines scored there, the random one also drawn "
            "there"),
    source_path="manuscript/figures/table_2_core_set.csv",
    note=("One entry rather than two because the leaderboard is the Core Set with "
          "scores on it, not a second set. The left half is `select_core_set.py`'s "
          "row for each selected dataset; the right half is one row per scoring "
          "split, on the leaderboard's public metric and interval. The writer draws "
          "the random baseline as the leaderboard's generator does and scores all "
          "three baselines with a copy of the leaderboard's metric and bootstrap, "
          "against the split files' labels; it reconciles the random baseline "
          "against the leaderboard's scored row, where the leaderboard's pin holds "
          "the split, and the other two against what their own runs reported. "
          "`pipeline` is `none` "
          "because the join belongs beside `build_corpus_tables.py` rather than "
          "inside `core_set`, which must not have to wait on a leaderboard "
          "submission to publish its own selection."),
)


def pending() -> list[Item]:
    """Registered items that nothing produces, in citation order.

    Cited and numbered, but no script writes them. An item whose file is
    *misnamed* is not pending but broken, and `verify()` reports it.
    """
    missing = [i for i in ITEMS.values()
               if i.source_path is None and i.pipeline == "none"]
    return sorted(missing, key=lambda i: (i.kind, i.number))


def misnamed() -> list[Item]:
    """Items whose writer does not use the registry's stem. Always empty.

    `verify()` fails on these: such a pipeline keeps writing the old file name
    after a renumbering, so a re-run never produces what the manuscript links.
    The copy into `PUBLISHED_DIR` is transport, not correction.
    """
    return sorted((i for i in ITEMS.values() if i.drifted),
                  key=lambda i: (i.kind, i.number))


def verify() -> list[str]:
    """Every way the registry can be internally wrong. Empty list means consistent.

    One number on two items, or two numbers on one item, counting the number the
    stem carries as text, since the stem is the copy that ends up in a file name.
    """
    problems: list[str] = []
    seen: dict[tuple[str, int], str] = {}
    for key, entry in ITEMS.items():
        slot = (entry.kind, entry.number)
        if slot in seen:
            problems.append(f"{_name(entry.kind, entry.number)} is claimed by both "
                            f"{seen[slot]!r} and {key!r}")
        seen[slot] = key
        digits = [part for part in entry.stem.split("_") if part.isdigit()]
        if digits and int(digits[0]) != entry.number:
            problems.append(f"{key!r} is {_name(entry.kind, entry.number)} but its "
                            f"stem says {digits[0]}: {entry.stem!r}")
        if entry.drifted:
            problems.append(
                f"{key!r} is written as {Path(entry.source_path).name!r} but this "
                f"registry names it {entry.stem!r} - {entry.writer or 'its writer'} "
                f"has to take the stem from `stem({key!r})`, or a renumbering "
                f"leaves the file behind")
    return problems


def pending_table() -> str:
    """A Markdown table of what is registered and still unwritten."""
    rows = pending()
    if not rows:
        return "Every registered display item is produced by something."
    head = ["| item | should be | is today | pipeline |", "|---|---|---|---|"]
    body = []
    for i in rows:
        today = (f"`{Path(i.source_path).name}`" if i.source_path
                 else "**nothing produces it**")
        body.append(f"| {_name(i.kind, i.number)} | `{i.stem}` | {today} | "
                    f"`{i.pipeline}` |")
    return "\n".join(head + body)


def misnamed_table() -> str:
    """A Markdown table of the writers that do not use the registry's stem."""
    rows = misnamed()
    if not rows:
        return ("Every writer names its output from this registry, so re-running a "
                "pipeline produces the file the manuscript links.")
    head = ["| item | writer produces | registry names it | pipeline |",
            "|---|---|---|---|"]
    body = [f"| {_name(i.kind, i.number)} | `{Path(i.source_path).name}` | "
            f"`{i.filename}` | `{i.pipeline}` |" for i in rows]
    return "\n".join(head + body)


def item(key: str) -> Item:
    return ITEMS[key]


def stem(key: str) -> str:
    """The file stem a plot or table writer should use."""
    return ITEMS[key].stem


def name(key: str) -> str:
    """How the manuscript cites it: 'Figure 3', 'Supplementary Table 3'."""
    return _name(ITEMS[key].kind, ITEMS[key].number)


def published(key: str, ext: str) -> str:
    """Where the item ships, repo-relative. The path a clone will have."""
    return f"{PUBLISHED_DIR}/{ITEMS[key].stem}.{ext}"


def publishable() -> list[Item]:
    """Items a pipeline produces, in citation order - the publish step's worklist."""
    return sorted((i for i in ITEMS.values() if i.publishable),
                  key=lambda i: (KIND_ORDER[i.kind], i.number))


def renumbering_note() -> str:
    """Which manuscript section each registered item is cited in."""
    rows = sorted(ITEMS.values(),
                  key=lambda i: (i.section, KIND_ORDER[i.kind], i.number))
    lines = ["Section 2.2 is the audit and holds most of what this registry knows; the "
             "QC-feature baseline is part of Section 2.4, with the Core Set. Every item "
             "this registry knows, by the section that cites it:", ""]
    for section in sorted({i.section for i in rows}):
        items = ", ".join(_name(i.kind, i.number) for i in rows
                          if i.section == section)
        lines.append(f"- Section {section} — {items}")
    lines += ["", "`common/bin/manuscript_items.py` is the only place these numbers are "
              "written; the plot scripts and this document both read them from it."]
    return "\n".join(lines)


def index_table() -> str:
    """A Markdown index of every item: number, file, what it is."""
    order = sorted(ITEMS.values(), key=lambda i: (KIND_ORDER[i.kind], i.number))
    head = ["| item | file | pipeline | drawn from |", "|---|---|---|---|"]
    body = [f"| **{_name(i.kind, i.number)}** — {i.title.rstrip('.')} | "
            f"`{i.filename}` | `{i.pipeline}` | `{i.source or '—'}` |"
            for i in order]
    return "\n".join(head + body)


if __name__ == "__main__":
    problems = verify()
    print(index_table())
    print()
    print("## Registered but unwritten", "", sep="\n")
    print(pending_table())
    print()
    print("## Writers that do not use these names", "", sep="\n")
    print(misnamed_table())
    print()
    print(f"Published to `{PUBLISHED_DIR}/` by `publish_display_items.py`.")
    print()
    print(renumbering_note())
    if problems:
        print()
        for problem in problems:
            print(f"INCONSISTENT: {problem}", file=sys.stderr)
        raise SystemExit(1)
