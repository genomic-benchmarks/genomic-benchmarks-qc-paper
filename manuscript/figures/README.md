# The paper's display items

Every figure and table that the paper cites, under the name that the paper uses.
This is the only directory of results in git; the pipelines write to
`runs/<pipeline>/<date>_<label>/`, which is not in git.

Supplementary Tables 2 and 3 (the comparison with other tools and the definitions
of the ten checks) are written by hand: they describe tools, not results.
`publish_display_items.py` reports them as `in place`. Five commands make the
rest, in this order:

```bash
python3 common/bin/build_corpus_tables.py --out manuscript/figures
python3 common/bin/build_core_set_table.py --out manuscript/figures
python3 common/bin/draw_tool_overview.py
python3 common/bin/build_supplementary_data.py --out manuscript/figures
python3 common/bin/publish_display_items.py --copy
```

1. Table 1, Supplementary Table 1 and `curated_corpus.csv` (the table of
   Supplementary Data 1), from `datasets/*/*_metadata.json`. No pipeline makes
   them, so `publish_display_items.py` reports them as `in place`.
2. Table 2, the Core Set and the launch leaderboard. It joins the published
   `core_set` selection to the three launch baselines (random, QC-feature and
   agentic) and scores them itself, with the leaderboard's metric and interval.
   It needs the numpy, pandas, scipy and scikit-learn of the `joint_checks`
   environment.
3. Figure 1, the tool overview. It is HTML and CSS in `common/tool_overview/`,
   printed to PDF by headless Chromium; the PNG is rasterised from the PDF. It
   needs Chromium and poppler's `pdftoppm` besides the audit environment, and it
   is held to the same limits as the matplotlib figures.
4. Supplementary Data 1–4, the four Excel workbooks. Each opens on a README sheet
   that defines every column. They read `curated_corpus.csv` and three published
   runs (the flag table of `dataset_audit`, the baseline table of `joint_checks`
   and the timings of `qc_runtime`) and compute nothing. Supplementary Data 3
   keeps the 39 columns that the paper defines; Supplementary Data 4 names its
   columns by their units and leaves out the host names. Without `--out` it
   checks that the workbooks are current. It needs `openpyxl`.
5. Everything else, copied from the pipelines as `common/bin/manuscript_items.py`
   lists it. Without `--copy` it only checks. It fails if an item is missing, if
   a copy differs from its source, if a file here is not in the registry, or if a
   figure was drawn by a matplotlib other than the one its pipeline pins (read
   from the PDF's producer string). It runs last because it also checks the
   output of the first four.

Every file has the name that its pipeline wrote: each writer takes its stem from
`manuscript_items.stem()`, and `verify()` fails if an entry's `source_path` does
not carry that stem. So renumbering the paper is one edit in the registry and a
re-run. The tables behind Supplementary Data 2 and 3 keep fixed names in their
runs (`flag_matrix.csv`, `baseline_results.csv`), because `core_set` reads the
second; only the workbooks carry a number.

Figures are in PNG (for a document) and PDF (for print). `curated_corpus.csv`
has no number: it is the table of Supplementary Data 1.

## What the items measure

The journal asks for Helvetica or Arial at 8–12 pt, with little variance within
a figure. Every figure is set in Liberation Sans, which has Arial's metrics and is
in `common/fonts/`. `audit_style.py` keeps its five type sizes within 8–10 pt, and
`save_figure` checks the rendered PDF rather than the text artists, because a
mathtext superscript prints at 0.7× its declared size.

The journal also asks for no title or caption inside a figure, and for panels
denoted by lowercase letters. So each panel carries its letter and the legend
says what it shows. Identifiers stay: a unit on an axis, a boundary named on its
rule, a curve named in a key, and the names of small multiples (the commands of
Supplementary Figure 1, the datasets of Supplementary Figure 3, the releases of
Figure 4). Figure 2f has both axes categorical, so its unit is in the caption. No
figure has a bold line across its head or a line at its foot.

Each figure must fit on one page. The page cap is 247 mm (A4 less 25 mm at head
and foot) and the width is 183 mm (the Nature-family double column). These are
house choices, and `save_figure` enforces them because nothing downstream does.

| Item | Size | Lettering |
|---|---|---|
| Figure 1 tool overview | 183 × 136 mm | 8-10 pt |
| Figure 2 audit overview | 183 × 213 mm | 8-10 pt |
| Figure 3 positional anchors | 183 × 65 mm | 8-10 pt |
| Figure 4 miRBench history | 183 × 152 mm | 8-10 pt |
| Figure 5 GENEB comparison | 183 × 82 mm | 8-10 pt |
| Supplementary Figure 1 runtime | 183 × 64 mm | 8-10 pt |
| Supplementary Figure 2 threshold sensitivity | 183 × 118 mm | 8-10 pt |
| Supplementary Figure 3 positional profiles | 183 × 227 mm | 8 pt |
| Supplementary Figure 4 size floor | 183 × 115 mm | 8-10 pt |

`save_figure` also fails on text printed over text, because a 1 mm collision at
print size cannot be seen on screen at 300 dpi. `draw_tool_overview.py` checks
Figure 1 the same way on the laid-out page, with the band, the width and the page
cap from `audit_style.py`.

Supplementary Data 2, the flag matrix, is a workbook and not a figure: its 100
rows would need 340 mm, and each cell is one of four categorical values.
