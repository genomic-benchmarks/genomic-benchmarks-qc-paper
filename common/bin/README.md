# `common/bin` — the modules more than one pipeline must agree about

Each of the eight pipelines has its own `bin/` and its own Nextflow cache. This
directory holds the Python modules that **two or more of them must not be able to
disagree about**, the launcher preamble all of them source, and seven
**repository-level tools** that answer a question about the repository as a whole,
so no pipeline can own them.

## The test for whether something belongs here

Ask: *if two pipelines held different copies of this, would the paper be wrong?*

- The figure palette and type scale — yes: two figures would claim to share a
  legend and not do so. → `audit_style.py`
- The loader that turns a metadata record into a dataframe — yes: two pipelines
  could score different splits of one dataset, or cut one regression target at two
  medians. → `gb_data.py`
- A figure's number and file stem — yes: written in more than one file, they
  drift. → `manuscript_items.py`
- A pipeline's own feature builder, scorer or plot layout — **no.** It stays in the
  pipeline that produces it, even when a second pipeline reads its results.

Only *silent* disagreement counts. A divergence that announces itself (a crash, a
missing column, a failed assertion) does not need a module here.

## What is here

| Module | Owned contract | Imported by |
|---|---|---|
| `audit_style.py` | One palette, one type scale, one set of flag boundaries; figures laid out at final printed size (183 mm) | `dataset_audit`, `design_studies`, `qc_runtime`, `mirbench_history`, `published_scores` |
| `gb_data.py` | How a `datasets/*/*_metadata.json` record becomes splits, and how the internal validation carve is drawn | `joint_checks` |
| `manuscript_items.py` | Every display item's number and file stem — the one place they are written | `dataset_audit`, `design_studies`, `qc_runtime`, `mirbench_history`, `published_scores`; the registry every pipeline's items are named from |
| `check_names.py` | Maps the check names that `genomic-benchmarks-qc` renamed onto their current spelling, so archived and fresh runs are read by the same code | `dataset_qc`, `dataset_audit`, `core_set`, `mirbench_history` |
| `check_shared_pins.py` | Asserts that the environments drawing figures through `audit_style` pin the same plotting stack | run by hand; imported by `publish_display_items.py` |

## The shared launcher preamble

All nine launchers — the eight `run_pipeline.sh` and
`mirbench_history/run_comparison.sh` — source `launcher_env.sh` before
`nextflow run`. The failures it prevents are silent: a task runs an interpreter
nobody chose and reports `ModuleNotFoundError` for a package its environment has.
It refuses to start without:

- **no python ahead of the substitution point.** `conda activate` replaces the
  active prefix's `bin` in place rather than prepending, so anything ahead of it
  outranks every task environment. Virtualenvs are dropped automatically (by
  `pyvenv.cfg`, not by the name or by `$VIRTUAL_ENV` alone); anything else stops
  the run.
- **a `conda` executable**, not a shell function: every `.command.run` runs
  `source $(conda info ...)/bin/activate <env>` with no rc file loaded.
- **`nextflow` and its JRE**, by activating the conda environment `NEXTFLOW_ENV`
  (default `nextflow`), not by prepending it.
- **`conda` still reachable afterwards**, appended, because activation takes the
  base's `bin` off `PATH`.
- **the package caches beside the checkout**, not in `$HOME`: `CONDA_PKGS_DIRS`,
  `PIP_CACHE_DIR`, `HF_HOME` and `HF_HUB_CACHE`, unless the caller has set them.
  conda reports a full quota as `InvalidArchiveError`, which reads like a corrupt
  package.
- **no second conda solver in `.conda_cache`**, which all eight pipelines share:
  while an `env-*.lock` is held, a launch stops rather than corrupt the build in
  progress. `GB_ALLOW_CONCURRENT_ENV_BUILDS=1` overrides it.

## The repository-level tools

Not imported by any pipeline. Run by hand: the first before any pipeline, the
others in this order when a figure changes.

| Tool | What it produces or checks | Fails when |
|---|---|---|
| `fetch_datasets.py` | Whether `datasets/` holds the split files the metadata names; with `--download` it fetches the 202 published ones and checks each against its SHA-256. The 32 of `nucleotide_benchmarks` come only from their notebook | a published file is missing, or a file or a download does not match its `sha256` |
| `build_corpus_tables.py` | Table 1, Supplementary Table 1 and the corpus table of Supplementary Data 1, counted from `datasets/*/*_metadata.json` | a total does not reconcile, or an exclusion reason has no criterion |
| `build_core_set_table.py` | Table 2: the `core_set` selection and the random, QC-feature and agentic baselines, scored on the leaderboard's metric and interval | a prediction file does not hold exactly its split's IDs, a score recomputed here disagrees with the one its own run reported, or the leaderboard scored a split another way |
| `draw_tool_overview.py` | Figure 1, the one figure no pipeline draws: HTML under `common/tool_overview/`, printed by headless Chromium | any type falls outside the lettering band, text prints over text or past the canvas, the page passes the cap, or a font embeds as Type 3 |
| `build_supplementary_data.py` | Supplementary Data 1–4, one Excel workbook each, whose README sheet defines every column | a source is missing, a workbook no longer says what its source says, or a sheet has a column its README does not define |
| `publish_display_items.py` | Whether every display item is where the paper says, named as the paper names it | an item is missing, a published copy differs from its source, a file here is unregistered, or a figure was drawn by a matplotlib its pipeline no longer pins |
| `check_shared_pins.py` | Whether the environments drawing figures agree on the plotting stack | a pin diverges without a declared exception |

`build_supplementary_data.py` measures nothing: it turns the corpus table and the
published runs' CSVs into workbooks, so a re-run pipeline can make it stale, which
it reports, but not wrong.

Matplotlib writes its version into every PDF. That is how `publish_display_items.py`
catches a pin bump, after which every figure on disk is still the old stack's, with
unchanged inputs, script and checksum.

## How a pipeline reaches them

One mechanism, two parts:

1. **A symlink in the pipeline's own `bin/`.** `workflows/design_studies/bin/audit_style.py` is a
   symlink to `../../../common/bin/audit_style.py`, so `import audit_style` works
   from a checkout with nothing on `PYTHONPATH`.
2. **Staged as an explicit Nextflow `path` input**, not left to `bin/` on `PATH`. A
   staged file is part of the task's hash, so editing the palette invalidates every
   figure drawn with it. With `bin/` only on `PATH`, an edited module silently
   reuses the old result.

The import does not read the staged copy. Nextflow stages inputs as symlinks, and
Python sets `sys.path[0]` to the *resolved* directory of the script, the checkout's
`bin/`. Part 1 put the module there, so the copy imported is the file the task was
handed.

Scripts run by hand outside Nextflow, such as the five display-item commands of
REPRODUCE.md step 12, need part 1 only.

## Why `bin/` and not `src/gbpaper/`

Part 2 stages modules *by file*, and a staged file must be importable by bare name.
A package under `src/` would be staged as a directory and imported as
`gbpaper.audit_style`, which buys nothing: this code is not going to PyPI
(`genomic-benchmarks-qc`, a dependency, is). If that changes: add `__init__.py`,
stage the directory, adjust 33 import lines.

## Adding a module

1. Put the real file here.
2. `ln -s ../../../common/bin/<module>.py <pipeline>/bin/<module>.py` in each consumer.
3. Add it to the `path` inputs of the processes that need it.
4. Add a row to the module table naming the contract it owns: what two pipelines
   would get wrong without it.

A repository-level tool skips steps 2 and 3: nothing imports it. Add a row to the
tools table instead, and say what makes it *fail*.
