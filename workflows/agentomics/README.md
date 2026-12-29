# Agentomics Core Set workflow

Runs [Agentomics-ML](https://github.com/BioGeMT/agentomics-ml) with the Codex
provider on the Genomic Benchmarks Core Set through two wrappers:

1. `bin/run_agentomics.py` stages `train` and optional `val` as Agentomics
   flat-CSV datasets, runs `agentomics-check-dataset`, then `agentomics-run`
   for model development.
2. `bin/run_inference.py` stages each available `test` and `test_leftout` split
   as a temporary flat CSV and runs `agentomics-inference` on the frozen model to
   save its predictions and metrics.

**Test-data boundary.** During development, `run_agentomics.py` imports only
`genomic-benchmarks-data4agents`, which exposes no test data or test metadata.
`run_inference.py` imports `genomic-benchmarks-data` to evaluate the frozen
models and never invokes Codex; its temporary test CSVs are outside the
Agentomics workspace and are removed after inference.

## Generated data

Ignored by git:

```text
workflows/agentomics/work/
├── datasets/                              # Wrapper-staged Agentomics inputs
│   └── <collection>__<dataset>/
│       ├── train.csv
│       ├── validation.csv                 # When data4agents supplies val
│       ├── metadata.json
│       └── dataset_description.md
└── runs/
    └── <UTC timestamp>_<label>/
        ├── agentomics/
        │   └── <collection>__<dataset>/    # Agentomics workspace
        └── inference/
            └── <collection>__<dataset>/
                ├── test/
                │   ├── predictions.csv
                │   └── predictions.metrics.json
                └── test_leftout/           # Only when supplied
                    ├── predictions.csv
                    └── predictions.metrics.json
```

The layout inside an Agentomics workspace is Agentomics' own.

## Setup

- Python 3.12 or later with `venv` support
- Git and network access, to install the pinned data packages from GitHub and
  to download datasets and Docker images
- Docker with access to its daemon: Agentomics runs development and inference
  in containers
- Codex CLI authenticated with `codex login`: `agentomics-run` uses the Codex
  provider as its model-development agent

From the repository root:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r workflows/agentomics/requirements.txt

codex login --device-auth
docker info
agentomics-run --provider codex --list-models
```

`requirements.txt` pins the Agentomics version and installs both data packages
from one pinned `genomic-benchmarks-data` commit.

Optional W&B tracking: put the API key, project and account or team name in
`workflows/agentomics/.env` (ignored by git). `run_agentomics.py` loads it
without replacing variables already exported in the shell.

```dotenv
WANDB_API_KEY=...
WANDB_PROJECT_NAME=...
WANDB_ENTITY=...
```

## Model development

Check the selection, derived paths and commands without downloading data,
creating output or starting Docker or Codex:

```bash
python workflows/agentomics/bin/run_agentomics.py \
    --dataset BEACON/CRISPROnTarget \
    --dataset GUE_v2/transcription_factor_prediction_mouse_4 \
    --model gpt-6.1-sol \
    --iterations 1 \
    --run-label smoke \
    --cpu-only \
    --dry-run
```

Remove `--dry-run` to execute the development batch:

```bash
python workflows/agentomics/bin/run_agentomics.py \
    --dataset BEACON/CRISPROnTarget \
    --model gpt-6.1-sol \
    --iterations 1 \
    --run-label smoke \
    --cpu-only              # Exclude if GPU available on compute resources
```

Run the entire Core Set by omitting `--dataset`:

```bash
python workflows/agentomics/bin/run_agentomics.py \
    --model gpt-6.1-sol \
    --iterations 1 \
    --run-label core \
    --keep-going
```

The staged `train.csv` and `validation.csv` hold only `id`, the declared input
columns and the original target column; `metadata.json` and
`dataset_description.md` are derived from the package metadata. The
description gives the task description, collection, species, molecular level,
task category, task type, input columns, target column, evaluation metric and
target meanings when supplied. Each dataset runs in its own workspace.

| Option | Effect |
|---|---|
| `--dataset COLLECTION/DATASET` | select a dataset; repeat for a batch. Default: every dataset marked `core_set` in `genomic-benchmarks-data4agents` |
| `--run-label LABEL` | name of the default batch directory, `work/runs/<UTC timestamp>_<label>` |
| `--results-dir PATH` | use an exact batch directory |
| `--dry-run` | print actions and commands without executing them |
| `--keep-going` | continue to later datasets after a failure; still exits nonzero if any failed |
| `--model MODEL` | passed to `agentomics-run` |
| `--iterations N` | passed to `agentomics-run`; wrapper default `1` |
| `--exploration-iterations N` | passed to `agentomics-run` |
| `--cpu-only` | passed to `agentomics-run` |
| `--run-python-timeout SECONDS` | passed to `agentomics-run`: limits one Python command the agent launches, such as a training script, not the whole dataset run. Agentomics' default is 21600 seconds (6 hours) per `run_python` execution |

The wrapper derives `--dataset`, `--task-type`, `--val-metric`,
`--datasets-dir` and `--workspace-dir`. Core Set metadata uses binary
classification or regression and Average Precision or Spearman correlation;
these become Agentomics `classification`/`regression` and `AUPRC`/`SPEARMAN`.

Batch names include UTC time to the second, for example
`2026-10-23T154210Z_smoke`. The wrapper refuses to overwrite an existing
dataset workspace.

## Test inference

Point inference at a completed batch directory:

```bash
python workflows/agentomics/bin/run_inference.py \
    --run-dir workflows/agentomics/work/runs/<timestamp>_smoke \
    --dataset BEACON/CRISPROnTarget \
    --cpu-only
```

For each dataset the wrapper reads the available test splits from the full
package metadata and evaluates both `test` and `test_leftout` when both exist.
Each temporary input CSV holds `id`, the feature columns used during
development and the original target column; `row_index` and other package-only
columns are left out, because Agentomics would treat extra columns as model
inputs. The target column's name is passed as `--label-col`, which Agentomics
separates from the inputs and uses to compute metrics.

| Option | Effect |
|---|---|
| `--run-dir PATH` | the completed batch holding the Agentomics workspaces |
| `--dataset COLLECTION/DATASET` | select a dataset; repeat for several. Default: every Core Set workspace found in `--run-dir` |
| `--dry-run` | print the planned inputs and commands without loading test data or running inference |
| `--keep-going` | continue to later splits and datasets after a failure; still exits nonzero if any failed |
| `--iteration-dir NAME` | passed to `agentomics-inference`: a model directory relative to the dataset's workspace. Default: Agentomics' `best_iteration_snapshot` |
| `--cpu-only` | passed to `agentomics-inference` |

The wrapper derives `--agent-dir`, `--input`, `--output` and `--label-col`.

## Tests

Synthetic DataFrames and mocked package and subprocess calls: no downloads,
Docker, Codex or Agentomics.

```bash
python -m unittest discover -s workflows/agentomics/tests -v
```
