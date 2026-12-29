#!/bin/bash

# Launcher for the Core Set pipeline.
#
# Seconds, one CPU: it reads four tables three other pipelines already wrote. It
# runs locally by default and needs no -resume bookkeeping. It is last in the
# chain - dataset_qc, dataset_audit, joint_checks, then this - and main.nf names
# whichever of the three has not run yet rather than failing inside a task.

set -euo pipefail

export NXF_SYNTAX_PARSER=v2

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

# PATH, conda, Nextflow and the caches, settled before anything is scheduled.
# Everything it checks fails silently in a task rather than loudly here: a
# virtualenv on PATH shadows every conda environment Nextflow activates,
# Nextflow's activation line needs a `conda` that is an executable file and not
# the shell function `conda init` writes into ~/.bashrc, a second solver in the
# shared .conda_cache corrupts it, and a package cache left in $HOME fills the
# quota mid-build. It also puts those caches beside the checkout.
# See common/bin/launcher_env.sh.
source "${PROJECT_ROOT}/common/bin/launcher_env.sh"

# The three upstream runs. Each defaults to that pipeline's published run, so
# straight after step 6 this is just `./run_pipeline.sh`. Point one at a dated run
# to select against it instead, without touching any `published` symlink.
AUDIT_RESULTS_DIR="${AUDIT_RESULTS_DIR:-${PROJECT_ROOT}/runs/dataset_audit/published}"
QC_RESULTS_DIR="${QC_RESULTS_DIR:-${PROJECT_ROOT}/runs/dataset_qc/published}"
CORPUS_ARM_RESULTS_DIR="${CORPUS_ARM_RESULTS_DIR:-${PROJECT_ROOT}/runs/joint_checks/published/corpus_arm}"

# runs/<pipeline>/<date>_<label>/, one convention across the eight pipelines, with
# `published` symlinking the run the paper reports. Set RUN_LABEL to name the run;
# RESULTS_DIR overrides the whole path. The date stops a re-run overwriting the
# numbers the manuscript cites.
RUN_LABEL="${RUN_LABEL:-unlabelled}"
RESULTS_DIR="${RESULTS_DIR:-${PROJECT_ROOT}/runs/core_set/$(date +%Y-%m-%d)_${RUN_LABEL}}"

# Overridable because Nextflow refuses a second -profile on the command line:
#   PROFILE=conda,slurm ./run_pipeline.sh
PROFILE="${PROFILE:-conda,local}"

# Pinned to the pipeline directory rather than left to default to the launch
# directory: `-resume` can only find a cache it can name, so a run launched from
# the repository root would silently recompute everything and leave a second work
# tree outside the `workflows/*/work/` rule that ignores this one.
WORK_DIR="${WORK_DIR:-${SCRIPT_DIR}/work}"

# Timestamped execution reports. Passed here rather than set in nextflow.config
# because the stamp needs a date and the v2 config parser allows no variable
# declarations; these override the fixed names the config falls back to.
STAMP="$(date +%Y-%m-%d_%H-%M-%S)"
REPORT_ARGS=(
    -with-trace "${RESULTS_DIR}/pipeline_info/execution_trace_${STAMP}.txt"
    -with-report "${RESULTS_DIR}/pipeline_info/execution_report_${STAMP}.html"
    -with-timeline "${RESULTS_DIR}/pipeline_info/execution_timeline_${STAMP}.html"
    -with-dag "${RESULTS_DIR}/pipeline_info/pipeline_dag_${STAMP}.svg"
)

nextflow run "${SCRIPT_DIR}/main.nf" \
    --audit_results_dir "$AUDIT_RESULTS_DIR" \
    --qc_results_dir "$QC_RESULTS_DIR" \
    --corpus_arm_results_dir "$CORPUS_ARM_RESULTS_DIR" \
    --results_dir "$RESULTS_DIR" \
    -profile "$PROFILE" \
    -work-dir "$WORK_DIR" \
    "${REPORT_ARGS[@]}" \
    "$@"

echo "Core Set selected!"
echo "Results are in: $RESULTS_DIR"
