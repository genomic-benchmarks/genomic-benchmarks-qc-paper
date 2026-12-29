#!/bin/bash

# Launcher for the dataset QC pipeline.

set -euo pipefail

export NXF_SYNTAX_PARSER=v2

# Paths relative to this script, so it runs from any directory.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

# Checks PATH, conda and Nextflow before anything is scheduled (a virtualenv on
# PATH, `conda` as a shell function, a second solver in .conda_cache) and moves the
# package caches off $HOME, whose quota a build fills. See common/bin/launcher_env.sh.
source "${PROJECT_ROOT}/common/bin/launcher_env.sh"

# Override by exporting DATASET_DIR / RESULTS_DIR.
DATASET_DIR="${DATASET_DIR:-${PROJECT_ROOT}/datasets}"

# Publishes to runs/dataset_qc/<date>_<RUN_LABEL>/; dated, so a re-run cannot
# overwrite the `published` run the paper cites.
RUN_LABEL="${RUN_LABEL:-unlabelled}"
RESULTS_DIR="${RESULTS_DIR:-${PROJECT_ROOT}/runs/dataset_qc/$(date +%Y-%m-%d)_${RUN_LABEL}}"

# Default: the full list in nextflow.config. A subset:
#   COLLECTIONS=OmniGenBench,nucleotide_benchmarks ./run_pipeline.sh
COLLECTIONS_ARG=()
if [[ -n "${COLLECTIONS:-}" ]]; then
    COLLECTIONS_ARG=(--collections "$COLLECTIONS")
fi

# -resume only with a session id: a bare -resume takes the latest .nextflow/history
# entry, which may be a -preview run with no cache, and silently recomputes
# EVALUATE_SPLITS (~42 CPU-h). Empty starts fresh, as a new gb-qc version needs.
# The QC window is set in nextflow.config; pass e.g. --end_position 200 only for a one-off.
RESUME_ARG=()
if [[ -n "${RESUME_SESSION:-}" ]]; then
    RESUME_ARG=(-resume "$RESUME_SESSION")
fi

# Local by default. On a cluster: PROFILE=conda,slurm ./run_pipeline.sh
# (a variable, because Nextflow refuses a second -profile).
PROFILE="${PROFILE:-conda,local}"

# Pinned here, not to the launch directory: a run launched elsewhere would not
# find this cache with -resume, and would leave a work tree outside the
# gitignored workflows/*/work/.
WORK_DIR="${WORK_DIR:-${SCRIPT_DIR}/work}"

# Timestamped reports; the v2 config parser cannot build the stamp, so the config
# only holds fixed fallback names.
STAMP="$(date +%Y-%m-%d_%H-%M-%S)"
REPORT_ARGS=(
    -with-trace "${RESULTS_DIR}/pipeline_info/execution_trace_${STAMP}.txt"
    -with-report "${RESULTS_DIR}/pipeline_info/execution_report_${STAMP}.html"
    -with-timeline "${RESULTS_DIR}/pipeline_info/execution_timeline_${STAMP}.html"
    -with-dag "${RESULTS_DIR}/pipeline_info/pipeline_dag_${STAMP}.svg"
)

nextflow run "${SCRIPT_DIR}/main.nf" \
    --dataset_dir "$DATASET_DIR" \
    --results_dir "$RESULTS_DIR" \
    --max_labels 2 \
    "${COLLECTIONS_ARG[@]}" \
    -profile "$PROFILE" \
    -work-dir "$WORK_DIR" \
    "${REPORT_ARGS[@]}" \
    "${RESUME_ARG[@]}" \
    "$@"

echo "Pipeline execution completed!"
echo "Results are in: $RESULTS_DIR"
echo "Pipeline info: ${RESULTS_DIR}/pipeline_info/"

# Check the published tree against what its readers expect. Here, not a process:
# publishing happens after the workflow ends. Stdlib only. A run that breaks its
# contract is a failed run, so no `|| true`.
echo
python3 "${SCRIPT_DIR}/bin/check_results_contract.py" "$RESULTS_DIR"
