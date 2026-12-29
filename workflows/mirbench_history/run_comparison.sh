#!/bin/bash

# Launcher for the miRBench history pipeline's comparison entry point.
#
#   ./run_comparison.sh [before_run] [after_run]
#
# Seconds. Reads two published dataset_qc runs and writes the figure, its table
# and the tool's HTML reports; measures nothing itself.

set -euo pipefail

export NXF_SYNTAX_PARSER=v2

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

source "${PROJECT_ROOT}/common/bin/launcher_env.sh"

# after: the run the manuscript reports, through the `published` symlink, never
# by date. before: the newest run_qc.sh run, unless the first argument or
# BEFORE_RUN names another.
newest_before_run() {
    ls -d "${PROJECT_ROOT}"/runs/dataset_qc/*_mirbench-history* 2>/dev/null | sort | tail -n 1 || true
}
BEFORE_RUN="${1:-${BEFORE_RUN:-$(newest_before_run)}}"
AFTER_RUN="${2:-${AFTER_RUN:-${PROJECT_ROOT}/runs/dataset_qc/published}}"

[[ -n "$BEFORE_RUN" ]] || { echo "no mirbench-history run under runs/dataset_qc - run ./run_qc.sh first" >&2; exit 1; }
for run in "$BEFORE_RUN" "$AFTER_RUN"; do
    [[ -d "$run" ]] || { echo "no such run: $run" >&2; exit 1; }
done
echo "before: $BEFORE_RUN"
echo "after:  $AFTER_RUN"

RUN_LABEL="${RUN_LABEL:-before-after}"
RESULTS_DIR="${RESULTS_DIR:-${PROJECT_ROOT}/runs/mirbench_history/$(date +%Y-%m-%d)_${RUN_LABEL}}"

PROFILE="${PROFILE:-conda,local}"
WORK_DIR="${WORK_DIR:-${SCRIPT_DIR}/work}"

STAMP="$(date +%Y-%m-%d_%H-%M-%S)"
REPORT_ARGS=(
    -with-trace "${RESULTS_DIR}/pipeline_info/execution_trace_${STAMP}.txt"
    -with-report "${RESULTS_DIR}/pipeline_info/execution_report_${STAMP}.html"
    -with-timeline "${RESULTS_DIR}/pipeline_info/execution_timeline_${STAMP}.html"
    -with-dag "${RESULTS_DIR}/pipeline_info/pipeline_dag_${STAMP}.svg"
)

nextflow run "${SCRIPT_DIR}/compare.nf" \
    --before_run "$BEFORE_RUN" \
    --after_run "$AFTER_RUN" \
    --results_dir "$RESULTS_DIR" \
    -profile "$PROFILE" \
    -work-dir "$WORK_DIR" \
    "${REPORT_ARGS[@]}"

echo "Comparison completed!"
echo "Results are in: $RESULTS_DIR"
