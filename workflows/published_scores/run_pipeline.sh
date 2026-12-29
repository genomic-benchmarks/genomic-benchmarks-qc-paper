#!/bin/bash

# Launcher for the published scores pipeline: a minute on one CPU, locally by
# default. Reads the corpus arm's predictions and published_scores.csv; trains nothing.

set -euo pipefail

export NXF_SYNTAX_PARSER=v2

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

# PATH, conda, Nextflow and the caches; see common/bin/launcher_env.sh.
source "${PROJECT_ROOT}/common/bin/launcher_env.sh"

# The upstream run: joint_checks' `published` run unless set.
CORPUS_ARM_RESULTS_DIR="${CORPUS_ARM_RESULTS_DIR:-${PROJECT_ROOT}/runs/joint_checks/published/corpus_arm}"
PUBLISHED_SCORES="${PUBLISHED_SCORES:-${SCRIPT_DIR}/published_scores.csv}"

# runs/<pipeline>/<date>_<label>/; RESULTS_DIR overrides the whole path.
RUN_LABEL="${RUN_LABEL:-unlabelled}"
RESULTS_DIR="${RESULTS_DIR:-${PROJECT_ROOT}/runs/published_scores/$(date +%Y-%m-%d)_${RUN_LABEL}}"

# Overridable because Nextflow refuses a second -profile on the command line.
PROFILE="${PROFILE:-conda,local}"

# In the pipeline directory, so -resume finds its cache from any launch directory.
WORK_DIR="${WORK_DIR:-${SCRIPT_DIR}/work}"

STAMP="$(date +%Y-%m-%d_%H-%M-%S)"
REPORT_ARGS=(
    -with-trace "${RESULTS_DIR}/pipeline_info/execution_trace_${STAMP}.txt"
    -with-report "${RESULTS_DIR}/pipeline_info/execution_report_${STAMP}.html"
    -with-timeline "${RESULTS_DIR}/pipeline_info/execution_timeline_${STAMP}.html"
    -with-dag "${RESULTS_DIR}/pipeline_info/pipeline_dag_${STAMP}.svg"
)

nextflow run "${SCRIPT_DIR}/main.nf" \
    --corpus_arm_results_dir "$CORPUS_ARM_RESULTS_DIR" \
    --published_scores "$PUBLISHED_SCORES" \
    --results_dir "$RESULTS_DIR" \
    -profile "$PROFILE" \
    -work-dir "$WORK_DIR" \
    "${REPORT_ARGS[@]}" \
    "$@"

echo "Published scores compared!"
echo "Results are in: $RESULTS_DIR"
