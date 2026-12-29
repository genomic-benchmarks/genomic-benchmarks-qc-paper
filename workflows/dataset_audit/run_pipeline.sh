#!/bin/bash

# Launcher for the dataset audit pipeline. Cheap, so it runs locally by default.

set -euo pipefail

export NXF_SYNTAX_PARSER=v2

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

# Checks PATH, conda, Nextflow and the caches before anything is scheduled, and
# puts the caches beside the checkout. See common/bin/launcher_env.sh.
source "${PROJECT_ROOT}/common/bin/launcher_env.sh"

# A dataset_qc results directory, or an unpacked Zenodo archive of one.
QC_RESULTS_DIR="${QC_RESULTS_DIR:-${PROJECT_ROOT}/runs/dataset_qc/published}"
DATASET_DIR="${DATASET_DIR:-${PROJECT_ROOT}/datasets}"
# runs/<pipeline>/<date>_<label>/, dated so a re-run cannot overwrite the run the
# paper reports (`published` links it). RESULTS_DIR overrides the whole path.
RUN_LABEL="${RUN_LABEL:-unlabelled}"
RESULTS_DIR="${RESULTS_DIR:-${PROJECT_ROOT}/runs/dataset_audit/$(date +%Y-%m-%d)_${RUN_LABEL}}"

# An environment variable, because Nextflow refuses a second -profile:
#   PROFILE=conda,slurm ./run_pipeline.sh
PROFILE="${PROFILE:-conda,local}"

# Pinned to the pipeline directory, so `-resume` finds the cache from any launch
# directory and no stray work/ lands outside the gitignored `workflows/*/work/`.
WORK_DIR="${WORK_DIR:-${SCRIPT_DIR}/work}"

# Timestamped reports; the v2 config parser cannot build the stamp, so they
# override the config's fixed names from here.
STAMP="$(date +%Y-%m-%d_%H-%M-%S)"
REPORT_ARGS=(
    -with-trace "${RESULTS_DIR}/pipeline_info/execution_trace_${STAMP}.txt"
    -with-report "${RESULTS_DIR}/pipeline_info/execution_report_${STAMP}.html"
    -with-timeline "${RESULTS_DIR}/pipeline_info/execution_timeline_${STAMP}.html"
    -with-dag "${RESULTS_DIR}/pipeline_info/pipeline_dag_${STAMP}.svg"
)

nextflow run "${SCRIPT_DIR}/main.nf" \
    --qc_results_dir "$QC_RESULTS_DIR" \
    --dataset_dir "$DATASET_DIR" \
    --results_dir "$RESULTS_DIR" \
    -profile "$PROFILE" \
    -work-dir "$WORK_DIR" \
    "${REPORT_ARGS[@]}" \
    "$@"

echo "Audit completed!"
echo "Results are in: $RESULTS_DIR"
