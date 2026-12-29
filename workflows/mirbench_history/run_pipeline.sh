#!/bin/bash

# Launcher for the miRBench history pipeline's curation entry point.
#
#   ./run_pipeline.sh                   # fetch, curate, verify provenance
#
# Minutes on a login node; the download is cached by storeDir. Next steps:
# run_qc.sh (needs SLURM), then run_comparison.sh.

set -euo pipefail

export NXF_SYNTAX_PARSER=v2

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

# PATH, conda, Nextflow and the caches; see common/bin/launcher_env.sh.
source "${PROJECT_ROOT}/common/bin/launcher_env.sh"

RAW_DIR="${RAW_DIR:-${SCRIPT_DIR}/raw}"
CORPUS_DIR="${CORPUS_DIR:-${SCRIPT_DIR}/datasets}"

# runs/<pipeline>/<date>_<label>/ gets the provenance report and the pins; the
# corpus itself stays in CORPUS_DIR, an input to the next two steps.
RUN_LABEL="${RUN_LABEL:-curation}"
RESULTS_DIR="${RESULTS_DIR:-${PROJECT_ROOT}/runs/mirbench_history/$(date +%Y-%m-%d)_${RUN_LABEL}}"

# Overridable because Nextflow refuses a second -profile on the command line:
#   PROFILE=conda,slurm ./run_pipeline.sh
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
    --raw_dir "$RAW_DIR" \
    --corpus_dir "$CORPUS_DIR" \
    --results_dir "$RESULTS_DIR" \
    -profile "$PROFILE" \
    -work-dir "$WORK_DIR" \
    "${REPORT_ARGS[@]}" \
    "$@"

echo "Curation completed!"
echo "Corpus is in:  $CORPUS_DIR/miRBench_history"
echo "Results are in: $RESULTS_DIR"
