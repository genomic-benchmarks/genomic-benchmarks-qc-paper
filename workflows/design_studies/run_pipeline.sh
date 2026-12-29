#!/bin/bash

# Launcher for the design-studies pipeline. Runs locally by default: the longest
# task, the size-floor simulation, takes about half an hour.

set -euo pipefail

export NXF_SYNTAX_PARSER=v2

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

# Settles PATH, conda, Nextflow and the caches before anything is scheduled, or
# exits; see common/bin/launcher_env.sh.
source "${PROJECT_ROOT}/common/bin/launcher_env.sh"

# A full dataset_qc results directory, not the Zenodo record: the class sizes
# are read from the reports under datasets/.
QC_RESULTS_DIR="${QC_RESULTS_DIR:-${PROJECT_ROOT}/runs/dataset_qc/published}"
AUDIT_RESULTS_DIR="${AUDIT_RESULTS_DIR:-${PROJECT_ROOT}/runs/dataset_audit/published}"
# The curated split files; the reporter-library study reads mRNABench/.
DATASET_DIR="${DATASET_DIR:-${PROJECT_ROOT}/datasets}"
# Publishes to runs/design_studies/<date>_<RUN_LABEL>/; RESULTS_DIR overrides the
# whole path. The date stops a re-run overwriting the run the paper cites.
RUN_LABEL="${RUN_LABEL:-unlabelled}"
RESULTS_DIR="${RESULTS_DIR:-${PROJECT_ROOT}/runs/design_studies/$(date +%Y-%m-%d)_${RUN_LABEL}}"

# Overridable because Nextflow refuses a second -profile on the command line:
#   PROFILE=conda,slurm ./run_pipeline.sh
PROFILE="${PROFILE:-conda,local}"

# Pinned here, not to the launch directory: -resume only finds a cache it can
# name, and a work/ at the repository root would not be gitignored.
WORK_DIR="${WORK_DIR:-${SCRIPT_DIR}/work}"

# Timestamped reports, overriding the config's fixed names (the v2 config parser
# cannot build a date).
STAMP="$(date +%Y-%m-%d_%H-%M-%S)"
REPORT_ARGS=(
    -with-trace "${RESULTS_DIR}/pipeline_info/execution_trace_${STAMP}.txt"
    -with-report "${RESULTS_DIR}/pipeline_info/execution_report_${STAMP}.html"
    -with-timeline "${RESULTS_DIR}/pipeline_info/execution_timeline_${STAMP}.html"
    -with-dag "${RESULTS_DIR}/pipeline_info/pipeline_dag_${STAMP}.svg"
)

nextflow run "${SCRIPT_DIR}/main.nf" \
    --qc_results_dir "$QC_RESULTS_DIR" \
    --audit_results_dir "$AUDIT_RESULTS_DIR" \
    --datasets_dir "$DATASET_DIR" \
    --results_dir "$RESULTS_DIR" \
    -profile "$PROFILE" \
    -work-dir "$WORK_DIR" \
    "${REPORT_ARGS[@]}" \
    "$@"

echo "Analyses completed!"
echo "Results are in: $RESULTS_DIR"
