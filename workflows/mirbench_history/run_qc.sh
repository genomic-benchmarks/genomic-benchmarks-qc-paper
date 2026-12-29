#!/bin/bash
# Run genomic-benchmarks-qc over the historical corpus.
#
#   PROFILE=conda,slurm ./run_qc.sh
#
# The profile has to be passed: EVALUATE_SPLITS requests 32 CPUs, and the
# default `conda,local` profile on a 2-CPU login node refuses the process
# rather than queueing it.
#
# Delegates to dataset_qc's launcher through DATASET_DIR, RUN_LABEL and
# COLLECTIONS, so the before columns are measured by the same pipeline as the
# after column. The QC window (end_position, min_coverage), the identity
# threshold and the pinned gb-qc build are deliberately left at dataset_qc's
# defaults, and PROFILE is not defaulted here: a setting passed on this side
# would make the two columns incomparable.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

export DATASET_DIR="${DATASET_DIR:-${SCRIPT_DIR}/datasets}"
export RUN_LABEL="${RUN_LABEL:-mirbench-history}"
export COLLECTIONS="${COLLECTIONS:-miRBench_history}"

# Its own work tree, so a resume cannot collide with the corpus-wide run's cache.
export WORK_DIR="${WORK_DIR:-${SCRIPT_DIR}/work}"

if [[ ! -d "$DATASET_DIR/miRBench_history" ]]; then
    echo "no corpus at $DATASET_DIR/miRBench_history - run ./run_pipeline.sh first" >&2
    exit 1
fi

exec "${PROJECT_ROOT}/workflows/dataset_qc/run_pipeline.sh" "$@"
