#!/bin/bash

# Launcher for the QC runtime pipeline. Portable: no scheduler directives or
# absolute paths. The site's sbatch wrapper (slurm_job.sh, untracked) calls it.

export NXF_SYNTAX_PARSER=v2

# Paths relative to this script, so it runs from any directory.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"

# Nextflow keeps its resume history in the launch directory (.nextflow/); launched
# elsewhere, -resume silently finds no cache and recomputes hours of work.
cd "$SCRIPT_DIR"

# Local by default. On a cluster: PROFILE=conda,slurm ./run_pipeline.sh (a
# variable, because Nextflow refuses a second -profile). A runtime measured
# locally is not the published one: see `slurm_constraint` in nextflow.config.
PROFILE="${PROFILE:-conda,local}"


# Checks PATH, conda and Nextflow before anything is scheduled (a virtualenv on
# PATH, `conda` as a shell function, a second solver in .conda_cache) and moves the
# package caches off $HOME, whose quota a build fills. See common/bin/launcher_env.sh.
source "${PROJECT_DIR}/common/bin/launcher_env.sh"

# Publishes to runs/qc_runtime/<date>_<RUN_LABEL>/. Name a run under other
# resources, so it is not compared with or published over the laptop-class one:
#   PROFILE=conda,slurm,cluster RUN_LABEL=cluster WORK_DIR="$PWD/work_cluster" \
#   RESUME=0 ./run_pipeline.sh
# Under sbatch, export these in the submitting shell: `sbatch --export` splits
# on the commas in PROFILE.
RUN_LABEL="${RUN_LABEL:-unlabelled}"
RESULTS_DIR="${RESULTS_DIR:-${PROJECT_DIR}/runs/qc_runtime/$(date +%Y-%m-%d)_${RUN_LABEL}}"
WORK_DIR="${WORK_DIR:-${SCRIPT_DIR}/work}"

# On by default. A task's cache key does not cover its cpus and memory, so a run
# under other resources would republish the previous run's numbers from cache:
# any change of resources, either way, needs RESUME=0 and its own WORK_DIR.
RESUME="${RESUME:-1}"
RESUME_ARGS=()
if [[ "$RESUME" != "0" ]]; then
    RESUME_ARGS+=(-resume)
fi

# Extra Nextflow arguments, word-split: workflow parameters a profile cannot carry,
# e.g. EXTRA_ARGS="--split_memory_limit 50G". Not in a profile's `params {}`: under
# NXF_SYNTAX_PARSER=v2 that block is discarded once any --param (here always
# --results_dir) is passed.
read -r -a EXTRA_ARGS_ARRAY <<< "${EXTRA_ARGS:-}"

# Timestamped reports; the v2 config parser cannot build the stamp, so the config
# only holds fixed fallback names.
STAMP="$(date +%Y-%m-%d_%H-%M-%S)"
REPORT_ARGS=(
    -with-trace "${RESULTS_DIR}/pipeline_info/execution_trace_${STAMP}.txt"
    -with-report "${RESULTS_DIR}/pipeline_info/execution_report_${STAMP}.html"
    -with-timeline "${RESULTS_DIR}/pipeline_info/execution_timeline_${STAMP}.html"
)

echo "profile: ${PROFILE}"
echo "results: ${RESULTS_DIR}"
echo "work:    ${WORK_DIR}"
echo "resume:  ${RESUME}"
echo "extra:   ${EXTRA_ARGS:-none}"

nextflow run "${SCRIPT_DIR}/main.nf" \
  --results_dir "${RESULTS_DIR}" \
  -work-dir "${WORK_DIR}" \
  -profile "$PROFILE" \
  "${REPORT_ARGS[@]}" \
  "${EXTRA_ARGS_ARRAY[@]}" \
  "${RESUME_ARGS[@]}"
