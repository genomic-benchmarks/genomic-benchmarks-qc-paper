#!/bin/bash

# Launcher for the joint QC-feature model.
#
# Local, portable and tracked: no scheduler directives, no absolute paths. On a
# cluster the executor is a profile - `PROFILE=conda,slurm ./run_pipeline.sh` -
# and the sbatch wrapper that sets a site up and calls this file is slurm_job.sh
# beside it, untracked, because #SBATCH lines hold one cluster's paths and
# partitions.
#
# The whole arm is about twenty minutes on a cluster over 92 datasets, most of it
# one dataset (AGO2_eCLIP_Manakov2022), and needs no GPU: the Core Set's fifth
# gate reads the table this writes, and a gate whose input needs a GPU allocation
# is a gate nobody recomputes.

export NXF_SYNTAX_PARSER=v2

# Resolve paths relative to this script so it can be run from any directory.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"

# Nextflow keeps its resume history in the launch directory, in .nextflow/, so a
# run started from anywhere else silently finds no cache and recomputes
# everything `-resume` was meant to skip. The sbatch wrapper's --chdir says the
# same thing; this is what makes a bare launch match it.
cd "$SCRIPT_DIR"

# PATH, conda, Nextflow and the caches, settled before anything is scheduled.
# Everything it checks fails silently in a task rather than loudly here: a
# virtualenv on PATH shadows every conda environment Nextflow activates,
# Nextflow's activation line needs a `conda` that is an executable file and not
# the shell function `conda init` writes into ~/.bashrc, a second solver in the
# shared .conda_cache corrupts it, and a package cache left in $HOME fills the
# quota mid-build. It also puts those caches beside the checkout.
# See common/bin/launcher_env.sh.
source "${PROJECT_DIR}/common/bin/launcher_env.sh"

# Local by default, so that a fresh clone runs without a scheduler. Switch the
# executor with the environment variable, because Nextflow refuses a second
# -profile on the command line:
#   PROFILE=conda,slurm ./run_pipeline.sh
PROFILE="${PROFILE:-conda,local}"

# runs/<pipeline>/<date>_<label>/, one convention across the eight pipelines, with
# `published` symlinking the run the paper reports. Set RUN_LABEL to name the run;
# RESULTS_DIR overrides the whole path. The date stops a re-run overwriting the
# numbers the manuscript cites.
RUN_LABEL="${RUN_LABEL:-unlabelled}"
RESULTS_DIR="${RESULTS_DIR:-${PROJECT_DIR}/runs/joint_checks/$(date +%Y-%m-%d)_${RUN_LABEL}}"
WORK_DIR="${WORK_DIR:-${SCRIPT_DIR}/work}"
RESUME="${RESUME:-1}"

RESUME_ARGS=()
if [[ "$RESUME" != "0" ]]; then
    RESUME_ARGS+=(-resume)
fi

read -r -a EXTRA_ARGS_ARRAY <<< "${EXTRA_ARGS:-}"

# Timestamped execution reports, overriding the fixed fallback names in
# nextflow.config: a -resume that only republishes a finished run would otherwise
# replace the trace holding the original runtimes with all-CACHED rows.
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
