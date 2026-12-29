# Sourced by every pipeline launcher, before it reaches `nextflow run`:
#
#   source "<repo>/common/bin/launcher_env.sh"
#
# It prevents one failure: a task runs an interpreter nobody chose and reports
# `ModuleNotFoundError: No module named 'pandas'` in an environment that has
# pandas. The cause is always PATH, and nothing fails where the wrong PATH is set.
# So a launcher either starts with an environment its tasks can use, or exits.
#
# Reads PROFILE (default `conda,local`, as in all nine launchers) to decide whether
# conda is needed, and NEXTFLOW_ENV (default `nextflow`), the conda environment
# that carries Nextflow. Safe to source twice. Sections 0 and 0b are about the
# shared conda cache, the rest about PATH. GB_ALLOW_CONCURRENT_ENV_BUILDS=1 skips
# section 0b, GB_ALLOW_SHADOWING_PYTHON=1 section 4.

# The checkout root: this file is <root>/common/bin/launcher_env.sh.
GB_REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

# --------------------------------------------------------------------------
# 0. Caches on the volume the checkout is on, not in $HOME.
#
# conda, pip and Hugging Face cache into $HOME by default, tens of gigabytes; the
# package cache alone outgrows a modest quota in one dataset_qc environment build.
# conda then dies mid-download with
#
#     InvalidArchiveError ... Disk quota exceeded
#
# which reads like a corrupt package. Beside the checkout, the caches sit with
# .conda_cache, in a place .gitignore already covers. An exported value is left
# alone:  HF_HOME=/scratch/$USER/hf ./run_pipeline.sh
# --------------------------------------------------------------------------
gb_redirect_caches_off_home() {
    export CONDA_PKGS_DIRS="${CONDA_PKGS_DIRS:-${GB_REPO_ROOT}/.conda_pkgs}"
    export PIP_CACHE_DIR="${PIP_CACHE_DIR:-${GB_REPO_ROOT}/.pip_cache}"
    export HF_HOME="${HF_HOME:-${GB_REPO_ROOT}/.hf_cache}"
    export HF_HUB_CACHE="${HF_HUB_CACHE:-${HF_HOME}/hub}"

    # conda silently falls through to the next pkgs dir (in $HOME) when it cannot
    # create CONDA_PKGS_DIRS, so make all three here.
    mkdir -p "$CONDA_PKGS_DIRS" "$PIP_CACHE_DIR" "$HF_HUB_CACHE"
}

# --------------------------------------------------------------------------
# 0b. One conda solver at a time in the shared environment cache.
#
# conda.cacheDir is `${baseDir}/../../.conda_cache` in all eight nextflow.config
# files. Two solvers writing it at once corrupt each other's packages, reported
# as a broken package rather than a collision. Nextflow holds an env-<hash>.lock
# while it builds, so a lock means a build is running: a run that would collide
# stops in the first second, not hours in. Once the environments exist there is
# no lock and pipelines run concurrently: this gates building, not running.
# --------------------------------------------------------------------------
gb_refuse_concurrent_env_build() {
    local cache="${GB_REPO_ROOT}/.conda_cache" locks=()

    [[ -n "${GB_ALLOW_CONCURRENT_ENV_BUILDS:-}" ]] && return 0

    compgen -G "${cache}/env-*.lock" > /dev/null 2>&1 || return 0
    locks=("${cache}"/env-*.lock)

    cat >&2 <<MSG
launcher: a conda environment build is already in progress in
  ${cache}

$(printf '      %s\n' "${locks[@]}")
  Every pipeline here resolves into that one cache, and two solvers writing it at
  the same time corrupt each other's packages - reported later as a broken package
  in a run that has nothing to do with this one. Wait for the build to finish and
  start again.

  If the build that took these locks died and left them behind, delete them; if
  the collision is deliberate and understood:
      GB_ALLOW_CONCURRENT_ENV_BUILDS=1 ./run_pipeline.sh
MSG
    exit 1
}

# --------------------------------------------------------------------------
# 1. A virtualenv's bin directory ahead of everything else.
#
# A virtualenv already on PATH stays ahead of the task's conda environment (see
# section 4), so the task runs the venv's python. `$VIRTUAL_ENV` is set only by
# `activate`, so a shell that inherited a PATH still carrying .venv/bin (a CI
# runner, `sbatch --export=ALL`, `env -u VIRTUAL_ENV`) gets past a guard on it.
# So the test is also on the directory, and not on the name `.venv`: a virtualenv
# is any bin/ whose parent holds pyvenv.cfg. A conda environment has none.
# --------------------------------------------------------------------------
gb_strip_virtualenvs_from_path() {
    local entry keep=() dropped=() joined saved_ifs entries=()

    saved_ifs=$IFS
    IFS=':' read -r -a entries <<< "$PATH"
    IFS=$saved_ifs

    for entry in "${entries[@]}"; do
        [[ -z "$entry" ]] && continue
        if { [[ -n "${VIRTUAL_ENV:-}" ]] && [[ "$entry" == "${VIRTUAL_ENV%/}/bin" ]]; } \
           || [[ -f "${entry%/bin}/pyvenv.cfg" ]]; then
            dropped+=("$entry")
        else
            keep+=("$entry")
        fi
    done

    if (( ${#dropped[@]} > 0 )); then
        printf -v joined '%s:' "${keep[@]}"
        PATH="${joined%:}"
        export PATH
        printf 'launcher: dropped %s from PATH (a virtualenv would shadow every task environment)\n' \
            "${dropped[*]}" >&2
    fi

    unset VIRTUAL_ENV
}

# --------------------------------------------------------------------------
# 2. A conda that is an executable file, not a shell function.
#
# Nextflow writes this into every task's .command.run:
#
#     source $(conda info --json | awk ...)/bin/activate <env>
#
# and runs it with `bash .command.run`, which loads no rc file. If `conda` is only
# the shell function `conda init` writes into ~/.bashrc, `conda info` is not found,
# the `source` resolves to /bin/activate, and activation fails **silently**: the
# task runs whichever python PATH offers first. No config can change that
# generated line, so the launcher puts the executable on PATH or exits.
# --------------------------------------------------------------------------
gb_require_conda_executable() {
    # type -P finds only a file: a function or alias named conda is what the task
    # will not have.
    if type -P conda >/dev/null 2>&1; then
        return 0
    fi

    # Set by `conda init` and every `conda activate`; names the real file.
    if [[ -n "${CONDA_EXE:-}" && -x "${CONDA_EXE}" ]]; then
        PATH="$(dirname "${CONDA_EXE}"):${PATH}"
        export PATH
        return 0
    fi

    # A function in this shell can still name the base, though the task will not
    # inherit the function.
    local base=""
    if declare -F conda >/dev/null 2>&1; then
        base="$(conda info --base 2>/dev/null || true)"
        if [[ -n "$base" && -x "${base}/bin/conda" ]]; then
            PATH="${base}/bin:${PATH}"
            export PATH
            return 0
        fi
    fi

    cat >&2 <<'MSG'
launcher: no `conda` executable on PATH, and the run needs one.

  Every task activates its environment with a line Nextflow generates:
      source $(conda info --json | ...)/bin/activate <env>
  run under `bash .command.run`, which loads no rc file. A `conda` that exists
  only as the shell function `conda init` writes into ~/.bashrc is not there for
  that line, and the activation fails without saying so - the task then runs
  against whatever python PATH offered first and dies on an import.

  Fix it in the launching shell, by any of:
      export PATH="$(conda info --base)/bin:$PATH"
      export CONDA_EXE=/path/to/conda        # miniforge3/bin/conda, or similar
      source ~/.bashrc                       # if it is a login shell that has it

  Or run without conda entirely:
      PROFILE=docker,local ./run_pipeline.sh
MSG
    exit 1
}

# --------------------------------------------------------------------------
# 3. Nextflow itself, and the JRE it needs.
#
# An sbatch script could `source ~/.bashrc` and `conda activate nextflow`, but a
# non-interactive shell does neither by itself, and neither is fatal when it fails.
# Here it is one answer for all nine launchers, with a message rather than
# `nextflow: command not found` mid-script.
#
# It *activates* the environment rather than prepending its bin directory: a
# prepended directory is never taken off again, so the python beside nextflow
# would shadow every task environment (section 4).
# --------------------------------------------------------------------------
gb_require_nextflow() {
    local env_name="${NEXTFLOW_ENV:-nextflow}" conda_exe base

    if type -P nextflow >/dev/null 2>&1; then
        gb_set_java_home
        return 0
    fi

    conda_exe="$(type -P conda 2>/dev/null || true)"
    base=""
    [[ -n "$conda_exe" ]] && base="$("$conda_exe" info --base 2>/dev/null || true)"

    if [[ -n "$base" && -x "${base}/envs/${env_name}/bin/nextflow" ]]; then
        # The hook `conda init` writes into an rc file, evaluated here so that
        # `conda activate` works in a shell that loaded no rc file.
        eval "$("$conda_exe" shell.bash hook 2>/dev/null)"
        conda activate "$env_name" || {
            echo "launcher: could not activate the conda environment '${env_name}'." >&2
            exit 1
        }
        gb_set_java_home
        return 0
    fi

    cat >&2 <<MSG
launcher: no \`nextflow\` on PATH, and none in the conda environment \`${env_name}\`.

  Install it once and this resolves itself for every pipeline:
      conda create -n ${env_name} -c bioconda -c conda-forge nextflow

  If it lives somewhere else, name it:
      NEXTFLOW_ENV=<env> ./run_pipeline.sh
      PATH=/path/to/nextflow/bin:\$PATH ./run_pipeline.sh
MSG
    exit 1
}

# Nextflow finds its JVM through JAVA_HOME before PATH. Its conda environment ships
# a JRE, so pointing JAVA_HOME there makes a machine with no system java work.
gb_set_java_home() {
    local prefix
    [[ -n "${JAVA_HOME:-}" ]] && return 0
    prefix="$(dirname "$(dirname "$(type -P nextflow)")")"
    [[ -x "${prefix}/bin/java" ]] && export JAVA_HOME="${prefix}"
    return 0
}

# --------------------------------------------------------------------------
# 3b. conda has to still be reachable after that activation.
#
# `conda activate` substitutes rather than adds, so activating any environment
# takes the base's bin directory, which holds `conda`, off PATH. A task then dies:
#
#     .command.run: line 330: conda: command not found
#     .command.run: line 330: /bin/activate: No such file or directory
#
# Appended, not prepended, and `condabin` before `bin`: condabin holds conda and
# nothing that could shadow a task's interpreter.
# --------------------------------------------------------------------------
gb_keep_conda_reachable() {
    local base="" dir

    type -P conda >/dev/null 2>&1 && return 0

    # conda is a shell function here (from the hook), so it can still answer;
    # CONDA_EXE, <base>/bin/conda, is the fallback.
    base="$(conda info --base 2>/dev/null || true)"
    if [[ -z "$base" && -n "${CONDA_EXE:-}" ]]; then
        base="$(dirname "$(dirname "${CONDA_EXE}")")"
    fi

    for dir in "${base}/condabin" "${base}/bin"; do
        if [[ -n "$base" && -x "${dir}/conda" ]]; then
            PATH="${PATH}:${dir}"
            export PATH
            return 0
        fi
    done

    echo "launcher: activating '${NEXTFLOW_ENV:-nextflow}' left no conda on PATH," >&2
    echo "  and neither ${base:-<conda base>}/condabin nor .../bin holds one. Every task" >&2
    echo "  needs it: Nextflow's generated activation line calls \`conda info\`." >&2
    exit 1
}

# --------------------------------------------------------------------------
# 4. Nothing that provides a python may sit ahead of the entry conda will replace.
#
# `conda activate <env>` does not prepend: it *substitutes* the active prefix's
# bin directory (the base's, when nothing is active) with the new one, in place.
# Measured:
#
#     before  nextflow-env/bin : miniforge3/bin : /usr/local/bin : /usr/bin
#     after   nextflow-env/bin : task-env/bin   : /usr/local/bin : /usr/bin
#
# So every directory ahead of that point outranks the task's environment: a
# virtualenv, a conda bin prepended by hand, a `~/.local/bin` with a python. Each
# gives `ModuleNotFoundError` for an installed module, and none fails where PATH
# was set. Hence a check on the shape of PATH, not a list of known offenders.
# GB_ALLOW_SHADOWING_PYTHON=1 skips it, when the shadow is deliberate.
# --------------------------------------------------------------------------
gb_reject_shadowing_python() {
    local pivot entry offenders=() saved_ifs entries=() base

    [[ -n "${GB_ALLOW_SHADOWING_PYTHON:-}" ]] && return 0

    if [[ -n "${CONDA_PREFIX:-}" ]]; then
        pivot="${CONDA_PREFIX}/bin"
    else
        base="$(conda info --base 2>/dev/null || true)"
        [[ -z "$base" ]] && return 0
        pivot="${base}/bin"
    fi

    saved_ifs=$IFS
    IFS=':' read -r -a entries <<< "$PATH"
    IFS=$saved_ifs

    for entry in "${entries[@]}"; do
        [[ "$entry" == "$pivot" ]] && break
        if [[ -x "${entry}/python" || -x "${entry}/python3" ]]; then
            offenders+=("$entry")
        fi
    done

    (( ${#offenders[@]} == 0 )) && return 0

    cat >&2 <<MSG
launcher: these directories provide a python and sit ahead of ${pivot} on PATH:

$(printf '      %s\n' "${offenders[@]}")
  Every task activates its own conda environment, and \`conda activate\` replaces
  the entry above in place rather than prepending. Anything ahead of it therefore
  stays ahead of the task's environment too, and the task runs against a python
  that has none of the packages its environment declares - reported as
  ModuleNotFoundError for a module that is definitely installed.

  Take them off PATH for the run, or, if this is deliberate:
      GB_ALLOW_SHADOWING_PYTHON=1 ./run_pipeline.sh
MSG
    exit 1
}

gb_redirect_caches_off_home
gb_refuse_concurrent_env_build
gb_strip_virtualenvs_from_path

# The same PROFILE default as every launcher, wherever the file is sourced.
case "${PROFILE:-conda,local}" in
    *conda*)
        gb_require_conda_executable
        gb_require_nextflow
        gb_keep_conda_reachable
        gb_reject_shadowing_python
        ;;
    *)
        gb_require_nextflow
        ;;
esac
