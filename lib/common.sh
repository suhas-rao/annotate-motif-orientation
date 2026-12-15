#!/usr/bin/env bash
# common.sh — helper functions shared by run_pipeline.sh and the stage modules. Source, do not execute.

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" >&2; }
die() { log "FATAL: $*"; exit 1; }
check_file_exists() { [[ -f "$1" ]] || die "Required file not found: $1"; }
check_dir_exists()  { [[ -d "$1" ]] || die "Required directory not found: $1"; }
require_cmd()       { command -v "$1" >/dev/null 2>&1 || die "Required command not on PATH: $1"; }

# Resume sentinels: ${OUTDIR}/${SAMPLE}/.done_${STAGE}
stage_done() { [[ -f "$1/$2/.done_$3" ]]; }
mark_done()  { touch "$1/$2/.done_$3"; }

# activate_env [NAME]: activate a conda env if NAME is non-empty; otherwise rely on PATH.
activate_env() {
    local env_name="${1:-}"
    [[ -z "$env_name" ]] && return 0
    command -v conda >/dev/null 2>&1 || die "--conda-env given but conda is not on PATH"
    set +eu +o pipefail          # conda's activate scripts reference unset variables
    eval "$(conda shell.bash hook)"
    conda activate "$env_name" || { set -eu -o pipefail; die "Failed to activate conda env: $env_name"; }
    set -eu -o pipefail
    log "Activated conda env: $env_name"
}

# submit_job NAME SCRIPT DEP_JOBID [extra sbatch flags...]  -> prints the job id
submit_job() {
    local name="$1" script="$2" dep="${3:-}"; shift 3
    local -a args=(--parsable --job-name="$name" --export=ALL
                   --output="${SLURM_LOG_DIR}/%x_%j.out" --error="${SLURM_LOG_DIR}/%x_%j.err")
    [[ -n "${SLURM_PARTITION:-}" ]] && args+=(--partition="$SLURM_PARTITION")
    [[ -n "${SLURM_ACCOUNT:-}" ]] && args+=(--account="$SLURM_ACCOUNT")
    [[ "$dep" =~ ^[0-9]+$ ]] && args+=(--dependency="afterok:${dep}")
    sbatch "${args[@]}" "$@" "$script" | cut -d';' -f1
}
