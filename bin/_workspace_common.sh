#!/usr/bin/env bash
set -euo pipefail

hev_c1_code_root() {
    cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P
}

hev_c1_workspace_tool() {
    printf '%s/scripts/workspace/manage_workspace.py' "$(hev_c1_code_root)"
}

hev_c1_require_arg() {
    local value="$1"
    local label="$2"
    if [[ -z "${value}" ]]; then
        printf 'Missing required argument: %s\n' "${label}" >&2
        exit 1
    fi
}

hev_c1_parse_run_args() {
    HEV_C1_WORKSPACE=""
    HEV_C1_RUN_ID=""
    HEV_C1_EXTRA_ARGS=()

    while [[ $# -gt 0 ]]; do
        case "$1" in
            --workspace)
                shift
                [[ $# -gt 0 ]] || { printf 'Missing value for --workspace\n' >&2; exit 1; }
                HEV_C1_WORKSPACE="$1"
                ;;
            --run-id)
                shift
                [[ $# -gt 0 ]] || { printf 'Missing value for --run-id\n' >&2; exit 1; }
                HEV_C1_RUN_ID="$1"
                ;;
            --)
                shift
                HEV_C1_EXTRA_ARGS+=("$@")
                break
                ;;
            *)
                HEV_C1_EXTRA_ARGS+=("$1")
                ;;
        esac
        shift || true
    done

    hev_c1_require_arg "${HEV_C1_WORKSPACE}" "--workspace"
    hev_c1_require_arg "${HEV_C1_RUN_ID}" "--run-id"
}

hev_c1_check_workspace() {
    python3 "$(hev_c1_workspace_tool)" check-workspace "$1" "$2"
}

# Source conda's profile script so that `conda activate` works inside the
# subshells Nextflow spawns. No path is hardcoded: the location is auto-detected,
# and only as a last resort can the user set CONDA_SH in code/config/local.env.
hev_c1_source_conda() {
    local code_root local_env candidate conda_bin base
    code_root="$(hev_c1_code_root)"
    local_env="${code_root}/config/local.env"

    # Optional user override (see config/local.env.example).
    if [[ -f "${local_env}" ]]; then
        # shellcheck source=/dev/null
        source "${local_env}"
    fi

    local candidates=()
    [[ -n "${CONDA_SH:-}" ]] && candidates+=("${CONDA_SH}")

    # Derive from a conda/mamba executable already on PATH.
    if conda_bin="$(command -v conda 2>/dev/null)"; then
        base="$(conda info --base 2>/dev/null || true)"
        [[ -n "${base}" ]] && candidates+=("${base}/etc/profile.d/conda.sh")
        candidates+=("$(dirname "$(dirname "${conda_bin}")")/etc/profile.d/conda.sh")
    fi

    # Active environment and common install locations.
    [[ -n "${CONDA_PREFIX:-}" ]] && candidates+=("${CONDA_PREFIX}/etc/profile.d/conda.sh")
    candidates+=(
        "${HOME}/miniconda3/etc/profile.d/conda.sh"
        "${HOME}/miniforge3/etc/profile.d/conda.sh"
        "${HOME}/mambaforge/etc/profile.d/conda.sh"
        "${HOME}/anaconda3/etc/profile.d/conda.sh"
        "/opt/conda/etc/profile.d/conda.sh"
    )

    for candidate in "${candidates[@]}"; do
        if [[ -n "${candidate}" && -f "${candidate}" ]]; then
            # shellcheck source=/dev/null
            source "${candidate}"
            return 0
        fi
    done

    # If conda is already usable as a function/binary, no sourcing is needed.
    command -v conda >/dev/null 2>&1 && return 0

    printf 'Warning: could not locate conda (conda.sh). If Nextflow conda activation fails, set CONDA_SH in %s (see %s.example).\n' \
        "${local_env}" "${local_env}" >&2
    return 0
}

hev_c1_run_nextflow() {
    local workspace_dir="$1"
    local run_id="$2"
    local entrypoint="$3"
    shift 3

    local code_root
    code_root="$(hev_c1_code_root)"
    local run_dir
    run_dir="$(cd "${workspace_dir}/runs/${run_id}" && pwd -P)"

    hev_c1_check_workspace "${workspace_dir}" "${run_id}"

    local shared_conda_root legacy_conda_pkgs
    shared_conda_root="$(cd "${workspace_dir}/shared/conda" && pwd -P)"
    legacy_conda_pkgs="${run_dir}/conda_pkgs"

    mkdir -p "${run_dir}/logs" "${run_dir}/nxf_home" "${shared_conda_root}/envs" "${shared_conda_root}/pkgs"
    export NXF_HOME="${run_dir}/nxf_home"
    export NXF_LOG="${run_dir}/logs/nextflow.log"

    if [[ -d "${legacy_conda_pkgs}" ]]; then
        export CONDA_PKGS_DIRS="${legacy_conda_pkgs}"
    else
        export CONDA_PKGS_DIRS="${shared_conda_root}/pkgs"
    fi

    # Initialize conda so that subshell activation works in Nextflow processes.
    hev_c1_source_conda

    cd "${run_dir}"
    nextflow run "${code_root}/${entrypoint}" -c config/nextflow.config "$@"
}
