#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 4 ]]; then
    printf 'Usage: check_workspace.sh --workspace <workspace_dir> --run-id <run_id>\n' >&2
    exit 1
fi

workspace_dir=""
run_id=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --workspace)
            shift
            workspace_dir="$1"
            ;;
        --run-id)
            shift
            run_id="$1"
            ;;
        *)
            printf 'Unsupported argument: %s\n' "$1" >&2
            exit 1
            ;;
    esac
    shift
done

code_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
python3 "${code_root}/scripts/workspace/manage_workspace.py" check-workspace "${workspace_dir}" "${run_id}"
