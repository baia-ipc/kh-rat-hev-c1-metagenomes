#!/usr/bin/env bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/_workspace_common.sh"

hev_c1_parse_run_args "$@"
HEV_C1_CODE_ROOT="$(hev_c1_code_root)"
hev_c1_run_nextflow \
    "${HEV_C1_WORKSPACE}" \
    "${HEV_C1_RUN_ID}" \
    "pipelines/assembly_and_contigs_taxonomy_selection.nf" \
    -c "${HEV_C1_CODE_ROOT}/config/pipelines/assembly_and_contigs_taxonomy_selection.config" \
    "${HEV_C1_EXTRA_ARGS[@]}"
