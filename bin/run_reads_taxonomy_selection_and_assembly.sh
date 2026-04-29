#!/usr/bin/env bash
set -euo pipefail

source "$(dirname "${BASH_SOURCE[0]}")/_workspace_common.sh"

hev_c1_parse_run_args "$@"
hev_c1_run_nextflow \
    "${HEV_C1_WORKSPACE}" \
    "${HEV_C1_RUN_ID}" \
    "pipelines/reads_taxonomy_selection_and_assembly.nf" \
    "${HEV_C1_EXTRA_ARGS[@]}"
