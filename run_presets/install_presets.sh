#!/usr/bin/env bash
#
# Copy the reproduction preset files into an initialized workspace.
#
# Usage:
#   run_presets/install_presets.sh <workspace_dir> [run_id] [preset_set]
#
# <workspace_dir>  Path to the workspace created by init_workspace.sh / init_run.sh.
# [run_id]         Run to configure (default: analysis-2026).
# [preset_set]     Preset directory under run_presets/ to install from
#                  (default: the run_id). Use this when a run uses a different name
#                  than its preset data, e.g. the phylogeny-only run
#                  "phylogenetic-analysis-2026" installs the "analysis-2026" presets.
#
# The input-set and refdata-set IDs are fixed for this run and must match the
# IDs used at `init_run` time.
#
set -euo pipefail

INPUT_SET_ID="hev_c1_current_inputs"
REFDATA_SET_ID="hev_c1_default_refs_v1"

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"

if [[ $# -lt 1 || $# -gt 3 ]]; then
    printf 'Usage: %s <workspace_dir> [run_id] [preset_set]\n' "$(basename "$0")" >&2
    exit 1
fi

workspace_dir="$1"
run_id="${2:-analysis-2026}"
preset_set="${3:-${run_id}}"

preset_dir="${script_dir}/${preset_set}"
if [[ ! -d "${preset_dir}" ]]; then
    printf 'No preset set found "%s" at: %s\n' "${preset_set}" "${preset_dir}" >&2
    exit 1
fi

if [[ ! -d "${workspace_dir}" ]]; then
    printf 'Workspace directory not found: %s\n' "${workspace_dir}" >&2
    printf 'Initialize it first with init_workspace.sh and init_run.sh.\n' >&2
    exit 1
fi

workspace_dir="$(cd "${workspace_dir}" && pwd -P)"

input_meta="${workspace_dir}/shared/input_sets/${INPUT_SET_ID}/metadata"
refdata_meta="${workspace_dir}/shared/refdata_sets/${REFDATA_SET_ID}/metadata"
run_dir="${workspace_dir}/runs/${run_id}"

# source -> destination pairs
copy_one() {
    local src="$1" dst="$2"
    mkdir -p "$(dirname "${dst}")"
    cp "${src}" "${dst}"
    printf '  %-28s -> %s\n' "$(basename "${src}")" "${dst}"
}

printf 'Installing presets into workspace: %s (run: %s)\n' "${workspace_dir}" "${run_id}"

# Shared and full-pipeline (SRA) manifests + config.
copy_one "${preset_dir}/samples.tsv"              "${input_meta}/samples.tsv"
copy_one "${preset_dir}/reference_accessions.tsv" "${refdata_meta}/reference_accessions.tsv"
copy_one "${preset_dir}/tree_ref_accessions.tsv"  "${refdata_meta}/tree_ref_accessions.tsv"
copy_one "${preset_dir}/user.config"              "${run_dir}/config/user.config"

# SRA accession mapping for the full pipeline.
copy_one "${preset_dir}/sra_accessions.tsv"       "${run_dir}/sra_accessions.tsv"

# Phylogeny-from-GenBank staging.
copy_one "${preset_dir}/genbank_accessions.tsv"   "${run_dir}/genbank_accessions.tsv"
copy_one "${preset_dir}/candidates.tsv"           "${run_dir}/genbank_inputs/candidates.tsv"

printf 'Done.\n'
printf 'Remember to edit taxonomy_assembly_kraken_db in %s/config/user.config.\n' "${run_dir}"
