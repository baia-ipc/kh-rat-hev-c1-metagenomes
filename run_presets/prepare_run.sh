#!/usr/bin/env bash
#
# Prepare the reproduction run with a single command.
#
# This initializes the workspace, creates the run with the fixed set IDs, and
# installs the preset manifests and config. After it finishes you only need to
# (a) stage the input data and (b) edit the Kraken2 DB path, then launch Nextflow.
#
# Usage:
#   code/run_presets/prepare_run.sh <workspace_dir> [run_id] [preset_set]
#
# <workspace_dir>  Path to the workspace to create/use (e.g. "workspace").
# [run_id]         Run to prepare (default: analysis-2026).
# [preset_set]     Preset directory under run_presets/ to install from
#                  (default: the run_id). For the phylogeny-only run, use
#                  "phylogenetic-analysis-2026 analysis-2026" so the distinctly
#                  named run installs the shared "analysis-2026" presets.
#
set -euo pipefail

INPUT_SET_ID="hev_c1_current_inputs"
REFDATA_SET_ID="hev_c1_default_refs_v1"

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
code_root="$(cd "${script_dir}/.." && pwd -P)"

if [[ $# -lt 1 || $# -gt 3 ]]; then
    printf 'Usage: %s <workspace_dir> [run_id] [preset_set]\n' "$(basename "$0")" >&2
    exit 1
fi

workspace_dir="$1"
run_id="${2:-analysis-2026}"
preset_set="${3:-${run_id}}"
derived_set_id="${run_id}"

printf '==> Initializing workspace: %s\n' "${workspace_dir}"
"${code_root}/bin/init_workspace.sh" "${workspace_dir}"

printf '==> Creating run: %s (input=%s, refdata=%s, derived=%s)\n' \
    "${run_id}" "${INPUT_SET_ID}" "${REFDATA_SET_ID}" "${derived_set_id}"
"${code_root}/bin/init_run.sh" "${workspace_dir}" "${run_id}" \
    "${INPUT_SET_ID}" "${REFDATA_SET_ID}" "${derived_set_id}"

printf '==> Installing presets (set: %s)\n' "${preset_set}"
"${script_dir}/install_presets.sh" "${workspace_dir}" "${run_id}" "${preset_set}"

cat <<EOF

Run "${run_id}" is prepared (all preset files installed).
Next steps depend on your entry point — see the matching guide:
  - Full pipeline (from SRA):   docs/REPRODUCE_FROM_SRA.md
  - Phylogeny only (from GenBank): docs/REPRODUCE_FROM_GENBANK.md
EOF
