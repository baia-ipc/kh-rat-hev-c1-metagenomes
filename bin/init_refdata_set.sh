#!/usr/bin/env bash
set -euo pipefail

code_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
python3 "${code_root}/scripts/workspace/manage_workspace.py" init-refdata-set "$@"
