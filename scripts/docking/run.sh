#!/usr/bin/env bash
set -euo pipefail
project_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$project_root"
if [[ ! -x .conda/docking/bin/python ]]; then
  echo "Create .conda/docking with environment.docking.yml first." >&2
  exit 1
fi
if [[ $# -eq 0 ]]; then
  echo "Usage: bash scripts/docking/run.sh <command> [arguments...]" >&2
  exit 1
fi
conda run --no-capture-output --prefix "$project_root/.conda/docking" \
  env MMTBX_CCP4_MONOMER_LIB="$project_root/tools/geostd" \
  PATH="$project_root/tools/AutoDock-GPU/bin:$project_root/.conda/docking/bin:$PATH" \
  "$@" 2>&1 | python3 "$project_root/scripts/common/path_privacy.py"
