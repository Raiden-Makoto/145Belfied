#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"
reinvent_source="$project_root/tools/REINVENT4"

if [[ ! -f "$reinvent_source/reinvent/Reinvent.py" ]]; then
  echo "REINVENT4 source is missing from $reinvent_source" >&2
  exit 1
fi

# Run the pinned source with Conda's installed libraries. This avoids pip
# replacing Conda's PyTorch/setuptools packages to satisfy upstream metadata.
conda run --no-capture-output -n celiac-reinvent \
  env PYTHONPATH="$reinvent_source${PYTHONPATH:+:$PYTHONPATH}" \
  python "$project_root/scripts/generation/run_reinvent.py" "$@" 2>&1 \
  | python3 "$project_root/scripts/common/path_privacy.py"
