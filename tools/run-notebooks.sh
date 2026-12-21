#!/usr/bin/env bash
# Execute the notebooks in notebooks/ (or the ones given) in place, in name
# order, so their saved outputs match the current code and results. Quarto
# shows the saved outputs; it does not run notebooks. Cells tagged
# "skip-execution" are skipped. Outputs of a notebook over 50 MB are
# cleared, as git-commit.sh refuses such files.
#
# usage: tools/run-notebooks.sh [NOTEBOOK ...]    (or: pixi run notebooks)
set -euo pipefail
cd "$(dirname "$0")/.."

if [ $# -eq 0 ]; then
  mapfile -t notebooks < <(find notebooks -name '*.ipynb' -not -path '*/.ipynb_checkpoints/*' | sort)
else
  notebooks=("$@")
fi
[ ${#notebooks[@]} -gt 0 ] || { echo "no notebooks in notebooks/"; exit 0; }

for nb in "${notebooks[@]}"; do
  echo "== $nb"
  PYDEVD_DISABLE_FILE_VALIDATION=1 jupyter nbconvert --log-level=WARN \
    --to notebook --execute --inplace "$nb"
  if [ -n "$(find "$nb" -size +50M)" ]; then
    echo "$nb is over 50 MB: clearing its outputs (make smaller figures or tables)"
    jupyter nbconvert --log-level=WARN --clear-output --inplace "$nb"
  fi
done
