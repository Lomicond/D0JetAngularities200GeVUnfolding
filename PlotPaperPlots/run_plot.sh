#!/usr/bin/env bash
# Relative data paths use the caller's cwd.
# bash PlotPaperPlots/run_plot.sh [--setup] [--check | PlotD0MassIntegrated.py ARGS...]
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
project=$(dirname -- "$here")
paper=${PAPER_VENV:-"$project/.venv-paper"}
base=${PAPER_PYTHON:-python3}
export MPLBACKEND=Agg
check_packages() {
    "$1" - <<'PY'
import sys
print("Python", sys.version.split()[0], sys.executable, flush=True)
import numpy, scipy, matplotlib, uproot, iminuit
for mod in (numpy, scipy, matplotlib, uproot, iminuit):
    print(mod.__name__, mod.__version__)
PY
}
if [[ ${1:-} == --setup ]]; then
    shift
    if [[ ! -e "$paper" ]]; then
        "$base" -m venv "$paper"
    fi
    [[ -f "$paper/pyvenv.cfg" && -x "$paper/bin/python" ]] || { echo "Invalid virtual environment: $paper" >&2; exit 1; }
    py="$paper/bin/python"
    "$py" -m pip install --only-binary=:all: numpy scipy matplotlib uproot 'iminuit>=2.10'
elif [[ -n ${PAPER_VENV:-} || -x "$paper/bin/python" ]]; then
    py="$paper/bin/python"
elif [[ -x "$project/.venv-final/bin/python" ]]; then
    py="$project/.venv-final/bin/python"
elif [[ -x "$project/.venv-final/bin/python3" ]]; then
    py="$project/.venv-final/bin/python3"
else
    py="$base"
fi
check_packages "$py" || {
    echo "To install plotting packages in a separate environment run: bash \"$here/run_plot.sh\" --setup" >&2
    exit 1
}
if [[ $# == 0 || $1 == --check ]]; then exit 0; fi
script=$1
shift
if [[ "$script" != */* ]]; then script="$here/$script"; fi
[[ -f "$script" ]] || { echo "Script not found: $script" >&2; exit 2; }
exec "$py" "$script" "$@"
