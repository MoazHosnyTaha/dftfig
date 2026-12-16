#!/usr/bin/env bash
# Suite 5 - beyond closed-shell organics (needs dftfig >= 1.1.0 and ORCA 6.x).
#   ./run_suite5.sh                 all four projects, then the analysis
#   ./run_suite5.sh --only 5c       one project (5a, 5b, 5c or 5d)
#   ./run_suite5.sh --dry-run       validate and write every ORCA input, run nothing
#   ./run_suite5.sh --analyze-only
# DFTFIG_PYTHON: the Python that has dftfig installed (default: python3).
# DFTFIG_SRC:    a dftfig source checkout to use instead of the installed package (optional).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${DFTFIG_PYTHON:-python3}"
SRC="${DFTFIG_SRC:-}"
[[ -n "$SRC" ]] && export PYTHONPATH="$SRC${PYTHONPATH:+:$PYTHONPATH}"
export DFTFIG_NO_GUI=1 MPLBACKEND=Agg
ONLY="" ; DRY=0 ; ANALYZE=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --only) ONLY="$2"; shift 2;;
    --dry-run) DRY=1; shift;;
    --analyze-only) ANALYZE=1; shift;;
    -h|--help) sed -n '2,8p' "$0"; exit 0;;
    *) echo "unknown option $1" >&2; exit 2;;
  esac
done
if [[ "$ANALYZE" -eq 1 ]]; then "$PY" "$ROOT/analyze_suite5.py" --root "$ROOT"; exit 0; fi

# The suite tests the beyond-closed-shell code (dftfig 1.1.0): refuse to run without it.
if ! "$PY" -c "import dftfig.elements, dftfig.microsolv" 2>/dev/null; then
  echo "the dftfig that $PY imports lacks the beyond-closed-shell code: install dftfig >= 1.1.0" >&2
  exit 3
fi
[[ -n "$SRC" ]] && { git -C "$SRC" rev-parse HEAD > "$ROOT/dftfig_commit.txt" 2>/dev/null || true; }
TIMINGS="$ROOT/suite5_timings.csv"
[[ -f "$TIMINGS" ]] || echo "project,wall_seconds,exit_code,timestamp_utc" > "$TIMINGS"

run_one() {   # run_one <dir> <stages>
  local dir="$1" stages="$2"
  [[ -n "$ONLY" && "$dir" != "$ONLY"* ]] && return 0
  echo; echo ">>> $dir"
  pushd "$ROOT/$dir" >/dev/null
  "$PY" -m dftfig.cli validate -c config.yaml
  if [[ "$DRY" -eq 1 ]]; then
    sed 's/^  dry_run: false/  dry_run: true/' config.yaml > .dry.yaml
    "$PY" -m dftfig.cli run $stages -c .dry.yaml || true
    rm -f .dry.yaml; popd >/dev/null; return 0
  fi
  local t0=$(date +%s); set +e
  "$PY" -m dftfig.cli run $stages -c config.yaml; local rc=$?; set -e
  echo "$dir,$(( $(date +%s) - t0 )),$rc,$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$TIMINGS"
  "$PY" -m dftfig.cli report -c config.yaml --format md || true
  "$PY" -m dftfig.cli verify -c config.yaml || true
  popd >/dev/null
}

run_one 5a_heavy_halogens_ecp        "build opt sp fukui cubes descriptors nmr figures"
run_one 5b_open_shell_radicals       "build opt sp fukui cubes descriptors figures"
run_one 5c_microsolvation_nmr_dmso   "build opt sp descriptors nmr figures"
run_one 5d_metals_experimental       "build opt sp cubes descriptors figures"
[[ "$DRY" -eq 1 ]] || "$PY" "$ROOT/analyze_suite5.py" --root "$ROOT"
