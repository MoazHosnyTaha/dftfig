#!/usr/bin/env bash
# Suite 4a - conformer ensembles (GOAT -> DFT re-optimization -> Boltzmann-averaged 1H NMR), CDCl3.
# Run from anywhere:   ./run_suite4.sh            (full run, two passes)
#                      ./run_suite4.sh --dry-run  (validate both configs, write ORCA inputs only)
#                      ./run_suite4.sh --analyze-only
# Needs: ORCA 6.x with otool_xtb (GOAT uses xTB) and dftfig >= 1.0.0.
# DFTFIG_PYTHON: the Python that has dftfig installed (default: python3).
# DFTFIG_SRC:    a dftfig source checkout to use instead of the installed package (optional).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJ="$ROOT/4a_ensemble_nmr_cdcl3"
PY="${DFTFIG_PYTHON:-python3}"
SRC="${DFTFIG_SRC:-}"
[[ -n "$SRC" ]] && export PYTHONPATH="$SRC${PYTHONPATH:+:$PYTHONPATH}"
export DFTFIG_NO_GUI=1 MPLBACKEND=Agg
MODE="${1:-run}"
TIMINGS="$ROOT/suite4_timings.csv"
[[ -f "$TIMINGS" ]] || echo "pass,stages,wall_seconds,exit_code,timestamp_utc" > "$TIMINGS"

if [[ "$MODE" == "--analyze-only" ]]; then
  "$PY" "$ROOT/analyze_suite4.py" --project "$PROJ"; exit 0
fi

cd "$PROJ"
"$PY" -m dftfig.cli doctor || true
"$PY" -m dftfig.cli --version 2>/dev/null | tee dftfig_version.txt || true
[[ -n "$SRC" ]] && { git -C "$SRC" rev-parse HEAD 2>/dev/null | tee dftfig_commit.txt || true; }
"$PY" -m dftfig.cli validate -c config_single.yaml
"$PY" -m dftfig.cli validate -c config.yaml
if [[ "$MODE" == "--dry-run" ]]; then
  sed 's/^  dry_run: false/  dry_run: true/' config_single.yaml > .dry.yaml
  "$PY" -m dftfig.cli run build opt sp descriptors nmr -c .dry.yaml || true
  rm -f .dry.yaml
  echo "dry run done - inspect runs/*/chloroform/*.inp"; exit 0
fi

timed() {  # timed <pass> <config> <stages...>
  local pass="$1" cfg="$2"; shift 2
  local t0=$(date +%s); set +e
  "$PY" -m dftfig.cli run "$@" -c "$cfg"; local rc=$?; set -e
  echo "$pass,\"$*\",$(( $(date +%s) - t0 )),$rc,$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$TIMINGS"
  return $rc
}

# PASS 1 - the single-structure answer a user gets without the ensemble stage
timed single config_single.yaml build opt sp descriptors nmr
mkdir -p results_single
cp runs/nmr_shieldings.csv runs/nmr_environments.csv runs/descriptors.csv results_single/

# PASS 2 - GOAT ensemble on the same project; the main-structure jobs are reused (resume)
timed ensemble config.yaml ensemble nmr figures

"$PY" -m dftfig.cli report -c config.yaml --format md || true
"$PY" -m dftfig.cli verify -c config.yaml || true
"$PY" "$ROOT/analyze_suite4.py" --project "$PROJ"
