# Handoff (2026-12-14)

## Goal

dftfig drives ORCA from structures to publication-ready figures, descriptors and NMR. The
current work extends it beyond closed-shell organics (heavy elements, radicals,
cluster-continuum NMR, metals) and validates that in benchmark Suite 5 for the paper.

Paths below: `$SUITE5` = `~/Desktop/DFTFIG_Paper/benchmarks/05_beyond_closed_shell`
(outside this repo, not under git).

## Done

- Code: ECP electron counts, open-shell parsing and figures, SOLVATOR clusters with xTB
  pre-relaxation and a convergence gate, relaxed-ion (adiabatic) IE/EA. The last two are in
  `d25c0f0`, which is not on `main` yet.
- 5a heavy halogens: IE MAE 0.130 eV (n = 4). `dft verify` clean.
- 5b radicals: IE MAE 0.213 eV (n = 5), all spin states as expected. `dft verify` clean.
- 5d metals: smoke test only, 4 of 4 optimized to minima. No accuracy claim.
- 5c NMR in DMSO: water, methanol and tert-butanol clusters converged and have shifts.

## Left

1. **5c Pyrrole cluster: not converged.** The last manual run ended normally at its 100-step
   limit (2026-12-13 16:07). All five criteria still fail and the energy oscillates by about
   0.2 mEh per step, so another restart may not be enough by itself.
2. **5c Ethanol cluster: not converged.** It stopped at 120 steps with energy and gradients
   met but RMS and max step not met. It has no cluster shift yet.
3. **Do not run `./run_suite5.sh --only 5c` before both converge.** `microsolv.py` moves an
   unconverged `_opt.out` aside (replacing the previous `.unconverged.out`) and restarts from
   the xTB geometry, which loses the progress. A converged manual result is reused.
4. The 5c tables predate the manual Pyrrole runs, and `dft verify` fails there for that
   reason. The suite rerun in step 3 should refresh both.
5. Two local test failures: `test_gui.py` expects 133 parameters but there are 135 (the README
   says 133 too), and `test_figureapi.py` fails because a message wraps mid-phrase.
6. The `CHANGELOG.md` "Not yet run against ORCA" note is out of date now that Suite 5 has run.
7. `benchmarks/setup_benchmarks.py`, `benchmarks/README.md` and `run_suite5.sh` hardcode local
   paths.

## Key files

- `dftfig/microsolv.py`: cluster-continuum NMR and the convergence gate
- `dftfig/elements.py`: ECP and basis coverage
- `dftfig/runner.py`: running and resuming ORCA jobs
- `dftfig/parsers.py`, `dftfig/descriptors.py`: output parsing, IE/EA
- `tests/test_beyond_closed_shell.py`: tests for this work
- `docs/methods.md`, "Beyond closed-shell organics": the limits of each addition
- `$SUITE5/analysis/suite5_summary.md`: current results
- `$SUITE5/suite5_rerun.log`: log of the last runs

## Commands

Continue Pyrrole (about 3.5 h per 100 steps; check that no ORCA job is already running there):

```bash
SUITE5=~/Desktop/DFTFIG_Paper/benchmarks/05_beyond_closed_shell
cd $SUITE5/5c_microsolvation_nmr_dmso/runs/Pyrrole_microsolv/dmso
cp Pyrrole_microsolv_dmso_opt.out bak/opt_part3.out   # the next run overwrites it
cp Pyrrole_microsolv_dmso_opt.xyz restart.xyz
nohup ~/orca_6_1_0/orca Pyrrole_microsolv_dmso_opt.inp > Pyrrole_microsolv_dmso_opt.out 2>&1 &
```

The input already has `%maxcore 1100` and reads `restart.xyz` plus the xTB Hessian. Ethanol can
be continued the same way after pointing its input at a `restart.xyz`.

Check convergence, then finish 5c and refresh the analysis:

```bash
grep -E "HURRAY|did not converge" Pyrrole_microsolv_dmso_opt.out
cd $SUITE5 && ./run_suite5.sh --only 5c
```

Tests and lint, from the repo root:

```bash
PY=~/micromamba/envs/cabs/bin/python3
$PY -m pytest -q
$PY -m ruff check .
```

The disk is 97% full (14 GB free on 2026-12-14). Check `df -h ~` before starting ORCA.
