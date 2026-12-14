# Handoff (2026-12-14)

## Goal

dftfig drives ORCA from structures to publication-ready figures, descriptors and NMR. The
current work extends it beyond closed-shell organics (heavy elements, radicals,
cluster-continuum NMR, metals) and validates that in benchmark Suite 5 for the paper.

`$SUITE5` = `~/Desktop/DFTFIG_Paper/benchmarks/05_beyond_closed_shell` (not under git).

## Done

- The code and follow-ups are on `main` (pull requests #3 and #4). A rerun now continues an
  unfinished cluster optimization from its last geometry and Hessian.
- Suite 5 is complete and `dft verify` is clean for 5c:
  - 5a heavy halogens: IE MAE 0.130 eV (n = 4).
  - 5b radicals: IE MAE 0.213 eV (n = 5), all spin states as expected.
  - 5c 1H NMR in DMSO, all 5 clusters converged (Pyrrole and Ethanol continued by hand):

    | mean absolute error, ppm | implicit | cluster |
    |---|---|---|
    | O-H (4) | 3.47 | 1.36 |
    | N-H (1) | 1.66 | 2.32 |
    | C-H (6) | 0.30 | 0.36 |

  - 5d metals: smoke test only (4 of 4 minima), no accuracy claim.
- Checked locally on the merged code: ruff, tests on Python 3.10 to 3.13 and with PyMOL,
  wheel build with `twine check --strict`.

## Left

1. **GitHub Actions is blocked by billing.** No job starts, so `main` shows red. Fix under
   Settings, Billing & plans, then rerun. macOS has not been tested on the current code.
2. **The restart fix has never run against ORCA.** On the first real restart, check the output
   for `Cartesian Hessian read successfully`.
3. **Paper:** replace any older 5c numbers. The cluster helps O-H only, and each molecule has
   one SOLVATOR sample; average several seeds before claiming more.
4. Optional cleanup: the `*.orig-20261214` backups in `$SUITE5`, and the worktree
   `.claude/worktrees/inspiring-varahamihira-9a7c40` (its commit is merged).

## Key files

- `dftfig/microsolv.py`: cluster-continuum NMR, convergence gate, restart
- `dftfig/elements.py`: ECP and basis coverage
- `dftfig/runner.py`: running and reusing ORCA jobs
- `tests/test_beyond_closed_shell.py`: tests for this work
- `docs/methods.md`, "Beyond closed-shell organics": limits of each addition
- `docs/superpowers/plans/2026-12-14-finish-suite5.md`: how Suite 5 was finished
- `$SUITE5/analysis/suite5_summary.md`: results
- `$SUITE5/README_suite5.md`: how to run, and the hand restarts

## Commands

Tests and lint, from the repo root:

```bash
MPLBACKEND=Agg ~/micromamba/envs/cabs/bin/python3 -m pytest -q -m "not orca"
~/micromamba/envs/cabs/bin/python3 -m ruff check .
```

Suite 5 (`--only 5c` reuses finished jobs; `--analyze-only` only rebuilds the summary). Check
`df -h ~` first. `~/Desktop/DFTFIG_Paper/.trackerignore` keeps the desktop search index off these files,
which once filled the disk; do not remove it.

```bash
cd ~/Desktop/DFTFIG_Paper/benchmarks/05_beyond_closed_shell
./run_suite5.sh --only 5c
```

Rerun CI on `main` after fixing billing:

```bash
gh run rerun 49249656202 --repo MoazHosnyTaha/dftfig
gh run rerun 49249656252 --repo MoazHosnyTaha/dftfig
```
