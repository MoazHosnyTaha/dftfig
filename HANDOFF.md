# Handoff (2026-12-14)

## Goal

dftfig drives ORCA from structures to publication-ready figures, descriptors and NMR. The
current work extends it beyond closed-shell organics (heavy elements, radicals,
cluster-continuum NMR, metals) and validates that in benchmark Suite 5 for the paper.

`$SUITE5` = `~/Desktop/DFTFIG_Paper/benchmarks/05_beyond_closed_shell` (not under git).

## Done

- The code and follow-ups are on `main` (pull requests #3 to #5). A rerun continues an
  unfinished cluster optimization from its last geometry and Hessian, checked against ORCA
  6.1.0 on a water cluster.
- `nmr.solvator_random` draws a new solvent shell (pull request #6). The same change fixes
  reruns that reused the old cluster after `nmr.explicit_solvent` changed.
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
- GitHub Actions runs again, macOS included.

## Left

1. **Paper:** the cluster helps O-H only, and each molecule has one SOLVATOR sample. State
   that limit. No Suite 5 text was in the manuscript when last checked here.
2. **Extra solvent-shell seeds were stopped** (too slow). `$SUITE5/5c_seeds/` holds only
   unfinished runs. Do not restart them unless asked.
3. **GUI:** the Results tab shows `descriptors.csv` only, not the cluster NMR tables.
4. Not tested: restarting a cluster optimization that was killed partway.
5. Optional cleanup: the `*.orig-20261214` backups in `$SUITE5`, `$SUITE5/5c_seeds/`, and
   the worktree `.claude/worktrees/inspiring-varahamihira-9a7c40` (its commit is merged).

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

Tests and lint, from the repo root. The PyMOL tests need the project's PyMOL first on
`PATH`, not the system one:

```bash
PATH="$HOME/micromamba/envs/dftfig/bin:$PATH" MPLBACKEND=Agg ~/micromamba/envs/cabs/bin/python3 -m pytest -m "not orca"
```

```bash
~/micromamba/envs/cabs/bin/python3 -m ruff check .
```

Suite 5 (`--only 5c` reuses finished jobs; `--analyze-only` only rebuilds the summary). Check
`df -h ~` first. `~/Desktop/DFTFIG_Paper/.trackerignore` keeps the desktop search index off these files,
which once filled the disk; do not remove it.

```bash
cd ~/Desktop/DFTFIG_Paper/benchmarks/05_beyond_closed_shell
./run_suite5.sh --only 5c
```
