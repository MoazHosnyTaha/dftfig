# Finish Suite 5 Implementation Plan

> **Status:** executed on 2026-12-14. `HANDOFF.md` has the outcome.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Converge the two remaining 5c clusters, refresh the Suite 5 results, and clear the repo leftovers.

**Architecture:** Continue the two ORCA optimizations by hand, then let `run_suite5.sh` reuse them. The repo cleanups are independent and can be done while ORCA runs.

**Tech Stack:** ORCA 6.1.0, Python (`~/micromamba/envs/cabs/bin/python3`), pytest, ruff.

**Spec:** `HANDOFF.md`

## Global Constraints

- In a restart input, change only `%geom`, `%pal` and `%maxcore`. A different `!` line or `%cpcm` block makes the suite rerun treat the result as stale, recompute it and overwrite it.
- Do not run `./run_suite5.sh` (without `--analyze-only`) until both clusters print `HURRAY`.
- One ORCA job at a time (6 processes; Pyrrole needs about 6.6 GB of the 11 GB RAM).
- Check `df -h ~` before each ORCA start (13 GB free on 2026-12-14).
- Do not loosen the convergence gate.

## Review Focus

- A converged manual result must be reused, not recomputed: the suite log says "reusing completed output" for all five cluster optimizations.
- `cluster_opt_microsolv.csv` will count only the last restart segment in `cycles` for Pyrrole and Ethanol. Do not quote it as the total.
- The suite overwrites `_opt.inp` with its own version (xTB start geometry), so the restart inputs must be saved first.
- The current 5c MAEs are not like-for-like: implicit is averaged over all protons, cluster only over those with a value. Do not quote them (see Task 3).

---

Paths: `S5=~/Desktop/DFTFIG_Paper/benchmarks/05_beyond_closed_shell`, `RUNS=$S5/5c_microsolvation_nmr_dmso/runs`, `PY=~/micromamba/envs/cabs/bin/python3`.

## State checked on 2026-12-14

| | Pyrrole | Ethanol |
|---|---|---|
| Criteria failing | all 5 | RMS and max step only |
| Behaviour | energy oscillates about 0.2 mEh; max gradient fell to 0.0004 near step 80, then rose to 0.0028 | energy flat to a few µEh |
| Last segment | 100 steps, 3 h 25 min | 120 steps, 4 h 20 min |
| `%maxcore` | 1100 | 500 |
| Trust radius | 0.1 | 0.1 |

No `orca` process was visible to `pgrep` from the sandbox. Check again from a normal terminal before starting.

### Task 1: Converge Pyrrole

**Files:** `$RUNS/Pyrrole_microsolv/dmso/Pyrrole_microsolv_dmso_opt.{inp,out,xyz,carthess}`

- [ ] **Step 1: Save the last segment and set up the restart**

```bash
cd ~/Desktop/DFTFIG_Paper/benchmarks/05_beyond_closed_shell/5c_microsolvation_nmr_dmso/runs/Pyrrole_microsolv/dmso
cp Pyrrole_microsolv_dmso_opt.out bak/opt_part3.out
cp Pyrrole_microsolv_dmso_opt.inp bak/opt_part3.inp
cp Pyrrole_microsolv_dmso_opt.xyz restart.xyz
cp Pyrrole_microsolv_dmso_opt.carthess restart.carthess
```

- [ ] **Step 2: Damp the oscillation**

Replace the `%geom` block. The updated Hessian replaces the original xTB one, and a negative `Trust` fixes the radius at that size.

```
%geom
  InHess Read
  InHessName "restart.carthess"
  Trust -0.05
  MaxIter 100
end
```

- [ ] **Step 3: Start ORCA and check the setup took effect**

```bash
nohup ~/orca_6_1_0/orca Pyrrole_microsolv_dmso_opt.inp > Pyrrole_microsolv_dmso_opt.out 2>&1 &
```

After the first cycle the output must show the Hessian read without error and a trust radius of 0.050.

- [ ] **Step 4: Check the result**

Run: `grep -E "HURRAY|did not converge" Pyrrole_microsolv_dmso_opt.out`
Expected: `HURRAY`.

If it did not converge, repeat Steps 1-3 once more (`opt_part4`). After that, stop and decide between more steps and reporting Pyrrole as unconverged.

### Task 2: Converge Ethanol

**Files:** `$RUNS/Ethanol_microsolv/dmso/Ethanol_microsolv_dmso_opt.{inp,out,xyz,carthess}`

- [ ] **Step 1: Save and set up the restart**

```bash
cd ~/Desktop/DFTFIG_Paper/benchmarks/05_beyond_closed_shell/5c_microsolvation_nmr_dmso/runs/Ethanol_microsolv/dmso
mkdir -p bak
cp Ethanol_microsolv_dmso_opt.out bak/opt_part1.out
cp Ethanol_microsolv_dmso_opt.inp bak/opt_part1.inp
cp Ethanol_microsolv_dmso_opt.xyz restart.xyz
cp Ethanol_microsolv_dmso_opt.carthess restart.carthess
```

- [ ] **Step 2: Point the input at the restart files**

Set `InHessName "restart.carthess"` and the last line to `* xyzfile 0 1 restart.xyz`. Leave the trust radius alone, since only the step criteria fail.

- [ ] **Step 3: Run, after Task 1 has finished**

```bash
nohup ~/orca_6_1_0/orca Ethanol_microsolv_dmso_opt.inp > Ethanol_microsolv_dmso_opt.out 2>&1 &
```

- [ ] **Step 4: Check the result**

Run: `grep -E "HURRAY|did not converge" Ethanol_microsolv_dmso_opt.out`
Expected: `HURRAY`. The same two-restart limit as Task 1 applies.

### Task 3: Finish 5c and refresh the analysis

**Files:** `$S5/analysis/*`, `$S5/README_suite5.md`, `$S5/analyze_suite5.py:152-154`

`analyze_suite5.py` prints `n = len(sub)` and takes each mean separately, skipping missing cluster values. Today's "OH/NH n = 5: 3.11 vs 1.50" averages cluster over 3 protons, and on those same 3 implicit is 3.23. "C-H n = 6: 0.30 vs 0.22" averages cluster over 2, and on those same 2 implicit is 0.19, so the cluster is slightly worse there, not better.

- [ ] **Step 0:** Before the suite run, make both means use the same rows: inside the loop, `m = sub.dropna(subset=["err_cluster"])`, take `n` and both MAEs from `m`, and print `(n = len(m) of len(sub))`. Check with `./run_suite5.sh --analyze-only`: OH/NH must read `n = 3 of 5`, implicit 3.23, cluster 1.50. `--analyze-only` overwrites `analysis/`, so copy that folder first.
- [ ] **Step 1:** In each cluster folder, copy the converged `_opt.inp` to `bak/opt_converged.inp`.
- [ ] **Step 2:** Run the suite for 5c.

```bash
cd ~/Desktop/DFTFIG_Paper/benchmarks/05_beyond_closed_shell && ./run_suite5.sh --only 5c 2>&1 | tee suite5_5c_final.log
```

Expected: five "reusing completed output" lines for the cluster optimizations, new GIAO jobs for Pyrrole and Ethanol, and a clean `dft verify`.

- [ ] **Step 3:** Check `analysis/suite5_summary.md`: 5 of 5 clusters converged, no empty `cluster` cells, exchangeable OH/NH `n = 5 of 5`, C-H `n = 6 of 6`.
- [ ] **Step 4:** Add to `README_suite5.md` that Pyrrole and Ethanol were continued by hand, with the number of segments, total steps and the changed `%geom` settings.

### Task 4: Fix the two local test failures and stale parameter docs

**Files:**
- Modify: `tests/test_gui.py:91`, `tests/test_figureapi.py` (`test_a_plugin_asking_for_a_future_contract_is_refused`), `README.md:26`, `README.md:330`
- Regenerate: `docs/parameter_reference.md`

- [ ] **Step 1:** Change `133` to `135` in `tests/test_gui.py` and both README lines.
- [ ] **Step 2:** Make the message assertion independent of line wrapping:

```python
assert "figure API" in " ".join(capsys.readouterr().out.split())
```

- [ ] **Step 3:** Run `$PY tools/gen_param_docs.py`. Then `grep -c cluster_ docs/parameter_reference.md` must be above 0 (it has no `cluster_xtb_preopt` or `cluster_opt_maxiter` today; the handoff does not mention this).
- [ ] **Step 4:** Run `$PY -m pytest -q` and `$PY -m ruff check .`. Expected: no failures.
- [ ] **Step 5:** Commit these four files.

### Task 5: Remove hardcoded paths

**Files:**
- Modify: `benchmarks/setup_benchmarks.py:26`, `benchmarks/README.md:33,53`, `$S5/run_suite5.sh:11-12`

- [ ] **Step 1:** `DEFAULT_DEST = Path.home() / "Desktop/DFTFIG_Paper/benchmarks"` (`--dest` already overrides it).
- [ ] **Step 2:** Use `~/Desktop/...` in the README commands and `$HOME/...` for the two defaults in `run_suite5.sh`. Edit the script only while it is not running.
- [ ] **Step 3:** `grep -rn "/home/" benchmarks/*.py benchmarks/*.md $S5/run_suite5.sh` returns nothing, and `$PY -m ruff check .` passes.
- [ ] **Step 4:** Commit the two repo files (the script is not under git).

### Task 6: Update the CHANGELOG (after Task 3)

**Files:** Modify: `CHANGELOG.md:9-11`

- [ ] **Step 1:** Replace "Not yet run against ORCA" with a statement of what Suite 5 showed: 5a IE MAE 0.130 eV (n = 4), 5b 0.213 eV (n = 5), 5c values from the refreshed summary, 5d smoke test only with no accuracy claim.
- [ ] **Step 2:** Commit.

## Not in this plan

Merging into `main` (done afterwards, in pull requests #3 and #4).
