# Handoff (2026-12-16)

## Goal

dftfig drives ORCA from structures to publication-ready figures, descriptors and NMR. The
code now covers beyond-closed-shell chemistry (heavy elements, radicals, cluster-continuum
NMR, metals), checked in benchmark Suites 1 to 5. The current work is **publishing the
tool**. The paper's framing: dftfig is an *automation layer*, not a quantum-chemical method.
Accuracy numbers belong to ORCA and the chosen level of theory; the benchmarks test that
the workflow sets up, runs, checks, recovers and documents calculations across chemistry.

Paths outside git: `$SUITE5` = `~/Desktop/DFTFIG_Paper/benchmarks/05_beyond_closed_shell`,
`$MS` = `~/Desktop/DFTFIG_Paper/manuscript`.

## State of the code

- **Released 1.1.0** (tag `v1.1.0`, GitHub release): the beyond-closed-shell features, the
  version the paper describes. `__version__`, `CITATION.cff` and the README cite block say
  1.1.0; CHANGELOG has an empty "Unreleased" above it.
- Pull request #8 (gas-phase labels, commit `bf35b4a`) was merged with a merge commit
  (`718c70a`), so `bf35b4a`, cited in the Fig. 11 caption, is in `main`. Figure footnotes and
  `dft report` no longer name a solvation model for gas-phase runs; no number changed.
- The code that ran Suite 5 is kept by annotated tags: `bench/suite5ab-code` (`2f9c7ec`, 5a
  and 5b) and `bench/suite5c-code` (`fc4165b`, 5c). That work reached `main` squashed
  (pull request #3), so the `claude/project-thread-*` branches can now be deleted.
- Offline tests: 638 passed, 2 deselected (need ORCA), 1 xfailed. CI: Ubuntu and macOS,
  Python 3.10 to 3.13.

## Manuscript (`$MS`, not under git)

- `dftfig_manuscript_JCheminf.docx`: the original (2026-12-10). Do not edit.
- `dftfig_manuscript_JCheminf_v2.docx` (clean) and `..._v2_tracked.docx` (tracked changes,
  author "Claude"): the rewrite in J. Cheminformatics (BMC) format, about 36 pages as
  rendered. Both pass the docx validator; rejecting all changes reproduces the original.
- `figures/` has the new `Fig1_Workflow_Architecture_v1.1`, `Fig9_Conformer_Ensemble_NMR`,
  `Fig10_Beyond_Closed_Shell` and `Fig11_Metal_Complexes`; `figures_JCheminf_v2.zip` is the
  full set. Fig. 11 was redrawn from commit `bf35b4a` (its stamp shows that commit).
- What v2 changed: automation framing throughout; Suites 4 and 5 added (Figs 9 to 11, Tables
  7 and 8); old Tables 7 and 8 became 9 and 10; new Discussion section "Automation and
  accuracy"; limitations and conclusions rewritten; two references added (def2 ECPs).
- Facts to keep: 13 projects; 93 frequency-checked optimizations (91 from ordinary
  structures), 5 of those (5%) first converged to saddle points, plus 2 deliberate
  transition-state inputs, all ended at minima; 2,122 manifest files re-hashed, all matched;
  two of five solvent clusters (ethanol, pyrrole) were continued by hand.
- The old text said "58 structures" and "56 optimizations, three (5%)". The run records give
  50 and 48, three (6%) for Suites 1 to 3, so v2 uses those. Old caption duplicates and a
  wrong table cross-reference were fixed.
- Placeholders still open: Zenodo DOIs and release tag, funding, acknowledgements and the
  AI-use statement.
- The edit script is `/tmp/claude-1000/ms/revise.py` (temporary, may be gone). The tracked
  docx is the record of the edits.

## Journal decision (2026-12-16)

Constraint: no fees. The user's funder will not cover them, so use a hybrid journal's
subscription route. Details below were checked by another assistant against the journals'
pages and reported by the user; they were not independently verified here.

- Ruled out: J. Cheminformatics (fully open access, APC $2,390). JCAMD and JMGM want
  experimental validation or new scientific insight. Molecular Informatics: fit is weak.
- **Chosen plan: JCIM Application Note plus a ChemRxiv preprint.** Application Notes
  describe novel software and are judged on functionality, reliability, accessibility,
  documentation, reproducibility and impact. Limit: 4,000 words including abstract, main
  text and figure captions (references excluded); longer needs justifying in the cover
  letter. ACS hybrid: $0 if open access is not chosen (open access would be $4,000 to
  $4,500). Median 31 days to first decision (JCIM page).
- Preprint: post the exact submitted note, with its Supporting Information, on ChemRxiv
  once the Zenodo DOIs exist. ACS allows it; after acceptance, link the JCIM DOI.
- Risks: editors may see an ORCA wrapper next to AQME and DELFIN, so make the combination
  explicit (checked automation, figure safeguards, drug-oriented descriptors, checksummed
  provenance). The Uni-pKa checkpoint is non-commercial, so say the core is MIT and the
  model optional.
- Fallback: J. Comput. Chem., "Software News and Updates" (select editor Prof. Schreiner).
  Free Format submission, no stated word limit, 150-word abstract, square 5 cm graphical
  abstract with a 75-word text, title of at most 15 words without "novel, new, first", at
  most five keywords, and a cover letter answering Wiley's questions. Then Molecular
  Informatics or J. Mol. Model.

## Next steps, in order

Steps 1 to 3 (merge pull request #8, tag the benchmark commits, release 1.1.0) are done.

4. Fix the archive: the reports and figures of the gas-phase projects (`$SUITE5` 5a, 5b,
   5d; check Suites 2a and 3b too) still say SMD. Regenerate them, run `dft verify`, and
   refresh the manifests. Add the Suite 4 and 5 scripts to the benchmark archive (the repo
   `benchmarks/` only has Suite 1 to 3 scripts).
5. Zenodo: deposit the code (1.1.0) and the benchmark archive; fill in the DOIs.
6. Clean-install test in a fresh environment: install, run the bundled demo, and write the
   ORCA requirement (free for academics, registration needed) into the quick-start. JCIM
   reviewers weigh accessibility and documentation.
7. Optional but useful: have one outside person run dftfig on their own molecules (JCIM
   scores impact); rerun the ethanol and pyrrole clusters with the current automatic
   continuation (hours of compute; it does not change optimizer settings, so they may
   still fail); a sites-of-metabolism check of the Fukui maps (otherwise keep it as a
   stated limitation).
8. Write the JCIM note (at most 4,000 words). Main text: workflow, figure safeguards,
   drug-oriented descriptor layer, one table of what ran without help (v2 Table 8). Move
   Suites 1 to 5 detail, the pKa table and the tool comparison to the Supporting
   Information. Write the cover letter. Fill the placeholders. Post the preprint.

## Still open from before

- GUI: the Results tab shows `descriptors.csv` only, not the cluster NMR tables.
- Not tested: restarting a cluster optimization that was killed partway.
- The extra solvent-shell seed runs were stopped (too slow). Do not restart them unless asked.
- Optional cleanup: the `*.orig-20261214` backups in `$SUITE5`. `analyze_suite5.py` now
  averages implicit and cluster errors over the same protons; the manuscript numbers were
  checked against the current CSVs.
- `dftfig/report.py` cites `metz2000` for ECPs, which may be the wrong reference for iodine
  (def2-ECP: Peterson et al. 2003, doi 10.1063/1.1622924). Worth checking.

## Key files

- `dftfig/microsolv.py`: cluster-continuum NMR, convergence gate, restart
- `dftfig/elements.py`: ECP and basis coverage
- `dftfig/figureapi.py` (`level_of_theory`) and `dftfig/report.py`: the gas-phase labels
- `dftfig/runner.py`: running and reusing ORCA jobs
- `tests/test_beyond_closed_shell.py`: tests for the beyond-closed-shell work
- `docs/methods.md`, "Beyond closed-shell organics": limits of each addition
- `$SUITE5/analysis/suite5_summary.md`, `$SUITE5/README_suite5.md`: results, how to run, and
  the hand restarts
- `$MS`: manuscript files above

## Commands

Tests and lint, from the repo root. The PyMOL tests need the project's PyMOL first on
`PATH`, not the system one:

```bash
PATH="$HOME/micromamba/envs/dftfig/bin:$PATH" MPLBACKEND=Agg ~/micromamba/envs/cabs/bin/python3 -m pytest -m "not orca"
```

```bash
~/micromamba/envs/cabs/bin/python3 -m ruff check .
```

Redraw figures of a finished project without touching the hashed archive: copy the project
folder to a temporary directory (leave out `scratch`), then run there:

```bash
PYTHONPATH=<repo root> ~/micromamba/envs/cabs/bin/python3 -m dftfig figures -c config.yaml
```

Suite 5 (`--only 5c` reuses finished jobs; `--analyze-only` only rebuilds the summary). Check
`df -h ~` first. `~/Desktop/DFTFIG_Paper/.trackerignore` keeps the desktop search index off these files,
which once filled the disk; do not remove it.

```bash
cd ~/Desktop/DFTFIG_Paper/benchmarks/05_beyond_closed_shell
./run_suite5.sh --only 5c
```

Sandbox notes: `git push` and `gh` need the sandbox off for credentials, and so does writing
under `~/Desktop/DFTFIG_Paper`. Render a docx with `/snap/bin/libreoffice --headless
--convert-to pdf` (the docx skill's `soffice.py` cannot find it).
