# Changelog

All notable changes to this project are documented here.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project uses [semantic versioning](https://semver.org/).

## [1.2.2] - 2026-12-25 - hotfix for transition-metal and open-shell figure generation

### Fixed

- **Figure property resolution for non-drug species (`dftfig/__main__.py`):** Fixed `stage_figures()` passing an invalid `spec=` keyword argument to `properties.outside_drug_domain()` (now passes `multiplicity=s.multiplicity`), which raised `TypeError` on transition-metal complexes and open-shell radicals whose `spec.parent_mol` is `None`.

## [1.2.1] - 2026-12-25 - audit fixes: resume invalidation, subprocess cleanup, provenance & GUI lifecycle

### Fixed

- **Process cleanup & non-zero exit codes (`dftfig/__main__.py`, `dftfig/runner.py`, `dftfig/provenance.py`, `dftfig/gui/workers.py`, `dftfig/gui/main_window.py`):**
  - Installed a `SIGTERM` handler in the CLI entry point that stops active ORCA process trees and exits `130` (matching `SIGINT`), and added `PipelineRunner.wait_stopped()` in `DftfigMainWindow.closeEvent()` so closing the GUI never orphans running ORCA/MPI workers.
  - Fixed the `max_parallel_jobs == 1` serial branch in `runner.run_job()` so `KeyboardInterrupt` / `BaseException` kills the active ORCA process tree before `_unregister(proc)` clears `_LIVE`, then re-raises.
  - `dft run` / `python -m dftfig` now return exit code `1` whenever any final post-continuation ORCA calculation fails or fails to converge (while self-healed saddle escapes and microsolvation continuations that converge still exit `0`).
  - Extended `provenance.verify()` and `dft verify` with `failed_outputs` detection so active `.out` files that did not terminate normally or failed convergence cause a non-zero exit instead of certifying an incomplete run (excluding archived `*.stale.out`, `*.unconverged.out`, `*_attempt*.out`, `*_saddle.out`, and `*_xtbopt.out`).
- **Resume invalidation & provenance integrity (`dftfig/orca_io.py`, `dftfig/runner.py`, `dftfig/cubes.py`, `dftfig/descriptors.py`, `dftfig/provenance.py`):**
  - Emitted `# dftfig_geom_sha256:` in `orca_io.write_input()` for every stage and updated `runner._keywords_changed()` to compare `* xyzfile <charge> <mult>`, `# dftfig_geom_sha256:` (respecting saddle-promoted and microsolv-continued origins), `%output` population blocks, and `%geom OptimizeHydrogens`—invalidating stale outputs when charges, multiplicities, pH/geometries, population schemes, or `strain.relax_hydrogens` change while preserving post-saddle-escape idempotency.
  - Validated cached `esp.cube` against `eldens.cube` (mtime, non-empty size, grid shape, origin, axes, and atom coordinates) before reusing, recomputing `orca_vpot` on mismatch and guarding shape mismatches in `surface_esp_stats()`.
  - Checked `parsers.convergence_failed()` in `runner.run_job()`, `descriptors.collect()` warnings, and `dft status` (`unconverged`).
  - Removed `ensemble`, `uvvis`, `nmr`, and `strain` from `HASH_EXCLUDED_SECTIONS` while registering their defaults in `HASH_NEUTRAL_AT_DEFAULT` (and moving `ensemble.goat_nprocs` to `HASH_EXCLUDED_KEYS`) so default configs keep the exact legacy `config_sha` (`6fb99591d8ba`), non-default changes to those sections update `config_sha`, and archived `v1.1.0`/`v1.2.0` manifests still verify cleanly.
- **Scientific inputs, strain, microsolvation, charge export & report (`dftfig/molecules.py`, `dftfig/geom.py`, `dftfig/strain.py`, `dftfig/microsolv.py`, `dftfig/nmr.py`, `dftfig/config.py`, `dftfig/charge_export.py`, `dftfig/report.py`):**
  - Always neutralized organic drug-domain inputs onto `spec.parent_mol` (leaving permanently charged quaternary ammoniums, radicals, and transition-metal complexes intact) so already-ionized SDFs never double-count ionization in `clogP`, `HBD`, `logD7.4`, or `CNS MPO`.
  - Cleared `spec.has_3d = False` in `geom.build_all()` when `use_sdf_geometry: false` so ETKDG conformers are never treated as supplied 3D poses by `strain.stage()`, and warned explicitly when `structure_source: xyz` yields `NaN` heavy-atom RMSD.
  - Removed the shared molecule-level `<cname>_start.xyz` clobber write in `microsolv.py` for multi-solvent runs and skipped GIAO NMR jobs for any `(molecule, solvent)` cluster that failed convergence.
  - Extended Tripos `.mol2` `O.co2` + `ar` typing to phosphates, sulfonates/mesylates/tosylates, and bicarbonates with full RDKit round-trip sanitization, added `config.advisories()` checks for mismatched `export.charge_scheme` vs. `property.population`, and clarified missing-scheme warnings in `charge_export.py`.
  - Corrected NMR Methods wording to state molecular graph-symmetry averaging (not fast exchange for diastereotopic protons), added a `Medium` column to multi-solvent NMR and UV-Vis report tables, and matched strain Methods wording to `energy_level` when `property.enabled: false`.
  - Enabled sequential polyprotic SMARTS ionization (`M7`) for phosphates/phosphonates (`pKa` ~2.0, 6.5, 12.3) and vicinal 1,2-diamines (`EDTA` → `-3`, phosphoserine → `-2`, citric acid → `-3` at pH 7.4).
  - Added Mislow–Raban isotope-tagging diastereotopicity detection (`diastereotopic` column in `nmr_environments.csv` and asterisked note in `dft report` NMR tables).
  - Hardened scientific and pipeline edge cases (`L1`–`L10`): `NaN` variance for empty positive/negative ESP regions with `esp_nu = 0.0` formatted as `—` in reports; replaced non-standard `omega_minus_eV` / `max_omega_minus_eV` with chemically standard `f_minus_folded` / `max_f_minus`; split bridging hydrides equally in `_fold_heavy_values()`; validated conformer nucleus maps in `nmr.average_shieldings()` and warned on multi-environment NMR reference compounds; required explicit non-null `n_imaginary == 0` for confirmed ensemble minima and computed ensemble pose strain independently of monomer reference availability; tracked `orca_vpot` under `runner`'s kill-tracked subprocess group with guaranteed `vpot_grid.xyz` cleanup in `finally`; guarded empty/corrupt CSVs and PNGs in `dft report` while restricting embedded figures to `figures.which` + companion plots; and guarded truncated `*.solvator.xyz` files in `microsolv.py`.
- **Desktop GUI safety, lifecycle & launcher (`dftfig/gui/main_window.py`, `dftfig/gui/views.py`, `dftfig/gui/presets.py`, `dftfig/gui/results_tables.py`, `dftfig/gui/__init__.py`, `dftfig/gui/widgets.py`, `dftfig/gui/qvf_viewer.py`, `dftfig/pka_pkasso.py`):**
  - Treated `None` YAML sections as `{}` in `config.deep_merge()`; surfaced unloadable `config.yaml` files via a persistent error banner and blocked destructive Save/Run until resolved.
  - Added `charge_mode`, `charge`, `multiplicity_mode`, `multiplicity`, and `protonation_ph` to `PRESERVED_KEYS` in `presets.py`.
  - Checked `has_running_tasks()` in `closeEvent()` so Qt never aborts on a live background `QThread`.
  - Debounced Parameters-page pH reloads, synced `_dirty` on pre-run Save with external-modification detection and Undo-banner invalidation on manual edits, guarded concurrent QVF exports across both viewer/export buttons, wrote `Path=$HOME` into `dftfig.desktop` with a non-root `/` startup guard, and exported merged table rows directly from `MedChemTablesWidget`.
  - Lowered `DftfigMainWindow` minimum size to `960×600` for 1280×720 displays and clamped `FigureLightboxDialog` to ≤90% of screen `availableGeometry()`; debounced 3D QVF surface sliders (100 ms + immediate on release) with a 24-entry LRU mesh cache; and protected `pka_pkasso` module-level caches with a `threading.Lock`.

## [1.2.0] - 2026-12-23 - medicinal-chemistry bridges, scientific upgrades & redesigned Desktop Studio

### Added

- **Self-healing microsolvation cluster continuation** (`dftfig/microsolv.py`, `nmr.cluster_max_restarts`):
  automatically continues unconverged explicit-solvent cluster optimizations within a single `dft run`
  using bounded, RAM-safe ORCA 6 `%geom` escalations while keeping the DFT functional, basis, and
  solvation strictly identical, logging attempts in `cluster_opt_microsolv.csv`, and maintaining the
  strict convergence gate before GIAO NMR.
- **¹³C GIAO NMR support** (`dftfig/nmr.py`, `dftfig/figures/nmr_spectrum.py`, `dftfig/report.py`,
  `nmr.nuclei`): computes ¹H, ¹³C, or combined `H,C` isotropic shieldings in the same single ORCA GIAO
  job referenced against computed TMS, averages chemically equivalent carbons by RDKit symmetry, writes
  Boltzmann-weighted ¹³C shifts when ensembles run, emits a dedicated `nmr_13c_spectrum.png`
  (220 → 0 ppm) alongside `nmr_spectrum.png`, and renders ¹³C shift tables in `dft report`.
- **Opt-in pH-aware protonation** (`molecules.protonation_ph`): generates the dominant microspecies at
  a target pH (e.g., `7.4`) prior to geometry optimization using `pKasso` (with RDKit SMARTS fallback,
  honoring `figures.pka_source: builtin` so non-commercial models are never invoked unexpectedly),
  preserving 3D heavy-atom coordinates, skipping open-shell/metal complexes and explicit charge overrides
  cleanly, and anchoring downstream `properties.py`, `speciation.py`, and `lipophilicity.py` to the
  canonical parent structure.
- **Bioactive / docked pose conformational strain** (`dftfig/strain.py`, `strain.enabled`,
  `strain.relax_hydrogens`): relaxes only hydrogens of supplied 3D poses (`%geom OptimizeHydrogens true end`)
  at the `opt` level, runs an `sp` single point, computes ΔE_strain (kcal/mol) against the unconstrained
  minimum (and lowest GOAT conformer when present) plus symmetry-corrected heavy-atom RMSD, assigns
  `low` / `moderate` / `high` triage labels in `pose_strain.csv` and `descriptors.csv`, and adds
  Perola & Charifson (2004) Methods/citations in `dft report`.
- **MD & docking partial-charge export** (`dftfig/charge_export.py`, `export.*`, `dft export-charges`):
  zero-ORCA-cost export of exact 6-decimal integer-conserved (and optionally symmetry-averaged) DFT
  partial charges into Tripos `.mol2` (pure-Python/RDKit SYBYL atom & bond typing), `.pqr`, and
  charge-tagged `.sdf` files, usable both during `dft run` and retroactively on any finished run.
- **Quantitative Politzer–Murray surface ESP & σ-holes** (`dftfig/esp_surface.py`,
  `cubes.esp_analysis_isovalue`): headless marching-tetrahedra extraction on the 0.001 a.u. density
  isosurface from existing `eldens.cube` / `esp.cube` grids, computing global V_s,max, V_s,min,
  positive/negative/total surface areas, average deviation Π, variances, electrostatic balance ν,
  per-atom surface extrema, and directional halogen/chalcogen σ-hole maxima (`sigma_hole_max_kcal`),
  with Politzer & Murray citations and summary tables in `dft report`.
- **Covalent warhead reactivity descriptors & 9th built-in figure** (`dftfig/descriptors.py`,
  `dftfig/figures/covalent_reactivity.py`): adds per-atom local electrophilicity ω_k⁺ and nucleophilicity
  ω_k⁻ (eV) to `atom_descriptors.csv`, top reactive-site columns to `descriptors.csv`, and the opt-in
  `covalent_reactivity` figure mapping heavy-atom ω_k⁺ and dual descriptor Δf_k = f_k⁺ − f_k⁻.
- **Redesigned PySide6 Desktop Studio & upgraded Linux launcher** (`dftfig/gui/`): 6-stage workflow
  navigation rail (`Project & Molecules`, `Workflow & Presets`, `Parameters`, `Run & Monitor`,
  `Results`, `Diagnostics & Guide`), 7 curated medicinal-chemistry workflow presets with one-click Undo,
  non-blocking live pH protonation preview, Basic/Advanced + Modified filtering with search spanning all
  147 parameters across 15 groups, unified Results Workspace (Figures Gallery, interactive Data & MedChem
  tables, 3D QVF Viewer, one-click Charge Export / Report / Manifest Verification), Dark & Light themes,
  and upgraded `dft install-desktop` (`--desktop` shortcut, scalable SVG app icon, `StartupWMClass=dftfig`,
  and one-click GUI installer button).
- **Report, QVF & descriptor integration**: `dft report` now renders cluster-continuum NMR shift and
  convergence tables, adds `spin_density` and `covalent_reactivity` captions, and auto-cites
  `peterson2003` (post-d groups 16–18) and `andrae1990` (4d/5d transition metals); `qvf_export.py`
  exports `spindens.cube` with `α-SOMO`/`α-LUMO` labels, omits solvation models in gas phase, and cleans
  `-3c` level strings; `qvf_viewer.py` expands transition-metal covalent radii and CPK colours;
  `descriptors.py` records `adiabatic_cation_multiplicity` / `adiabatic_anion_multiplicity` for relaxed
  ions; `config.estimate()` accounts for microsolvation, relaxed Fukui, open-shell `_alt` ions,
  `conformers.xtb_preopt`, and `strain` jobs.

### Fixed

- **Microsolvation restart & cache hygiene** (`microsolv.py`): unfinished cluster restarts no longer
  fall back to `*_xtbopt.hess`; SHA-256 solute-geometry staleness checks invalidate stale `*_solvator.out`
  when solute coordinates change while keeping archived `v1.1.0` outputs reusable; `dry_run` no longer
  overwrites cached solute files.
- **Open-shell domain & stability caching** (`properties.py`, `runner.py`): `outside_drug_domain()` now
  catches open-shell overrides from `molecules.multiplicities` and `multiplicity_mode: fixed (>1)`;
  `_significant_blocks()` tracks `%scf` and `%basis` changes without triggering re-execution loops after
  `_drop_stability()` recovery.
- **XYZ charge overrides & custom relativistic / `*-PP` bases** (`inputs.py`, `elements.py`,
  `descriptors.py`, `report.py`): `_read_xyz()` now applies `molecules.charges` even in `auto` mode;
  custom all-electron relativistic (`x2c-*`, `DKH-*`, `ZORA-*`, `SARC-*`) and explicit `*-PP` bases no
  longer receive unwanted `def2-TZVP`/`def2-ECP` injections or mislabelled ECP methods text.
- **Figure, wizard, GUI & table polish**: fixed `spin_density.py` all-hydrogen edge case, Mulliken/Löwdin
  title wording, `panel_label_style` (>12 panels), and figure cleanup; fixed `"in the gas phase"` wording
  in `frontier_orbitals.py` and `report.py`; coerced `molecules.charges`/`molecules.multiplicities` to
  `int` in both GUI `ParamCard` and CLI `wizard.py` for exact `config_sha` parity; preserved covalent
  Fukui summary columns across subsequent `descriptors.collect()` / `dft figures` runs; eliminated signed
  `-0.000000` zero formatting in `charge_export.py` and `report.py`.
- **Packaging & install instructions**: updated docs from non-existent PyPI `pip install dftfig` to
  GitHub release installs (`@v1.2.0`), named missing optional packages (`PySide6>=6.6`, `python-docx`),
  switched setuptools to `packages.find` (`dftfig*`) so `demo_data` is cleanly packaged, and registered
  `covalent_reactivity` under `[project.entry-points."dftfig.figures"]`.

### Unchanged on purpose

- Every new `1.2.0` parameter defaults to legacy behavior and is registered in
  `provenance.HASH_NEUTRAL_AT_DEFAULT`: default `1.0.0`/`1.1.0` configurations produce the exact same
  `config_sha` (`6fb99591d8ba`), and archived `1.1.0` benchmark directories resume without invalidation.

## [1.1.0] - 2026-12-16 - beyond closed-shell organics

Run against ORCA 6.1.0 in benchmark Suite 5 (limits of each addition: docs/methods.md,
"Beyond closed-shell organics"):

- Heavy halogens (I, Br): adiabatic delta-SCF IE MAE 0.130 eV (n = 4).
- Radicals: adiabatic delta-SCF IE MAE 0.213 eV (n = 5), all spin states as expected.
- Cluster-continuum 1H NMR in DMSO, one SOLVATOR cluster per molecule: O-H/N-H MAE 1.55 ppm
  against 3.11 ppm implicit (n = 5); C-H 0.36 ppm against 0.30 ppm (n = 6), so no gain for
  C-H. Two of the five clusters (ethanol, pyrrole) did not converge within the step limit
  and were continued by hand.
- Metals: smoke test only (4 of 4 optimized to minima); no accuracy claim.

### Added

- `nmr.solvator_random` (default off): SOLVATOR with `RANDOMSOLV TRUE`, to sample more than
  one solvent shell. ORCA's default seed is fixed, so without it every run of a compound
  builds the same cluster.

### Fixed

- **Gas-phase runs were labelled with a solvation model**: figure footnotes printed the
  configured model (e.g. `SMD`) and `dft report` wrote "in gas ... using the SMD implicit
  solvent model". The ORCA inputs never had a solvent block for gas, so no number changes;
  redraw figures and regenerate reports of gas-phase runs made before this fix.
- **A changed cluster-continuum setting reused the old cluster**: after changing
  `nmr.explicit_solvent` a rerun kept the previous SOLVATOR output. `%SOLVATOR` changes are
  now detected, and when the cluster changes, the optimization and GIAO outputs computed for
  the previous one are renamed to `*.stale.out` and recomputed.
- **A rerun of an unfinished cluster optimization started over**: after ORCA's step limit or an
  interrupted run it began again from the xTB geometry and Hessian. It now continues from the
  last geometry (`*_opt.xyz`) and, where ORCA wrote one, the updated Hessian
  (`*_opt.carthess`), copied to `*_restart.xyz` / `*_restart.carthess` before the new run
  overwrites them. Delete `*_opt.xyz` to start from the xTB geometry again; a `*_opt.carthess`
  that is not being continued from is then set aside as `*_opt.stale.carthess`.
- **Cluster-continuum NMR on unconverged clusters**: the SOLVATOR cluster optimizations of
  Suite 5c all stopped at ORCA's step limit, and their geometries went on to GIAO without a
  warning. Each cluster is now pre-relaxed with GFN2-xTB/ALPB and its numerical xTB Hessian
  seeds the DFT optimization (`nmr.cluster_xtb_preopt`, default on); `nmr.cluster_opt_maxiter`
  bounds the DFT steps. Only converged clusters get NMR, `cluster_opt_microsolv.csv` records
  each one, an earlier unconverged optimization is kept as `*_opt.unconverged.out` and
  rerun, and a GIAO result made on a replaced geometry is set aside as `*_nmr.stale.out`.
  The report's methods text now describes the cluster protocol.
- **`fukui.geometry = relaxed` did nothing**: the setting was offered but the ions were always
  computed at the neutral geometry. It now re-optimizes each ion (both candidate spin states
  for open-shell molecules) at the optimization level and adds a property-level single point,
  giving `IE_eV_adiabatic` / `EA_eV_adiabatic` in `descriptors.csv` beside the vertical values.
  The vertical ion single points used for the Fukui functions are unchanged.
- **Elements beyond krypton (iodine, tin, platinum...)**: ORCA replaces their core electrons
  by the def2 effective core potential whenever a def2-type basis is used, and numbers only
  the electrons it treats explicitly. The orbital index of the HOMO/LUMO cubes was computed
  from the sum of atomic numbers, so for any molecule with such an element the "HOMO" cube
  was a virtual orbital. The count now leaves out the ECP core electrons (new
  `dftfig/elements.py`), and `descriptors.csv` gains `ecp_core_electrons` plus a warning if
  ORCA's own electron count (NEL) disagrees.
- **Basis sets that stop at krypton or earlier** (pcSseg-n, pcseg-n, Pople, Dunning): an
  element they do not cover now gets the def2 basis of matching zeta, with the def2-ECP
  beyond Kr, through `%basis NewGTO/NewECP`, instead of an ORCA abort. The substitution is
  printed when the molecules are loaded and stated in the report's methods text.
  Lanthanides and elements beyond Rn are refused with a clear message.
- **Spin state from the drawn structure**: unpaired electrons drawn explicitly (`[O][O]`,
  carbenes, nitrenes) now set the multiplicity (O2 was run as a singlet). Structures without
  radical electrons are unchanged.

### Added

- `molecules.charges` and `molecules.multiplicities`: per-molecule overrides (needed for
  metal complexes and non-lowest spin states).
- Open-shell support: `parsers.open_shell_orbitals` (beta frontier orbitals, spin-unresolved
  HOMO/LUMO), `parsers.s_squared` and `parsers.spin_populations`; `descriptors.csv` gains
  `open_shell`, `S2`, `S2_ideal`, `S2_excess` and a spin-contamination warning
  (<S^2> more than 10% above S(S+1)); the open-shell cubes are the alpha SOMO, alpha LUMO and
  the spin density, and `frontier_orbitals` labels them as such; new figure `spin_density`
  (Loewdin spin populations on the 2D structure, with <S^2>); `theory.stability_check`
  (`%scf StabPerform`). NMR is skipped for open-shell species (paramagnetic shifts need
  hyperfine terms), and pKa/logD are not predicted for radicals or metal complexes.
- `nmr.explicit_solvent` (0 = off): cluster-continuum NMR. ORCA's SOLVATOR places N explicit
  solvent molecules (GFN2-xTB, ALPB, stochastic), the cluster is re-optimized in the continuum
  and GIAO shifts of the solute atoms are written to `nmr_*_microsolv.csv` beside the
  implicit-only tables (new `dftfig/microsolv.py`).
- `conformers.xtb_preopt`: GFN2-xTB pre-optimization of the starting geometry, applied
  automatically to transition-metal complexes and to structures UFF cannot type.
- Citations for the def2-ECPs (Metz et al. 2000; Andrae et al. 1990), checked in Crossref.

### Fixed after the first Suite 5 run (still branch-only, still unrun on ORCA)

- **A failing stability analysis no longer kills the property job.** `theory.stability_check`
  is optional; on Methyl (4 atoms, 9 electrons, 6 MPI ranks) ORCA's stability solver diverged
  after the SCF had converged and the job was lost. The job is now rerun once without
  `StabPerform`, and `descriptors.csv` warns that the SCF solution was not verified.
- **Open-shell ion spin states.** The ion of an open-shell neutral was always the lowest spin
  state, which is the wrong ground state for the NO anion (a triplet) and impossible for
  higher multiplicities. dftfig now runs both candidates (M-1 and M+1, the second as
  `*_alt.inp`) and keeps the lower energy, for the delta-SCF IE/EA and for the Fukui charges;
  `descriptors.csv` records `cation_multiplicity` / `anion_multiplicity`. Closed-shell
  molecules run exactly the jobs they did before.
- **`spin_density` figure**: the caption said red/blue but the map was drawn in green
  contours, with element colours (red O, blue N) that read as spin. It now draws a signed
  blue-white-red map on one scale for all panels, black atom labels and a colour bar.

### Unchanged on purpose

- Every new key is left out of the configuration hash at its default
  (`provenance.HASH_NEUTRAL_AT_DEFAULT`): all nine benchmark configurations keep their
  recorded `config_sha`, and closed-shell organic runs write the same inputs and the same
  `descriptors.csv` columns as before.

## [1.0.0] - 2026-12-10

### Added

- **GUI-first Desktop Studio (`dftfig/gui/`):** Launching `dft` (or `dftfig` / `dftfig-gui`) opens the PySide6 desktop interface automatically when a display and `PySide6` are available, falling back to the guided CLI on headless/HPC systems. Includes `dft install-desktop` for Linux application-menu integration, Dark (Calm) and Light (Clean) themes (`Ctrl+T`), drag-and-drop molecule loading with live 2D RDKit previews, searchable 128-parameter reference with presets and live gating, live pipeline execution monitor, and one-click missing package installation in **Diagnostics**.
- **Interactive 3D QVF Viewer (`dftfig/gui/qvf_viewer.py`):** Dedicated 3D viewer tab and icon inside **Results & Figures** that reads `.qvf` archives directly, extracts Marching-Tetrahedra isosurfaces with volume-preserving Taubin smoothing (**Smoothness** `0%–100%`), renders HOMO/LUMO lobes and continuous red–white–blue MEP surfaces, supports Hirshfeld/Fukui atom coloring and distance inspection, and animates harmonic vibrational modes.
- **Researcher Guide & DFT Method Primer (`dftfig/gui/guide_page.py`):** Built-in five-tab handbook explaining drug-discovery applications, step-by-step usage, `theory.functional`, `theory.dispersion`, and basis sets (`theory.basis_opt`, `property.basis_sp`, `nmr.basis`, `theory.aux_basis`) with direct jumps into Settings.
- **Expanded ORCA 6 Method Catalog:** 23 exchange–correlation functionals (range-separated hybrids, `-3c` composites, global/meta-hybrids, pure GGAs/meta-GGAs, and double hybrids with automatic `AutoAux`), 18 optimization / 17 property basis sets, 18 `SMD`/`CPCM` solvents, `MBIS`/`CHELPG`/`RESP` population schemes, `theory.quasi_rrho`, `uvvis.triplets`, and `uvvis.solvent_eq`.
- **Full Verified DOI Citations (`dftfig/citations.py`, `dftfig/report.py`):** Expanded Crossref-verified references covering all ORCA 6 functionals, basis-set families (`def2`, `ma-def2`, `pcseg`, `pcSseg`, `cc-pVXZ`, `6-31G*`, `6-311G*`), and population methods (`Hirshfeld`, `MBIS`, `CHELPG`, `RESP`).
- **Reproducible 3-Part Manuscript Benchmark Suite (`benchmarks/`):** Automated setup, runner, and 600-DPI analyzer validated across 8 FDA-approved drugs, NIST IE/dipole tiers, Fulmer 2010 `1H` NMR shifts, mixed-charge batches, and $D_{3h}$ saddle-point recovery.

### Changed

- Modernized default level of theory to `wB97X-D4` (`def2-SVP` opt // `def2-TZVP` property, `SMD` solvation, `rwb` MEP, `conventional` MLP) and removed all legacy paper/reference-set scaffolding.

## [0.10.1] - 2026-12-08

### Added

- NMR chemical shifts (`nmr.enabled: true`, new stage `nmr`, off by default): GIAO isotropic shieldings of 1H (or 1H and 13C, `nmr.nuclei`) at the optimized geometry, referenced to tetramethylsilane that the stage optimizes and computes at the same level (delta = sigma(TMS) - sigma). Functional and basis default to the property step and can be set with `nmr.functional` and `nmr.basis`. Nuclei equivalent by connectivity are one environment (fast exchange); OH, NH and SH protons are flagged as unreliable in an implicit solvent; there is no spin-spin coupling. With the conformer ensemble present (`nmr.use_ensemble`), shieldings are computed for every weighted conformer and Boltzmann-averaged atom by atom. Writes `nmr_shieldings.csv` and `nmr_environments.csv`; the `nmr_spectrum` figure (select it in `figures.which`) draws one line per environment with area proportional to the proton count and writes `nmr_spectra.csv`. `dft report` adds the Methods paragraph (GIAO references checked in Crossref) and a table. The settings are outside the configuration hash. ORCA needs the `%eprnmr` block after the coordinates, so the input writer now supports blocks that follow the geometry. Ran end to end with ORCA 6.1.0 on ethanol and phenol (B3LYP/def2-SVP, single structure) and on ethanol with a two-conformer average. New `dftfig/nmr.py`, 16 tests plus 1 for the report.
- UV-Vis from TDDFT (`uvvis.enabled: true`, new stage `uvvis`, off by default): one extra single point per molecule and solvent at the optimized geometry, at the property-step functional and basis set, `uvvis.nroots` singlet states (20), Tamm-Dancoff by default. The vertical excitations are read from the output into `uvvis_transitions.csv`, and `uvvis_summary.csv` gives the first bright band (f >= 0.01), the strongest band and the last computed state per molecule. The `uv_spectrum` figure (select it in `figures.which`) draws Gaussian-broadened spectra with the oscillator strengths as sticks, shades the range below the last computed state as incomplete, and writes `uv_spectra.csv`; the band integral reproduces f / 4.319e-9 (tested). `dft report` adds the Methods sentence and a table. Settings `figures.uv_fwhm_ev` (0.35 eV) and `figures.uv_range_nm`. The settings are outside the configuration hash. Parser tested against a real ORCA 6.1.0 table; the full stage ran end to end on ethanol and phenol (B3LYP/def2-SVP, not a recommended level for excitations). New `dftfig/uvvis.py`, 11 tests plus 1 for the report.
- Conformer ensembles (`ensemble.enabled: true`, new stage `ensemble`, off by default): ORCA's GOAT search at GFN2-xTB (built into ORCA 6, no separate xtb or CREST), the lowest conformers within `ensemble.window_kcal` (3 kcal/mol, at most `ensemble.max_dft` = 5) re-optimized and re-evaluated by the ordinary pipeline as a sub-run in `runs/ensemble/` (own config and manifest), ranked by G = E(property single point) + thermal correction of the frequency job, duplicates merged (heavy-atom RMSD and free-energy thresholds), Boltzmann-weighted at `theory.temperature`. Writes `ensemble_conformers.csv` and `ensemble_summary.csv` (weighted mean, weighted standard deviation and range of every descriptor, the input-structure value beside it, effective number of conformers, and how many conformers GOAT found in the window versus how many went to DFT). `dft report` adds the Methods paragraph and a table. The `ensemble` settings are outside the configuration hash so switching it on does not change the hash of the single-structure results. New `dftfig/ensemble.py`, 16 tests plus 2 for the report. The GOAT step itself was not run when this was written (see docs/usage.md); the DFT sub-run, ranking and weighting were run end to end on ethanol with ORCA 6.1.0 using stand-in GOAT output.
- Figure `ir_spectrum` (select it in `figures.which`; off by default): harmonic IR spectrum of every molecule from the frequency job the optimization already ran, read from the `.hess` file, so it costs no extra ORCA time. Lorentzian bands whose peak height is the intensity (km/mol), the strongest bands labelled, imaginary modes flagged, and the numbers written to `ir_peaks.csv` and `ir_spectra.csv`. Settings `figures.ir_fwhm` (20 cm-1), `figures.ir_scale` (1.0, unscaled; the factor depends on the method and you must cite your own) and `figures.ir_range` (400,4000). Wavenumbers are harmonic and from implicit-solvent frequencies; the figure footnote says so. New `ir.py`, `FigureContext.hessian_file`, 8 tests.
- `dft qvf`: writes one QVF archive (Quantum Visualization Format, Apache-2.0, readable by vibe-view and other QVF tools) per molecule and solvent into `runs/qvf/`: optimized structure with bonds, harmonic modes with IR intensities from the `.hess` file, HOMO, LUMO, density and electrostatic-potential grids, Hirshfeld charges, Fukui indices, and the run's provenance including the dftfig settings hash. Archives pass the reference `qvf validate`. The QVF writer is not a dftfig dependency: install it only if you use this command (`pip install "git+https://github.com/vibe-qc/qvf#subdirectory=python"`). New modules `dftfig/qvf_export.py` and `dftfig/hessfile.py` (an ORCA `.hess` reader that Stage 4's IR spectrum will reuse).
- `cubes.read_cube` now reads orbital cubes: it miscounted the grid of a cube with a negative atom count (one extra header line) and raised.
- `dft report`: writes `runs/report.docx` (or `--format md`) from a finished run: a Methods paragraph built from the manifest (functional, dispersion, basis, solvent model, ORCA version, keyword lines, restarts, pKa source) with a numbered reference list, the molecule/electronic/property tables, the warnings recorded in the run, the figures and the provenance status. Anything it cannot cite (an unusual functional or solvation model) is listed under "To complete before submission" instead of being guessed. Word output needs the optional `dftfig[report]` extra. New modules `dftfig/report.py`, `dftfig/citations.py`, 13 tests.
- `molecules.structure_source: auto` (now the default): read every ligand file in `molecules.sdf_dir` whatever its format — SDF, MOL, MOL2, PDB, XYZ, `.smi`/`.smiles` lists and CSV tables of names and SMILES — in one pass. A PDB needs a SMILES template (it has no bond orders), an XYZ without a SMILES gets bonds perceived from the geometry for the configured charge and says so, and a file that cannot be read is skipped with its reason instead of stopping the run. `structure_source: sdf` keeps the old behaviour. New module `dftfig/inputs.py`, 20 tests.
- tests/test_refine.py: 31 tests for the saddle-point restart (mode parsing, displacement,
  strategy table, the retry loop with scripted ORCA output including the worse-restart, flat-mode and
  missing-mode-block cases). Coverage of `refine.py` goes from 29% to 96%.
- `dft install-pkasso [--cuda] [--no-checkpoint]`: builds a private environment for pKasso
  (per-user data folder, CPU PyTorch on Linux and Windows, `pkasso` and `unipkainfer`), remembers
  its location in `~/.config/dftfig/paths.yaml` and pre-downloads the Uni-pKa checkpoint with visible
  progress. It never touches the environment `dft` runs in. dftfig finds pKasso on `PATH`, beside its
  own interpreter, at the remembered path, or in this private environment, in that order.
  `bash install.sh --with-pkasso` runs it after the main install. Not a default dependency:
  pKasso pulls in PyTorch and the Uni-pKa checkpoint is licensed CC BY-NC 4.0.
- `figures.pka_source: pkasso`: macroscopic pKa from [pKasso](https://github.com/bindresearch/pkasso)
  (Uni-pKa, MolGpKa or both), run through its command line, optional install. New parameters
  `figures.pka_model` and `figures.pka_model_dir`; `pip install dftfig[pkasso]` or
  `pip install pkasso unipkainfer`. Predictions are attributed in `pKa_source`, written to
  `pkasso_macro_pkas.csv` with the versions used, and cached. A missing install is reported
  by `dft doctor` and refused at the start of a run, not at the last figure. See docs/methods.md
  for the licence note on the Uni-pKa checkpoint. The built-in SMARTS model stays the default.

- `figures.pka_max_transitions`: limit the speciation figure to the first N acidic and first N
  basic ionizations (nearest the neutral species); the figure says how many values it left out and
  the tables keep all of them. Default 0 shows everything.
- `manifest.json` records the git commit of the dftfig source (`dftfig_commit`,
  `dftfig_commit_dirty`) and a `libraries` block with the versions of RDKit, MORFEUS, PyMOL,
  numpy, scipy, pandas and matplotlib, plus pKasso, unipkainfer and the model when pKasso supplied
  the pKa. `descriptors.csv` gains a `dftfig_commit` column and the `frontier_orbitals` footer
  shows the commit. `ctx.provenance` gains a `dftfig_commit` key.

### Changed

- `mpo_metabolism` panel A: compound labels are placed by measurement (new `dftfig.labels`
  module) instead of at fixed offsets. Each label tries a ring of positions around its marker and
  takes the one that touches no marker, no other label, no fixed note and stays inside the axes,
  with a leader line only when it is not next to its marker. The old placement overprinted labels
  and ran one onto the y-axis in all three case-study groups; the new tests measure the rendered
  text extents and fail on the old layout.
- `mpo_metabolism`: the "bubble area proportional to P_app" note is drawn only when a permeability
  was supplied; without one every bubble has the same size and the note described an encoding
  that was not there.

### Fixed

- Built-in pKa table, found by comparing it with 12 drugs: the imide pattern was written for aliphatic
  carbonyls and never matched the aromatic imide of uracil or 5-fluorouracil; the sulfonamide patterns
  required a secondary N-H and missed primary sulfonamides such as sulfanilamide; the biguanide pattern
  fixed one tautomer, so metformin drawn the other way was read as a guanidine (13.6) plus an amidine
  (11.5), which showed up as a charge of +2 from pH 0 to 10 and a logD near -5. All three now match.
  A new rule covers the N7-H of xanthines (theophylline, 8.8). Four centres that got no prediction now
  get one (11 of 12 centres are covered). The class values are still set partly from the same
  compounds, which `pka.KNOWN_WEAKNESSES` and docs/methods.md now say.
- `speciation` carried the title "Acid–base behaviour of the derivatives", a leftover from the
  compound series the tool was first written for. It now reads "Acid–base behaviour and net charge
  versus pH", which is true for any molecules.
- pKasso: the one-time Uni-pKa checkpoint download (about 570 MB) ran silently, so the first
  `dft figures` looked hung, and when the connection broke every following molecule restarted
  the download from zero. dftfig now says up front that a download is coming, shows its progress
  bar, and stops asking the model after the first failed download. A `pkasso` command that is on
  `PATH` but does not start is reported by `dft doctor` instead of being trusted.
- `speciation`: the caption of a compound with both acidic and basic pKa values ran into its
  neighbour's caption in a four-panel figure. Each class now has its own line; the regression
  test measures the rendered text extents.

- `mpo_metabolism` crashed with an RDKit "size mismatch" error on a molecule whose 3D
  record has a C=N double bond with stereochemistry defined by a hydrogen (metformin from
  PubChem). `Chem.RemoveHs` keeps that hydrogen, so the heavy-atom graph had one atom more
  than the per-atom weights. The new `molecules.heavy_atom_mol` removes it too and is used
  by `mpo_metabolism` and `speciation`. The crash aborted `dft run` at the last figure,
  after all the calculations had finished, so `dft figures` regenerates the missing figure
  without ORCA. The predicted pKa of metformin does not change.

## [0.10.1] - 2026-11-29

Released so that the version stamp on a figure identifies the code that drew it. 0.10.0 had
this bug, and a figure from before the fix and one after it would otherwise both read
"dftfig 0.10.0". Figures stamped 0.10.0 that show a positive LUMO have the hidden
explanation line described below; `dft figures` redraws them in seconds with no ORCA.

### Fixed
- The unbound-LUMO warning in `frontier_orbitals` was invisible. When the LUMO lies above
  the vacuum level - which is every molecule at a range-separated functional such as
  wB97X-D4 - the gap box carries a second line explaining that the gap is not an
  excitation energy. That line was in the figure but painted over: it hangs below the
  LUMO panel into the gap above the HOMO panel, the HOMO axes are created later and so
  drawn on top, and their white image padding hid every character except the first and
  last, which poked out at the box edges as a stray "L" and "y". Found on the first real
  four-molecule run, not by the tests: the existing test asked whether the text existed in
  the artist tree, and it did throughout.

  The axes is now raised above the row below, and the warning is two short lines rather
  than one long one, which at four molecules was as wide as the whole column and made
  neighbouring boxes touch. The new test measures occlusion directly - render the figure,
  render it again with every other axes hidden, and compare the annotation's region: 33 to
  194 pixels differ on the old code and exactly 0 on the fix. An earlier version of the
  test counted amber pixels in the box and was fooled by the box's own amber border, so it
  passed on the bug; it was replaced rather than kept.

## [0.10.0] - 2026-11-24

### Fixed
- `render.orientation: first_molecule` did nothing. It has been a documented choice since
  the parameter existed, promising a least-squares fit of every molecule onto the first
  by maximum common substructure; what it actually did was fall through to
  `principal_plane`. The alignment branch in the renderer only fired when it was handed a
  list of core atom indices, and no caller ever passed one - the argument was a keyword
  with a default on all four render functions and nothing else.

  It is implemented now, in a new `dftfig/align.py`: the maximum common substructure
  across the whole set, the first molecule's copy of it as the reference frame, and a
  Kabsch fit of every other molecule onto that. The camera is what moves - the orbital
  and electrostatic-potential panels are isosurfaces through a cube, whose values live
  on a grid fixed in space, so rotating the molecule would leave its own density behind.
  Sets that share nothing large enough to orient by say so and fall back to per-molecule
  principal axes.

  Two choices in there are not library defaults and are each pinned by a test:
  reflections are rejected, because a mirror image fits near-coplanar points at least as
  well as a rotation and a singular value decomposition will return one - a mirrored
  molecule in a figure is a drawing of the other enantiomer; and the reference frame has
  a fixed sign convention, so two runs on the same molecules cannot disagree.

- `frontier_orbitals` still came out wider than its panels at a single molecule - a
  2.90 in canvas saved as 5.02 in, 42% of it empty. The earlier fix sized the canvas
  against the title and the method footnote but not against the colour-bar label, which
  is a sentence and, at one molecule, longer than the whole panel column. The label now
  wraps, the title wraps once shrinking hits its 7 pt floor, and the margins are measured
  for the number of lines each actually took - without that last part, fixing the width
  simply moved the problem, putting the second line of the title through the panel titles
  and the second line of the label through the footnote.

### Added
- `figstyle.wrap_text` breaks a string on word boundaries to the figure width.
  `wrap_fields` packs whole fields and cannot help when one field is itself wider than
  the figure, which is what happens to a sentence-length axis label on a narrow canvas.

### Changed
- `frontier_orbitals` went from 12% statement coverage to 97%, and it was the least
  tested module in the package while being the figure most people look at. Both bugs
  found in it this month - a matplotlib backend that blocked forever on import, and the
  over-wide canvas - were on lines no test executed, and the single-molecule case above
  was found by writing these tests. The renders need PyMOL and a cube; the layout around
  them does not, and that is where the mistakes were, so the tests supply a context whose
  panels are unavailable and let everything else run. Package coverage is 63%, from 53%.

## [0.9.1] - 2026-11-24

### Fixed
- The bundled demo run was missing from 0.9.0. `.gitignore` carries a `runs/` rule, there
  to keep a user's working directory out of the repository, and it silently swallowed all
  22 files of the demo payload - the ORCA outputs and the cubes - while committing the
  two structures beside them. `dft demo` therefore failed on any install of 0.9.0 that
  came from the repository or from the Zenodo archive of that tag. **Use 0.9.1 or later;
  the 0.9.0 archive is incomplete.**

  Caught by the test that checks the payload is present and complete, which is why it
  exists: locally the files were on disk and everything passed, and only a clean checkout
  could tell the difference.

## [0.9.0] - 2026-11-24

### Added
- `dft demo` builds every figure and both descriptor tables from a finished calculation
  that ships with the package, in about half a minute, with no ORCA installed. Until now
  the only way to find out what dftfig produces was to install a quantum chemistry
  program and wait hours - a poor way to evaluate a tool and an impossible one for
  anyone deciding whether installing ORCA was worth it at all.

  What is bundled is a real run, not a mock: aniline and phenol at B3LYP-D3BJ/def2-SVP
  with a def2-TZVP property single point in CPCM water, with the genuine ORCA outputs
  and the real cubes those calculations produced, gzipped to keep the package small
  (5.7 MB). `dft demo` unpacks them into ./dftfig-demo and runs the two stages that need
  no quantum chemistry - descriptors and figures - against them, so the demo exercises
  the same code a real run does. The config it used is left behind, so a setting can be
  changed and the figures rebuilt, still without ORCA.

  The pair is chosen rather than arbitrary. Aniline is a base and phenol is an acid, so
  the speciation figure shows one curve rising and one falling on the same pH axis; and
  two molecules is the smallest set that demonstrates what the figures are for, which is
  comparing compounds on a shared scale.

### Changed
- `dft doctor` reports whether MORFEUS is present, separately from the packages that
  decide its exit code, since the steric descriptors are optional.

### Fixed
- The three tests that start a fresh interpreter to check the matplotlib backend
  silently depended on dftfig being pip-installed in the current environment: without
  it the child could not import the package and the test failed for a reason unrelated
  to backends. They now set the import path explicitly, through a `child_env` fixture
  shared with the demo test.

## [0.8.0] - 2026-11-24

### Added
- Steric and shape descriptors, computed from the geometry ORCA already optimized. The
  descriptor set was electronic only: orbital energies, the reactivity indices derived
  from them, and condensed Fukui functions. A molecule's reactivity also depends on how
  crowded and what shape it is, and that half was missing.
  - `descriptors.csv` gains nineteen whole-molecule columns: solvent-accessible surface
    and volume, the dispersion surface and P_int with its range, the longest interatomic
    distance, the three principal moments of inertia with their normalised ratios, and
    the shape indices derived from them - asphericity, eccentricity, spherocity, inertial
    shape factor, radius of gyration and mean deviation from the best-fitting plane.
  - `atom_descriptors.csv` is new: one row per molecule x medium x atom, carrying
    per-atom surface, dispersion, buried and free volume, coordination number and
    pyramidalization beside the Fukui functions and charges. Until now the local
    electronic data lived in one file per molecule; this is the single table to hand a
    QSAR or machine-learning model as a feature matrix.
  - `property.sterics` turns the block off. `dft doctor` reports whether MORFEUS is
    present, and a run without it still produces the electronic descriptors.

  Three choices there are not the library defaults. Buried volume counts hydrogens -
  MORFEUS excludes them, which is right for a phosphine cone around a metal centre and
  wrong on an organic molecule, where excluding them gives methane's carbon a buried
  volume of exactly zero. Pyramidalization uses bonded neighbours from a covalent-radius
  connectivity matrix rather than the three nearest atoms, which would otherwise hand
  every hydrogen a pyramidalization near 2. And Fukui columns are filled for the
  reference medium only, because that is where the ion single points run - an empty cell
  elsewhere means "not computed there", not "failed".

  These describe the one optimized conformer, not a Boltzmann-weighted ensemble.
  Workflows that report ensemble averages run a semi-empirical method over every
  conformer to get the weights; dftfig does not, and `docs/methods.md` says so where the
  descriptors are documented.

### Changed
- `morfeus-ml` is a dependency, and `environment.yml` installs it through pip.

## [0.7.0] - 2026-11-23

### Added
- `figures.labels` maps a molecule name to the name the figures should print. Molecule
  names double as directory names and ORCA file stems, so a PubChem download arrives as
  Conformer3D_COMPOUND_CID_176870 and every panel says so. Renaming the input would
  orphan the finished calculations; a label does not, and re-running only the figures
  stage costs seconds.
- `property.functional_sp` runs the property single point at a different functional from
  the geometry optimization - optimize with r2SCAN-3c, report orbital energies from
  wB97X-D4. Empty means reuse the optimization functional, so existing runs are
  unaffected. The ion single points follow the same functional, since the Koopmans
  descriptors compare them with the neutral.

- The figures stage shows what it is doing. It names each figure before building it,
  reports anything that took more than ten seconds, and runs a spinner while PyMOL is
  working. PyMOL is silent until it exits, so a dense cube on a drug-sized molecule gave
  minutes of blank terminal that were indistinguishable from a hang - which is exactly
  how it was first reported.

### Changed
- The README is 133 lines instead of 987. Installing, running, the figures, the commands
  and the citation stay; the reference material moved to `docs/usage.md`,
  `docs/methods.md` and `docs/troubleshooting.md`, linked from a table. Nothing was
  deleted.
- The last references to the manuscript's figure numbers are gone from the prose: the
  renamed figures are now called `frontier_orbitals`, `speciation`, `lipophilicity` and
  `mpo_metabolism` everywhere, not only in the code.

### Fixed
- The frontier_orbitals figure is now as wide as its panels need, instead of as wide as
  its longest line of text. The canvas already scaled with the molecule count, but the
  style saves with `bbox_inches="tight"`, which grows the output until it contains every
  artist - so the method footnote and the title, both fixed-length, set the width
  whenever they were longer than the panels. Two molecules came out a third empty on the
  right; four happened to look right because the panels were wider than the text. The
  footnote now wraps to the figure width and the title shrinks to fit, and the bottom
  margin is sized from the wrap so the extra lines do not land on the colour-bar label.
  On two molecules the file goes from 7.29 to 4.98 inches wide; at four and above
  nothing changes.

- Each stage now decides for itself whether it needs a basis set and a dispersion
  correction. A composite method carries both, so pairing a composite with a
  non-composite across the two stages previously named a basis for the composite or
  added dispersion twice.
- `resume` no longer reuses a finished job whose level of theory has changed. It
  compared only "did this terminate normally", so editing the functional and re-running
  kept the old numbers while the figure footnote claimed the new method.
- The figure footnote reports the two halves separately and omits the basis for a
  composite, instead of printing the optimization functional for both.
- Parameter help and module docstrings referred to the figures by the manuscript's old
  numbers ("Figure 2", "Figure 13") after the 0.6.0 rename. Nine files updated; the one
  remaining reference is the genuine citation of Figure 1 of the source paper.

- The figures stage could hang forever on the first figure. dftfig never pinned a
  matplotlib backend, so on a machine with PyQt installed - which chemistry
  environments usually have, because PyMOL brings it in - matplotlib selected a Qt
  backend and the first `plt.figure()` blocked inside QApplication creation. The
  process sat at no CPU cost with no output, which is indistinguishable from a slow
  render. dftfig now pins `MPLBACKEND=Agg` at package import unless the user set it
  themselves; it writes figures to files and never opens a window.

## [0.6.0] - 2026-11-22

### Changed
- **The built-in figures are named after their content, not after figure numbers.**
  `fig2` is now `frontier_orbitals`, `fig12` is `speciation`, `fig13` is `lipophilicity`
  and `fig14` is `mpo_metabolism`; the output files follow the same names. The old names
  came from the manuscript this pipeline was first written to reproduce and mean nothing
  to anyone else. A configuration using them still works: the names are resolved on load
  and `dft validate` rewrites them, saying what it changed.

### Added
- A banner for the README, composed from the pipeline's own rendered output.

## [0.5.0] - 2026-11-22

First public release.

The version numbers below 0.5.0 in this file are from private development before the
repository was made public; they are kept because they record why several defaults are
what they are. The public API is **not** yet stable: the figure plugin contract
(`dftfig.figureapi`, `API_VERSION = 1`) may still change in response to the first people
who write against it. Version 1.0.0 is reserved for the point at which it is declared
stable.

### Added
- A documented, versioned figure plugin API (`dftfig/figureapi.py`, `API_VERSION = 1`).
  A figure is now a module that declares `NAME`, `TITLE` and `REQUIRES` and exposes
  `build(ctx)`, where `ctx` is a `FigureContext` carrying the resolved config, the
  molecules (RDKit mol in a defined atom order, plus charge, multiplicity, formula and
  run directory), the DFT descriptor table, the resolved property table, the output
  directory and the provenance block - with accessors for the things figures used to
  work out for themselves: locating a cube file, obtaining a rendered 3D panel, reading
  a descriptor for one molecule and medium, the reference solvent. A figure never builds
  a path. The docstring states what a change to the contract would mean for existing
  plugins.
- Figure discovery from two sources: the `dftfig.figures` entry-point group, which the
  four built-ins now use themselves and which any pip-installed package can declare, and
  plain `.py` files in a project-local directory (`figures.plugin_dir`, `./dft_figures`
  by default) for the common case where a user does not want to package anything. Both
  appear in `dft params figures.which` and in the interview, with where they came from;
  a project-local file overrides a built-in of the same name.
- `REQUIRES` is checked before a figure is drawn, so a figure needing PyMOL on a machine
  without PyMOL is skipped with that sentence instead of raising from inside the
  renderer. A broken or malformed plugin is reported and skipped rather than killing the
  run, and one declaring a higher `API_VERSION` than this dftfig provides is refused.
- `docs/writing-a-figure.md`: a complete worked example built from scratch - a
  condensed-Fukui bar panel, under 60 lines, no PyMOL - covering the whole loop from
  writing the file to the PNG. The same figure ships runnable in
  `examples/fukui_bars/`, and a test loads it through directory discovery and renders it.
- `figures.plugin_dir` (advanced): where project-local figure modules are looked for.

### Changed
- fig2, fig12, fig13 and fig14 consume only the documented contract. They no longer
  import `_save` out of `fig2`, construct run-directory paths, call `cubes`/`render`/`mlp`
  directly, or read `cfg["execution"]["work_dir"]`. `stage_figures` dispatches through
  the registry instead of four hard-coded `if` branches with four different argument
  lists. The rendered output is unchanged - verified by regenerating all four figures
  from a finished run and comparing them pixel by pixel against the previous
  implementation.
- `PYMOL_RGB` moved from `figures/fig2.py` to `render.py`, next to the palettes it
  belongs to, and the matplotlib colour-bar ramps are now `figstyle.esp_colormap` /
  `figstyle.mlp_colormap`, reachable from any plugin as `ctx.esp_colormap()` /
  `ctx.mlp_colormap()`.

### Fixed
- `FigureContext.descriptor_row` / `property_row` return Python scalars. `df.iloc[0]`
  hands back `numpy.bool_`, for which `value is True` is False - the test Figure 2 uses
  to decide whether to print "minimum confirmed". The caption disappeared the moment the
  row stopped coming from `DataFrame.iterrows`, which is covered by a test now.
- fig12 no longer evaluates `int(permanent_charge or 0)` on a missing value. `NaN` is
  truthy, so that expression reached `int(nan)` and raised `ValueError` for any compound
  whose properties CSV left the column blank.
- fig2's "minimum after N restarts" branch rebound the loop variable `n` - the compound
  name - to the restart count. Harmless only because nothing read it afterwards.

- A pytest suite: 207 tests over the parsers, the config layer, executable discovery,
  the pKa model, input generation under `execution.dry_run` and figure rendering. It
  needs neither ORCA nor a network connection; tests that drive ORCA or PyMOL carry the
  `orca` / `pymol` markers and skip themselves when the program is absent.
- Test fixtures of genuine ORCA 6.1 output (aniline in water, opt+freq / property /
  cation / anion), trimmed to 19-82% of their original size by
  `tools/trim_orca_output.py`. `tests/fixtures/full_file_values.json` records what every
  parser returned for the untrimmed files, and a test compares the trimmed fixtures
  against it, so the trimming is verified rather than trusted.
- The accuracy claim for the SMARTS pKa model is now a parametrised test over 17
  reference compounds with their literature sources, not a sentence in the README.
  Warfarin is an `xfail`: its vinylogous acid is read as a phenol and comes out 5.0 log
  units high.
- GitHub Actions: the suite on Ubuntu and macOS across Python 3.10-3.13, a conda job
  that installs PyMOL so the rendering tests actually run, a ruff lint job, and a build
  job that checks the wheel with twine and runs the installed `dft` command.
- Provenance (`dftfig/provenance.py`), so every number and figure can be traced to the
  calculation that produced it:
  - `descriptors.csv` gains `dftfig_version`, `orca_version`, `orca_keywords_opt`,
    `orca_keywords_sp` and `config_sha`. The ORCA version and both keyword lines are
    read from the output files themselves, never by starting ORCA again.
  - `config_sha` is a 12-character hash of the resolved configuration, excluding what
    cannot change a number: the whole `render` and `figures` sections, plus
    `execution.work_dir`, `execution.scratch_dir`, `execution.orca_path`,
    `execution.nprocs`, `execution.maxcore_mb`, `execution.max_parallel_jobs`,
    `execution.resume` and `cubes.esp_nprocs`. The same chemistry run on a laptop and on
    a cluster hashes identically; a different functional, basis, solvation model,
    population scheme, grid, threshold or molecule set does not.
  - `runs/manifest.json`, written at the end of every run: versions, an ISO-8601 UTC
    timestamp, the platform, the resolved config, the `config_sha`, and the path, size
    and SHA-256 of every input, output, geometry, cube, table, PyMOL script and figure.
  - `dft verify` (`python -m dftfig verify`) re-checks that manifest against the disk and
    reports files that are missing, changed or unlisted. It exits 0 only when everything
    agrees, 1 on any disagreement and 2 when there is no manifest, so it can gate a
    publication script.
  - Figure 2's method stamp carries a second line with the dftfig version and the
    `config_sha`, which is what links a printed figure to a row of `descriptors.csv`.
- `parsers.program_version()` and `parsers.input_keyword_line()`: the ORCA version and the
  literal `!` keyword line, both read out of an existing output file.
- `tests/test_provenance.py` with a real ORCA 6.1.0 output as a fixture
  (`tests/fixtures/ANIL_water_sp.out`): hash stability under core-count changes, hash
  sensitivity to functional and basis, the manifest round-trip through `dft verify`, and
  the version parser.
- `dft doctor`: reports ORCA, PyMOL, physical and logical core counts, memory and
  Python packages, so a new user can diagnose their own machine before asking for help.
- Automatic discovery of ORCA and PyMOL (`dftfig/discover.py`). Checks `$ORCA_PATH`,
  `PATH` and the usual install locations, and remembers what it finds in
  `~/.config/dftfig/paths.yaml`. A candidate is accepted only if `orca_plot` and
  `orca_vpot` sit beside it, which rules out the GNOME Orca screen reader that
  occupies `/usr/bin/orca` on most Linux desktops.
- `LICENSE` (MIT) and `THIRD_PARTY.md` recording every dependency's licence and
  stating explicitly that ORCA is not redistributed.
- macOS and Windows branches for physical-core detection.

### Changed
- `execution.orca_path` now defaults to empty, meaning "search this machine", instead
  of an absolute path inside the original author's home directory.
- Packaging: the version has one source (`dftfig.__version__`); RDKit is declared as the
  dependency it has always been; classifiers, keywords, URLs and test extras added.
  `pip install dftfig` now produces a working installation.
- `install.sh` and `uninstall.sh` no longer contain hardcoded paths. The `dft` launcher
  resolves its own location through symlinks and finds a usable interpreter.
- Process cancellation goes through one `_kill_tree()` helper: process groups on POSIX,
  `taskkill /T` on Windows.
- The arrow-key menu is used only where termios exists; elsewhere every question falls
  back automatically to a numbered prompt.

### Fixed
- The advisory about plotting a LUMO with a diffuse basis checked `cubes.orbitals`
  against `frontier_pm1` and `all_valence`, which are not values the registry offers, so
  it was never issued for `homo_lumo_pm1` or `homo_lumo_pm2` - the two settings that plot
  the most weakly bound virtual orbitals.
- `properties.load_properties` wrote the `formula` column with `.at` before the column
  existed, which pandas 4 turns from a silent insertion into a KeyError.

### Removed
- `run_all.sh`, superseded by `dft run`.

---

<!-- Legacy pre-reset development history (predates the 0.x -> 1.0.0 versioning reset) -->

## [legacy-pre-reset 1.4.0]

### Fixed
- A failed ORCA job no longer ends the whole run with `OSError: File name too long`.
  `parsers._text()` used `Path(src).exists()` to tell a path from output text; a
  filename component may not exceed 255 bytes, so that call raised rather than
  returning False on a long output, and `error_message()` fed it exactly such a string.
- `execution.nprocs` above the physical core count is clamped on load, and a job that
  still hits Open MPI's "not enough slots available" is retried at the real count.
  Open MPI allocates one slot per physical core, not per hardware thread.

### Changed
- `property.basis_sp` defaults to `def2-TZVP` instead of `6-311++G(d,p)`. A neutral
  organic molecule has a negative electron affinity, so a diffuse basis describes its
  LUMO as a discretised continuum state: measured on benzene, phenol, aniline and
  toluene, `6-311++G(d,p)` gave LUMO energies of +1.11 to +1.21 eV and 9.4-10.8 eV gaps
  with detached lobes, against bound pi* LUMOs and 5.5-6.7 eV without diffuse functions.
  Added `ma-def2-TZVP` and `def2-TZVPD`, and an advisory when a diffuse basis is
  combined with a LUMO cube.
- The molecule table prints once per run rather than once per stage.

## [legacy-pre-reset 1.3.0]

### Changed
- Presets removed. `dft run` walks all ten pipeline steps and asks about every setting
  that applies, in execution order. The two figure-styling steps are offered as a single
  keep-or-change question. Parameters that cannot take effect are not asked about.

### Fixed
- `dft` menu "Settings" edited the registry defaults instead of the saved `config.yaml`.

## [legacy-pre-reset 1.2.0]

### Fixed
- The MEP is computed with serial `orca_vpot` by default. `orca_vpot_mpi` re-reads
  `<base>.SHARKINP.tmp`, which ORCA deletes on normal termination, so the parallel path
  worked only after a job that had crashed - producing an empty MEP row while the single
  point reported success.
- The saddle-point escape promotes the best attempt, not the last one.
- A mode smaller than `theory.saddle_small_mode_cm` is reported as a free internal
  rotation rather than a reaction saddle; no amount of further optimization removes one.
- Figure 12 uses one depiction scale across the row; Figure 13 captions are anchored to
  their grid cells; Figure 14 de-overlaps labels of compounds with identical TPSA.

## [legacy-pre-reset 1.1.1]

### Fixed
- The interactive menu used `tty.setraw`, which also clears `OPOST`, so newlines stopped
  carriage-returning and the display walked diagonally across the terminal. Now
  `tty.setcbreak`.
