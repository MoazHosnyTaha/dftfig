<p align="center">
  <img src="docs/assets/banner.png" alt="dftfig - automated DFT and figure pipeline for ORCA" width="100%">
</p>

# dftfig — automated DFT and figure pipeline for ORCA

[![tests](https://github.com/MoazHosnyTaha/dftfig/actions/workflows/tests.yml/badge.svg)](https://github.com/MoazHosnyTaha/dftfig/actions/workflows/tests.yml)
[![build](https://github.com/MoazHosnyTaha/dftfig/actions/workflows/build.yml/badge.svg)](https://github.com/MoazHosnyTaha/dftfig/actions/workflows/build.yml)
[![python](https://img.shields.io/badge/python-3.10--3.13-blue)](https://www.python.org)
[![license](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24472276.svg)](https://doi.org/10.5281/zenodo.24472276)

Give it structures; it gives you back the figures. dftfig drives ORCA through geometry
optimization, frequencies, a property single point and the N±1 single points, then renders
the result as publication-ready figures — with every parameter explained as you choose it,
and every number traceable to the calculation that produced it.

It exists because the gap between "the calculation finished" and "the figure is in the
manuscript" is usually a week of manual Avogadro, GaussView, PyMOL and Illustrator work
that nobody records, and that nobody can reproduce afterwards.

## Why dftfig

- **Structures in, figures out.** SDF, MOL, MOL2, PDB, XYZ, SMILES or CSV. Charge and multiplicity come from the
  formal charges, so cations, anions, zwitterions and neutrals run in one batch and one solvent loop.
- **Desktop-first, CLI when you need it.** `dft` opens the PySide6 Desktop Studio (6-stage workflow rail,
  7 curated medicinal-chemistry presets, Basic/Advanced explanations and cost estimates for all 147 parameters
  across 15 groups, live ORCA progress, interactive Data & MedChem tables, figure gallery, and built-in 3D QVF
  viewer for orbitals, MEP surfaces, spin density, Fukui colouring and normal modes). On a cluster or over SSH
  the same workflow runs headless.
- **Eleven stages, one command.** Optimization + frequencies, property single point, N±1 single points, cubes and
  electrostatic potential (plus quantitative Politzer–Murray surface ESP descriptors and σ-holes), optional TDDFT
  UV-Vis, GIAO ¹H/¹³C NMR, GOAT conformer ensembles with Boltzmann weighting, bioactive pose conformational strain,
  descriptors, MD/docking charge exports, figures and a Word/Markdown report.
- **It checks its own geometries.** Every optimization is followed by a frequency job. A saddle point is restarted
  automatically (displacement along the imaginary mode, then a finer grid and tighter convergence), the best
  attempt is kept, and a structure that is still not a minimum is stamped on the figure — never silently plotted.
- **Drug-discovery layer included.** HOMO/LUMO, ΔSCF IE/EA, conceptual-DFT indices, condensed Fukui functions
  (Hirshfeld, MBIS, CHELPG, RESP, Löwdin, Mulliken, Mayer), pKa (built-in SMARTS model or Uni-pKa/MolGpKa via
  pKasso), speciation, logD₇.₄, TPSA, CNS MPO and radical-Fukui labile sites; MORFEUS steric and shape descriptors.
- **Machine-learning ready tables.** `descriptors.csv` (one row per molecule × medium) and `atom_descriptors.csv`
  (one row per atom) carry every number behind the figures, plus a `warnings` column.
- **Honest figures.** Electrostatic-potential colour ranges are measured from the surfaces and shared across
  molecules; an unbound (positive) LUMO is labelled "not an excitation energy"; predicted values are labelled as
  predictions.
- **Verifiable.** `manifest.json` records dftfig commit, ORCA and library versions, the settings hash, every ORCA
  keyword line and a SHA-256 per file; `dft verify` re-checks them. `dft report` writes the methods paragraph and
  the citations of every method that was actually used.
- **Extensible.** A figure is a plugin: a `.py` file with `NAME`, `TITLE`, `REQUIRES` and `build(ctx)`.

## Install

Three pieces: the Python package, PyMOL for the 3D panels, and ORCA itself. The first two
come from one conda environment; ORCA you install separately.

**1. Clone the repository**

```bash
git clone https://github.com/MoazHosnyTaha/dftfig.git
cd dftfig
```

**2. Create the environment.** conda is recommended because it is the only way to get the
open-source PyMOL build:

```bash
conda env create -f environment.yml   # Python 3.11, RDKit, PyMOL, matplotlib, MORFEUS
conda activate dftfig
pip install -e .                      # puts the `dft` command on your PATH
```

`mamba env create -f environment.yml` does the same thing faster. Python 3.10 or newer is
required.

If you would rather use an environment you already have, install from the GitHub release
(dftfig is not on PyPI):

```bash
pip install "git+https://github.com/MoazHosnyTaha/dftfig.git@v1.2.0"
```

That brings RDKit and everything else — but not PyMOL, whose open-source build is not on
PyPI. Without it the 3D panels of `frontier_orbitals` and `lipophilicity` are skipped with a
message rather than failing; add it later with `conda install -c conda-forge pymol-open-source`.

To include the desktop graphical interface (`dft gui` / `dftfig-gui`), install the optional
`gui` extra:

```bash
pip install -e ".[gui]"      # in the clone; or, in any environment: pip install "PySide6>=6.6"
```

**3. Install ORCA.** It is not bundled and is not a Python dependency. ORCA is free for
academic use: register and download 6.x from the
[ORCA forum](https://orcaforum.kofo.mpg.de), then unpack it anywhere you like. dftfig
finds it by itself — it checks `$ORCA_PATH`, then your `PATH`, then the usual locations
(`~/orca*`, `/opt/orca*`, `/usr/local/orca*`, `/share/apps/orca*`) and remembers the
result in `~/.config/dftfig/paths.yaml`. A candidate only counts if `orca_plot` and
`orca_vpot` sit beside it, because on most Linux desktops `/usr/bin/orca` is the GNOME
**screen reader** and running that instead fails in a way that makes no sense. Set
`execution.orca_path` if you keep several ORCA versions.

**4. Optional: a trained pKa model (pKasso).** The speciation figure and the logD behind the CNS
MPO score need a pKa. By default dftfig predicts it from a SMARTS table (about ±1 log unit, nothing to
install). For a trained model — Uni-pKa or MolGpKa, through [pKasso](https://github.com/bindresearch/pkasso)
— run once:

```bash
dft install-pkasso
```

It builds a **private environment** (`~/.local/share/dftfig/pkasso` on Linux) with CPU PyTorch, pKasso and
Uni-pKa, then downloads the Uni-pKa checkpoint (about 570 MB, once). Nothing is installed into the
environment you run `dft` in, so the packages your other tools pin (RDKit, pandas, matplotlib) are left
alone. It is not part of the default install on purpose: pKasso pulls in PyTorch, and the Uni-pKa
checkpoint it distributes was trained on CC BY-NC 4.0 data, so using it is for non-commercial work.
Use it by setting `pka_source: pkasso` under `figures:` in `config.yaml`
([details](docs/methods.md#pka-from-a-trained-model-optional-pkasso)). If you would rather manage the
environment yourself: `pip install pkasso unipkainfer`, with CPU PyTorch installed first.
`dft install-pkasso --no-checkpoint` skips the download; `--cuda` keeps the GPU build of PyTorch.

**5. Check what your machine provides**

```bash
dft doctor
```

```
  OK  ORCA: /opt/orca_6_1_0/orca
      version 6.1.0
  OK  PyMOL: /home/you/miniconda3/envs/dftfig/bin/pymol
  OK  python packages: all present
  OK  steric descriptors: MORFEUS present
  OK  pKa from pKasso (optional): pKasso 0.6.5 (unipka, unipkainfer 0.3.1) at /home/you/.local/share/dftfig/pkasso/bin/pkasso
```

The pKasso line is optional. Without it you get a `!` line saying how to install it, and everything
else works with the built-in pKa model.

Linux and macOS are tested. Windows is expected to work and is not in the tested matrix:
the arrow-key menus need termios, so there every question falls back automatically to a
numbered prompt that takes the same answers. More detail in
[docs/usage.md](docs/usage.md#installing).

## Try it first — no ORCA needed

```bash
dft demo
```

A finished calculation ships with the package, so you can see every figure and both
descriptor tables in about half a minute without installing ORCA or waiting on a single
SCF cycle. Steps 3 to 5 above are not needed for this.

What is bundled is a real run, not a mock: aniline and phenol at B3LYP-D3BJ/def2-SVP with
a def2-TZVP property single point in CPCM water, with the genuine ORCA outputs and the
real cubes that calculation produced. `dft demo` unpacks them into `./dftfig-demo` and
runs the two stages that need no quantum chemistry — descriptors and figures — against
them, exactly as it would on your own compounds.

The pair is chosen rather than arbitrary. Aniline is a base and phenol is an acid, so the
speciation figure shows one curve rising and one falling on the same pH axis, and the
electrostatic potential panels share a single colour scale across both molecules. The
config that produced it is left in `dftfig-demo/config.yaml`: change something and re-run
`dft figures -c dftfig-demo/config.yaml` to see what that setting does, still without
ORCA.

## Run (Desktop GUI — recommended)

Running `dft` (or `dftfig` / `dftfig-gui`) opens the **Desktop Studio** automatically whenever
PySide6 and a graphical display are available:

```bash
dft                            # opens the Desktop GUI (falls back to CLI on headless servers)
dft install-desktop            # optional (Linux): add dftfig app shortcut + SVG icon to your app menu
dft install-desktop --desktop  # optional (Linux): also place a clickable launcher on ~/Desktop
```

Inside the redesigned **Desktop Studio** you move cleanly through six workspace views:
**1. Project & Molecules** (drag-and-drop ligands or paste SMILES with 2D RDKit cards and a live
non-blocking `molecules.protonation_ph` preview), **2. Workflow & Presets** (7 one-click medicinal-chemistry
recipes with live job/RAM/disk estimates and Undo), **3. Parameters** (Basic/Advanced and Modified filters
with search across all **147 parameters** in **15 groups**), **4. Run & Monitor** (live stage stepper and
searchable ORCA logs), **5. Results** (Figures Gallery for all **9 built-in figures**, sortable Data & MedChem
tables for descriptors, pose strain, atom reactivity and NMR, the built-in **3D QVF Viewer**, and one-click
MD/docking charge export, Markdown/Word reports, and SHA-256 manifest verification), and
**6. Diagnostics & Guide** (toolchain checks, one-click Linux desktop icon installer, and the built-in
DFT Method Primer). Switch between **Dark (Calm)** and **Light (Clean)** themes anytime (`Ctrl+T`).

**Structures are the only required input.** Charge and multiplicity come from the formal
charges in each file, so neutrals, cations and anions run together in one batch. MW, TPSA,
HBD, clogP, pKa, logD and the CNS MPO score are all derived from the connection table (pKa from a
SMARTS table, or from a trained model if you install the optional pKasso) — you
supply nothing but the molecules. Measured values override the predictions if you have them.

## HPC / Batch CLI (Headless & Scripting)

On university clusters, SSH sessions, or SLURM jobs without a display, every workflow runs cleanly
from the command line:

```bash
mkdir my_project && cd my_project
dft init                       # scaffolds config.yaml, molecules/ and data/
cp /path/to/ligands/* molecules/   # SDF, MOL, MOL2, PDB, XYZ, .smi or .csv
dft run                        # guided setup + full ORCA run (no questions if stages named)
dft run opt sp                 # run selected stages non-interactively
```

## What comes out

| figure | shows |
|---|---|
| `frontier_orbitals` | optimized geometry with the minimum check, HOMO and LUMO with the gap, electrostatic potential on the electron density |
| `speciation` | every ionizable centre annotated, and net charge across pH 0–14 |
| `lipophilicity` | per-atom Crippen logP painted on the molecular surface |
| `mpo_metabolism` | logD against TPSA with the CNS MPO score, plus sites of metabolism from the radical Fukui index |
| `nmr_spectrum` | ¹H and ¹³C NMR spectra from GIAO shifts against computed TMS (`nmr.enabled`, `nmr.nuclei: H / C / H,C`, off by default); emits `nmr_13c_spectrum.png` when ¹³C is included and writes `nmr_spectra.csv` |
| `uv_spectrum` | UV-Vis spectra from the TDDFT excitations of `uvvis.enabled` (off by default); also writes `uv_spectra.csv` |
| `ir_spectrum` | harmonic IR spectra from the frequency job already run (off by default; add it to `figures.which`); also writes `ir_peaks.csv` and `ir_spectra.csv` |
| `spin_density` | Löwdin (or Mulliken fallback) atomic spin populations (α − β) mapped on open-shell structures with ⟨S²⟩ annotations (off by default; add it to `figures.which`) |
| `covalent_reactivity` | heavy-atom maps of local electrophilicity ω<sub>k</sub><sup>+</sup> (eV) and the dual descriptor Δf<sub>k</sub> = f<sub>k</sub><sup>+</sup> − f<sub>k</sub><sup>−</sup> for covalent warhead triage (off by default; add it to `figures.which`) |

Plus two descriptor tables and a manifest:

| file | contents |
|---|---|
| `descriptors.csv` | one row per molecule × medium: every number behind the figures, a `warnings` column, and the whole-molecule descriptor set — electronic (IE, EA, χ, μ, η, ω, thermochemistry) beside steric and shape (SASA, dispersion P<sub>int</sub>, the inertial shape indices) |
| `atom_descriptors.csv` | one row per atom: condensed Fukui functions and charges beside per-atom SASA, dispersion, buried volume and pyramidalization — a feature matrix ready for a QSAR or machine-learning model |
| `manifest.json` | versions, settings hash and a SHA-256 per file, which `dft verify` checks against what is on disk |

The steric descriptors come from [MORFEUS](https://github.com/digital-chemistry-laboratory/morfeus)
and RDKit, computed on the geometry ORCA already optimized — no extra quantum chemistry
and no external program. They describe that one optimized conformer, not a
Boltzmann-weighted ensemble. Set `property.sterics: false` to skip them.

## What the figures look like (benchmark runs, unedited)

Every image below is the output of the benchmark projects described in the next section, produced by dftfig and
not edited afterwards. Every number on the panels was parsed from the ORCA outputs; the footer stamps the method,
the dftfig version and the settings hash. Suite 1 uses eight approved drugs (acetaminophen, caffeine, diazepam,
fluoxetine, ibuprofen, lidocaine, metformin, propranolol) at r2SCAN-3c // ωB97X-D4/def2-TZVP in SMD water.

**Frontier orbitals and electrostatic potential.** Optimized geometry with the minimum check (acetaminophen and
caffeine started as saddle points and were repaired by one automatic restart each), HOMO and LUMO, and V(r) on
the 0.0004 a.u. density isosurface on a colour scale shared by all eight molecules.

![Frontier orbitals and MEP of eight approved drugs](docs/assets/bench_frontier_orbitals.png)

**Ionizable centres and net charge against pH**, here with pKa values from the optional trained model (pKasso,
Uni-pKa), labelled as predictions.

![Speciation of eight approved drugs](docs/assets/bench_speciation.png)

**Lipophilicity painted on the molecular surface** (per-atom Crippen contributions), with TPSA and clogP.

![Molecular lipophilicity potential](docs/assets/bench_lipophilicity.png)

**CNS MPO space and radical-Fukui labile sites.** clogD₇.₄ against TPSA coloured by CNS MPO score, and the
atom-condensed radical Fukui index f⁰ on each structure. These are reactivity indices, not CYP predictions.

![CNS MPO and Fukui labile sites](docs/assets/bench_mpo_metabolism.png)

**Spectroscopy from the same run.** Harmonic IR spectra come free from the frequency jobs already run for the
minimum check (r2SCAN-3c, unscaled):

![Harmonic IR spectra of eight approved drugs](docs/assets/bench_ir_spectra.png)

TDDFT UV-Vis spectra (ωB97X-D4/def2-TZVP, 10 states, SMD water), with oscillator strengths as sticks:

![TDDFT UV-Vis spectra of eight approved drugs](docs/assets/bench_uv_spectra.png)

GIAO ¹H NMR spectra (PBE0/pcSseg-2) referenced to TMS computed at the same level; dashed lines mark exchangeable
OH/NH protons:

![GIAO 1H NMR spectra of eight approved drugs](docs/assets/bench_nmr_spectra.png)

**Mixed charges in one batch.** Benzoate (−1), choline (+1), ethanol (0) and glycine (zwitterion) run together
from their formal charges in SMD water, at ma-def2 basis sets; glycine stayed zwitterionic.

![Mixed-charge batch](docs/assets/bench_mixed_charges_mep.png)

## Commands

```
dft                 open Desktop GUI (or guided CLI on headless servers)
dft gui             explicitly launch the PySide6 desktop GUI (optional [gui] extra)
dftfig-gui          direct desktop GUI launcher
dft install-desktop add (or --uninstall) a Linux application-menu shortcut
dft run             walk the settings, then run everything
dft run opt sp      named stages only, no questions
dft doctor          what this machine provides
dft install-pkasso  optional trained pKa model, in a private environment
dft status          what is done, missing, or not a minimum
dft validate        check settings against this machine
dft params [KEY]    the parameter reference
dft verify          confirm the results match the manifest
dft run ensemble    with ensemble.enabled: GOAT conformers, DFT re-optimization, Boltzmann-weighted descriptors
dft run strain      with strain.enabled: docked/crystal 3D pose conformational strain and heavy-atom RMSD
dft export-charges  export exact integer-conserved DFT partial charges (.mol2, .pqr, .sdf) for MD and docking
dft qvf             one .qvf archive per molecule for vibe-view (needs the QVF writer, see docs/usage.md)
dft report          write runs/report.docx (or --format md): methods paragraph, tables, figures, warnings
```

## Benchmarks & validation

Five suites, thirteen projects, run with ORCA 6.1.0 on one laptop (Intel Core i5-12450HX, 6 cores per job).
Scripts, configurations, reference data and analyzers are in [benchmarks/](benchmarks/); the full archive
(inputs, ORCA outputs, figures, manifests) is on Zenodo, [10.5281/zenodo.25299409](https://doi.org/10.5281/zenodo.25299409).
All **2,122 files** recorded in the thirteen manifests re-hash to the recorded SHA-256 values.

The numbers below are from Suites 1 to 3 (eight projects, commit `c4f93ed`; later commits do not change
them).

![Validation against NIST ionization energies, CCCBDB dipoles and Fulmer 1H shifts](docs/assets/bench_validation_nist_nmr.png)

**Ionization energies and dipoles (gas phase, n = 6: benzene, phenol, aniline, fluorobenzene, pyridine, acetone).**
Reference IEs from the NIST WebBook, dipoles from CCCBDB.

| Level (optimization // property) | ΔSCF IE MAE (eV) | Koopmans IE MAE (eV) | Dipole MAE (D) | ORCA time per molecule (s) |
|---|---|---|---|---|
| r2SCAN-3c // ωB97X-D4/def2-TZVP | 0.20 | 0.26 | 0.072 | 172 |
| B3LYP-D3(BJ)/def2-SVP // def2-TZVP | 0.18 | 2.38 | 0.096 | 167 |
| **ωB97X-D4/def2-SVP // def2-TZVP (default)** | **0.18** | **0.23** | **0.084** | 214 |
| ωB97X-D4/def2-SVP // 6-311++G(d,p) | 0.21 | 0.28 | 0.120 | 284 |

ΔSCF IEs are equally good for all four levels. Only the range-separated hybrid also makes the HOMO eigenvalue a
usable IE (B3LYP's Koopmans error is 2.4 eV). n = 6 is a sanity check, not a functional benchmark.

**¹H NMR in CDCl₃ (8 solvents, 11 resonances, Fulmer et al. 2010).** GIAO PBE0/pcSseg-2 on ωB97X-D4/def2-SVP
geometries, SMD chloroform: MAE 0.11 ppm, RMSE 0.18 ppm, largest error 0.48 ppm (benzene). No scaling or fitting.

**Robustness.** 48 ordinary optimizations across Suites 1 to 3: 3 first converged to saddle points and all 3
reached minima after one automatic restart. Two deliberate transition-state inputs were also repaired: planar NH₃
(−831.9 cm⁻¹ → pyramidal minimum) and eclipsed ethane (−301.2 cm⁻¹ → staggered minimum). All 50 final structures
are minima. Over all five suites, 93 frequency-checked optimizations (91 from ordinary structures, 5 of them first
at saddle points, plus the 2 transition-state inputs) all ended at minima.

**Approved-drug showcase.** 8 drugs, 52 ORCA jobs, about 6 h of wall time on the laptop, all seven closed-shell figure types
and the report produced without manual steps.

**Structure-only properties (12 drugs with measured values).** Built-in SMARTS pKa: MAE 0.67 on 11/12 centres
(MAE 1.36 on the 4 centres not used to set the table). Uni-pKa via pKasso: MAE 0.21. Crippen logP: MAE 0.62.

**Suites 4 and 5 (dftfig 1.1.0).** Suite 4 compares GOAT conformer ensembles (Boltzmann-averaged ¹H shifts)
with the single default structure for three flexible drugs and a rigid control. Suite 5 covers iodine and
bromine compounds with def2 effective core potentials, five radicals (UKS, ⟨S²⟩ and stability checks, spin
density), cluster-continuum ¹H NMR with four explicit DMSO molecules, and a smoke test on four metal complexes
(no accuracy claim). Two of the five solvent clusters (ethanol, pyrrole) did not converge in the archived run
and were continued by hand; dftfig now continues such runs automatically. Results and caveats:
[Suite 4](benchmarks/04_conformer_ensembles/README_suite4.md), [Suite 5](benchmarks/05_beyond_closed_shell/README_suite5.md).

## Documentation

| | |
|---|---|
| [Usage](docs/usage.md) | installing, the ten setting steps, stages, inputs, runtimes |
| [Methods](docs/methods.md) | which choices matter, how pKa and logD are derived, what is checked, what it cannot do |
| [Writing a figure](docs/writing-a-figure.md) | the plugin API, with a worked example |
| [Parameter reference](docs/parameter_reference.md) | all 147 parameters across 15 groups |
| [Troubleshooting](docs/troubleshooting.md) | symptoms and fixes |

## Extending

Figures are plugins. Drop a `.py` file into `./dft_figures` declaring `NAME`, `TITLE`,
`REQUIRES` and `build(ctx)`, and it appears in `figures.which` — no install, no edit to
dftfig. The nine built-ins are the reference implementations;
[examples/fukui_bars](examples/fukui_bars/) is a complete one in 59 lines.

## Known limits

Built for closed-shell organic molecules, with these extensions since 1.1.0 (see
[docs/methods.md](docs/methods.md#beyond-closed-shell-organics)):
elements beyond Kr with def2 effective core potentials (lanthanides are not supported);
open-shell molecules with unrestricted DFT, <S^2> checks and a spin-density figure (no NMR,
pKa or logD for them); explicit microsolvation for exchangeable-proton NMR
(`nmr.explicit_solvent`); and experimental support for transition-metal complexes (3D input,
charge and spin set per molecule, xTB pre-optimization, no drug-property layer).

TDDFT (`uvvis.enabled`) computes vertical singlet excitations without vibronic structure, and
GIAO NMR (`nmr.enabled`) averages topologically equivalent nuclei without spin-spin coupling.
Implicit solvation does not describe hydrogen bonding to the solvent unless
`nmr.explicit_solvent` is used. A single conformer is computed unless the GOAT ensemble stage
is enabled. The default pKa model is SMARTS class averages (about ±1 log unit, validated against
17 reference compounds in `tests/test_pka.py`, with one documented failure);
`figures.pka_source: pkasso` uses a trained model instead (optional install, see
docs/methods.md for the licence note). Permeability, clearance and protein binding have no
structural estimate — supply them or the panels say so.

## Citing dftfig

Each release is archived on Zenodo. The concept DOI
[10.5281/zenodo.24472276](https://doi.org/10.5281/zenodo.24472276) always resolves to the latest
version; 1.1.0 is [10.5281/zenodo.25299534](https://doi.org/10.5281/zenodo.25299534). Cite the
version you ran:

```bibtex
@software{hassanein_dftfig_2026,
  author    = {Hassanein, Moaz H. T.},
  title     = {{dftfig}: an automated ORCA DFT and figure pipeline for molecular structures},
  version   = {1.2.0},
  year      = {2026},
  doi       = {10.5281/zenodo.24472276},
  url       = {https://github.com/MoazHosnyTaha/dftfig},
  note      = {ORCID 0009-0001-1389-9305}
}
```

Use the version you actually ran — `dft --version`, or read it from `descriptors.csv` or
the figure stamp. **Also cite what did the work:** dftfig orchestrates other people's
software and computes nothing itself, so cite **ORCA** (the version in your
`descriptors.csv`), **RDKit**, **PyMOL** if you show the 3D panels, and **MORFEUS** if
you report the steric descriptors.

## Contributing

Issues and questions: <https://github.com/MoazHosnyTaha/dftfig/issues> — usage questions
welcome, not only bugs. Please include the output of `dft doctor`. See
[CONTRIBUTING.md](CONTRIBUTING.md); contributors are expected to follow the
[Code of Conduct](CODE_OF_CONDUCT.md).

Maintainer: Moaz H. T. Hassanein, Department of Pharmaceutical Chemistry, Faculty of
Pharmacy, Sinai University — Kantara Branch, Ismailia, Egypt.
<moaz.hassanein@su.edu.eg> · [ORCID 0009-0001-1389-9305](https://orcid.org/0009-0001-1389-9305)

MIT licensed — see [LICENSE](LICENSE) and [THIRD_PARTY.md](THIRD_PARTY.md).
