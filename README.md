<p align="center">
  <img src="docs/assets/banner.png" alt="dftfig - automated DFT and figure pipeline for ORCA" width="100%">
</p>

# dftfig — automated DFT and figure pipeline for ORCA

[![tests](https://github.com/MoazHosnyTaha/dftfig/actions/workflows/tests.yml/badge.svg)](https://github.com/MoazHosnyTaha/dftfig/actions/workflows/tests.yml)
[![build](https://github.com/MoazHosnyTaha/dftfig/actions/workflows/build.yml/badge.svg)](https://github.com/MoazHosnyTaha/dftfig/actions/workflows/build.yml)
[![python](https://img.shields.io/badge/python-3.10--3.13-blue)](https://www.python.org)
[![license](https://img.shields.io/badge/license-MIT-green)](LICENSE)

Give it structures; it gives you back the figures. dftfig drives ORCA through geometry
optimization, frequencies, a property single point and the N±1 single points, then renders
the result as publication-ready figures — with every parameter explained as you choose it,
and every number traceable to the calculation that produced it.

It exists because the gap between "the calculation finished" and "the figure is in the
manuscript" is usually a week of manual Avogadro, GaussView, PyMOL and Illustrator work
that nobody records, and that nobody can reproduce afterwards.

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

If you would rather use an environment you already have, `pip install dftfig` brings RDKit
and everything else — but not PyMOL, whose open-source build is not on PyPI. Without it
the 3D panels of `frontier_orbitals` and `lipophilicity` are skipped with a message rather
than failing; add it later with `conda install -c conda-forge pymol-open-source`.

To include the desktop graphical interface (`dft gui` / `dftfig-gui`), install the optional
`gui` extra:

```bash
pip install "dftfig[gui]"    # or: pip install -e ".[gui]"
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
dft                    # opens the Desktop GUI (falls back to CLI on headless servers)
dft install-desktop    # optional (Linux): add dftfig app shortcut + icon to your app menu
```

Inside the GUI you can browse the built-in **Guide & DFT Primer** (covering drug-discovery
applications, workflow steps, `theory.functional`, `theory.dispersion`, and basis sets),
switch between **Dark (Calm)** and **Light (Clean)** themes (`Ctrl+T`), drag-and-drop ligands or
paste SMILES with live 2D RDKit previews, adjust every parameter with explanations and cost
estimates, run or stop ORCA stages live, zoom rendered figures, inspect exported `.qvf`
compounds interactively in the built-in **3D QVF Viewer** (HOMO/LUMO lobes, MEP surfaces,
Fukui/charge coloring, and vibrational modes), verify SHA-256 manifests, and export
Markdown/Word reports or QVF (`.qvf`) 3D archives.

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
| `nmr_spectrum` | 1H NMR spectra from GIAO shifts against computed TMS (`nmr.enabled`, off by default); also writes `nmr_spectra.csv` |
| `uv_spectrum` | UV-Vis spectra from the TDDFT excitations of `uvvis.enabled` (off by default); also writes `uv_spectra.csv` |
| `ir_spectrum` | harmonic IR spectra from the frequency job already run (off by default; add it to `figures.which`); also writes `ir_peaks.csv` and `ir_spectra.csv` |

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

## What the figures look like

Erlotinib and sorafenib, straight from their PubChem conformer SDFs, at
r2SCAN-3c/def2-TZVP in SMD water. Nothing was edited afterwards; every number on these
panels was parsed from the ORCA outputs, and the footnote carries the dftfig version and
a hash of the settings that produced them.

![Optimized geometries, frontier orbitals and the electrostatic potential of erlotinib and sorafenib](docs/assets/example_frontier_orbitals.png)

Geometry with the imaginary-frequency check, HOMO and LUMO with the gap
(3.159 and 3.307 eV), and V(r) on the 0.0004 a.u. density isosurface. The colour scale is
measured from the surfaces themselves and shared by both molecules, so the two panels can
be compared.

![Ionizable centres and net charge against pH](docs/assets/example_speciation.png)

Hydrogen-bond donors and acceptors marked on the 2D structure, the predicted pKa on the
site it belongs to, and net charge across pH 0–14.

![Crippen lipophilicity painted on the molecular surface](docs/assets/example_lipophilicity.png)

Per-atom logP contributions on the molecular surface, with TPSA and clogP beneath each.

![CNS MPO space and predicted sites of metabolism](docs/assets/example_mpo_metabolism.png)

logD against TPSA inside the CNS MPO desirable box, bubble area scaled by predicted
permeability, and the most labile position from the radical Fukui index.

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
dft qvf             one .qvf archive per molecule for vibe-view (needs the QVF writer, see docs/usage.md)
dft report          write runs/report.docx (or --format md): methods paragraph, tables, figures, warnings
```

## Benchmarks & Validation (v1.0.0)

Reproducible 3-part benchmark scripts and post-run analyzers live in [benchmarks/](benchmarks/):

- **8 FDA-Approved Drugs Showcase (`r2SCAN-3c // wB97X-D4/def2-TZVP`, `SMD water`):** 8/8 converged to verified minima (including automatic 1-restart saddle recovery on `Acetaminophen` and `Caffeine`), generating all 7 figure types, `pKasso` speciation/CNS MPO, MORFEUS sterics, and `.qvf` 3D archives.
- **NIST WebBook Vertical IE & CCCBDB Dipoles (`N = 6`):** `r2SCAN-3c // wB97X-D4/def2-TZVP` achieved dipole MAE = `0.072 D` ($R^2 = 0.996$) and $\Delta$-SCF IE MAE = `0.199 eV` while running ~20% faster than full `wB97X-D4/def2-SVP` and 39% faster than `wB97X-D4/def2-SVP // 6-311++G(d,p)`.
- **Solution-Phase GIAO $^1$H NMR in $\text{CDCl}_3$ (`PBE0/pcSseg-2` vs. Fulmer et al. 2010, `N = 11`):** MAE = `0.114 ppm`, RMSE = `0.182 ppm`, $R^2 = 0.9960$.
- **Robustness:** Single-batch mixed formal charges (`+1`, `0`, `-1`, zwitterion) across `SMD water` and `1-octanol`, plus automatic 1-restart recovery from exact $D_{3h}$ planar `NH3` (`-831.89 cm^-1`) and eclipsed `C2H6` (`-301.21 cm^-1`) transition states.

## Documentation

| | |
|---|---|
| [Usage](docs/usage.md) | installing, the ten setting steps, stages, inputs, runtimes |
| [Methods](docs/methods.md) | which choices matter, how pKa and logD are derived, what is checked, what it cannot do |
| [Writing a figure](docs/writing-a-figure.md) | the plugin API, with a worked example |
| [Parameter reference](docs/parameter_reference.md) | all 128 parameters |
| [Troubleshooting](docs/troubleshooting.md) | symptoms and fixes |

## Extending

Figures are plugins. Drop a `.py` file into `./dft_figures` declaring `NAME`, `TITLE`,
`REQUIRES` and `build(ctx)`, and it appears in `figures.which` — no install, no edit to
dftfig. The seven built-ins are the reference implementations;
[examples/fukui_bars](examples/fukui_bars/) is a complete one in 59 lines.

## Known limits

Closed-shell organics. No ECPs or transition metals; TDDFT (`uvvis.enabled`) computes vertical
singlet excitations without vibronic structure, and GIAO NMR (`nmr.enabled`) averages
topologically equivalent nuclei without spin-spin coupling (exchangeable OH/NH/SH shifts are
flagged because implicit solvation does not model explicit hydrogen bonding). The default pKa model is
SMARTS class averages (about ±1 log unit, validated against 17 reference compounds in
`tests/test_pka.py`, with one documented failure); `figures.pka_source: pkasso` uses a trained
model instead (optional install, see docs/methods.md for the licence note). Permeability, clearance and protein
binding have no structural estimate — supply them or the panels say so.

## Citing dftfig

dftfig is research software under active development. An archived release with a DOI will
be added when the accompanying paper is published; until then, cite the version you ran:

```bibtex
@software{hassanein_dftfig_2026,
  author    = {Hassanein, Moaz H. T.},
  title     = {{dftfig}: an automated ORCA DFT and figure pipeline for molecular structures},
  version   = {1.0.0},
  year      = {2026},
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
