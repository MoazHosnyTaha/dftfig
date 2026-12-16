# dftfig Manuscript Benchmark Suite

Reproducible 5-part benchmark campaign for **dftfig**, covering pharmaceutical/medicinal-chemistry workflows, DFT method accuracy vs. experimental NIST & $^{1}\text{H}$ NMR data, runtime scaling, and robustness on mixed charge states and transition-state saddle points, conformer ensembles, and chemistry beyond closed-shell organics (heavy elements, radicals, explicit solvation, metals).

## Overview of the 5 Suites

### Suite 1 — `01_fda_drug_showcase` (8 FDA-Approved Drugs, All 7 Figure Types)
- **Compounds (8):** `Acetaminophen`, `Caffeine`, `Ibuprofen`, `Metformin`, `Lidocaine`, `Propranolol`, `Diazepam`, `Fluoxetine` (spanning neutral, weak acid, weak base, strong biguanide base, chlorinated and trifluoromethylated CNS & peripheral drugs).
- **Level of theory:** `r2SCAN-3c` (`opt + freq`) // `wB97X-D4/def2-TZVP` (`property` + frozen `N±1` Hirshfeld Fukui + TD-DFT UV-Vis + GIAO `PBE0/pcSseg-2` $^{1}\text{H}$ NMR) in `SMD water`.
- **Outputs:** All 7 publication figures (`frontier_orbitals`, `speciation`, `lipophilicity`, `mpo_metabolism`, `ir_spectrum`, `uv_spectrum`, `nmr_spectrum`), `descriptors.csv`, `atom_descriptors.csv`, `.qvf` 3D archives, Markdown + Word `.docx` reports, and SHA-256 `manifest.json` verification.

### Suite 2 — `02_method_accuracy_speed` (Method Accuracy, Speed & Spectroscopy Validation)
- **2A — `2a_nist_ie_dipole_tiers` (Gas-Phase NIST WebBook Vertical IE & CCCBDB Dipole Moments):**
  - **Compounds (6):** `Benzene`, `Phenol`, `Aniline`, `Fluorobenzene`, `Pyridine`, `Acetone` (`reference_nist.csv`).
  - **4 Method Tiers Compared:**
    1. `tier1_r2scan3c_sp_wb97xd4`: `r2SCAN-3c` opt+freq // `wB97X-D4/def2-TZVP` SP
    2. `tier2_b3lyp_d3bj`: `B3LYP D3BJ/def2-SVP` opt+freq // `B3LYP D3BJ/def2-TZVP` SP
    3. `tier3_wb97xd4`: `wB97X-D4/def2-SVP` opt+freq // `wB97X-D4/def2-TZVP` SP
    4. `tier4_diffuse_6311ppgdp`: `wB97X-D4/def2-SVP` opt+freq // `wB97X-D4/6-311++G(d,p)` SP (quantifies the unbound positive-energy continuum LUMO artifact on neutral aromatics vs. bound $\pi^*$ LUMOs at `def2-TZVP`).
- **2B — `2b_nmr_1h_cdcl3_fulmer2010` ($^{1}\text{H}$ NMR GIAO Validation in $\text{CDCl}_3$):**
  - **Compounds (8, 11 proton environments spanning 1.85–8.02 ppm):** `Acetonitrile`, `Acetone`, `Dioxane`, `Nitromethane`, `Dichloromethane`, `Benzene`, `THF`, `DMF` in `SMD chloroform` (`wB97X-D4/def2-SVP` opt // GIAO `PBE0/pcSseg-2` vs. TMS), evaluated against Fulmer et al. (*Organometallics* **2010**, *29*, 2176; `reference_nmr_1h.csv`).

### Suite 3 — `03_robustness_stress_test` (Edge Cases & Self-Healing)
- **3A — `3a_mixed_charges_multisolvent`:** Runs `+1` (`Choline_cation`), `0` (`Ethanol_neutral`), `-1` (`Benzoate_anion`), and `+1/-1` (`Glycine_zwitterion`) together in **one batch** (`molecules.charge_mode: auto`) across `SMD water` and `1-octanol` at `wB97X-D4/ma-def2-SVP // ma-def2-TZVP` with `render.esp_scale: auto_shared`.
- **3B — `3b_saddle_point_recovery`:** Starts from exact $D_{3h}$ planar `Ammonia_planar` and exact $D_{3h}$ eclipsed `Ethane_eclipsed` first-order transition states, demonstrating automatic imaginary-mode detection, normal-mode displacement restart, convergence to verified minima (`n_imaginary = 0`), and `saddle_history.csv` audit logging.

### Suite 4 — `04_conformer_ensembles` (GOAT Conformer Ensembles)
- **4A — `4a_ensemble_nmr_cdcl3`:** `Ibuprofen`, `Lidocaine`, `Propranolol` (flexible) and `Caffeine` (rigid control); GOAT/xTB search → DFT re-optimization → Boltzmann-averaged $^{1}\text{H}$ NMR in `SMD chloroform`, compared with the single-structure answer against 24 assigned proton groups.
- **Files:** configs, input SDFs, reference shifts, `run_suite4.sh`, `analyze_suite4.py`; see [`04_conformer_ensembles/README_suite4.md`](04_conformer_ensembles/README_suite4.md).

### Suite 5 — `05_beyond_closed_shell` (Heavy Elements, Radicals, Cluster-Continuum NMR, Metals; dftfig ≥ 1.1.0)
- **5A** heavy halogens with def2 ECPs, **5B** open-shell radicals, **5C** cluster-continuum $^{1}\text{H}$ NMR in DMSO (ORCA SOLVATOR), **5D** metal complexes (smoke test, no accuracy claim).
- **Files:** configs, 5D input structures, reference data, `run_suite5.sh`, `analyze_suite5.py`; see [`05_beyond_closed_shell/README_suite5.md`](05_beyond_closed_shell/README_suite5.md).

---

## How to Run

### 1. One-Command Batch Execution (Resumable)
```bash
cd ~/Desktop/DFTFIG_Paper/benchmarks

# Quick pre-flight check (no ORCA compute):
./run_benchmarks.sh --dry-run

# Run Suites 1-3 + compile manuscript tables & 600-DPI summary plots:
./run_benchmarks.sh

# Or run one suite at a time (resume=true skips already finished jobs):
./run_benchmarks.sh --suite 1
./run_benchmarks.sh --suite 2
./run_benchmarks.sh --suite 3

# Rebuild manuscript tables & plots anytime:
./run_benchmarks.sh --analyze-only
```

### 2. Inspecting Any Benchmark Project in the Desktop GUI
Every benchmark subfolder is a standard `dftfig` project — open any of them in the Desktop GUI:
```bash
dft -c ~/Desktop/DFTFIG_Paper/benchmarks/01_fda_drug_showcase/config.yaml
```
Inside **Results & Figures**, you can zoom the rendered figures, inspect `descriptors.csv`, verify `manifest.json`, and explore the interactive **3D QVF Viewer**.

### 3. Re-Scaffolding From Scratch
```bash
python benchmarks/setup_benchmarks.py --dest /path/to/benchmarks --nprocs 6 --maxcore-mb 500
```
