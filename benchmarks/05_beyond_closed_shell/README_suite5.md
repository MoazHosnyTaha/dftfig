# Suite 5 — beyond closed-shell organics

Benchmarks for the beyond-closed-shell code of dftfig 1.1.0: heavy elements with effective core
potentials, radicals, cluster-continuum NMR and metals.

| project | what it tests | molecules | reference |
|---|---|---|---|
| 5a_heavy_halogens_ecp | def2-ECP electron count (HOMO cube, NEL check), def2 substitute for pcSseg-2 on iodine, ΔSCF IE and dipole | CH3I, PhI, CH3Br, PhBr (Br = no-ECP control) | NIST WebBook IE (evaluated); CCCBDB experimental dipoles |
| 5b_open_shell_radicals | spin state from the structure (O2 triplet), UKS, <S²>, stability check, spin-density figure, ΔSCF IE | O2, NO, NO2, CH3•, TEMPO | NIST WebBook IE; CCCBDB dipoles |
| 5c_microsolvation_nmr_dmso | cluster-continuum ¹H NMR (4 explicit DMSO, ORCA SOLVATOR) vs implicit SMD, exchangeable OH/NH vs C–H | water, methanol, ethanol, tert-butanol, pyrrole | Fulmer et al. 2010, (CD3)2SO column |
| 5d_metals_experimental | smoke test only: xTB pre-optimization, per-molecule spin, completion, minima, <S²>, geometry | ZnCl2, CuCl2 (doublet), cisplatin, ferrocene | none — no accuracy claim |

Levels: 5a/5b ωB97X-D4/def2-SVP opt+freq // def2-TZVP (= Suite 2a tier 3), gas phase;
5c as Suite 2b (GIAO PBE0/pcSseg-2), SMD DMSO; 5d r2SCAN-3c // ωB97X-D4/def2-TZVP, gas phase.

The configs are the ones of the archived run (same `config_sha` per project); only
`execution.orca_path` and `render.pymol_path` are blank, so dftfig finds ORCA and PyMOL itself.
5a–5c build their structures from the SMILES in `config.yaml`; 5d reads `input_xyz/`.

## Run
Needs dftfig >= 1.1.0 and ORCA 6.x. Copy this folder somewhere outside the repository, then:
```bash
./run_suite5.sh --dry-run     # seconds: validates, writes inputs
./run_suite5.sh               # all four; or --only 5a / 5b / 5c / 5d
./run_suite5.sh --analyze-only
```
The script refuses to start if the dftfig it imports lacks the beyond-closed-shell code.
`DFTFIG_PYTHON` selects the Python with dftfig installed (default `python3`); `DFTFIG_SRC` points
at a source checkout instead, and its commit is then written to `dftfig_commit.txt`.
Cost on a 6-core laptop: 5a and 5b well under an hour each, 5d about an hour, 5c several hours
(cluster GIAO jobs of about 45 atoms). Rerunning the same command resumes.

## Reference notes
- IEs are NIST WebBook evaluated values (adiabatic for O2, NO, NO2). NO2 is bent while NO2+ is
  linear, so its vertical IE lies far above the adiabatic one — it is listed but excluded from
  the IE MAE. TEMPO's 6.73 eV is a single photoelectron value (Morishima et al. 1972).
- No experimental gas-phase dipole is in CCCBDB for iodobenzene or TEMPO (left blank).
- 5c group mapping (`heavy_atoms_0based`) follows the SMILES atom order in config.yaml.
  Only one SOLVATOR cluster is computed per molecule; `nmr.solvator_random` samples others.
- In the archived run, two 5c cluster optimizations (ethanol, pyrrole) did not converge within
  the step limit and were continued by hand; the archive's README records how. dftfig 1.1.0
  continues an unfinished cluster optimization automatically on a rerun.

## Output
`analysis/suite5_summary.md`, per-project CSVs and `analysis/Fig_suite5.png/.pdf`.

The run reported in the paper, with every input, output and manifest, is in the benchmark
archive on Zenodo.
