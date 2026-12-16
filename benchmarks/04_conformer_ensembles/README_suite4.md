# Suite 4 — conformer ensembles (GOAT)

**Question.** Does dftfig's ensemble stage (GOAT/xTB search → DFT re-optimization → free-energy
ranking → Boltzmann weights) change the answer compared with the single structure a user gets
by default, and does it move ¹H shifts closer to experiment?

**Design (4a, CDCl3).** Three flexible drugs (ibuprofen, lidocaine, propranolol free base) and one
rigid control (caffeine; the ensemble should collapse to effective n ≈ 1 and change nothing).
Same level as Suite 1, solvent changed: r2SCAN-3c opt+freq // ωB97X-D4/def2-TZVP SP, SMD
chloroform; GIAO PBE0/pcSseg-2 vs TMS at the same level. GOAT: XTB + ALPB(chloroform),
3.0 kcal/mol window, up to 6 conformers to DFT, duplicates merged (0.15 Å, 0.1 kcal/mol), 298.15 K.

The same project is run twice. The ensemble/NMR sections are outside the config hash, so pass 2
reuses every pass-1 job and only adds the ensemble:

| pass | config | stages | result |
|---|---|---|---|
| 1 | config_single.yaml | build opt sp descriptors nmr | single-structure shifts → results_single/ |
| 2 | config.yaml | ensemble nmr figures | Boltzmann-averaged shifts and descriptors → runs/ |

The configs are the ones of the archived run (same `config_sha`, 040b95aee021); only
`execution.orca_path` and `render.pymol_path` are blank, so dftfig finds ORCA and PyMOL itself.

## Reference data
`reference_nmr_1h.csv` holds 24 proton groups with their sources (`reference_nmr_1h_TEMPLATE.csv` is
the empty copy). NH/OH protons are excluded (implicit solvent cannot describe them).
- Ibuprofen: HMDB0001925, experimental 500 MHz CDCl3 spectrum (HMDB spectrum 1804).
- Lidocaine: HMDB0014426, experimental CDCl3 spectrum (HMDB spectrum 2235). Its three ring H form one
  unresolved multiplet and are compared as one 3H group.
- Propranolol (free base): CN113511979A (CDCl3) for the naphthyl H and the methyls; Tran et al.,
  J Chem 2020, doi:10.1155/2020/9597426 for the 2.9–3.1 and 4.1–4.3 ppm regions. Neither source assigns
  NCH/CH2N or OCH2/CHOH individually, so each pair is compared as one 3H group; naphthyl H4/H6/H7
  (7.44–7.50 m) is one group.
- Caffeine: HMDB0001847, 90 MHz CDCl3 (HMDB spectrum 2495), standard N7 > N3 > N1 methyl assignment.
- Ibuprofen's two aromatic doublets are assigned by substituent increments (7.22 ortho to
  CH(CH3)COOH, 7.11 ortho to isobutyl).
HMDB citation: Wishart et al., Nucleic Acids Res 2022, 50, D622, doi:10.1093/nar/gkab1062.
`heavy_atoms_0based` maps each group to the SDF atom order in `molecules/` — do not edit it or the
SDFs. `setup_suite4.py` documents how the SDFs were made (RDKit ETKDG, seed 42, MMFF94s); they are
shipped, so it does not need to be run.

## Run
Needs ORCA 6.x with `otool_xtb` (GOAT uses xTB). Copy this folder somewhere outside the
repository, then:
```bash
./run_suite4.sh --dry-run    # seconds: validates both configs, writes the ORCA/GOAT inputs
./run_suite4.sh              # the real run (resumable: rerun the same command after a stop)
./run_suite4.sh --analyze-only
```
`DFTFIG_PYTHON` selects the Python with dftfig installed (default `python3`); `DFTFIG_SRC` points
at a source checkout instead, and its commit is then written to `dftfig_commit.txt`.
Cost on a 6-core laptop: each DFT conformer is about 0.5–1 h with its NMR job, so up to 18
flexible conformers plus GOAT take **10–20 h**.

## Outputs (analysis/)
- `nmr_groups.csv`, `nmr_stats.csv` — per group and per molecule: MAE/RMSE/max/bias, single vs
  ensemble; paired-bootstrap 95% CI of the MAE change in `suite4_summary.md`.
- `ensemble_descriptors.csv` — conformers in window / to DFT / distinct, effective number,
  dipole, gap, HOMO, LUMO: ensemble mean, SD, range and the input-structure value.
- `cost.csv` — ORCA time split into single structure / GOAT / conformers.
- `Fig_suite4_ensemble_nmr.png/.pdf` — computed vs experiment (open: single; filled: ensemble)
  and |error| per proton group.

The run reported in the paper, with every input, output and manifest, is in the benchmark
archive on Zenodo.
