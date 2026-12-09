"""Scaffold the 3-Part Journal of Cheminformatics benchmark suite for dftfig.

Creates deterministic 3D ligand SDFs, symmetric saddle-point XYZ structures, validated
``config.yaml`` files, NIST & Fulmer-2010 experimental reference CSVs, the one-command
``run_benchmarks.sh`` runner, and ``analyze_results.py`` inside ``--dest``.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import shutil
import stat
import sys
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

from dftfig import config as C
from dftfig import discover, pka_pkasso
from dftfig import molecules as M
from dftfig import params as P

DEFAULT_DEST = Path("/home/moazhosnytaha/Desktop/DFTFIG_Paper/benchmarks")

# ------------------------------------------------------------------ 1. Datasets
FDA_DRUGS: list[tuple[str, str, str]] = [
    ("Acetaminophen", "CC(=O)Nc1ccc(O)cc1", "Analgesic (weak phenol acid)"),
    ("Caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C", "Xanthine CNS stimulant (neutral)"),
    ("Ibuprofen", "CC(C)Cc1ccc(cc1)C(C)C(=O)O", "NSAID (carboxylic acid)"),
    ("Metformin", "CN(C)C(=N)NC(=N)N", "Antidiabetic biguanide (strong base, polar)"),
    ("Lidocaine", "CCN(CC)CC(=O)Nc1c(C)cccc1C", "Local anesthetic (tertiary amine)"),
    ("Propranolol", "CC(C)NCC(O)COc1cccc2ccccc12", "Beta-blocker (basic amine, CNS-active)"),
    ("Diazepam", "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21", "Chlorinated benzodiazepine (CNS)"),
    ("Fluoxetine", "CNCCC(Oc1ccc(cc1)C(F)(F)F)c1ccccc1", "Trifluoromethylated SSRI (CNS)"),
]

# NIST Chemistry WebBook (vertical photoelectron IE, eV) & NIST CCCBDB (gas-phase dipole, Debye)
NIST_MOLECULES: list[tuple[str, str, float, float, str]] = [
    ("Benzene", "c1ccccc1", 9.24, 0.000, "NIST WebBook PE / CCCBDB"),
    ("Phenol", "Oc1ccccc1", 8.70, 1.224, "NIST WebBook vertical PE (adiabatic 8.51 eV) / CCCBDB"),
    ("Aniline", "Nc1ccccc1", 7.74, 1.530, "NIST WebBook vertical PE / CCCBDB"),
    ("Fluorobenzene", "Fc1ccccc1", 9.20, 1.600, "NIST WebBook vertical PE / CCCBDB"),
    ("Pyridine", "c1ccncc1", 9.31, 2.190, "NIST WebBook vertical PE / CCCBDB"),
    ("Acetone", "CC(=O)C", 9.70, 2.880, "NIST WebBook vertical PE / CCCBDB"),
]

# Fulmer et al., Organometallics 2010, 29 (9), 2176-2179 (1H NMR in CDCl3 vs TMS)
NMR_MOLECULES: list[tuple[str, str]] = [
    ("Acetonitrile", "CC#N"),
    ("Acetone", "CC(=O)C"),
    ("Dioxane", "C1COCCO1"),
    ("Nitromethane", "C[N+](=O)[O-]"),
    ("Dichloromethane", "ClCCl"),
    ("Benzene", "c1ccccc1"),
    ("THF", "C1CCOC1"),
    ("DMF", "CN(C)C=O"),
]

NMR_REFERENCE_ROWS: list[tuple[str, str, float, str]] = [
    ("Acetonitrile", "CH3 (s)", 2.10, "Fulmer et al., Organometallics 2010, 29, 2176"),
    ("Acetone", "CH3 (s)", 2.17, "Fulmer et al., Organometallics 2010, 29, 2176"),
    ("Dioxane", "CH2 (s)", 3.71, "Fulmer et al., Organometallics 2010, 29, 2176"),
    ("Nitromethane", "CH3 (s)", 4.33, "Fulmer et al., Organometallics 2010, 29, 2176"),
    ("Dichloromethane", "CH2 (s)", 5.30, "Fulmer et al., Organometallics 2010, 29, 2176"),
    ("Benzene", "Ar-H (s)", 7.36, "Fulmer et al., Organometallics 2010, 29, 2176"),
    ("THF", "CH2-3,4 (m)", 1.85, "Fulmer et al., Organometallics 2010, 29, 2176"),
    ("THF", "CH2-2,5 (m)", 3.76, "Fulmer et al., Organometallics 2010, 29, 2176"),
    ("DMF", "N-CH3 cis (s)", 2.88, "Fulmer et al., Organometallics 2010, 29, 2176"),
    ("DMF", "N-CH3 trans (s)", 2.96, "Fulmer et al., Organometallics 2010, 29, 2176"),
    ("DMF", "CHO (s)", 8.02, "Fulmer et al., Organometallics 2010, 29, 2176"),
]

MIXED_CHARGE_SPECIES: list[tuple[str, str, str]] = [
    ("Choline_cation", "C[N+](C)(C)CCO", "+1 quaternary ammonium cation"),
    ("Ethanol_neutral", "CCO", "0 neutral alcohol"),
    ("Benzoate_anion", "O=C([O-])c1ccccc1", "-1 carboxylate anion"),
    ("Glycine_zwitterion", "[NH3+]CC(=O)[O-]", "0 net charge (+1/-1 zwitterion)"),
]


# ------------------------------------------------------------------ 2. Structure Builders
def _write_3d_sdf(path: Path, name: str, smiles: str, seed: int = 42) -> None:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES for {name}: {smiles}")
    mol = Chem.AddHs(mol)
    mol.SetProp("_Name", name)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) < 0:
        AllChem.EmbedMolecule(mol, randomSeed=seed, useRandomCoords=True)
    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s", maxIters=1000)
    else:
        AllChem.UFFOptimizeMolecule(mol, maxIters=1000)
    path.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.close()


def _write_planar_ammonia_xyz(path: Path) -> None:
    """Exact D3h trigonal-planar NH3 (guaranteed nitrogen-inversion transition state)."""
    r_nh = 1.000
    lines = ["4", "Ammonia exact D3h planar transition state", "N   0.000000   0.000000   0.000000"]
    for deg in (0.0, 120.0, 240.0):
        rad = math.radians(deg)
        lines.append(f"H  {r_nh * math.cos(rad):10.6f} {r_nh * math.sin(rad):10.6f}   0.000000")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_eclipsed_ethane_xyz(path: Path) -> None:
    """Exact D3h eclipsed C2H6 (guaranteed torsional rotation transition state)."""
    z_c = 0.765
    r_ch_xy = 1.090 * math.sin(math.radians(70.5))
    dz_h = 1.090 * math.cos(math.radians(70.5))
    lines = [
        "8",
        "Ethane exact D3h eclipsed torsional transition state",
        f"C   0.000000   0.000000 {-z_c:10.6f}",
        f"C   0.000000   0.000000 {z_c:10.6f}",
    ]
    for sign in (-1.0, 1.0):
        zc = sign * z_c
        zh = zc + sign * dz_h
        for deg in (0.0, 120.0, 240.0):
            rad = math.radians(deg)
            lines.append(f"H  {r_ch_xy * math.cos(rad):10.6f} {r_ch_xy * math.sin(rad):10.6f} {zh:10.6f}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# ------------------------------------------------------------------ 3. Base Hardware Config
def _base_cfg(nprocs: int, maxcore_mb: int) -> dict:
    cfg = P.defaults()
    rep = discover.report()
    if rep.get("orca"):
        cfg["execution"]["orca_path"] = str(rep["orca"])
    if rep.get("pymol"):
        cfg["render"]["pymol_path"] = str(rep["pymol"])
    cfg["execution"]["nprocs"] = nprocs
    cfg["execution"]["maxcore_mb"] = maxcore_mb
    cfg["execution"]["max_parallel_jobs"] = 1
    cfg["execution"]["resume"] = True
    cfg["molecules"]["structure_source"] = "auto"
    cfg["molecules"]["sdf_dir"] = "molecules"
    return cfg


def _save_and_verify_project(proj_dir: Path, cfg: dict) -> None:
    proj_dir.mkdir(parents=True, exist_ok=True)
    cfg_path = proj_dir / "config.yaml"

    # Validate & verify reload + molecule discovery from inside proj_dir
    old_cwd = Path.cwd()
    try:
        os.chdir(proj_dir)
        C.validate(cfg)
        C.save(cfg, cfg_path)
        loaded = C.load(str(cfg_path))
        C.validate(loaded)
        specs = M.load_molecules(loaded)
        if not specs:
            raise RuntimeError(f"No molecules discovered in {proj_dir}")
    finally:
        os.chdir(old_cwd)


# ------------------------------------------------------------------ 4. Suite Scaffolder
def scaffold_benchmarks(
    dest: Path,
    *,
    nprocs: int = 6,
    maxcore_mb: int = 500,
) -> list[tuple[str, str, Path]]:
    """Populate the full 3-Part benchmark directory tree; returns ``[(suite, job_id, proj_dir)]``."""
    dest = Path(dest).expanduser().resolve()
    dest.mkdir(parents=True, exist_ok=True)
    pkasso_ready, _ = pka_pkasso.status("unipka")
    rep = discover.report()
    has_pymol = bool(rep.get("pymol"))

    jobs: list[tuple[str, str, Path]] = []

    # ==================== SUITE 1: 8 FDA Drugs Showcase ====================
    s1_dir = dest / "01_fda_drug_showcase"
    (s1_dir / "data").mkdir(parents=True, exist_ok=True)
    for name, smi, _note in FDA_DRUGS:
        _write_3d_sdf(s1_dir / "molecules" / f"{name}.sdf", name, smi)

    cfg1 = _base_cfg(nprocs, maxcore_mb)
    cfg1["theory"]["functional"] = "r2SCAN-3c"
    cfg1["theory"]["dispersion"] = "none"
    cfg1["theory"]["run_freq"] = True
    cfg1["property"]["enabled"] = True
    cfg1["property"]["functional_sp"] = "wB97X-D4"
    cfg1["property"]["basis_sp"] = "def2-TZVP"
    cfg1["property"]["population"] = "Hirshfeld"
    cfg1["solvation"]["model"] = "SMD"
    cfg1["solvation"]["solvents"] = ["water"]
    cfg1["fukui"]["enabled"] = True
    cfg1["uvvis"]["enabled"] = True
    cfg1["uvvis"]["nroots"] = 10
    cfg1["nmr"]["enabled"] = True
    cfg1["nmr"]["nuclei"] = "H"
    cfg1["nmr"]["functional"] = "PBE0"
    cfg1["nmr"]["basis"] = "pcSseg-2"
    cfg1["nmr"]["use_ensemble"] = False
    cfg1["cubes"]["enabled"] = True
    cfg1["cubes"]["grid_points"] = 60
    cfg1["cubes"]["esp"] = True
    cfg1["render"]["engine"] = "pymol" if has_pymol else "none"
    cfg1["figures"]["pka_source"] = "pkasso" if pkasso_ready else "predict"
    cfg1["figures"]["pka_model"] = "unipka"
    cfg1["figures"]["which"] = [
        "frontier_orbitals",
        "speciation",
        "lipophilicity",
        "mpo_metabolism",
        "ir_spectrum",
        "uv_spectrum",
        "nmr_spectrum",
    ]
    _save_and_verify_project(s1_dir, cfg1)
    jobs.append(("1", "1_fda_drug_showcase", s1_dir))

    # ==================== SUITE 2A: NIST IE & Dipole Method Tiers ====================
    s2a_root = dest / "02_method_accuracy_speed" / "2a_nist_ie_dipole_tiers"
    s2a_root.mkdir(parents=True, exist_ok=True)
    with (s2a_root / "reference_nist.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["molecule", "smiles", "exp_vertical_ie_ev", "exp_dipole_d", "reference"])
        for row in NIST_MOLECULES:
            w.writerow(row)

    tier_defs = [
        ("tier1_r2scan3c_sp_wb97xd4", "r2SCAN-3c", "def2-SVP", "wB97X-D4", "def2-TZVP"),
        ("tier2_b3lyp_d3bj", "B3LYP D3BJ", "def2-SVP", "", "def2-TZVP"),
        ("tier3_wb97xd4", "wB97X-D4", "def2-SVP", "", "def2-TZVP"),
        ("tier4_diffuse_6311ppgdp", "wB97X-D4", "def2-SVP", "", "6-311++G(d,p)"),
    ]
    for folder, f_opt, b_opt, f_sp, b_sp in tier_defs:
        tdir = s2a_root / folder
        for name, smi, _ie, _dip, _ref in NIST_MOLECULES:
            _write_3d_sdf(tdir / "molecules" / f"{name}.sdf", name, smi)
        tc = _base_cfg(nprocs, maxcore_mb)
        tc["theory"]["functional"] = f_opt
        tc["theory"]["basis_opt"] = b_opt
        tc["theory"]["dispersion"] = "none"
        tc["theory"]["run_freq"] = True
        tc["property"]["enabled"] = True
        tc["property"]["functional_sp"] = f_sp
        tc["property"]["basis_sp"] = b_sp
        tc["property"]["koopmans_mode"] = "both"
        tc["solvation"]["model"] = "none"
        tc["solvation"]["solvents"] = ["gas"]
        tc["fukui"]["enabled"] = True
        tc["cubes"]["enabled"] = False
        tc["render"]["engine"] = "none"
        tc["figures"]["reference_solvent"] = "gas"
        tc["figures"]["which"] = ["speciation", "mpo_metabolism", "ir_spectrum"]
        _save_and_verify_project(tdir, tc)
        jobs.append(("2", f"2a_{folder}", tdir))

    # ==================== SUITE 2B: 1H NMR Validation in CDCl3 ====================
    s2b_dir = dest / "02_method_accuracy_speed" / "2b_nmr_1h_cdcl3_fulmer2010"
    s2b_dir.mkdir(parents=True, exist_ok=True)
    for name, smi in NMR_MOLECULES:
        _write_3d_sdf(s2b_dir / "molecules" / f"{name}.sdf", name, smi)
    with (s2b_dir / "reference_nmr_1h.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["molecule", "proton_group", "exp_shift_ppm", "reference"])
        for row in NMR_REFERENCE_ROWS:
            w.writerow(row)

    nc = _base_cfg(nprocs, maxcore_mb)
    nc["theory"]["functional"] = "wB97X-D4"
    nc["theory"]["basis_opt"] = "def2-SVP"
    nc["theory"]["dispersion"] = "none"
    nc["theory"]["run_freq"] = True
    nc["property"]["enabled"] = True
    nc["property"]["basis_sp"] = "def2-TZVP"
    nc["solvation"]["model"] = "SMD"
    nc["solvation"]["solvents"] = ["chloroform"]
    nc["fukui"]["enabled"] = False
    nc["nmr"]["enabled"] = True
    nc["nmr"]["nuclei"] = "H"
    nc["nmr"]["functional"] = "PBE0"
    nc["nmr"]["basis"] = "pcSseg-2"
    nc["nmr"]["use_ensemble"] = False
    nc["cubes"]["enabled"] = False
    nc["render"]["engine"] = "none"
    nc["figures"]["reference_solvent"] = "chloroform"
    nc["figures"]["which"] = ["nmr_spectrum", "ir_spectrum"]
    _save_and_verify_project(s2b_dir, nc)
    jobs.append(("2", "2b_nmr_1h_cdcl3", s2b_dir))

    # ==================== SUITE 3A: Mixed Charges & Multi-Solvent ====================
    s3a_dir = dest / "03_robustness_stress_test" / "3a_mixed_charges_multisolvent"
    for name, smi, _desc in MIXED_CHARGE_SPECIES:
        _write_3d_sdf(s3a_dir / "molecules" / f"{name}.sdf", name, smi)
    mc = _base_cfg(nprocs, maxcore_mb)
    mc["molecules"]["charge_mode"] = "auto"
    mc["theory"]["functional"] = "wB97X-D4"
    mc["theory"]["basis_opt"] = "ma-def2-SVP"
    mc["theory"]["dispersion"] = "none"
    mc["theory"]["run_freq"] = True
    mc["property"]["enabled"] = True
    mc["property"]["basis_sp"] = "ma-def2-TZVP"
    mc["solvation"]["model"] = "SMD"
    mc["solvation"]["solvents"] = ["water", "octanol"]
    mc["fukui"]["enabled"] = True
    mc["cubes"]["enabled"] = True
    mc["cubes"]["grid_points"] = 50
    mc["cubes"]["esp"] = True
    mc["render"]["engine"] = "pymol" if has_pymol else "none"
    mc["render"]["esp_scale"] = "auto_shared"
    mc["figures"]["reference_solvent"] = "water"
    mc["figures"]["which"] = ["frontier_orbitals", "speciation", "lipophilicity", "mpo_metabolism"]
    _save_and_verify_project(s3a_dir, mc)
    jobs.append(("3", "3a_mixed_charges_multisolvent", s3a_dir))

    # ==================== SUITE 3B: Saddle-Point Automatic Recovery ====================
    s3b_dir = dest / "03_robustness_stress_test" / "3b_saddle_point_recovery"
    _write_planar_ammonia_xyz(s3b_dir / "input_xyz" / "Ammonia_planar.xyz")
    _write_eclipsed_ethane_xyz(s3b_dir / "input_xyz" / "Ethane_eclipsed.xyz")
    sc = _base_cfg(nprocs, maxcore_mb)
    sc["molecules"]["structure_source"] = "xyz"
    sc["molecules"]["xyz_dir"] = "input_xyz"
    sc["molecules"]["definitions"] = {
        "Ammonia_planar": "N",
        "Ethane_eclipsed": "CC",
    }
    sc["theory"]["functional"] = "wB97X-D4"
    sc["theory"]["basis_opt"] = "def2-SVP"
    sc["theory"]["dispersion"] = "none"
    sc["theory"]["run_freq"] = True
    sc["theory"]["saddle_max_attempts"] = 2
    sc["property"]["enabled"] = True
    sc["property"]["basis_sp"] = "def2-TZVP"
    sc["solvation"]["model"] = "none"
    sc["solvation"]["solvents"] = ["gas"]
    sc["fukui"]["enabled"] = False
    sc["cubes"]["enabled"] = False
    sc["render"]["engine"] = "none"
    sc["figures"]["reference_solvent"] = "gas"
    sc["figures"]["which"] = ["ir_spectrum"]
    _save_and_verify_project(s3b_dir, sc)
    jobs.append(("3", "3b_saddle_point_recovery", s3b_dir))

    # Copy analyzer script & README, then write runner script
    analyzer_src = Path(__file__).with_name("analyze_benchmarks.py")
    if analyzer_src.is_file():
        shutil.copy2(analyzer_src, dest / "analyze_results.py")
    readme_src = Path(__file__).with_name("README.md")
    if readme_src.is_file():
        shutil.copy2(readme_src, dest / "README.md")

    _write_runner_script(dest, jobs)
    return jobs


def _write_runner_script(dest: Path, jobs: list[tuple[str, str, Path]]) -> Path:
    py_exe = sys.executable
    repo_root = Path(__file__).resolve().parents[1]
    script_path = dest / "run_benchmarks.sh"

    job_lines = []
    for suite_id, job_id, proj_dir in jobs:
        rel = proj_dir.relative_to(dest)
        # Valid dftfig.cli.STAGES (skipping ensemble which is disabled in these configs)
        stages = "build opt sp fukui uvvis cubes descriptors nmr figures"
        job_lines.append(f'run_one "{suite_id}" "{job_id}" "{rel}" "{stages}"')
    jobs_block = "\n".join(job_lines)

    content = f"""#!/usr/bin/env bash
# One-command runner for the 3-Part dftfig Journal of Cheminformatics Benchmark Suite.
#
# Usage:
#   ./run_benchmarks.sh                 # Run all 3 benchmark suites + generate manuscript tables/figures
#   ./run_benchmarks.sh --suite 1       # Run Suite 1 only (8 FDA drugs showcase)
#   ./run_benchmarks.sh --suite 2       # Run Suite 2 only (NIST IE/dipole 4 method tiers + 1H NMR CDCl3)
#   ./run_benchmarks.sh --suite 3       # Run Suite 3 only (mixed charges + saddle-point recovery)
#   ./run_benchmarks.sh --dry-run       # Validate every config & write ORCA inputs without running ORCA
#   ./run_benchmarks.sh --analyze-only  # Rebuild manuscript tables & 600-DPI plots from finished runs
set -euo pipefail

ROOT="$(cd "$(dirname "${{BASH_SOURCE[0]}}")" && pwd)"
PY="${{DFTFIG_PYTHON:-{py_exe}}}"
export PYTHONPATH="{repo_root}${{PYTHONPATH:+:$PYTHONPATH}}"
export DFTFIG_NO_GUI=1
export MPLBACKEND=Agg

SUITE_FILTER="all"
DRY_RUN=0
ANALYZE_ONLY=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --suite)
      SUITE_FILTER="$2"
      shift 2
      ;;
    --dry-run)
      DRY_RUN=1
      shift
      ;;
    --analyze-only)
      ANALYZE_ONLY=1
      shift
      ;;
    -h|--help)
      sed -n '2,11p' "$0"
      exit 0
      ;;
    *)
      echo "Unknown option: $1 (use --help)" >&2
      exit 2
      ;;
  esac
done

TIMINGS="$ROOT/benchmark_timings.csv"
if [[ ! -f "$TIMINGS" ]]; then
  echo "suite,job_id,project_dir,wall_seconds,exit_code,timestamp_utc" > "$TIMINGS"
fi

if [[ "$ANALYZE_ONLY" -eq 1 ]]; then
  "$PY" "$ROOT/analyze_results.py" --root "$ROOT"
  exit 0
fi

echo "========================================================================"
echo "  dftfig Manuscript Benchmark Campaign"
echo "  Root   : $ROOT"
echo "  Python : $PY"
echo "  Suite  : $SUITE_FILTER   (dry_run=$DRY_RUN)"
echo "========================================================================"
"$PY" -m dftfig.cli doctor || true

run_one() {{
  local suite="$1"
  local job_id="$2"
  local rel_dir="$3"
  local stages="$4"
  local proj="$ROOT/$rel_dir"

  if [[ "$SUITE_FILTER" != "all" && "$SUITE_FILTER" != "$suite" ]]; then
    return 0
  fi

  echo ""
  echo "------------------------------------------------------------------------"
  echo ">>> [Suite $suite] $job_id  ($rel_dir)"
  echo "------------------------------------------------------------------------"

  pushd "$proj" >/dev/null
  "$PY" -m dftfig.cli validate -c config.yaml

  if [[ "$DRY_RUN" -eq 1 ]]; then
    popd >/dev/null
    return 0
  fi

  local t0
  t0="$(date +%s)"
  set +e
  # shellcheck disable=SC2086
  "$PY" -m dftfig.cli run $stages -c config.yaml
  local rc=$?
  set -e
  local t1
  t1="$(date +%s)"
  local elapsed=$((t1 - t0))
  local ts
  ts="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "$suite,$job_id,$rel_dir,$elapsed,$rc,$ts" >> "$TIMINGS"

  if [[ "$rc" -eq 0 ]]; then
    "$PY" -m dftfig.cli report -c config.yaml --format md || true
    "$PY" -m dftfig.cli report -c config.yaml --format docx || true
    "$PY" -m dftfig.cli qvf -c config.yaml || true
    "$PY" -m dftfig.cli verify -c config.yaml || true
    echo ">>> Completed $job_id in ${{elapsed}}s"
  else
    echo ">>> WARNING: $job_id exited with code $rc after ${{elapsed}}s" >&2
  fi
  popd >/dev/null
}}

{jobs_block}

if [[ "$DRY_RUN" -eq 0 ]]; then
  echo ""
  echo "========================================================================"
  echo "  Building Manuscript Tables & 600-DPI Summary Figures..."
  echo "========================================================================"
  "$PY" "$ROOT/analyze_results.py" --root "$ROOT"
  echo "All done! Summary report: $ROOT/manuscript_summary/BENCHMARK_REPORT.md"
fi
"""
    script_path.write_text(content, encoding="utf-8")
    script_path.chmod(script_path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return script_path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Scaffold the 3-Part dftfig benchmark suite.")
    parser.add_argument("--dest", default=str(DEFAULT_DEST), help="Destination folder for benchmark projects.")
    parser.add_argument("--nprocs", type=int, default=6, help="ORCA MPI processes per job (default: 6).")
    parser.add_argument("--maxcore-mb", type=int, default=500, help="ORCA memory per MPI process in MB (default: 500).")
    args = parser.parse_args(argv)

    jobs = scaffold_benchmarks(Path(args.dest), nprocs=args.nprocs, maxcore_mb=args.maxcore_mb)
    print(f"Scaffolded {len(jobs)} validated benchmark sub-projects in: {Path(args.dest).resolve()}")
    for suite_id, job_id, proj_dir in jobs:
        print(f"  [Suite {suite_id}] {job_id:<36} -> {proj_dir}")
    print(f"\nRunner ready: {Path(args.dest).resolve() / 'run_benchmarks.sh'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
