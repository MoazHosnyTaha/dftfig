"""Offline regression tests for Feature 1: bioactive / docked pose conformational strain."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dftfig import config as C
from dftfig import descriptors as D
from dftfig import ensemble as EN
from dftfig import molecules as M
from dftfig import params as P
from dftfig import strain as ST

_OK = "\n                             ****ORCA TERMINATED NORMALLY****\n"


def _orca_out(energy: float, syms: list[str], xyz: list[tuple[float, float, float]], *,
              ok: bool = True, converged: bool = True) -> str:
    coord_lines = "\n".join(f"  {s:<2s}  {x:12.6f} {y:12.6f} {z:12.6f}"
                            for s, (x, y, z) in zip(syms, xyz))
    extra = "" if converged else "\nThe optimization did not converge\n"
    return (
        "Program Version 6.1.0\n"
        "CARTESIAN COORDINATES (ANGSTROEM)\n"
        "---------------------------------\n"
        f"{coord_lines}\n\n"
        "ORBITAL ENERGIES\n"
        "----------------\n"
        "  NO   OCC          E(Eh)            E(eV)\n"
        "   0   2.0000      -0.300000        -8.1634\n"
        "   1   0.0000      -0.050000        -1.3606\n\n"
        f"FINAL SINGLE POINT ENERGY     {energy:.8f}\n"
        "Magnitude (Debye)      : 1.5000\n"
        f"{extra}"
        + (_OK if ok else "\nORCA finished by error termination in SCF\n")
    )


def _xyz_block(syms: list[str], xyz: list[tuple[float, float, float]]) -> str:
    lines = [str(len(syms)), "pose"]
    for s, (x, y, z) in zip(syms, xyz):
        lines.append(f"{s:<3s} {x:12.6f} {y:12.6f} {z:12.6f}")
    return "\n".join(lines) + "\n"


def _make_3d_sdf(path: Path, smiles: str, name: str) -> tuple[Chem.Mol, list[str], list[tuple[float, float, float]]]:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(mol)
    mol.SetProp("_Name", name)
    w = Chem.SDWriter(str(path))
    w.write(mol)
    w.close()
    conf = mol.GetConformer()
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    xyz = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z)
           for i in range(mol.GetNumAtoms())]
    return mol, syms, xyz


def test_strain_hopt_and_sp_computes_delta_e_rmsd_and_triage(tmp_path, monkeypatch):
    from dftfig import runner

    sdf_dir = tmp_path / "mols"
    sdf_dir.mkdir()
    mol_a, syms_a, xyz_a = _make_3d_sdf(sdf_dir / "PhMe.sdf", "Cc1ccccc1", "PhMe")
    mol_b, syms_b, xyz_b = _make_3d_sdf(sdf_dir / "EtOH.sdf", "CCO", "EtOH")
    mol_c, syms_c, xyz_c = _make_3d_sdf(sdf_dir / "MeOH.sdf", "CO", "MeOH")
    mol_d, syms_d, xyz_d = _make_3d_sdf(sdf_dir / "iPrOH.sdf", "CC(C)O", "iPrOH")

    work = tmp_path / "runs"
    cfg = P.defaults()
    cfg["molecules"]["structure_source"] = "sdf"
    cfg["molecules"]["sdf_dir"] = str(sdf_dir)
    cfg["solvation"]["solvents"] = ["water"]
    cfg["figures"]["reference_solvent"] = "water"
    cfg["execution"]["work_dir"] = str(work)
    cfg["execution"]["resume"] = True
    cfg["property"]["sterics"] = False
    cfg["strain"]["enabled"] = True
    cfg["strain"]["relax_hydrogens"] = True

    specs = M.load_molecules(cfg)
    M.write_manifest(cfg, specs)

    # Create a phenyl ring-flipped reference geometry for PhMe (swap ortho/meta pairs):
    # symmetry-corrected GetBestRMS must report 0.000 A!
    ring_c = [a.GetIdx() for a in mol_a.GetAtoms() if a.GetIsAromatic()]
    # Mirror-swap the two ortho carbons (and two meta carbons) by rotating 180 deg around C(Me)-C(ipso).
    c_me = next(a.GetIdx() for a in mol_a.GetAtoms() if a.GetAtomicNum() == 6 and not a.GetIsAromatic())
    c_ip = next(nb.GetIdx() for nb in mol_a.GetAtomWithIdx(c_me).GetNeighbors() if nb.GetIsAromatic())
    p_me = np.array(xyz_a[c_me])
    p_ip = np.array(xyz_a[c_ip])
    axis = p_ip - p_me
    axis = axis / np.linalg.norm(axis)
    # 180-deg rotation around axis through p_ip: v' = 2*(v.a)*a - v
    xyz_a_rot = []
    for p in xyz_a:
        v = np.array(p) - p_ip
        v_rot = 2.0 * np.dot(v, axis) * axis - v + p_ip
        xyz_a_rot.append(tuple(float(x) for x in v_rot))
    assert len(ring_c) == 6
    # Verify heavy_atom_rmsd handles symmetry flip cleanly (~0 A)
    assert ST.heavy_atom_rmsd(mol_a, syms_a, xyz_a_rot) < 1e-4

    # Write unconstrained reference sp.out for all 4 molecules.
    # Strain deltas: PhMe = +1.5 (low), EtOH = +3.8 (moderate), MeOH = +7.2 (high), iPrOH = -0.8 (below opt min)
    ref_e = {"PhMe": -271.500000, "EtOH": -155.000000, "MeOH": -115.700000, "iPrOH": -194.300000}
    pose_de_kcal = {"PhMe": 1.5, "EtOH": 3.8, "MeOH": 7.2, "iPrOH": -0.8}
    geom_map = {
        "PhMe": (syms_a, xyz_a_rot),
        "EtOH": (syms_b, xyz_b),
        "MeOH": (syms_c, xyz_c),
        "iPrOH": (syms_d, xyz_d),
    }
    for name in ("PhMe", "EtOH", "MeOH", "iPrOH"):
        d = work / name / "water"
        d.mkdir(parents=True, exist_ok=True)
        syms, xyz = geom_map[name]
        (d / f"{name}_water_sp.out").write_text(_orca_out(ref_e[name], syms, xyz))

    D.collect(cfg)
    assert (work / "descriptors.csv").exists()

    seen_inps: dict[str, str] = {}

    def fake_run_many(run_cfg, jobs):
        res = []
        for inp, label in jobs:
            inp = Path(inp)
            text = inp.read_text()
            seen_inps[inp.name] = text
            if run_cfg["execution"].get("dry_run"):
                res.append({"ok": True, "input": str(inp), "output": str(inp.with_suffix(".out")),
                            "reused": False, "label": label})
                continue
            name = inp.name.split("_water_")[0]
            syms, xyz = geom_map[name]
            e_val = ref_e[name] + pose_de_kcal[name] / ST.HARTREE_TO_KCAL
            out = inp.with_suffix(".out")
            out.write_text(_orca_out(e_val, syms, xyz))
            if "pose_hopt" in inp.name:
                inp.with_suffix(".xyz").write_text(_xyz_block(syms, xyz))
            res.append({"ok": True, "input": str(inp), "output": str(out), "reused": False, "label": label})
        return res

    monkeypatch.setattr(runner, "run_many", fake_run_many)

    # 1. Dry run writes H-opt inputs cleanly and creates no pose_strain.csv yet.
    dry_cfg = {**cfg, "execution": {**cfg["execution"], "dry_run": True}}
    dry_df = ST.stage(dry_cfg, specs)
    assert dry_df.empty
    assert not (work / "pose_strain.csv").exists()
    assert "%geom\n  OptimizeHydrogens true\nend" in seen_inps["PhMe_water_pose_hopt.inp"]
    assert "FREQ" not in seen_inps["PhMe_water_pose_hopt.inp"].splitlines()[0]

    # 2. Real run computes strain, RMSD, triage labels, and merges into descriptors.csv.
    df = ST.stage(cfg, specs)
    assert (work / "pose_strain.csv").exists()
    assert "%plots" not in seen_inps["PhMe_water_pose_sp.inp"]
    by_mol = df.set_index("molecule")
    assert by_mol.loc["PhMe", "pose_strain_kcal"] == pytest.approx(1.5, abs=1e-3)
    assert by_mol.loc["PhMe", "pose_strain_class"] == "low"
    assert by_mol.loc["PhMe", "pose_heavy_rmsd_A"] < 1e-4
    assert by_mol.loc["EtOH", "pose_strain_class"] == "moderate"
    assert by_mol.loc["MeOH", "pose_strain_class"] == "high"
    assert by_mol.loc["iPrOH", "pose_strain_kcal"] == pytest.approx(-0.8, abs=1e-3)
    assert by_mol.loc["iPrOH", "pose_strain_class"] == "low (below opt min)"

    desc = pd.read_csv(work / "descriptors.csv").set_index("molecule")
    assert desc.loc["MeOH", "pose_strain_class"] == "high"
    assert desc.loc["PhMe", "pose_strain_kcal"] == pytest.approx(1.5, abs=1e-3)

    # 3. Re-running descriptors.collect() preserves pose strain columns.
    desc2 = D.collect(cfg).set_index("molecule")
    assert desc2.loc["MeOH", "pose_strain_class"] == "high"


def test_strain_compares_against_goat_ensemble_and_preserves_protonated_3d_pose(tmp_path, monkeypatch):
    from dftfig import runner

    sdf_dir = tmp_path / "mols"
    sdf_dir.mkdir()
    _make_3d_sdf(sdf_dir / "Ibuprofen.sdf", "CC(C)Cc1ccc(C(C)C(=O)O)cc1", "Ibuprofen")

    work = tmp_path / "runs"
    cfg = P.defaults()
    cfg["molecules"]["structure_source"] = "sdf"
    cfg["molecules"]["sdf_dir"] = str(sdf_dir)
    cfg["molecules"]["protonation_ph"] = 7.4
    cfg["figures"]["pka_source"] = "builtin"
    cfg["solvation"]["solvents"] = ["water"]
    cfg["figures"]["reference_solvent"] = "water"
    cfg["execution"]["work_dir"] = str(work)
    cfg["strain"]["enabled"] = True
    cfg["strain"]["relax_hydrogens"] = True

    specs = M.load_molecules(cfg)
    assert specs["Ibuprofen"].charge == -1
    assert specs["Ibuprofen"].has_3d is True  # heavy-atom 3D pose preserved after pH 7.4 deprotonation

    # Also add a SMILES-only spec to confirm clean skip without crashing.
    smi_mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    specs["SmiOnly"] = M.MoleculeSpec(name="SmiOnly", mol=smi_mol, charge=0, multiplicity=1,
                                      source="smiles", smiles="CCO", has_3d=False)

    ibu_mol = specs["Ibuprofen"].mol
    conf = ibu_mol.GetConformer()
    syms = [a.GetSymbol() for a in ibu_mol.GetAtoms()]
    xyz = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z)
           for i in range(ibu_mol.GetNumAtoms())]

    d = work / "Ibuprofen" / "water"
    d.mkdir(parents=True, exist_ok=True)
    e_opt_sp = -655.100000
    e_ens_min = -655.104000  # ensemble found a conformer 2.51 kcal/mol lower than single opt
    e_pose = e_opt_sp + 2.0 / ST.HARTREE_TO_KCAL
    (d / "Ibuprofen_water_sp.out").write_text(_orca_out(e_opt_sp, syms, xyz))

    # Write GOAT ensemble tables
    pd.DataFrame([
        {"parent": "Ibuprofen", "medium": "water", "conformer": "Ibuprofen_c01", "n_imaginary": 0},
        {"parent": "Ibuprofen", "medium": "water", "conformer": "Ibuprofen_c02", "n_imaginary": 1},
    ]).to_csv(work / "ensemble_conformers.csv", index=False)
    (work / "ensemble" / "runs").mkdir(parents=True, exist_ok=True)
    pd.DataFrame([
        {"molecule": "Ibuprofen_c01", "medium": "water", "E_sp_Eh": e_ens_min},
        {"molecule": "Ibuprofen_c02", "medium": "water", "E_sp_Eh": e_ens_min - 0.05},  # imaginary -> excluded
    ]).to_csv(work / "ensemble" / "runs" / "descriptors.csv", index=False)

    def fake_run_many(run_cfg, jobs):
        out_res = []
        for inp, label in jobs:
            inp = Path(inp)
            inp.with_suffix(".out").write_text(_orca_out(e_pose, syms, xyz))
            if "pose_hopt" in inp.name:
                inp.with_suffix(".xyz").write_text(_xyz_block(syms, xyz))
            out_res.append({"ok": True, "input": str(inp), "output": str(inp.with_suffix(".out")),
                            "reused": False, "label": label})
        return out_res

    monkeypatch.setattr(runner, "run_many", fake_run_many)
    df = ST.stage(cfg, specs)
    assert list(df["molecule"]) == ["Ibuprofen"]  # SmiOnly skipped cleanly
    row = df.iloc[0]
    assert row["pose_strain_kcal"] == pytest.approx(2.0, abs=1e-3)
    expected_vs_ens = (e_pose - e_ens_min) * ST.HARTREE_TO_KCAL
    assert row["pose_strain_vs_ensemble_kcal"] == pytest.approx(expected_vs_ens, abs=1e-3)


def test_strain_defensive_guards_failed_jobs_property_disabled_and_rmsd_mismatch(tmp_path, monkeypatch):
    from dftfig import runner

    sdf_dir = tmp_path / "mols"
    sdf_dir.mkdir()
    mol_a, syms_a, xyz_a = _make_3d_sdf(sdf_dir / "Good.sdf", "CCO", "Good")
    mol_b, syms_b, xyz_b = _make_3d_sdf(sdf_dir / "BadHopt.sdf", "CO", "BadHopt")
    mol_c, syms_c, xyz_c = _make_3d_sdf(sdf_dir / "BadSP.sdf", "CCC", "BadSP")

    # Atom-count / element mismatch guard in heavy_atom_rmsd
    assert np.isnan(ST.heavy_atom_rmsd(mol_a, syms_a[:-1], xyz_a[:-1]))
    assert np.isnan(ST.heavy_atom_rmsd(mol_a, ["N"] + syms_a[1:], xyz_a))

    work = tmp_path / "runs"
    cfg = P.defaults()
    cfg["molecules"]["structure_source"] = "sdf"
    cfg["molecules"]["sdf_dir"] = str(sdf_dir)
    cfg["solvation"]["solvents"] = ["water"]
    cfg["execution"]["work_dir"] = str(work)
    cfg["strain"]["enabled"] = True
    cfg["strain"]["relax_hydrogens"] = True
    specs = M.load_molecules(cfg)

    geoms = {"Good": (syms_a, xyz_a), "BadHopt": (syms_b, xyz_b), "BadSP": (syms_c, xyz_c)}
    for name, (s, x) in geoms.items():
        d = work / name / "water"
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{name}_water_sp.out").write_text(_orca_out(-100.0, s, x))

    sp_ran = []

    def fake_run_many(run_cfg, jobs):
        res = []
        for inp, label in jobs:
            inp = Path(inp)
            name = inp.name.split("_water_")[0]
            s, x = geoms[name]
            if "pose_hopt" in inp.name:
                ok_flag = name != "BadHopt"
                inp.with_suffix(".out").write_text(_orca_out(-99.995, s, x, ok=ok_flag))
                if ok_flag:
                    inp.with_suffix(".xyz").write_text(_xyz_block(s, x))
            else:
                sp_ran.append(name)
                ok_flag = name != "BadSP"
                inp.with_suffix(".out").write_text(_orca_out(-99.996, s, x, ok=ok_flag))
            res.append({"ok": True, "input": str(inp), "output": str(inp.with_suffix(".out")),
                        "reused": False, "label": label})
        return res

    monkeypatch.setattr(runner, "run_many", fake_run_many)
    df = ST.stage(cfg, specs).set_index("molecule")
    assert "BadHopt" not in sp_ran
    assert df.loc["Good", "status"] == "ok"
    assert not np.isnan(df.loc["Good", "pose_strain_kcal"])
    assert df.loc["BadHopt", "status"] == "pose H-opt failed"
    assert np.isnan(df.loc["BadHopt", "pose_strain_kcal"])
    assert df.loc["BadSP", "status"] == "pose SP failed"
    assert np.isnan(df.loc["BadSP", "pose_strain_kcal"])

    # property.enabled: false (relax_hydrogens=True) compares E_pose_hopt directly against opt.out
    work2 = tmp_path / "runs_noprop"
    cfg2 = P.defaults()
    cfg2["molecules"]["structure_source"] = "sdf"
    cfg2["molecules"]["sdf_dir"] = str(sdf_dir)
    cfg2["molecules"]["only"] = "Good"
    cfg2["solvation"]["solvents"] = ["water"]
    cfg2["property"]["enabled"] = False
    cfg2["execution"]["work_dir"] = str(work2)
    cfg2["strain"]["enabled"] = True
    cfg2["strain"]["relax_hydrogens"] = True
    specs2 = M.load_molecules(cfg2)
    d2 = work2 / "Good" / "water"
    d2.mkdir(parents=True, exist_ok=True)
    (d2 / "Good_water_opt.out").write_text(_orca_out(-155.0, syms_a, xyz_a))

    calls2 = []

    def fake_noprop(run_cfg, jobs):
        for inp, _label in jobs:
            inp = Path(inp)
            calls2.append(inp.name)
            inp.with_suffix(".out").write_text(_orca_out(-155.0 + 2.5 / ST.HARTREE_TO_KCAL, syms_a, xyz_a))
            inp.with_suffix(".xyz").write_text(_xyz_block(syms_a, xyz_a))
        return [{"ok": True, "input": str(j[0]), "output": str(Path(j[0]).with_suffix(".out")),
                 "reused": False, "label": j[1]} for j in jobs]

    monkeypatch.setattr(runner, "run_many", fake_noprop)
    df2 = ST.stage(cfg2, specs2)
    assert calls2 == ["Good_water_pose_hopt.inp"]  # single job, no redundant SP
    assert df2.iloc[0]["energy_level"] == "opt"
    assert df2.iloc[0]["pose_strain_kcal"] == pytest.approx(2.5, abs=1e-3)


def test_strain_estimate_and_ensemble_sub_config(tmp_path):
    sdf_dir = tmp_path / "sdfs"
    sdf_dir.mkdir()
    _make_3d_sdf(sdf_dir / "A.sdf", "CCO", "A")
    _make_3d_sdf(sdf_dir / "B.sdf", "CO", "B")

    cfg = P.defaults()
    cfg["molecules"]["structure_source"] = "sdf"
    cfg["molecules"]["sdf_dir"] = str(sdf_dir)
    cfg["solvation"]["solvents"] = ["water", "dmso"]
    cfg["strain"]["enabled"] = False
    base = C.estimate(cfg)["total_orca_jobs"]
    assert "strain_jobs" not in C.estimate(cfg)

    cfg["strain"]["enabled"] = True
    cfg["strain"]["relax_hydrogens"] = True
    est_2 = C.estimate(cfg)
    assert est_2["strain_jobs"] == 2 * 2 * 2  # 2 mols x 2 solvents x (hopt + sp)
    assert est_2["total_orca_jobs"] == base + 8

    cfg["strain"]["relax_hydrogens"] = False
    est_1 = C.estimate(cfg)
    assert est_1["strain_jobs"] == 2 * 2 * 1
    assert est_1["total_orca_jobs"] == base + 4

    sub = EN.sub_config(cfg, tmp_path / "ens")
    assert sub["strain"]["enabled"] is False
    assert sub["export"]["charges"] is False
