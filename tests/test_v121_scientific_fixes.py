"""Behavioral offline regression tests for v1.2.1 scientific, microsolv, charge export,
and report fixes (B6, B7, B10, M3, M6, M8, M9, M10, M11, M12).
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dftfig import charge_export, config, geom, microsolv, mlp, molecules, params, properties, report, runner, strain


# ------------------------------------------------------------------ B6: already-ionized SDF neutral parent
def test_already_ionized_sdf_uses_neutral_parent_for_medchem_properties(tmp_path: Path):
    """B6: Already-ionized SDF (Ibuprofen-, Lidocaine+) must match neutral parent clogP/HBD/logD74/CNS MPO."""
    sdf_dir = tmp_path / "mols"
    sdf_dir.mkdir()

    def _write_sdf(name: str, smi: str):
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        AllChem.EmbedMolecule(m, randomSeed=42)
        m.SetProp("_Name", name)
        Chem.MolToMolFile(m, str(sdf_dir / f"{name}.sdf"))

    _write_sdf("Ibuprofen_ion", "CC(C)Cc1ccc(C(C)C(=O)[O-])cc1")
    _write_sdf("Ibuprofen_neu", "CC(C)Cc1ccc(C(C)C(=O)O)cc1")
    _write_sdf("Lidocaine_ion", "CC[NH+](CC)CC(=O)Nc1c(C)cccc1C")
    _write_sdf("Lidocaine_neu", "CCN(CC)CC(=O)Nc1c(C)cccc1C")
    _write_sdf("Choline", "C[N+](C)(C)CCO")

    for ph in (None, 7.4):
        cfg = params.defaults()
        cfg["execution"]["work_dir"] = str(tmp_path / f"runs_{ph}")
        cfg["molecules"]["structure_source"] = "sdf"
        cfg["molecules"]["sdf_dir"] = str(sdf_dir)
        cfg["molecules"]["protonation_ph"] = ph
        cfg["figures"]["pka_source"] = "builtin"

        specs = molecules.load_molecules(cfg)
        assert specs["Ibuprofen_ion"].parent_mol is not None
        assert specs["Lidocaine_ion"].parent_mol is not None
        assert Chem.GetFormalCharge(specs["Ibuprofen_ion"].parent_mol) == 0
        assert Chem.GetFormalCharge(specs["Lidocaine_ion"].parent_mol) == 0
        # Permanently charged quaternary ammonium stays +1
        assert Chem.GetFormalCharge(specs["Choline"].parent_mol) == 1

        parent_mols = {n: s.parent_mol for n, s in specs.items()}
        rd = {n: mlp.rdkit_properties(m) for n, m in parent_mols.items()}
        pdf = properties.load_properties(cfg, rd, mols=parent_mols, specs=specs).set_index("molecule")
        for col in ("clogP_rdkit", "HBD", "logD74", "cns_mpo"):
            assert pdf.loc["Ibuprofen_ion", col] == pytest.approx(pdf.loc["Ibuprofen_neu", col], abs=1e-4)
            assert pdf.loc["Lidocaine_ion", col] == pytest.approx(pdf.loc["Lidocaine_neu", col], abs=1e-4)


# ------------------------------------------------------------------ B7 & M11: strain + use_sdf_geometry & xyz RMSD
def test_use_sdf_geometry_false_clears_has_3d_and_strain_skips(tmp_path: Path, capsys):
    """B7: When use_sdf_geometry: false, geom.build_all clears spec.has_3d and strain.stage skips with hint."""
    sdf_dir = tmp_path / "mols"
    sdf_dir.mkdir()
    m = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(m, randomSeed=42)
    m.SetProp("_Name", "EtOH")
    Chem.MolToMolFile(m, str(sdf_dir / "EtOH.sdf"))

    cfg = params.defaults()
    cfg["execution"]["work_dir"] = str(tmp_path / "runs")
    cfg["molecules"]["structure_source"] = "sdf"
    cfg["molecules"]["sdf_dir"] = str(sdf_dir)
    cfg["molecules"]["use_sdf_geometry"] = False
    cfg["strain"]["enabled"] = True

    specs = molecules.load_molecules(cfg)
    assert specs["EtOH"].has_3d is True
    geom.build_all(cfg, specs)
    assert specs["EtOH"].has_3d is False

    df = strain.stage(cfg, specs)
    assert df.empty
    out = capsys.readouterr().out
    assert "use_sdf_geometry: true" in out


def test_strain_warns_on_xyz_rmsd_atom_order_mismatch(tmp_path: Path, monkeypatch, capsys):
    """M11: Warn explicitly when structure_source=xyz atom order differs from companion SMILES -> NaN RMSD."""
    xyz_dir = tmp_path / "xyzs"
    xyz_dir.mkdir()
    # Water with atom order H, H, O instead of SMILES order O, H, H
    (xyz_dir / "Water.xyz").write_text(
        "3\nwater\nH 0.95 0.0 0.0\nH -0.24 0.92 0.0\nO 0.0 0.0 0.0\n",
        encoding="utf-8",
    )
    (xyz_dir / "Water.smi").write_text("O Water\n", encoding="utf-8")

    cfg = params.defaults()
    cfg["execution"]["work_dir"] = str(tmp_path / "runs")
    cfg["molecules"]["structure_source"] = "xyz"
    cfg["molecules"]["xyz_dir"] = str(xyz_dir)
    cfg["molecules"]["definitions"] = {"Water": "O"}
    cfg["strain"]["enabled"] = True
    cfg["strain"]["relax_hydrogens"] = False
    cfg["solvation"]["solvents"] = ["water"]

    specs = molecules.load_molecules(cfg)
    d = Path(cfg["execution"]["work_dir"]) / "Water" / "water"
    d.mkdir(parents=True)
    fake_sp = (
        "CARTESIAN COORDINATES (ANGSTROEM)\n"
        "---------------------------------\n"
        "  H   0.95 0.00 0.00\n"
        "  H  -0.24 0.92 0.00\n"
        "  O   0.00 0.00 0.00\n\n"
        "FINAL SINGLE POINT ENERGY      -76.40000000\n"
        "****ORCA TERMINATED NORMALLY****\n"
    )
    (d / "Water_water_sp.out").write_text(fake_sp, encoding="utf-8")
    (d / "Water_water_opt.out").write_text(fake_sp, encoding="utf-8")

    def _fake_run(_cfg, jobs):
        out_res = []
        for inp, label in jobs:
            out = Path(inp).with_suffix(".out")
            out.write_text(fake_sp, encoding="utf-8")
            out_res.append(runner.JobResult(ok=True, input=str(inp), output=str(out), label=label))
        return out_res

    monkeypatch.setattr(runner, "run_many", _fake_run)
    df = strain.stage(cfg, specs)
    assert len(df) == 1
    assert pd.isna(df.loc[0, "pose_heavy_rmsd_A"])
    out = capsys.readouterr().out
    assert "heavy-atom RMSD unavailable" in out


# ------------------------------------------------------------------ B10 & M10: multi-solvent microsolv isolation
def test_microsolv_multi_solvent_isolation_and_skips_failed_cluster_nmr(tmp_path: Path, monkeypatch):
    """B10 & M10: No shared <cname>_start.xyz clobber across solvents, and failed clusters never run GIAO NMR."""
    cfg = params.defaults()
    cfg["execution"]["work_dir"] = str(tmp_path / "runs")
    cfg["molecules"]["structure_source"] = "smiles"
    cfg["molecules"]["definitions"] = {"EtOH": "CCO"}
    cfg["solvation"]["solvents"] = ["water", "dmso"]
    cfg["nmr"]["enabled"] = True
    cfg["nmr"]["explicit_solvent"] = 1
    cfg["nmr"]["cluster_xtb_preopt"] = False
    cfg["nmr"]["cluster_max_restarts"] = 0

    work = Path(cfg["execution"]["work_dir"])
    specs = molecules.load_molecules(cfg)
    m = Chem.Mol(specs["EtOH"].mol)
    AllChem.EmbedMolecule(m, randomSeed=42)
    sol_lines = Chem.MolToXYZBlock(m).splitlines()
    n_sol = int(sol_lines[0].strip())

    for solv in ("water", "dmso"):
        d = work / "EtOH" / solv
        d.mkdir(parents=True)
        (d / f"EtOH_{solv}_opt.xyz").write_text(Chem.MolToXYZBlock(m), encoding="utf-8")

    # Distinct solvent clusters: water adds 1 O atom, dmso adds 1 S atom
    cluster_by_solv = {
        "water": "\n".join([str(n_sol + 1), "water_cluster", *sol_lines[2:], "O 4.0 0.0 0.0"]) + "\n",
        "dmso": "\n".join([str(n_sol + 1), "dmso_cluster", *sol_lines[2:], "S 5.0 0.0 0.0"]) + "\n",
    }
    nmr_called_solvents: list[str] = []

    def _fake_run_many(_cfg, jobs):
        out_res = []
        for inp, label in jobs:
            inp = Path(inp)
            out = inp.with_suffix(".out")
            solv = "water" if "water" in inp.stem else "dmso"
            if inp.stem.endswith("_solvator"):
                out.write_text("****ORCA TERMINATED NORMALLY****\n", encoding="utf-8")
                (inp.parent / f"{inp.stem}.solvator.xyz").write_text(cluster_by_solv[solv], encoding="utf-8")
                out_res.append(runner.JobResult(ok=True, input=str(inp), output=str(out), label=label))
            elif inp.stem.endswith("_opt"):
                # Verify per-solvent start xyz was NOT clobbered by the other solvent!
                start_txt = (inp.parent / "EtOH_microsolv_start.xyz").read_text()
                assert (f"{solv}_cluster") in start_txt
                (inp.parent / f"{inp.stem}.xyz").write_text(cluster_by_solv[solv], encoding="utf-8")
                if solv == "water":
                    out.write_text(
                        "GEOMETRY OPTIMIZATION CYCLE   2\n"
                        "***               THE OPTIMIZATION HAS CONVERGED     ***\n"
                        "HURRAY\n"
                        "****ORCA TERMINATED NORMALLY****\n",
                        encoding="utf-8",
                    )
                    out_res.append(runner.JobResult(ok=True, input=str(inp), output=str(out), label=label))
                else:
                    # dmso cluster fails convergence -> must be excluded from GIAO NMR (M10)
                    out.write_text(
                        "GEOMETRY OPTIMIZATION CYCLE   2\n"
                        "The optimization did not converge\n"
                        "****ORCA TERMINATED NORMALLY****\n",
                        encoding="utf-8",
                    )
                    out_res.append(runner.JobResult(ok=False, input=str(inp), output=str(out), label=label))
            elif inp.stem.endswith("_nmr"):
                nmr_called_solvents.append(solv)
                rows = ["CHEMICAL SHIELDING SUMMARY (ppm)", "Nucleus Element Isotropic Anisotropy", "--- --- --- ---"]
                for idx, a in enumerate(m.GetAtoms()):
                    rows.append(f"  {idx:3d}      {a.GetSymbol():2s}       28.000         1.000")
                rows.append("****ORCA TERMINATED NORMALLY****")
                out.write_text("\n".join(rows) + "\n", encoding="utf-8")
                out_res.append(runner.JobResult(ok=True, input=str(inp), output=str(out), label=label))
        return out_res

    monkeypatch.setattr(runner, "run_many", _fake_run_many)
    failures: list[str] = []
    res = microsolv.run(cfg, specs, {"water": [], "dmso": []}, lambda _s: {"H": 31.8}, failures=failures)
    assert res is not None
    # B10: No shared molecule-level start xyz created
    assert not (work / "EtOH_microsolv" / "EtOH_microsolv_start.xyz").exists()
    # M10: GIAO NMR ran ONLY for converged water cluster, NEVER for unconverged dmso cluster
    assert nmr_called_solvents == ["water"]
    # Final failure recorded for unconverged dmso cluster
    assert len(failures) == 1 and "dmso" in failures[0]


# ------------------------------------------------------------------ M6 & M8: oxoanion MOL2 + charge_export advisories
@pytest.mark.parametrize("name,smi,expect_oco2", [
    ("acetate", "CC(=O)[O-]", True),
    ("bicarbonate", "OC(=O)[O-]", True),
    ("methylphosphate2-", "COP(=O)([O-])[O-]", True),
    ("methylphosphate1-", "COP(=O)(O)[O-]", True),
    ("mesylate", "CS(=O)(=O)[O-]", True),
    ("tosylate", "Cc1ccc(S(=O)(=O)[O-])cc1", True),
    ("carbonate", "[O-]C(=O)[O-]", False),
    ("nitrobenzene", "O=[N+]([O-])c1ccccc1", False),
])
def test_charge_export_oxoanion_mol2_roundtrip(tmp_path: Path, name: str, smi: str, expect_oco2: bool):
    """M8: Resonance-equivalent oxoanions emit valid Tripos .mol2 and round-trip through RDKit with exact charge."""
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    AllChem.EmbedMolecule(m, randomSeed=42)
    coords = [tuple(p) for p in m.GetConformer().GetPositions()]
    q = [Chem.GetFormalCharge(m) / m.GetNumAtoms()] * m.GetNumAtoms()
    out = tmp_path / f"{name}.mol2"
    charge_export.write_mol2(m, coords, q, name, out)
    txt = out.read_text(encoding="utf-8")
    assert ("O.co2" in txt) is expect_oco2
    rt = Chem.MolFromMol2Block(txt, sanitize=True, removeHs=False)
    assert rt is not None, f"RDKit failed to sanitize MOL2 for {name}"
    assert Chem.GetFormalCharge(rt) == Chem.GetFormalCharge(m)


def test_m6_charge_export_advisory_and_missing_scheme_message(tmp_path: Path, capsys):
    cfg = params.defaults()
    cfg["execution"]["work_dir"] = str(tmp_path / "runs")
    cfg["molecules"]["structure_source"] = "smiles"
    cfg["molecules"]["definitions"] = {"ANIL": "Nc1ccccc1"}
    cfg["property"]["population"] = "Hirshfeld"
    cfg["export"]["charges"] = True
    cfg["export"]["charge_scheme"] = "RESP"

    adv = config.advisories(cfg)
    assert any("export.charge_scheme" in a and "RESP" in a for a in adv)

    # Put a real SP output containing Hirshfeld/Loewdin/Mulliken (no RESP)
    d = Path(cfg["execution"]["work_dir"]) / "ANIL" / "water"
    d.mkdir(parents=True)
    fixture = Path(__file__).parent / "fixtures" / "ANIL_water_sp.out"
    (d / "ANIL_water_sp.out").write_text(fixture.read_text(), encoding="utf-8")

    written = charge_export.export_run(cfg)
    assert written == []
    out = capsys.readouterr().out
    assert "were not computed" in out


# ------------------------------------------------------------------ M3, M9, M12: report.py fixes
def test_report_nmr_wording_medium_columns_and_opt_level_strain(tmp_path: Path):
    work = tmp_path / "runs"
    work.mkdir()
    cfg = params.defaults()
    cfg["execution"]["work_dir"] = str(work)
    cfg["solvation"]["solvents"] = ["water", "dmso"]
    cfg["property"]["enabled"] = False
    cfg["nmr"]["enabled"] = True
    cfg["uvvis"]["enabled"] = True
    cfg["strain"]["enabled"] = True

    pd.DataFrame([
        {"molecule": "MolA", "medium": "water", "E_sp_Eh": -100.0, "e_homo_eV": -6.0, "e_lumo_eV": -1.0,
         "gap_eV": 5.0, "dipole_D": 2.0, "warnings": ""},
    ]).to_csv(work / "descriptors.csv", index=False)
    pd.DataFrame([
        {"molecule": "MolA", "medium": "water", "element": "H", "n_atoms": 2, "exchangeable": False,
         "shift_ppm": 7.25, "source": "single optimized structure"},
        {"molecule": "MolA", "medium": "dmso", "element": "H", "n_atoms": 2, "exchangeable": False,
         "shift_ppm": 7.40, "source": "single optimized structure"},
        {"molecule": "MolA", "medium": "water", "element": "C", "n_atoms": 1, "exchangeable": False,
         "shift_ppm": 128.4, "source": "single optimized structure"},
        {"molecule": "MolA", "medium": "dmso", "element": "C", "n_atoms": 1, "exchangeable": False,
         "shift_ppm": 129.1, "source": "single optimized structure"},
    ]).to_csv(work / "nmr_environments.csv", index=False)
    pd.DataFrame([
        {"molecule": "MolA", "medium": "water", "n_states": 10, "first_bright_nm": 280.0,
         "first_bright_fosc": 0.15, "strongest_nm": 240.0, "strongest_fosc": 0.40, "last_state_nm": 190.0},
        {"molecule": "MolA", "medium": "dmso", "n_states": 10, "first_bright_nm": 285.0,
         "first_bright_fosc": 0.16, "strongest_nm": 245.0, "strongest_fosc": 0.42, "last_state_nm": 192.0},
    ]).to_csv(work / "uvvis_summary.csv", index=False)
    pd.DataFrame([
        {"molecule": "MolA", "medium": "water", "relax_hydrogens": True, "energy_level": "opt",
         "pose_strain_kcal": 1.8, "pose_heavy_rmsd_A": 0.35, "pose_strain_class": "low", "status": "ok"},
    ]).to_csv(work / "pose_strain.csv", index=False)

    blocks, _cite = report.build_blocks(cfg)
    paras = "\n".join(b[1] for b in blocks if b[0] == "p")
    # M3: topological graph symmetry wording, never "fast exchange" as a claim
    assert "molecular graph symmetry" in paras
    assert "averaged (fast exchange)" not in paras
    # M12: optimization-level strain wording when energy_level == "opt"
    assert "compared directly at the optimization level" in paras
    assert "property level" not in paras.split("Bioactive pose conformational strain")[1]

    # M9: Medium column present in multi-solvent 1H NMR, 13C NMR, and UV-Vis tables
    tables = [b for b in blocks if b[0] == "table"]
    nmr_h = [b for b in tables if "Computed 1H shifts" in " ".join(b[1])]
    nmr_c = [b for b in tables if "Computed 13C shifts" in " ".join(b[1])]
    uv_t = [b for b in tables if "First bright band" in " ".join(b[1])]
    assert nmr_h and "Medium" in nmr_h[0][1]
    assert nmr_c and "Medium" in nmr_c[0][1]
    assert uv_t and "Medium" in uv_t[0][1]
