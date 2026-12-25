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


# ============================================================ M7, M3 (diastereotopic), L1-L10, L13
def test_m7_polyprotic_smarts_ionization():
    """M7: Polyprotic phosphates/phosphonates and polycarboxylic/1,2-diamine acids ionize properly at pH 7.4."""
    from dftfig import pka

    cases = [
        ("phosphoserine", "NC(COP(=O)(O)O)C(=O)O", -2),
        ("methylphosphate", "COP(=O)(O)O", -2),
        ("phosphoric_acid", "OP(=O)(O)O", -2),
        ("edta", "OC(=O)CN(CC(=O)O)CCN(CC(=O)O)CC(=O)O", -3),
        ("citric_acid", "OC(=O)CC(O)(C(=O)O)CC(=O)O", -3),
    ]
    for name, smi, expected_q in cases:
        m = Chem.MolFromSmiles(smi)
        res = pka.protonate_at_ph(m, 7.4)
        assert res["charge"] == expected_q, f"{name}: got q={res['charge']}, expected {expected_q}"


def test_m3_diastereotopic_detection_and_report_flagging(tmp_path: Path):
    """M3: Mislow-Raban isotope test flags diastereotopic environments without false positives on enantiotopic/homotopic."""
    from dftfig import nmr

    # 2-butanol (R): CH2 next to chiral center is diastereotopic
    but2 = Chem.AddHs(Chem.MolFromSmiles("CC[C@H](O)C"))
    envs_but2 = nmr.environments(but2, "H")
    assert any(e["n"] == 2 and e["diastereotopic"] is True for e in envs_but2)

    # Ethanol: CH2 is enantiotopic (NOT diastereotopic)
    etoh = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    assert all(e["diastereotopic"] is False for e in nmr.environments(etoh, "H"))

    # S-ibuprofen: isobutyl terminal methyl carbons are diastereotopic
    ibu = Chem.AddHs(Chem.MolFromSmiles("CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1"))
    c_envs = nmr.environments(ibu, "C")
    assert any(e["n"] == 2 and e["diastereotopic"] is True for e in c_envs)

    # shift_tables writes diastereotopic column and report.py annotates it with asterisk + caption
    sigma = {a.GetIdx(): 28.0 for a in but2.GetAtoms() if a.GetSymbol() == "H"}
    _atoms_df, envs_df = nmr.shift_tables(but2, sigma, {"H": 31.8}, "But2", "cdcl3", "single")
    assert "diastereotopic" in envs_df.columns
    assert bool(envs_df["diastereotopic"].any())

    work = tmp_path / "runs"
    work.mkdir()
    cfg = params.defaults()
    cfg["execution"]["work_dir"] = str(work)
    cfg["nmr"]["enabled"] = True
    pd.DataFrame([
        {"molecule": "But2", "medium": "cdcl3", "E_sp_Eh": -200.0, "e_homo_eV": -6.0, "e_lumo_eV": 0.5,
         "gap_eV": 6.5, "dipole_D": 1.6, "warnings": ""},
    ]).to_csv(work / "descriptors.csv", index=False)
    envs_df.to_csv(work / "nmr_environments.csv", index=False)
    blocks, _ = report.build_blocks(cfg)
    nmr_tbl = next(b for b in blocks if b[0] == "table" and "Computed 1H shifts" in " ".join(b[1]))
    assert "diastereotopic*" in nmr_tbl[2][0][-1]
    assert "chemically inequivalent" in nmr_tbl[3]


def test_l1_single_sign_esp_variance_nan_and_report_dash(tmp_path: Path):
    """L1: Empty positive or negative ESP surface has NaN variance, esp_nu = 0.0, and renders as '—' in report."""
    import numpy as np
    from dftfig import cubes, esp_surface

    # Synthetic spherical density bracketing 0.001 a.u. with strictly positive ESP
    n = 15
    grid = np.linspace(-3.0, 3.0, n)
    xx, yy, zz = np.meshgrid(grid, grid, grid, indexing="ij")
    r2 = xx ** 2 + yy ** 2 + zz ** 2
    dens_data = np.exp(-r2 / 0.8)
    esp_pos_data = np.full_like(dens_data, +0.05) + 0.01 * xx  # strictly positive everywhere
    esp_neg_data = np.full_like(dens_data, -0.05) + 0.01 * xx  # strictly negative everywhere
    origin = np.array([-3.0, -3.0, -3.0])
    axes = np.eye(3) * (6.0 / (n - 1))

    d_path = tmp_path / "eldens.cube"
    ep_path = tmp_path / "esp_pos.cube"
    en_path = tmp_path / "esp_neg.cube"
    cubes.write_cube(cubes.Cube("d", "d", origin, (n, n, n), axes, [6], [6.0], np.zeros((1, 3)), dens_data), d_path)
    cubes.write_cube(cubes.Cube("e", "e", origin, (n, n, n), axes, [6], [6.0], np.zeros((1, 3)), esp_pos_data), ep_path)
    cubes.write_cube(cubes.Cube("e", "e", origin, (n, n, n), axes, [6], [6.0], np.zeros((1, 3)), esp_neg_data), en_path)

    g_pos, _ = esp_surface.analyze_cubes(d_path, ep_path, isovalue=0.001)
    assert np.isnan(g_pos["esp_var_neg_kcal2"]) and np.isnan(g_pos["esp_mean_neg_kcal"])
    assert g_pos["esp_var_pos_kcal2"] > 0.0 and g_pos["esp_nu"] == 0.0

    g_neg, _ = esp_surface.analyze_cubes(d_path, en_path, isovalue=0.001)
    assert np.isnan(g_neg["esp_var_pos_kcal2"]) and np.isnan(g_neg["esp_mean_pos_kcal"])
    assert g_neg["esp_var_neg_kcal2"] > 0.0 and g_neg["esp_nu"] == 0.0

    # Report renders NaN variance as em-dash "—"
    work = tmp_path / "runs"
    work.mkdir()
    cfg = params.defaults()
    cfg["execution"]["work_dir"] = str(work)
    pd.DataFrame([
        {"molecule": "Cation", "medium": "water", "E_sp_Eh": -100.0, "e_homo_eV": -8.0, "e_lumo_eV": -2.0,
         "gap_eV": 6.0, "dipole_D": 0.0, "warnings": "", **g_pos},
    ]).to_csv(work / "descriptors.csv", index=False)
    blocks, _ = report.build_blocks(cfg)
    esp_tbl = next(b for b in blocks if b[0] == "table" and "Vs,max (kcal/mol)" in b[1])
    neg_var_idx = esp_tbl[1].index("sigma_-^2")
    assert esp_tbl[2][0][neg_var_idx] == "—"


def test_l3_bridging_hydride_folding_conserves_sum():
    """L3: Bridging H bonded to 2 heavy atoms splits its value equally so molecular sum is conserved."""
    from dftfig import descriptors

    # Diborane-like synthetic graph: B0 - H2 - B1 (H2 bridges B0 and B1) + terminal H3 on B0
    rw = Chem.RWMol()
    b0 = rw.AddAtom(Chem.Atom(5))
    b1 = rw.AddAtom(Chem.Atom(5))
    h_bridge = rw.AddAtom(Chem.Atom(1))
    h_term = rw.AddAtom(Chem.Atom(1))
    rw.AddBond(b0, h_bridge, Chem.BondType.SINGLE)
    rw.AddBond(b1, h_bridge, Chem.BondType.SINGLE)
    rw.AddBond(b0, h_term, Chem.BondType.SINGLE)
    mol = rw.GetMol()

    raw = [0.20, 0.30, 0.40, 0.10]  # sum = 1.00
    folded = descriptors._fold_heavy_values(mol, raw)
    assert folded is not None
    # B0 gets 0.20 + 0.40/2 + 0.10 = 0.50; B1 gets 0.30 + 0.40/2 = 0.50 -> sum = 1.00!
    assert folded[0] == pytest.approx(0.50)
    assert folded[1] == pytest.approx(0.50)
    assert pd.isna(folded[2]) and pd.isna(folded[3])
    assert (folded[0] + folded[1]) == pytest.approx(sum(raw))


def test_l4_and_l5_nmr_conformer_validation_and_reference_warning(capsys):
    """L4 & L5: average_shieldings skips truncated conformers with warning; reference_shielding warns on inequivalent ref."""
    from dftfig import nmr

    # L4: conformer 1 is truncated (missing atom 2) -> skipped rather than intersecting atom 2 away!
    avg = nmr.average_shieldings(
        [{0: 30.0, 1: 25.0, 2: 20.0}, {0: 32.0, 1: 27.0}, {0: 28.0, 1: 23.0, 2: 22.0}],
        [0.5, 0.3, 0.2],
    )
    assert set(avg.keys()) == {0, 1, 2}
    # Renormalized over conformers 0 (0.5) and 2 (0.2) -> weights 5/7 and 2/7
    assert avg[2] == pytest.approx((0.5 * 20.0 + 0.2 * 22.0) / 0.7)
    assert "skipped 1 conformer(s)" in capsys.readouterr().out

    # L5: multi-environment reference molecule (ethanol has 3 H environments) triggers warning
    etoh = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    rows = [{"index": i, "element": "H", "sigma": 28.0} for i in range(6)]
    nmr.reference_shielding(rows, "H", mol=etoh)
    assert "topologically inequivalent" in capsys.readouterr().out


def test_l6_and_l7_strain_nan_imaginary_and_independent_ensemble_strain(tmp_path: Path, monkeypatch, capsys):
    """L6 & L7: n_imaginary=NaN is not treated as confirmed minimum; ensemble strain computed even without monomer ref."""
    sdf_dir = tmp_path / "mols"
    sdf_dir.mkdir()
    m = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(m, randomSeed=42)
    m.SetProp("_Name", "EtOH")
    Chem.MolToMolFile(m, str(sdf_dir / "EtOH.sdf"))

    work = tmp_path / "runs"
    cfg = params.defaults()
    cfg["execution"]["work_dir"] = str(work)
    cfg["molecules"]["structure_source"] = "sdf"
    cfg["molecules"]["sdf_dir"] = str(sdf_dir)
    cfg["strain"]["enabled"] = True
    cfg["strain"]["relax_hydrogens"] = False
    cfg["solvation"]["solvents"] = ["water"]

    # Ensemble has 1 conformer with NaN n_imaginary (run_freq: false) and valid E_sp_Eh
    ens_runs = work / "ensemble" / "runs"
    ens_runs.mkdir(parents=True)
    pd.DataFrame([
        {"parent": "EtOH", "conformer": "EtOH_c01", "medium": "water", "n_imaginary": float("nan")},
    ]).to_csv(work / "ensemble_conformers.csv", index=False)
    pd.DataFrame([
        {"molecule": "EtOH_c01", "medium": "water", "E_sp_Eh": -155.0050},
    ]).to_csv(ens_runs / "descriptors.csv", index=False)

    # Pose SP completes with -155.0000 Eh, while monomer EtOH_water_sp.out is intentionally ABSENT!
    fake_pose_sp = (
        "FINAL SINGLE POINT ENERGY      -155.00000000\n"
        "****ORCA TERMINATED NORMALLY****\n"
    )

    def _fake_run(_cfg, jobs):
        out_res = []
        for inp, label in jobs:
            out = Path(inp).with_suffix(".out")
            out.write_text(fake_pose_sp, encoding="utf-8")
            out_res.append(runner.JobResult(ok=True, input=str(inp), output=str(out), label=label))
        return out_res

    monkeypatch.setattr(runner, "run_many", _fake_run)
    specs = molecules.load_molecules(cfg)
    df = strain.stage(cfg, specs)
    assert len(df) == 1
    # Monomer ref missing -> status != ok & pose_strain_kcal is NaN, YET pose_strain_vs_ensemble_kcal IS computed (L7)!
    assert df.loc[0, "status"] == "reference energy missing"
    assert pd.isna(df.loc[0, "pose_strain_kcal"])
    assert df.loc[0, "pose_strain_vs_ensemble_kcal"] == pytest.approx(0.0050 * 627.509474, abs=1e-2)
    # L6: explicit warning emitted for NaN n_imaginary
    assert "lack frequency data" in capsys.readouterr().out


def test_l8_esp_cube_cleans_vpot_grid_on_failure(tmp_path: Path):
    """L8: Failing orca_vpot runs via tracked subprocess and removes vpot_grid.xyz in finally."""
    import numpy as np
    from dftfig import cubes

    bin_dir = tmp_path / "orca_bin"
    bin_dir.mkdir()
    fake_orca = bin_dir / "orca"
    fake_orca.write_text("#!/bin/sh\nexit 0\n")
    fake_orca.chmod(0o755)
    fake_vpot = bin_dir / "orca_vpot"
    fake_vpot.write_text("#!/bin/sh\necho 'simulated failure' >&2\nexit 1\n")
    fake_vpot.chmod(0o755)

    cfg = params.defaults()
    cfg["execution"]["work_dir"] = str(tmp_path / "runs")
    cfg["execution"]["orca_path"] = str(fake_orca)
    cfg["execution"]["resume"] = False
    d = Path(cfg["execution"]["work_dir"]) / "Mol" / "water"
    d.mkdir(parents=True)
    cubes.write_cube(
        cubes.Cube("d", "d", np.zeros(3), (2, 2, 2), np.eye(3) * 0.5, [8], [8.0], np.zeros((1, 3)), np.ones((2, 2, 2))),
        d / "eldens.cube",
    )
    (d / "Mol_water_sp.gbw").write_bytes(b"fake")

    res = cubes.esp_cube(cfg, "Mol", "water")
    assert res is None
    assert not (d / "vpot_grid.xyz").exists(), "vpot_grid.xyz must be cleaned up on failure"
    assert not (d / "vpot.out").exists()


def test_l9_report_guards_corrupt_csv_png_and_filters_stale_figures(tmp_path: Path):
    """L9: Report skips empty/corrupt CSVs & PNGs without crashing and ignores stale unconfigured figures."""
    from PIL import Image

    work = tmp_path / "runs"
    fig_dir = work / "figures"
    fig_dir.mkdir(parents=True)
    cfg = params.defaults()
    cfg["execution"]["work_dir"] = str(work)
    cfg["figures"]["which"] = ["frontier_orbitals", "nmr_spectrum"]

    pd.DataFrame([
        {"molecule": "MolA", "medium": "water", "E_sp_Eh": -100.0, "e_homo_eV": -6.0, "e_lumo_eV": -1.0,
         "gap_eV": 5.0, "dipole_D": 2.0, "warnings": ""},
    ]).to_csv(work / "descriptors.csv", index=False)
    # 0-byte empty CSVs must NOT raise EmptyDataError
    (work / "pose_strain.csv").write_text("", encoding="utf-8")
    (work / "nmr_environments.csv").write_text("", encoding="utf-8")

    # Valid configured figure + valid companion 13C figure + stale unconfigured figure + corrupt PNG
    Image.new("RGB", (64, 48), "white").save(fig_dir / "frontier_orbitals.png")
    Image.new("RGB", (64, 48), "white").save(fig_dir / "nmr_13c_spectrum.png")
    Image.new("RGB", (64, 48), "white").save(fig_dir / "stale_unconfigured.png")
    (fig_dir / "nmr_spectrum.png").write_bytes(b"")  # 0-byte corrupt PNG

    blocks, _ = report.build_blocks(cfg)
    imgs = [Path(b[1]).name for b in blocks if b[0] == "image"]
    assert "frontier_orbitals.png" in imgs
    assert "nmr_13c_spectrum.png" in imgs
    assert "stale_unconfigured.png" not in imgs

    # If python-docx is installed, to_docx must NOT crash on the 0-byte nmr_spectrum.png
    try:
        import docx  # noqa: F401
        out_docx = report.to_docx(blocks, tmp_path / "report.docx")
        assert out_docx.is_file()
    except ImportError:
        pass


def test_l10_microsolv_handles_truncated_solvator_xyz(tmp_path: Path, monkeypatch):
    """L10: Truncated *.solvator.xyz logs warning and sets aside stale files instead of crashing."""
    cfg = params.defaults()
    cfg["execution"]["work_dir"] = str(tmp_path / "runs")
    cfg["molecules"]["structure_source"] = "smiles"
    cfg["molecules"]["definitions"] = {"EtOH": "CCO"}
    cfg["solvation"]["solvents"] = ["dmso"]
    cfg["nmr"]["enabled"] = True
    cfg["nmr"]["explicit_solvent"] = 1

    work = Path(cfg["execution"]["work_dir"])
    specs = molecules.load_molecules(cfg)
    m = Chem.Mol(specs["EtOH"].mol)
    AllChem.EmbedMolecule(m, randomSeed=42)
    d = work / "EtOH" / "dmso"
    d.mkdir(parents=True)
    (d / "EtOH_dmso_opt.xyz").write_text(Chem.MolToXYZBlock(m), encoding="utf-8")

    def _fake_run(_cfg, jobs):
        out_res = []
        for inp, label in jobs:
            inp = Path(inp)
            out = inp.with_suffix(".out")
            out.write_text("****ORCA TERMINATED NORMALLY****\n", encoding="utf-8")
            # Write truncated/corrupt solvator xyz (declares 50 atoms, has 0 lines)
            (inp.parent / f"{inp.stem}.solvator.xyz").write_text("50\ntruncated\n", encoding="utf-8")
            out_res.append(runner.JobResult(ok=True, input=str(inp), output=str(out), label=label))
        return out_res

    monkeypatch.setattr(runner, "run_many", _fake_run)
    failures: list[str] = []
    res = microsolv.run(cfg, specs, {"dmso": []}, lambda _s: {"H": 31.8}, failures=failures)
    assert res is None
    assert len(failures) == 1 and "truncated SOLVATOR" in failures[0]
    sdir = d / "microsolv"
    assert (sdir / "EtOH_dmso_solvator.stale.out").exists()
    assert (sdir / "EtOH_dmso_solvator.solvator.stale.xyz").exists()


def test_l13_pkasso_cache_lock_thread_safety():
    """L13: Concurrent clear_caches() + cache reads/writes never raise KeyError."""
    import threading
    from dftfig import pka_pkasso

    errors: list[Exception] = []

    def _clearer():
        for _ in range(200):
            try:
                pka_pkasso.clear_caches()
            except Exception as exc:
                errors.append(exc)

    def _reader():
        for i in range(200):
            try:
                with pka_pkasso._CACHE_LOCK:
                    pka_pkasso._STARTS[f"exe_{i % 5}"] = ""
                    _ = pka_pkasso._STARTS.get(f"exe_{i % 5}")
            except Exception as exc:
                errors.append(exc)

    threads = [threading.Thread(target=_clearer), threading.Thread(target=_reader),
               threading.Thread(target=_reader)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert errors == []

