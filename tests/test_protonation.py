"""Offline tests for opt-in pH-aware protonation (molecules.protonation_ph)."""
from __future__ import annotations

import stat
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dftfig import ensemble, figureapi, geom, mlp, molecules, params, pka, pka_pkasso, properties, provenance
from dftfig.figures import lipophilicity, speciation

IBUPROFEN = "CC(C)Cc1ccc(C(C)C(=O)O)cc1"
LIDOCAINE = "CCN(CC)CC(=O)Nc1c(C)cccc1C"
PROPRANOLOL = "CC(C)NCC(O)COc1cccc2ccccc12"
METFORMIN = "CN(C)C(=N)NC(=N)N"
CAFFEINE = "Cn1c(=O)c2c(ncn2C)n(C)c1=O"
GLYCINE = "NCC(=O)O"
QUAT = "C[N+](C)(C)C"


def _cfg(tmp_path: Path, **overrides) -> dict:
    cfg = params.defaults()
    cfg["execution"]["work_dir"] = str(tmp_path)
    cfg["molecules"]["structure_source"] = "smiles"
    cfg["solvation"]["solvents"] = ["water"]
    cfg["figures"]["reference_solvent"] = "water"
    for k, v in overrides.items():
        sec, name = k.split(".", 1)
        cfg[sec][name] = v
    return cfg


def test_smarts_protonation_acids_bases_zwitterions_biguanides_and_quats():
    # Acid: Ibuprofen at pH 7.4 -> carboxylate (-1); at pH 2.0 -> neutral (0)
    ibu = Chem.AddHs(Chem.MolFromSmiles(IBUPROFEN))
    r_ibu_74 = pka.protonate_at_ph(ibu, 7.4)
    assert r_ibu_74["changed"] is True and r_ibu_74["charge"] == -1
    assert "[O-]" in r_ibu_74["smiles"]
    r_ibu_20 = pka.protonate_at_ph(ibu, 2.0)
    assert r_ibu_20["changed"] is False and r_ibu_20["charge"] == 0

    # Bases: Lidocaine (pKa ~7.8) and Propranolol (pKa ~9.5) at pH 7.4 -> +1; at pH 12.0 -> 0
    lido = Chem.AddHs(Chem.MolFromSmiles(LIDOCAINE))
    r_lido_74 = pka.protonate_at_ph(lido, 7.4)
    assert r_lido_74["changed"] is True and r_lido_74["charge"] == 1
    assert pka.protonate_at_ph(lido, 12.0)["charge"] == 0

    prop = Chem.AddHs(Chem.MolFromSmiles(PROPRANOLOL))
    r_prop_74 = pka.protonate_at_ph(prop, 7.4)
    assert r_prop_74["changed"] is True and r_prop_74["charge"] == 1

    # Biguanide: Metformin -> valid resonance-stabilized +1 cation
    metf = Chem.AddHs(Chem.MolFromSmiles(METFORMIN))
    r_metf = pka.protonate_at_ph(metf, 7.4)
    assert r_metf["changed"] is True and r_metf["charge"] == 1
    assert Chem.MolFromSmiles(r_metf["smiles"]) is not None

    # Zwitterion: Glycine at pH 7.4 -> net charge 0 with [NH3+] and [O-]
    gly = Chem.AddHs(Chem.MolFromSmiles(GLYCINE))
    r_gly = pka.protonate_at_ph(gly, 7.4)
    assert r_gly["changed"] is True and r_gly["charge"] == 0
    assert "[NH3+]" in r_gly["smiles"] and "[O-]" in r_gly["smiles"]

    # Non-ionizable drug (Caffeine) and permanently charged quat remain unchanged
    caff = Chem.AddHs(Chem.MolFromSmiles(CAFFEINE))
    r_caff = pka.protonate_at_ph(caff, 7.4)
    assert r_caff["changed"] is False and r_caff["charge"] == 0

    quat = Chem.AddHs(Chem.MolFromSmiles(QUAT))
    r_quat = pka.protonate_at_ph(quat, 7.4)
    assert r_quat["changed"] is False and r_quat["charge"] == 1


def test_pkasso_single_protonation_caching_and_fallback_mocked(tmp_path, monkeypatch):
    calls = tmp_path / "calls.log"
    fake = tmp_path / "pkasso"
    fake.write_text(
        "#!/bin/sh\n"
        f'echo "$@" >> "{calls}"\n'
        'if [ "$1" = "--help" ]; then exit 0; fi\n'
        'sdf=""; txt=""\n'
        'while [ $# -gt 0 ]; do\n'
        '  case "$1" in\n'
        '    --sdf-out) sdf="$2"; shift 2;;\n'
        '    --txt-out) txt="$2"; shift 2;;\n'
        '    *) shift;;\n'
        '  esac\n'
        'done\n'
        'printf "Dominant microstate\\nSMILES: CC(C)Cc1ccc(C(C)C(=O)[O-])cc1\\nNet charge: -1\\nProbability: 0.999\\n" > "$txt"\n'
    )
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)

    monkeypatch.setattr(pka_pkasso, "executable", lambda: str(fake))
    monkeypatch.setattr(pka_pkasso, "versions", lambda exe=None: pka_pkasso.Versions("0.6.5", "0.3.1"))
    monkeypatch.setattr(pka_pkasso, "checkpoint_cached", lambda m, d=None: True)
    pka_pkasso._STARTS.clear()

    cache_path = tmp_path / "pkasso_protonation_cache.json"
    mol = Chem.AddHs(Chem.MolFromSmiles(IBUPROFEN))
    res1 = pka_pkasso.protonate(mol, 7.4, model="molgpka", cache_path=cache_path)
    assert res1["changed"] is True and res1["charge"] == -1
    assert res1["engine"] == "pkasso:molgpka"
    assert res1["probability"] == pytest.approx(0.999)
    n_calls_1 = len(calls.read_text().splitlines())

    # Second call hits cache -> zero extra subprocess invocations
    res2 = pka_pkasso.protonate(mol, 7.4, model="molgpka", cache_path=cache_path)
    assert res2["smiles"] == res1["smiles"] and res2["charge"] == -1
    assert len(calls.read_text().splitlines()) == n_calls_1

    # Subprocess failure inside load_molecules falls back cleanly to built-in SMARTS
    fake_bad = tmp_path / "pkasso_fail"
    fake_bad.write_text("#!/bin/sh\nif [ \"$1\" = \"--help\" ]; then exit 0; fi\necho boom >&2\nexit 1\n")
    fake_bad.chmod(fake_bad.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setattr(pka_pkasso, "executable", lambda: str(fake_bad))
    pka_pkasso._STARTS.clear()

    cfg = _cfg(tmp_path / "fallback", **{
        "molecules.definitions": {"IBU": IBUPROFEN},
        "molecules.protonation_ph": 7.4,
        "figures.pka_model": "molgpka",
    })
    specs = molecules.load_molecules(cfg)
    assert specs["IBU"].charge == -1
    assert specs["IBU"].protonation_engine == "smarts"


def test_builtin_pka_source_never_invokes_pkasso(tmp_path, monkeypatch):
    def boom(*a, **k):
        raise AssertionError("pKasso must NOT be called when figures.pka_source == 'builtin'")

    monkeypatch.setattr(pka_pkasso, "executable", lambda: "/fake/pkasso")
    monkeypatch.setattr(pka_pkasso, "protonate", boom)
    monkeypatch.setattr(pka_pkasso, "status", lambda m="unipka": (True, "ok"))

    cfg = _cfg(tmp_path, **{
        "molecules.definitions": {"IBU": IBUPROFEN, "LIDO": LIDOCAINE},
        "molecules.protonation_ph": 7.4,
        "figures.pka_source": "builtin",
    })
    specs = molecules.load_molecules(cfg)
    assert specs["IBU"].charge == -1 and specs["IBU"].protonation_engine == "smarts"
    assert specs["LIDO"].charge == 1 and specs["LIDO"].protonation_engine == "smarts"


def test_protonation_precedence_and_domain_guards(tmp_path, monkeypatch):
    monkeypatch.setattr(pka_pkasso, "executable", lambda: None)

    # 1. Explicit per-molecule charge override and domain exclusions (TM, open-shell) are skipped
    cfg = _cfg(tmp_path / "mixed", **{
        "molecules.definitions": {
            "IBU": IBUPROFEN,
            "IBU_OV": IBUPROFEN,
            "ZN": "Cl[Zn]Cl",
            "O2": "O=O",
            "TEMPO": "CC1(C)CCCC(C)(C)N1[O]",
        },
        "molecules.charges": {"IBU_OV": 0},
        "molecules.multiplicities": {"O2": 3},
        "molecules.protonation_ph": 7.4,
    })
    specs = molecules.load_molecules(cfg)
    assert specs["IBU"].charge == -1 and specs["IBU"].protonation_changed is True
    assert specs["IBU_OV"].charge == 0 and specs["IBU_OV"].protonation_changed is False
    assert "explicit charge override" in specs["IBU_OV"].protonation_engine
    assert specs["ZN"].protonation_changed is False and "transition-metal" in specs["ZN"].protonation_engine
    assert specs["O2"].protonation_changed is False and "open-shell" in specs["O2"].protonation_engine
    assert specs["TEMPO"].protonation_changed is False and "open-shell" in specs["TEMPO"].protonation_engine

    # 2. charge_mode = fixed skips protonation for all molecules
    cfg_fix = _cfg(tmp_path / "fixed", **{
        "molecules.definitions": {"IBU": IBUPROFEN},
        "molecules.charge_mode": "fixed",
        "molecules.charge": 0,
        "molecules.protonation_ph": 7.4,
    })
    specs_fix = molecules.load_molecules(cfg_fix)
    assert specs_fix["IBU"].charge == 0 and specs_fix["IBU"].protonation_changed is False
    assert "explicit charge override" in specs_fix["IBU"].protonation_engine


def test_protonation_3d_coordinate_preservation_and_xyz_source(tmp_path, monkeypatch):
    monkeypatch.setattr(pka_pkasso, "executable", lambda: None)

    # 1. 3D SDF input for Ibuprofen (deprotonation) and Lidocaine (protonation):
    #    heavy-atom coordinates stay preserved within < 0.01 A and H bond lengths stay physical.
    sdf_dir = tmp_path / "sdfs"
    sdf_dir.mkdir()
    orig_heavy_coords: dict[str, np.ndarray] = {}
    for name, smi in (("IBU", IBUPROFEN), ("LIDO", LIDOCAINE)):
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        AllChem.EmbedMolecule(m, randomSeed=42)
        AllChem.MMFFOptimizeMolecule(m)
        heavy = molecules.heavy_atom_mol(m)
        conf = heavy.GetConformer()
        orig_heavy_coords[name] = np.array(
            [[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
             for i in range(heavy.GetNumAtoms())]
        )
        w = Chem.SDWriter(str(sdf_dir / f"{name}.sdf"))
        w.write(m)
        w.close()

    cfg = _cfg(tmp_path / "run_sdf", **{
        "molecules.structure_source": "sdf",
        "molecules.sdf_dir": str(sdf_dir),
        "molecules.protonation_ph": 7.4,
    })
    specs = molecules.load_molecules(cfg)
    for name, expected_q in (("IBU", -1), ("LIDO", 1)):
        sp = specs[name]
        assert sp.charge == expected_q and sp.protonation_changed is True and sp.has_3d is True
        new_heavy = molecules.heavy_atom_mol(sp.mol)
        new_conf = new_heavy.GetConformer()
        new_coords = np.array(
            [[new_conf.GetAtomPosition(i).x, new_conf.GetAtomPosition(i).y, new_conf.GetAtomPosition(i).z]
             for i in range(new_heavy.GetNumAtoms())]
        )
        # Same set of heavy-atom positions preserved to machine precision (allowing canonical reorder)
        dists = np.linalg.norm(orig_heavy_coords[name][:, None, :] - new_coords[None, :, :], axis=2)
        assert float(dists.min(axis=1).max()) < 1e-3
        # Check every X-H bond length is physically reasonable (0.85 - 1.25 A)
        conf_all = sp.mol.GetConformer()
        for b in sp.mol.GetBonds():
            a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
            if 1 in (a1.GetAtomicNum(), a2.GetAtomicNum()):
                p1 = conf_all.GetAtomPosition(a1.GetIdx())
                p2 = conf_all.GetAtomPosition(a2.GetIdx())
                d = p1.Distance(p2)
                assert 0.85 <= d <= 1.25, f"{name}: distorted X-H bond length {d:.3f} A"

    # 2. .xyz input in auto mode with protonation_ph: geom.build_all writes updated protonated geometry
    #    (32 atoms for deprotonated Ibuprofen, not the 33-atom input .xyz!).
    xyz_dir = tmp_path / "xyz_in"
    xyz_dir.mkdir()
    m_ibu = Chem.AddHs(Chem.MolFromSmiles(IBUPROFEN))
    AllChem.EmbedMolecule(m_ibu, randomSeed=42)
    AllChem.MMFFOptimizeMolecule(m_ibu)
    geom.write_xyz(m_ibu, xyz_dir / "IBU.xyz")

    cfg_xyz = _cfg(tmp_path / "run_xyz", **{
        "molecules.structure_source": "auto",
        "molecules.sdf_dir": str(xyz_dir),
        "molecules.protonation_ph": 7.4,
    })
    specs_xyz = molecules.load_molecules(cfg_xyz)
    assert specs_xyz["IBU"].charge == -1 and specs_xyz["IBU"].n_atoms == m_ibu.GetNumAtoms() - 1
    geom.build_all(cfg_xyz, specs_xyz)
    syms_out, _ = geom.read_xyz(tmp_path / "run_xyz" / "IBU" / "IBU_start.xyz")
    assert len(syms_out) == specs_xyz["IBU"].n_atoms


def test_downstream_properties_speciation_and_lipophilicity_on_protonated_molecules(tmp_path, monkeypatch):
    import matplotlib
    matplotlib.use("Agg")
    from PIL import Image

    monkeypatch.setattr(pka_pkasso, "executable", lambda: None)

    defs = {"IBU": IBUPROFEN, "LIDO": LIDOCAINE}
    cfg_neutral = _cfg(tmp_path / "neutral", **{"molecules.definitions": defs, "molecules.protonation_ph": None})
    cfg_ph74 = _cfg(tmp_path / "ph74", **{"molecules.definitions": defs, "molecules.protonation_ph": 7.4})

    specs_n = molecules.load_molecules(cfg_neutral)
    specs_p = molecules.load_molecules(cfg_ph74)
    assert specs_p["IBU"].charge == -1 and specs_p["LIDO"].charge == 1

    # Neutral-parent properties must match identically (zero double-counting of ionization!)
    mols_n = {n: s.mol for n, s in specs_n.items()}
    parent_p = {n: (s.parent_mol if s.parent_mol is not None else s.mol) for n, s in specs_p.items()}
    rd_n = {n: mlp.rdkit_properties(m) for n, m in mols_n.items()}
    rd_p = {n: mlp.rdkit_properties(m) for n, m in parent_p.items()}
    df_n = properties.load_properties(cfg_neutral, rd_n, mols=mols_n, specs=specs_n)
    df_p = properties.load_properties(cfg_ph74, rd_p, mols=parent_p, specs=specs_p)

    for col in ("clogP_rdkit", "TPSA", "HBD", "logD74", "cns_mpo"):
        for mol_name in ("IBU", "LIDO"):
            vn = float(df_n[df_n["molecule"] == mol_name].iloc[0][col])
            vp = float(df_p[df_p["molecule"] == mol_name].iloc[0][col])
            assert vp == pytest.approx(vn, rel=1e-6), f"{mol_name}.{col} drifted: {vp} vs {vn}"

    # Verify speciation._annotated_2d and speciation.build() work cleanly on protonated species
    ctx = figureapi.build_context(cfg_ph74, specs_p, pd.DataFrame(), df_p)
    img_ibu = speciation._annotated_2d(specs_p["IBU"].parent_mol, [4.5], [])
    img_lido = speciation._annotated_2d(specs_p["LIDO"].parent_mol, [], [7.8])
    assert img_ibu.ndim == 3 and img_lido.ndim == 3

    captured_titles: list[str] = []
    orig_save = ctx.save

    def spy_save(fig, stem):
        captured_titles.extend(ax.get_title(loc="left") or ax.get_title() for ax in fig.axes)
        return orig_save(fig, stem)

    ctx.save = spy_save
    spec_paths = speciation.build(ctx)
    assert spec_paths and all(Path(p).exists() for p in spec_paths)
    assert any("computed at pH 7.4 (-1)" in t for t in captured_titles)
    assert any("computed at pH 7.4 (+1)" in t for t in captured_titles)

    # Verify mlp.prepare_mlp + lipophilicity.build() match the protonated ORCA geometry cleanly
    for name in ("IBU", "LIDO"):
        sp = specs_p[name]
        mol3d = Chem.Mol(sp.mol)
        AllChem.EmbedMolecule(mol3d, randomSeed=42)
        conf = mol3d.GetConformer()
        d = tmp_path / "ph74" / name / "water"
        d.mkdir(parents=True, exist_ok=True)
        coord_lines = ["CARTESIAN COORDINATES (ANGSTROEM)", "---------------------------------"]
        for i, a in enumerate(mol3d.GetAtoms()):
            p = conf.GetAtomPosition(i)
            coord_lines.append(f"  {a.GetSymbol():<2s}  {p.x:12.6f}  {p.y:12.6f}  {p.z:12.6f}")
        coord_lines.append("")
        (d / f"{name}_water_sp.out").write_text("\n".join(coord_lines))

        pdb, lo, hi = mlp.prepare_mlp(cfg_ph74, name, sp.mol)
        assert pdb is not None and pdb.exists() and lo < hi

    # Mock PyMOL rendering to verify lipophilicity.build() renders panels & neutral-parent captions cleanly
    fake_png = tmp_path / "ph74" / "_fake_mlp.png"
    Image.new("RGB", (120, 120), "white").save(fake_png)
    ctx_lip = figureapi.build_context(cfg_ph74, specs_p, pd.DataFrame(), df_p)
    monkeypatch.setattr(ctx_lip, "image", lambda n, kind, **kw: fake_png)
    lip_paths = lipophilicity.build(ctx_lip)
    assert lip_paths and all(Path(p).exists() for p in lip_paths)

    # ensemble.sub_config must reset protonation_ph to None so conformer SDFs are never re-protonated
    sub = ensemble.sub_config(cfg_ph74, tmp_path / "ph74" / "ensemble")
    assert sub["molecules"]["protonation_ph"] is None


def test_protonation_provenance_in_molecules_csv_and_config_sha(tmp_path, monkeypatch):
    monkeypatch.setattr(pka_pkasso, "executable", lambda: None)

    cfg0 = _cfg(tmp_path / "r0", **{"molecules.definitions": {"IBU": IBUPROFEN}, "molecules.protonation_ph": None})
    cfg1 = _cfg(tmp_path / "r1", **{"molecules.definitions": {"IBU": IBUPROFEN}, "molecules.protonation_ph": 7.4})
    assert provenance.config_sha(cfg0) != provenance.config_sha(cfg1)

    # Legacy molecules.csv without protonation_ph omits extra protonation columns
    specs0 = molecules.load_molecules(cfg0)
    m0 = pd.read_csv(molecules.write_manifest(cfg0, specs0))
    assert "protonation_ph" not in m0.columns

    # Active protonation_ph records full provenance in molecules.csv
    specs1 = molecules.load_molecules(cfg1)
    m1 = pd.read_csv(molecules.write_manifest(cfg1, specs1))
    assert {"input_smiles", "input_charge", "protonation_ph", "protonation_engine", "protonation_changed"} <= set(m1.columns)
    r = m1.iloc[0]
    assert int(r["input_charge"]) == 0 and int(r["charge"]) == -1
    assert float(r["protonation_ph"]) == pytest.approx(7.4)
    assert str(r["protonation_engine"]) == "smarts"
    assert bool(r["protonation_changed"]) is True
