"""Offline regression tests for Feature 2: MD & docking partial-charge export."""
from __future__ import annotations

import pandas as pd
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dftfig import charge_export as CE
from dftfig import cli
from dftfig import config as C
from dftfig import params as P
from dftfig import provenance

_OK = "\n                             ****ORCA TERMINATED NORMALLY****\n"


def _embed(smiles: str):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=11)
    conf = mol.GetConformer()
    coords = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z)
              for i in range(mol.GetNumAtoms())]
    return mol, coords


def _fake_sp_out(mol: Chem.Mol, coords: list[tuple[float, float, float]], *,
                 charges_by_scheme: dict[str, list[float]], net_q: int = 0) -> str:
    coord_lines = "\n".join(
        f"  {a.GetSymbol():<2s}  {x:12.6f} {y:12.6f} {z:12.6f}"
        for a, (x, y, z) in zip(mol.GetAtoms(), coords)
    )
    sections = [
        "Program Version 6.1.0",
        f"Total Charge           Charge          ....    {net_q}",
        "CARTESIAN COORDINATES (ANGSTROEM)",
        "---------------------------------",
        coord_lines,
        "",
    ]
    for scheme, qs in charges_by_scheme.items():
        if scheme == "Hirshfeld":
            sections.append("HIRSHFELD ANALYSIS")
            sections.append("  ATOM     CHARGE      SPIN")
            for i, (a, q) in enumerate(zip(mol.GetAtoms(), qs)):
                sections.append(f"  {i:3d} {a.GetSymbol():<2s}  {q:10.6f}  0.000000")
            sections.append("------------------")
        elif scheme == "MBIS":
            sections.append("MBIS ANALYSIS")
            for i, (a, q) in enumerate(zip(mol.GetAtoms(), qs)):
                sections.append(f"  {i:3d} {a.GetSymbol():<2s}  {q:10.6f}  6.000000  0.000000")
            sections.append("TOTAL")
        else:
            hdr = {
                "RESP": "RESP Charges",
                "CHELPG": "CHELPG Charges",
                "Loewdin": "LOEWDIN ATOMIC CHARGES",
                "Mulliken": "MULLIKEN ATOMIC CHARGES",
            }[scheme]
            sections.append(hdr)
            for i, (a, q) in enumerate(zip(mol.GetAtoms(), qs)):
                sections.append(f"  {i:3d} {a.GetSymbol():<2s} : {q:10.6f}")
            sections.append("Sum of atomic charges: 0.000000")
        sections.append("")
    sections.append(_OK)
    return "\n".join(sections)


def test_charge_conservation_exact_integer_sum_and_symmetry_averaging():
    # 1. Methane (1 singleton C + 4 equivalent Hs): exact 0.000000 and all 4 Hs identical.
    ch4, _ = _embed("C")
    groups = CE.equivalence_groups(ch4)
    raw = [-0.4000024, 0.1000009, 0.1000003, 0.1000007, 0.1000005]
    qs = CE.conserve_charges(raw, 0, groups, decimals=6)
    assert sum(int(round(q * 10**6)) for q in qs) == 0
    assert len({qs[1], qs[2], qs[3], qs[4]}) == 1

    # 2. Ethane (2 equivalent C + 6 equivalent H, no singletons): residual +2 ticks -> still 100% symmetric!
    c2h6, _ = _embed("CC")
    groups_et = CE.equivalence_groups(c2h6)
    raw_et = [-0.3000012, -0.3000012, 0.1000004, 0.1000004, 0.1000004, 0.1000004, 0.1000004, 0.1000004]
    qs_et = CE.conserve_charges(raw_et, 0, groups_et, decimals=6)
    assert sum(int(round(q * 10**6)) for q in qs_et) == 0
    assert qs_et[0] == qs_et[1]
    assert len(set(qs_et[2:])) == 1

    # 3. Charged carboxylate (-1) and ammonium (+1)
    ac, _ = _embed("CC(=O)[O-]")
    qs_ac = CE.conserve_charges([0.0] * ac.GetNumAtoms(), -1, CE.equivalence_groups(ac), decimals=6)
    assert sum(int(round(q * 10**6)) for q in qs_ac) == -1_000_000
    # Both carboxylate oxygens are equivalent -> identical charges
    o_idxs = [a.GetIdx() for a in ac.GetAtoms() if a.GetAtomicNum() == 8]
    assert qs_ac[o_idxs[0]] == qs_ac[o_idxs[1]]

    amm, _ = _embed("C[NH3+]")
    qs_amm = CE.conserve_charges([0.1234567] * amm.GetNumAtoms(), +1, CE.equivalence_groups(amm), decimals=6)
    assert sum(int(round(q * 10**6)) for q in qs_amm) == +1_000_000

    # 4. Mathematically indivisible symmetry (3 equivalent atoms summing to +1): exact sum & spread <= 1e-6.
    qs_3 = CE.conserve_charges([0.33, 0.34, 0.33], +1, [[0, 1, 2]], decimals=6)
    assert sum(int(round(q * 10**6)) for q in qs_3) == +1_000_000
    assert max(qs_3) - min(qs_3) == pytest.approx(1e-6, abs=1e-12)


@pytest.mark.parametrize("name,smiles,expected_types", [
    ("Ibuprofen_anion", "CC(C)Cc1ccc(C(C)C(=O)[O-])cc1", {"O.co2", "C.ar", "C.2"}),
    ("Acetaminophen", "CC(=O)Nc1ccc(O)cc1", {"N.am", "C.ar", "O.2", "O.3"}),
    ("Lidocaine_cation", "CC[NH+](CC)CC(=O)Nc1c(C)cccc1C", {"N.4", "N.am", "C.ar"}),
    ("Sulfanilamide", "Nc1ccc(S(N)(=O)=O)cc1", {"S.o2", "N.am", "N.pl3", "O.2"}),
    ("DMSO", "CS(C)=O", {"S.o", "O.2", "C.3"}),
    ("Caffeine", "Cn1c(=O)c2c(ncn2C)n(C)c1=O", {"N.am", "N.2", "C.2", "O.2"}),
    ("Metformin_cation", "CN(C)C(=[NH2+])NC(=N)N", {"C.cat", "N.pl3"}),
    ("Nitrobenzene", "O=[N+]([O-])c1ccccc1", {"N.pl3", "C.ar", "O.2"}),
    ("Acetonitrile", "CC#N", {"C.1", "N.1"}),
    ("Bromobenzene", "Brc1ccccc1", {"Br", "C.ar"}),
    ("Pyridine", "c1ccncc1", {"C.ar", "N.ar"}),
    ("Diazepam", "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21", {"Cl", "C.ar", "N.am", "N.2"}),
])
def test_sybyl_mol2_roundtrip_across_medchem_motifs(tmp_path, name, smiles, expected_types):
    mol, coords = _embed(smiles)
    q_int = Chem.GetFormalCharge(mol)
    raw = [0.02 * ((i % 7) - 3) for i in range(mol.GetNumAtoms())]
    qs = CE.conserve_charges(raw, q_int, CE.equivalence_groups(mol), decimals=6)

    p = tmp_path / f"{name}.mol2"
    CE.write_mol2(mol, coords, qs, name, p, scheme="RESP")
    text = p.read_text()

    rt = Chem.MolFromMol2Block(text, sanitize=True, removeHs=False)
    assert rt is not None, f"RDKit failed to parse {name}.mol2"
    assert rt.GetNumAtoms() == mol.GetNumAtoms()
    assert Chem.GetFormalCharge(rt) == q_int

    # Check exact charge sum parsed straight from the .mol2 ATOM section
    atom_block = text.split("@<TRIPOS>ATOM\n", 1)[1].split("@<TRIPOS>BOND", 1)[0].strip().splitlines()
    parsed_qs = [float(ln.split()[-1]) for ln in atom_block]
    parsed_types = {ln.split()[5] for ln in atom_block}
    assert sum(int(round(q * 10**6)) for q in parsed_qs) == q_int * 1_000_000
    assert expected_types <= parsed_types


def test_pqr_sdf_auto_scheme_cli_retroactive_and_manifest_tracking(tmp_path):
    mol, coords = _embed("CC(=O)[O-]")
    work = tmp_path / "runs"
    cfg = P.defaults()
    cfg["molecules"]["structure_source"] = "smiles"
    cfg["molecules"]["definitions"] = {"Acetate": "CC(=O)[O-]"}
    cfg["solvation"]["solvents"] = ["water"]
    cfg["figures"]["reference_solvent"] = "water"
    cfg["property"]["population"] = "RESP"
    cfg["execution"]["work_dir"] = str(work)

    d = work / "Acetate" / "water"
    d.mkdir(parents=True, exist_ok=True)
    n = mol.GetNumAtoms()
    resp_raw = [-0.15, 0.72, -0.781, -0.789, 0.01, -0.005, -0.004]  # intentionally asymmetric & drifts from -1
    assert len(resp_raw) == n
    loew_raw = [0.05] * n
    sp = d / "Acetate_water_sp.out"
    sp.write_text(_fake_sp_out(mol, coords, charges_by_scheme={"RESP": resp_raw, "Loewdin": loew_raw}, net_q=-1))

    # 1. resolve_charges("auto") reads cfg["property"]["population"] ("RESP").
    used, raw, target_q = CE.resolve_charges(cfg, sp, mol, "auto")
    assert used == "RESP"
    assert target_q == -1
    assert raw[1] == pytest.approx(0.72)

    # Explicit absent scheme raises clear ValueError listing available schemes.
    with pytest.raises(ValueError, match="available in this output: RESP, Loewdin"):
        CE.resolve_charges(cfg, sp, mol, "CHELPG")

    # Mayer population under "auto" falls back cleanly to Loewdin.
    cfg_mayer = {**cfg, "property": {**cfg["property"], "population": "Mayer"}}
    used_m, _, _ = CE.resolve_charges(cfg_mayer, sp, mol, "auto")
    assert used_m == "Loewdin"

    # 2. Save config and run standalone retroactive CLI `dft export-charges`.
    cfg_path = tmp_path / "config.yaml"
    C.save(cfg, cfg_path)
    rc = cli.main(["export-charges", "-c", str(cfg_path)])
    assert rc == 0

    ch_dir = work / "charges"
    mol2_p = ch_dir / "Acetate_water.mol2"
    pqr_p = ch_dir / "Acetate_water.pqr"
    sdf_p = ch_dir / "Acetate_water.sdf"
    summ_p = ch_dir / "charges_summary.csv"
    for p in (mol2_p, pqr_p, sdf_p, summ_p):
        assert p.exists()

    # Verify PQR lines have conserved sum and VdW radii
    pqr_lines = [ln for ln in pqr_p.read_text().splitlines() if ln.startswith("HETATM")]
    assert len(pqr_lines) == n
    pqr_qs = [float(ln.split()[-2]) for ln in pqr_lines]
    pqr_rads = [float(ln.split()[-1]) for ln in pqr_lines]
    assert sum(int(round(q * 10**6)) for q in pqr_qs) == -1_000_000
    assert all(1.0 <= r <= 2.0 for r in pqr_rads)

    # Verify SDF has atom.dprop.PartialCharge and provenance tags
    suppl = Chem.SDMolSupplier(str(sdf_p), removeHs=False, sanitize=True)
    m_sdf = suppl[0]
    assert m_sdf is not None
    assert m_sdf.GetProp("DFTFIG_CHARGE_SCHEME") == "RESP"
    assert m_sdf.GetProp("DFTFIG_SYMMETRY_AVERAGED") == "true"
    assert m_sdf.GetProp("DFTFIG_NET_CHARGE") == "-1"
    assert m_sdf.HasProp("DFTFIG_LEVEL")
    assert m_sdf.HasProp("DFTFIG_CONFIG_SHA")
    sdf_qs = [float(x) for x in m_sdf.GetProp("atom.dprop.PartialCharge").split()]
    assert sum(int(round(q * 10**6)) for q in sdf_qs) == -1_000_000

    # Symmetry averaging equalized both carboxylate oxygens
    o_idxs = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 8]
    assert sdf_qs[o_idxs[0]] == sdf_qs[o_idxs[1]]

    # 3. Manifest tracks exported .mol2/.pqr/.sdf files and verifies cleanly.
    provenance.write(cfg)
    ver = provenance.verify(cfg)
    assert ver["missing"] == [] and ver["changed"] == [] and ver["unlisted"] == []
    man = provenance.load(cfg)
    tracked_paths = {e["path"] for e in man["files"]}
    assert "charges/Acetate_water.mol2" in tracked_paths
    assert "charges/Acetate_water.pqr" in tracked_paths
    assert "charges/Acetate_water.sdf" in tracked_paths

    # 4. Legacy manifest (without .mol2/.pqr/.sdf in tracked_suffixes) stays backwards-compatible.
    man["tracked_suffixes"] = [".inp", ".out", ".xyz", ".cube", ".csv", ".pml", ".pdb", ".png", ".pdf", ".svg"]
    man["files"] = [e for e in man["files"] if not e["path"].endswith((".mol2", ".pqr", ".sdf"))]
    import json
    (work / provenance.MANIFEST_NAME).write_text(json.dumps(man))
    ver_legacy = provenance.verify(cfg)
    assert ver_legacy["unlisted"] == [] and ver_legacy["missing"] == []

    # 5. CLI flags: --no-sym-avg, --scheme, --formats, -o custom_dir
    custom = tmp_path / "custom_out"
    rc2 = cli.main([
        "export-charges", "-c", str(cfg_path), "Acetate",
        "-o", str(custom), "--scheme", "RESP", "--formats", "mol2", "--no-sym-avg",
    ])
    assert rc2 == 0
    assert (custom / "Acetate_water.mol2").exists()
    assert not (custom / "Acetate_water.pqr").exists()
    s_df = pd.read_csv(custom / "charges_summary.csv")
    assert bool(s_df.iloc[0]["symmetry_averaged"]) is False


def test_zero_charge_sum_never_prints_negative_zero(tmp_path):
    import math

    from dftfig import report

    # IEEE-754 cancellation: -0.3 + 0.1 + 0.2 == -5.55e-17; must normalize to +0.0, never -0.0.
    assert report._f(-0.0, 6) == "0.000000"
    assert report._f(-5.55e-17, 6) == "0.000000"
    assert report._f(-1e-9, 6) == "0.000000"
    assert not math.copysign(1.0, CE._clean_zero(-5.55e-17)) < 0

    mol = Chem.AddHs(Chem.MolFromSmiles("O"))  # H2O (3 atoms, neutral q=0)
    raw = [-0.300000, 0.100000, 0.200000]
    conserved = CE.conserve_charges(raw, target_int=0, decimals=6)
    assert sum(conserved) == pytest.approx(0.0, abs=1e-12)
    assert all(not (q == 0.0 and math.copysign(1.0, q) < 0) for q in conserved)

    # Full export_run on neutral H2O where float sum of conserved charges cancels to -5.55e-17
    work = tmp_path / "runs"
    d = work / "Water" / "water"
    d.mkdir(parents=True)
    # Give asymmetric raw charges summing to -0.3 + 0.1 + 0.2 so float sum can be -5.55e-17
    coords = [(0.0, 0.0, 0.0), (0.96, 0.0, 0.0), (-0.24, 0.93, 0.0)]
    coord_lines = "\n".join(f"  {a.GetSymbol():<2s}  {x:10.6f}  {y:10.6f}  {z:10.6f}"
                            for a, (x, y, z) in zip(mol.GetAtoms(), coords))
    h_lines = "\n".join(f"  {i:3d} {a.GetSymbol():<2s}  {q:10.6f}   0.000000"
                        for i, (a, q) in enumerate(zip(mol.GetAtoms(), [-0.3, 0.1, 0.2])))
    (d / "Water_water_sp.out").write_text(
        "Program Version 6.1.0\n"
        "CARTESIAN COORDINATES (ANGSTROEM)\n"
        "---------------------------------\n"
        f"{coord_lines}\n\n"
        "HIRSHFELD ANALYSIS\n"
        "  ATOM     CHARGE      SPIN\n"
        f"{h_lines}\n"
        "------------------\n\n"
        "****ORCA TERMINATED NORMALLY****\n",
        encoding="utf-8",
    )

    cfg = P.defaults()
    cfg["molecules"]["structure_source"] = "smiles"
    cfg["molecules"]["definitions"] = {"Water": "O"}
    cfg["solvation"]["solvents"] = ["water"]
    cfg["execution"]["work_dir"] = str(work)

    CE.export_run(cfg, scheme="Hirshfeld", symmetry_average=False, formats=["mol2", "pqr", "sdf"])
    csv_text = (work / "charges" / "charges_summary.csv").read_text(encoding="utf-8")
    assert "-0.000000" not in csv_text
    assert "0.000000" in csv_text


def test_export_charges_cli_help(capsys):
    from dftfig import cli

    assert cli.main(["export-charges", "--help"]) == 0
    assert cli.main(["export-charges", "-h"]) == 0
    assert cli.main(["report", "--help"]) == 0
    assert cli.main(["qvf", "--help"]) == 0
    out = capsys.readouterr().out
    assert "usage: dft export-charges" in out
    assert "--scheme" in out
    assert "--formats" in out
