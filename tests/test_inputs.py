"""structure_source: auto - one folder, any ligand file.

Each format is written to disk by the test itself, so what is tested is the reader's reading of
a real file and not a mock of RDKit. The two things worth proving per format are the molecule
that comes out (atom count, formal charge) and the refusal to guess when a format cannot tell
us something (PDB bond orders, XYZ charge).
"""
from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dftfig import config as C
from dftfig import inputs, molecules

METHYLAMMONIUM_MOL2 = """@<TRIPOS>MOLECULE
methylammonium
 7 6 0 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
      1 C1          0.0000    0.0000    0.0000 C.3     1  LIG1       0.0000
      2 N1          1.4800    0.0000    0.0000 N.4     1  LIG1       0.0000
      3 H1         -0.3600    1.0200    0.0000 H       1  LIG1       0.0000
      4 H2         -0.3600   -0.5100    0.8800 H       1  LIG1       0.0000
      5 H3         -0.3600   -0.5100   -0.8800 H       1  LIG1       0.0000
      6 H4          1.8500    0.9500    0.0000 H       1  LIG1       0.0000
      7 H5          1.8500   -0.4700    0.8200 H       1  LIG1       0.0000
@<TRIPOS>BOND
     1     1     2    1
     2     1     3    1
     3     1     4    1
     4     1     5    1
     5     2     6    1
     6     2     7    1
"""


def embed(smiles, seed=7):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    return mol


@pytest.fixture
def folder(tmp_path):
    d = tmp_path / "molecules"
    d.mkdir()
    return d


def cfg_for(make_cfg, folder, **extra):
    return make_cfg(**{"molecules.structure_source": "auto", "molecules.sdf_dir": str(folder),
                       "molecules.definitions": {}, **extra})


def load(make_cfg, folder, **extra):
    return molecules.load_molecules(cfg_for(make_cfg, folder, **extra))


# --------------------------------------------------------------------------- file finding
def test_only_supported_visible_files_are_found(folder):
    for name in ("a.sdf", "b.MOL2", "c.smi", "d.txt", ".hidden.sdf", "e.pdf"):
        (folder / name).write_text("x")
    assert [p.name for p in inputs.find_files(folder)] == ["a.sdf", "b.MOL2", "c.smi"]
    assert inputs.find_files(folder / "nope") == []


# ------------------------------------------------------------------------ 3D file formats
def test_sdf_mol_and_xyz_with_a_smiles_all_give_the_same_molecule(make_cfg, folder):
    mol = embed("CCO")
    Chem.MolToMolFile(mol, str(folder / "ethanol_a.sdf"))
    Chem.MolToMolFile(mol, str(folder / "ethanol_b.mol"))
    Chem.MolToXYZFile(mol, str(folder / "ethanol_c.xyz"))
    specs = load(make_cfg, folder, **{"molecules.definitions": {"ethanol_c": "CCO"}})
    assert set(specs) == {"ethanol_a", "ethanol_b", "ethanol_c"}
    assert {s.n_atoms for s in specs.values()} == {9}
    assert {s.charge for s in specs.values()} == {0}
    assert specs["ethanol_a"].has_3d and specs["ethanol_b"].has_3d
    assert specs["ethanol_c"].source == "xyz"            # the geometry is used verbatim


def test_a_charged_sdf_keeps_its_formal_charge(make_cfg, folder):
    Chem.MolToMolFile(embed("CC(=O)[O-]"), str(folder / "acetate.sdf"))
    spec = load(make_cfg, folder)["acetate"]
    assert spec.charge == -1 and spec.multiplicity == 1


def test_mol2_charge_comes_from_the_atom_types_not_the_partial_charges(make_cfg, folder):
    (folder / "methylammonium.mol2").write_text(METHYLAMMONIUM_MOL2)
    spec = load(make_cfg, folder)["methylammonium"]
    assert spec.charge == +1 and spec.n_atoms == 7 and spec.source == "mol2"
    assert any("partial charges" in n for n in spec.notes)


def test_a_broken_mol2_is_skipped_with_a_reason_and_the_rest_still_load(make_cfg, folder, capsys):
    (folder / "broken.mol2").write_text("@<TRIPOS>MOLECULE\nnothing\n")
    Chem.MolToMolFile(embed("CCO"), str(folder / "ethanol.mol"))
    specs = load(make_cfg, folder)
    assert set(specs) == {"ethanol"}
    assert "broken.mol2" in capsys.readouterr().out


# ----------------------------------------------------------------------------------- PDB
def test_a_pdb_without_a_template_is_refused_not_guessed(make_cfg, folder):
    Chem.MolToPDBFile(embed("CCO"), str(folder / "lig.pdb"))
    with pytest.raises(ValueError, match="none of the 1 file"):
        load(make_cfg, folder)
    with pytest.raises(ValueError, match="needs a SMILES template"):
        inputs.read_file(folder / "lig.pdb", cfg_for(make_cfg, folder))


def test_a_pdb_with_a_template_gets_its_bond_orders(make_cfg, folder):
    Chem.MolToPDBFile(embed("CC(=O)[O-]"), str(folder / "acetate.pdb"))
    specs = load(make_cfg, folder, **{"molecules.definitions": {"acetate": "CC(=O)[O-]"}})
    spec = specs["acetate"]
    assert spec.charge == -1 and spec.n_atoms == 7 and spec.source == "pdb"
    double = [b for b in spec.mol.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE
              or b.GetIsAromatic()]
    assert double, "bond orders were not assigned"


def test_a_template_that_does_not_match_the_pdb_is_an_error(make_cfg, folder):
    Chem.MolToPDBFile(embed("CCO"), str(folder / "lig.pdb"))
    cfg = cfg_for(make_cfg, folder, **{"molecules.definitions": {"lig": "c1ccccc1"}})
    with pytest.raises(ValueError, match="does not match"):
        inputs.read_file(folder / "lig.pdb", cfg)


# ----------------------------------------------------------------------------------- XYZ
def test_an_xyz_without_a_smiles_gets_bonds_from_the_geometry(make_cfg, folder):
    Chem.MolToXYZFile(embed("CCO"), str(folder / "ethanol.xyz"))
    spec = load(make_cfg, folder)["ethanol"]
    assert spec.charge == 0 and spec.n_atoms == 9
    assert any("perceived from the geometry" in n for n in spec.notes)
    assert "assumed" in spec.charge_origin


def test_an_anion_in_xyz_needs_its_charge_from_the_config(make_cfg, folder):
    Chem.MolToXYZFile(embed("CC(=O)[O-]"), str(folder / "acetate.xyz"))
    spec = load(make_cfg, folder, **{"molecules.charge_mode": "fixed",
                                     "molecules.charge": -1})["acetate"]
    assert spec.charge == -1


def test_an_xyz_whose_charge_cannot_be_perceived_says_what_to_set(make_cfg, folder):
    Chem.MolToXYZFile(embed("CC(=O)[O-]"), str(folder / "acetate.xyz"))
    # With the default charge of 0 the electron count is odd for a closed-shell perception.
    with pytest.raises(ValueError, match="charge|bonds"):
        inputs.read_file(folder / "acetate.xyz", cfg_for(make_cfg, folder))


def test_xyz_auto_mode_uses_per_molecule_charges_override(make_cfg, folder):
    Chem.MolToXYZFile(embed("CC(=O)[O-]"), str(folder / "acetate.xyz"))
    Chem.MolToXYZFile(embed("CCO"), str(folder / "ethanol.xyz"))
    specs = load(make_cfg, folder, **{"molecules.charge_mode": "auto",
                                      "molecules.charges": {"acetate": -1}})
    assert specs["acetate"].charge == -1
    assert "molecules.charges" in specs["acetate"].charge_origin
    assert specs["ethanol"].charge == 0
    assert "assumed" in specs["ethanol"].charge_origin

    # Explicit 0 override keeps "set for this molecule" rather than "assumed +0".
    specs2 = load(make_cfg, folder, **{"molecules.charge_mode": "auto",
                                       "molecules.charges": {"acetate": -1, "ethanol": 0}})
    assert specs2["ethanol"].charge == 0
    assert "molecules.charges" in specs2["ethanol"].charge_origin


# ------------------------------------------------------------------- SMILES lists and CSV
def test_a_smi_file_gives_one_molecule_per_line_with_names(make_cfg, folder):
    (folder / "set.smi").write_text("# a comment\nCCO ethanol\nCC(=O)[O-] acetate\nc1ccccc1\n")
    specs = load(make_cfg, folder)
    assert set(specs) == {"ethanol", "acetate", "set_3"}
    assert specs["acetate"].charge == -1 and not specs["ethanol"].has_3d


def test_a_single_line_smi_is_named_after_the_file(make_cfg, folder):
    (folder / "aspirin.smi").write_text("CC(=O)Oc1ccccc1C(=O)O\n")
    assert set(load(make_cfg, folder)) == {"aspirin"}


def test_a_csv_with_a_header_and_one_without(make_cfg, folder):
    (folder / "a.csv").write_text("id,smiles,note\nmeth,CN,x\nether,COC,y\n")
    (folder / "b.csv").write_text("water,O\nammonia,N\n")
    specs = load(make_cfg, folder)
    assert set(specs) == {"meth", "ether", "water", "ammonia"}


def test_a_csv_without_smiles_is_skipped_with_the_reason(make_cfg, folder):
    (folder / "bad.csv").write_text("\n")
    Chem.MolToMolFile(embed("CCO"), str(folder / "ethanol.mol"))
    assert set(load(make_cfg, folder)) == {"ethanol"}


def test_an_unparseable_smiles_is_skipped_loudly(make_cfg, folder, capsys):
    (folder / "x.smi").write_text("C(C ethanol\n")
    Chem.MolToMolFile(embed("CCO"), str(folder / "ok.mol"))
    assert set(load(make_cfg, folder)) == {"ok"}
    assert "x.smi" in capsys.readouterr().out


# --------------------------------------------------------------------- mixed and validation
def test_a_mixed_folder_loads_everything_with_unique_names(make_cfg, folder):
    Chem.MolToMolFile(embed("CCO"), str(folder / "ethanol.sdf"))
    (folder / "ethanol.smi").write_text("CCO\n")        # same stem, different file
    (folder / "extra.csv").write_text("name,smiles\nethanol,CCO\n")
    specs = load(make_cfg, folder)
    assert len(specs) == 3 and len(set(specs)) == 3


def test_an_empty_or_missing_folder_is_a_clear_error(make_cfg, tmp_path):
    with pytest.raises(FileNotFoundError, match="does not exist"):
        load(make_cfg, tmp_path / "nowhere")
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(FileNotFoundError, match="no structure files"):
        load(make_cfg, empty)


def test_validation_catches_a_missing_or_empty_auto_folder(make_cfg, tmp_path):
    cfg = cfg_for(make_cfg, tmp_path / "nowhere")
    with pytest.raises(C.ConfigError, match="does not exist"):
        C.validate(cfg)
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(C.ConfigError, match="no structure files"):
        C.validate(cfg_for(make_cfg, empty))
    (empty / "a.smi").write_text("CCO\n")
    C.validate(cfg_for(make_cfg, empty))


def test_the_default_source_is_auto_and_old_sdf_configs_still_work(make_cfg, folder):
    from dftfig import params as P
    assert P.defaults()["molecules"]["structure_source"] == "auto"
    Chem.MolToMolFile(embed("CCO"), str(folder / "ethanol.sdf"))
    Chem.MolToMolFile(embed("CCO"), str(folder / "skip.mol"))
    cfg = cfg_for(make_cfg, folder, **{"molecules.structure_source": "sdf"})
    assert set(molecules.load_molecules(cfg)) == {"ethanol"}   # sdf mode reads *.sdf only
