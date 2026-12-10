"""Heavy elements (ECPs), open shells, explicit microsolvation and metal handling.

None of these tests runs ORCA: they check the inputs dftfig writes, the parsers on stored
outputs, and the decisions taken from the structure.
"""
from __future__ import annotations

import copy

import numpy as np
import pytest
from rdkit import Chem

from dftfig import elements as E
from dftfig import molecules as M
from dftfig import orca_io, parsers, provenance
from dftfig import params as P
from dftfig import properties
from dftfig.figures import spin_density

from pathlib import Path
DEMO = str(Path(__file__).resolve().parent.parent / "dftfig" / "demo_data" / "runs" / "PHEN" / "water") + "/"


def _cfg(**over):
    cfg = P.defaults()
    cfg["molecules"]["structure_source"] = "smiles"
    for k, v in over.items():
        sec, key = k.split("__")
        cfg[sec][key] = v
    return cfg


def _spec(smiles, cfg, name="X"):
    return M._from_smiles(name, smiles, cfg)


# ------------------------------------------------------------------------- elements / ECP
def test_def2_ecp_core_counts():
    assert E.def2_ecp_core(35) == 0           # Br is all-electron in def2
    assert E.def2_ecp_core(53) == 28          # I
    assert E.def2_ecp_core(56) == 46          # Ba
    assert E.def2_ecp_core(78) == 60          # Pt
    with pytest.raises(ValueError):
        E.def2_ecp_core(64)                   # Gd: lanthanides unsupported


def test_basis_coverage_and_substitute():
    assert E.covers("def2-TZVP", 53) and E.covers("r2SCAN-3c", 53)
    assert not E.covers("pcSseg-2", 53) and E.covers("pcSseg-2", 35)
    assert not E.covers("6-311G(d,p)", 30) and E.covers("6-31G(d)", 30)
    assert E.substitute_basis("pcSseg-2") == "def2-TZVP"
    assert E.substitute_basis("6-31G(d)") == "def2-SVP"
    block = E.basis_block("pcSseg-2", [1, 6, 8, 53])
    assert 'NewGTO I "def2-TZVP" end' in block and 'NewECP I "def2-ECP" end' in block
    assert E.basis_block("def2-TZVP", [1, 6, 53]) == ""


def test_homo_cube_index_leaves_out_ecp_core_electrons():
    cfg = _cfg(cubes__enabled=True)
    spec = _spec("COc1ccc(I)cc1", cfg)              # C7H7IO, 110 electrons, 28 in the I core
    block = orca_io._plots_block(cfg, spec)
    homo = (110 - 28) // 2 - 1
    assert f'MO("homo.cube", {homo}, 0);' in block
    assert f'MO("lumo.cube", {homo + 1}, 0);' in block


def test_organic_plots_block_is_unchanged():
    cfg = _cfg(cubes__enabled=True)
    spec = _spec("c1ccccc1O", cfg)                  # phenol, 50 electrons
    assert 'MO("homo.cube", 24, 0);' in orca_io._plots_block(cfg, spec)


def test_nmr_input_gets_def2_substitute_for_iodine(tmp_path):
    cfg = _cfg(execution__work_dir=str(tmp_path), nmr__enabled=True, nmr__basis="pcSseg-2")
    spec = _spec("COc1ccc(I)cc1", cfg, "IA")
    text = orca_io.write_input(cfg, spec, "chloroform", "nmr").read_text()
    assert "pcSseg-2" in text and 'NewGTO I "def2-TZVP" end' in text
    sp = orca_io.write_input(cfg, spec, "chloroform", "sp").read_text()
    assert "NewGTO" not in sp                      # def2-TZVP covers iodine itself


def test_unsupported_element_is_refused():
    cfg = _cfg(molecules__definitions={"GdX": "[Gd]"})
    with pytest.raises(ValueError):
        M.load_molecules(cfg)


# --------------------------------------------------------------------------- spin states
def test_radical_electrons_set_the_multiplicity():
    cfg = _cfg()
    assert _spec("[O][O]", cfg).multiplicity == 3          # triplet O2, was singlet
    assert _spec("CC1(C)CCCC(C)(C)N1[O]", cfg).multiplicity == 2
    assert _spec("[CH2]", cfg).multiplicity == 3
    assert _spec("c1ccccc1", cfg).multiplicity == 1


def test_per_molecule_overrides():
    cfg = _cfg(molecules__charges={"Cu": 2}, molecules__multiplicities={"Cu": 2})
    s = _spec("[Cu]", cfg, "Cu")
    assert (s.charge, s.multiplicity) == (2, 2)
    cfg["molecules"]["multiplicities"] = {"Cu": 1}
    with pytest.raises(ValueError):                         # 27 electrons cannot be a singlet
        _spec("[Cu]", cfg, "Cu")


def test_open_shell_plots_block_has_somo_and_spin_density():
    cfg = _cfg(cubes__enabled=True)
    spec = _spec("CC1(C)CCCC(C)(C)N1[O]", cfg)              # TEMPO, 86 electrons? see below
    ne = spec.n_electrons
    n_alpha = (ne + 1) // 2
    block = orca_io._plots_block(cfg, spec)
    assert f'MO("homo.cube", {n_alpha - 1}, 0);' in block
    assert f'MO("lumo.cube", {n_alpha}, 0);' in block
    assert 'SpinDens("spindens.cube");' in block


def test_stability_check_block_only_when_asked(tmp_path):
    cfg = _cfg(execution__work_dir=str(tmp_path))
    spec = _spec("CC1(C)CCCC(C)(C)N1[O]", cfg, "T")
    assert "StabPerform" not in orca_io.write_input(cfg, spec, "water", "sp").read_text()
    cfg["theory"]["stability_check"] = True
    assert "StabPerform true" in orca_io.write_input(cfg, spec, "water", "sp").read_text()


# ------------------------------------------------------------------------------ parsers
def test_open_shell_parsers_on_a_uks_output():
    f = DEMO + "PHEN_water_cat.out"
    assert parsers.is_unrestricted(f)
    assert parsers.n_electrons(f) == 49 and parsers.total_charge(f) == 1
    s2 = parsers.s_squared(f)
    assert s2["S2"] == pytest.approx(0.764347) and s2["S2_ideal"] == pytest.approx(0.75)
    spin = parsers.spin_populations(f, "Mulliken")
    assert len(spin) == 13 and sum(spin.values()) == pytest.approx(1.0, abs=1e-3)
    o = parsers.open_shell_orbitals(f)
    assert o["n_alpha"] == 25 and o["n_beta"] == 24
    assert o["e_homo_anyspin_eV"] >= parsers.homo_lumo(f)["e_homo_eV"]


def test_closed_shell_output_has_no_open_shell_summary():
    f = DEMO + "PHEN_water_sp.out"
    assert parsers.open_shell_orbitals(f) == {} and parsers.s_squared(f) == {}


def test_spin_contamination_warning():
    from dftfig import descriptors as D
    f = DEMO + "PHEN_water_cat.out"
    row = {}
    notes = D._open_shell_and_ecp(f, row)
    assert row["open_shell"] and notes == []                # 0.764 vs 0.750 is clean
    old = D.SPIN_CONTAMINATION_FRACTION
    try:
        D.SPIN_CONTAMINATION_FRACTION = 0.01
        assert any("spin contamination" in n for n in D._open_shell_and_ecp(f, {}))
    finally:
        D.SPIN_CONTAMINATION_FRACTION = old


# ------------------------------------------------------------------------- config hash
def test_new_keys_at_default_leave_the_hash_unchanged():
    cfg = P.defaults()
    base = provenance.config_sha(cfg)
    legacy = copy.deepcopy(cfg)
    for key in provenance.HASH_NEUTRAL_AT_DEFAULT:
        sec, k = key.split(".")
        legacy[sec].pop(k, None)
    assert provenance.config_sha(legacy) == base
    cfg["molecules"]["multiplicities"] = {"X": 3}
    assert provenance.config_sha(cfg) != base


# ------------------------------------------------------------------------ microsolvation
def test_solvator_input():
    from dftfig import microsolv as MS
    text = MS.solvator_input("A", "A_opt.xyz", 0, 1, "chloroform", 5, 6)
    assert text.splitlines()[0] == "! XTB ALPB(chloroform)"
    assert "NSOLV 5" in text and "CLUSTERMODE STOCHASTIC" in text
    assert "* xyzfile 0 1 A_opt.xyz" in text


def test_cluster_solute_mapping():
    from dftfig import microsolv as MS
    assert MS.solute_matches(["O", "H", "H"], ["O", "H", "H", "C", "H"])
    assert not MS.solute_matches(["O", "H", "H"], ["C", "O", "H", "H"])
    cfg = _cfg()
    cs = MS.cluster_spec(_spec("O", cfg), ["O", "H", "H", "O", "H", "H"], "w_microsolv")
    assert cs.mol.GetNumAtoms() == 6 and cs.n_electrons == 20 and cs.multiplicity == 1


# ------------------------------------------------------------------- metals and domain
def test_drug_layer_is_skipped_outside_its_domain():
    def mk(s):
        return Chem.AddHs(Chem.MolFromSmiles(s))

    assert properties.outside_drug_domain(mk("Cl[Zn]Cl")) == "transition-metal complex"
    assert properties.outside_drug_domain(mk("CC1(C)CCCC(C)(C)N1[O]")) == "open-shell structure"
    assert properties.outside_drug_domain(mk("CC(=O)Nc1ccc(O)cc1")) == ""


def test_xtb_preopt_decision():
    from dftfig import geom
    cfg = _cfg()
    assert "transition metal" in geom.needs_xtb_preopt(cfg, _spec("Cl[Zn]Cl", cfg))
    assert geom.needs_xtb_preopt(cfg, _spec("CC(=O)Nc1ccc(O)cc1", cfg)) == ""
    cfg["conformers"]["xtb_preopt"] = True
    assert geom.needs_xtb_preopt(cfg, _spec("c1ccccc1", cfg))


# --------------------------------------------------------------------- spin_density figure
def test_spin_is_folded_onto_heavy_atoms():
    mol = Chem.AddHs(Chem.MolFromSmiles("[CH3]"))         # C + 3 H
    w = spin_density.folded_spin(mol, {0: 1.2, 1: -0.05, 2: -0.05, 3: -0.05})
    assert w.shape == (1,) and w[0] == pytest.approx(1.05)
    img = spin_density._image(Chem.AddHs(Chem.MolFromSmiles("CC1(C)CCCC(C)(C)N1[O]")),
                              np.linspace(-0.1, 0.6, 11))
    assert img.ndim == 3


def test_spin_density_is_registered():
    from dftfig import figureapi
    assert "spin_density" in figureapi.BUILTIN_MODULES
    assert any(c.value == "spin_density" for c in P.ALL_PARAMS["figures.which"].choices)
