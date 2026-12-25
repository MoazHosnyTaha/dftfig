"""Conformer ensembles: parsing, selection, Boltzmann weights, duplicates, averaging, sub-run setup."""
from __future__ import annotations

import math

import numpy as np
import pandas as pd
import pytest

from dftfig import ensemble as E

XYZ = """3
-76.40000000 conf 1
O 0.0 0.0 0.1173
H 0.0 0.7572 -0.4692
H 0.0 -0.7572 -0.4692
3
Energy = -76.39840000
O 0.0 0.0 0.1173
H 0.0 0.8 -0.4692
H 0.0 -0.8 -0.4692
"""


def test_ensemble_file_is_parsed_with_energies_and_coordinates(tmp_path):
    p = tmp_path / "e.xyz"
    p.write_text(XYZ)
    fr = E.parse_ensemble(p)
    assert len(fr) == 2 and fr[0].symbols == ["O", "H", "H"]
    assert fr[0].raw_energy == -76.4 and fr[1].raw_energy == pytest.approx(-76.3984)
    assert fr[1].xyz[1, 1] == 0.8


def test_hartree_energies_are_detected_and_converted():
    rel, unit = E.relative_kcal([-76.4, -76.3984])
    assert unit == "Eh" and rel[0] == 0 and rel[1] == pytest.approx(0.0016 * E.HARTREE_KCAL)


def test_relative_kcal_values_are_left_alone():
    rel, unit = E.relative_kcal([0.0, 1.2, 2.9])
    assert unit == "kcal/mol" and list(rel) == [0.0, 1.2, 2.9]


def test_the_unit_can_be_forced():
    rel, unit = E.relative_kcal([-2.0, -1.0], "kcal/mol")       # would be mistaken for Eh
    assert unit == "kcal/mol" and list(rel) == [0.0, 1.0]


def test_select_takes_the_lowest_within_the_window_up_to_the_cap():
    rel = np.array([2.0, 0.0, 4.0, 1.0, 0.5])
    assert E.select(rel, 3.0, 10) == [1, 4, 3, 0]
    assert E.select(rel, 3.0, 2) == [1, 4]
    assert E.select(rel, 0.0, 5) == [1]


def test_boltzmann_weights_follow_the_free_energy_at_the_given_temperature():
    w = E.boltzmann([0.0, 0.0], 310.15)
    assert list(w) == pytest.approx([0.5, 0.5])
    w = E.boltzmann([0.0, 1.0], 310.15)
    assert w[0] / w[1] == pytest.approx(math.exp(1.0 / (E.R_KCAL * 310.15)))
    assert w.sum() == pytest.approx(1.0)


def test_effective_number_is_one_for_a_single_conformer_and_n_for_equal_weights():
    assert E.effective_number([1.0, 0.0]) == pytest.approx(1.0)
    assert E.effective_number([0.25] * 4) == pytest.approx(4.0)


def test_kabsch_rmsd_ignores_rotation_and_translation_but_not_shape():
    rng = np.random.default_rng(1)
    a = rng.normal(size=(6, 3))
    th = 0.7
    rot = np.array([[math.cos(th), -math.sin(th), 0], [math.sin(th), math.cos(th), 0], [0, 0, 1]])
    assert E.kabsch_rmsd(a, a @ rot.T + 5.0) < 1e-9
    b = a.copy()
    b[0] += 1.0
    assert E.kabsch_rmsd(a, b) > 0.1


def test_duplicates_need_both_the_shape_and_the_energy_to_match():
    a = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]])
    b = a + 0.01
    c = a * np.array([3, 1, 1])
    heavy = np.array([True, True, True])
    # b is a copy of a, 0.05 kcal/mol up: dropped; c differs in shape: kept
    assert E.merge_duplicates(np.array([0.0, 0.05, 0.06]), [a, b, c], heavy, 0.15, 0.1) == [0, 2]
    # same shape but 1 kcal/mol apart: both kept
    assert E.merge_duplicates(np.array([0.0, 1.0]), [a, b], heavy, 0.15, 0.1) == [0, 1]


def _cfg(make_cfg):
    return make_cfg(**{"ensemble.enabled": True, "theory.temperature": 310.15})


def test_weight_table_weights_distinct_stable_conformers_only(make_cfg):
    cfg = _cfg(make_cfg)
    a = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]])
    tab = pd.DataFrame({"conformer": ["m_c01", "m_c02", "m_c03", "m_c04"],
                        "G_Eh": [-100.0, -100.0 + 0.0005, -100.0 + 0.0005, -100.0 + 0.0003],
                        "n_imaginary": [0, 0, 0, 1]})
    coords = {"m_c01": a, "m_c02": a * np.array([3, 1, 1]), "m_c03": a * np.array([3, 1, 1]),
              "m_c04": a * np.array([1, 3, 1])}
    out = E.weight_table(tab, cfg, coords, np.array([True] * 3))
    assert list(out["duplicate"]) == [False, False, True, False]
    assert list(out["used"]) == [True, True, False, False]      # m_c04 has an imaginary mode
    assert out["weight"].sum() == pytest.approx(1.0) and out["weight"].iloc[2] == 0
    assert out["weight"].iloc[0] > out["weight"].iloc[1]


def test_summary_is_the_weighted_mean_with_its_spread_and_the_input_structure_value():
    tab = pd.DataFrame({"conformer": ["m_c01", "m_c02"], "used": [True, True], "weight": [0.75, 0.25],
                        "dG_kcal": [0.0, 0.7], "G_Eh": [0.0, 0.0],
                        "dipole_D": [2.0, 4.0], "e_homo_eV": [-8.0, -8.0], "n_imaginary": [0.0, 0.0]})
    s = E.summarize(tab, "m", 3, pd.Series({"dipole_D": 2.5}))
    assert s["dipole_D"] == pytest.approx(2.5)
    assert s["dipole_D_range"] == 2.0 and s["dipole_D_sd"] == pytest.approx(math.sqrt(0.75 * 0.25 * 4))
    assert s["dipole_D_input_structure"] == 2.5 and s["e_homo_eV_sd"] == 0.0
    assert s["n_goat_in_window"] == 3 and s["n_dft"] == 2 and s["lowest_conformer"] == "m_c01"
    assert "n_imaginary" not in s


def test_goat_input_uses_the_search_solvent_and_cores(make_cfg):
    cfg = make_cfg(**{"solvation.solvents": ["water"], "execution.nprocs": 4})
    txt = E.goat_input(cfg, "m", "m_start.xyz", 0, 1, "water")
    assert txt.splitlines()[0] == "! GOAT XTB ALPB(water)"
    assert "%pal nprocs 4 end" in txt and txt.strip().endswith("* xyzfile 0 1 m_start.xyz")
    cfg["ensemble"]["xtb_implicit_solvent"] = False
    assert E.goat_input(cfg, "m", "x.xyz", 0, 1, "water").splitlines()[0] == "! GOAT XTB"


def test_conformer_sdf_keeps_bonds_and_takes_the_new_coordinates():
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(m, randomSeed=1)
    syms = [a.GetSymbol() for a in m.GetAtoms()]
    xyz = np.arange(len(syms) * 3, dtype=float).reshape(-1, 3) * 0.1
    text = E.conformer_sdf(m, syms, xyz, "CCO_c01")
    back = Chem.MolFromMolBlock(text.replace("$$$$", ""), removeHs=False)
    assert back.GetNumBonds() == m.GetNumBonds()
    assert back.GetConformer().GetAtomPosition(2).z == pytest.approx(xyz[2, 2], abs=1e-3)
    with pytest.raises(ValueError, match="atom order"):
        E.conformer_sdf(m, syms[::-1], xyz, "x")


def test_sub_run_has_the_same_chemistry_and_nothing_extra(make_cfg, tmp_path):
    cfg = _cfg(make_cfg)
    cfg["execution"]["work_dir"] = str(tmp_path / "runs")
    sub = E.sub_config(cfg, tmp_path / "runs" / "ensemble")
    assert sub["theory"] == cfg["theory"] and sub["solvation"] == cfg["solvation"]
    assert sub["fukui"]["enabled"] is False and sub["cubes"]["enabled"] is False
    assert sub["ensemble"]["enabled"] is False and sub["figures"]["which"] == ["speciation"]
    assert sub["molecules"]["structure_source"] == "sdf"
    assert str(sub["execution"]["work_dir"]).endswith("ensemble/runs")
    assert cfg["fukui"]["enabled"] is not None and cfg["ensemble"]["enabled"] is True   # parent untouched


def test_the_ensemble_settings_hash_when_non_default_and_ignore_goat_nprocs(make_cfg):
    from dftfig import provenance
    a = make_cfg()
    b = make_cfg(**{"ensemble.enabled": True, "ensemble.max_dft": 9})
    assert provenance.config_sha(a) != provenance.config_sha(b)
    # Hardware-only goat_nprocs stays hash-neutral
    c = make_cfg(**{"ensemble.goat_nprocs": 4})
    assert provenance.config_sha(a) == provenance.config_sha(c)


def test_a_disabled_stage_does_nothing(make_cfg):
    assert E.stage(make_cfg(), {}) is None
