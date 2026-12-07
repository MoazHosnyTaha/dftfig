"""NMR: the shielding parser, equivalence classes, averaging, shifts, the job's input, the figure."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from rdkit import Chem

from dftfig import nmr, orca_io, parsers
from dftfig.figureapi import Compound, FigureContext
from dftfig.figures import nmr_spectrum

# real ORCA 6.1.0 output of an ethanol GIAO job (H only), nucleus numbers are 0-based
OUT = """
--------------------------------
CHEMICAL SHIELDING SUMMARY (ppm)
--------------------------------


  Nucleus  Element    Isotropic     Anisotropy
  -------  -------  ------------   ------------
      3       H           30.368          8.804
      4       H           30.265          7.252
      5       H           30.367          6.915
      6       H           27.707          7.005
      7       H           27.958          6.447
      8       H           31.085         16.651


NMR shielding tensor and spin rotation calculation done in   0.0 sec
"""


def _ethanol():
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(m, randomSeed=3)
    return m


def test_shieldings_are_read_by_atom_number_and_element():
    rows = parsers.shieldings(OUT)
    assert [r["index"] for r in rows] == [3, 4, 5, 6, 7, 8]
    assert rows[0] == {"index": 3, "element": "H", "sigma": 30.368} and rows[5]["sigma"] == 31.085


def test_no_summary_means_no_rows():
    assert parsers.shieldings("nothing") == []


def test_ethanol_has_three_proton_environments_and_the_hydroxyl_is_flagged():
    envs = nmr.environments(_ethanol(), "H")
    assert sorted(e["n"] for e in envs) == [1, 2, 3]
    assert [e["exchangeable"] for e in sorted(envs, key=lambda e: e["n"])] == [True, False, False]


def test_symmetric_phenol_protons_pair_up():
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles("Oc1ccccc1"))
    AllChem.EmbedMolecule(m, randomSeed=3)
    assert sorted(e["n"] for e in nmr.environments(m, "H")) == [1, 1, 2, 2]


def test_shifts_are_the_reference_minus_the_shielding_and_environments_are_averaged():
    m = _ethanol()
    sigma = {r["index"]: r["sigma"] for r in parsers.shieldings(OUT)}
    atoms, envs = nmr.shift_tables(m, sigma, {"H": 31.8}, "EtOH", "water", "single optimized structure")
    row = atoms[atoms["atom_index_0based"] == 3].iloc[0]
    assert row["shift_ppm"] == pytest.approx(31.8 - 30.368)
    ch3 = envs[envs["n_atoms"] == 3].iloc[0]
    assert ch3["shift_ppm"] == pytest.approx(31.8 - np.mean([30.368, 30.265, 30.367]))
    oh = envs[envs["exchangeable"]].iloc[0]
    assert oh["n_atoms"] == 1 and oh["shift_ppm"] == pytest.approx(31.8 - 31.085)


def test_reference_shielding_is_the_mean_over_the_element():
    rows = [{"index": i, "element": "H", "sigma": s} for i, s in enumerate((31.0, 33.0))]
    assert nmr.reference_shielding(rows, "H") == 32.0
    with pytest.raises(ValueError, match="no C"):
        nmr.reference_shielding(rows, "C")


def test_conformer_average_weights_each_atom():
    out = nmr.average_shieldings([{0: 30.0, 1: 28.0}, {0: 32.0, 1: 28.0}], [3.0, 1.0])
    assert out[0] == pytest.approx(30.5) and out[1] == pytest.approx(28.0)


def test_the_nmr_job_puts_the_nuclei_block_after_the_coordinates(make_cfg, tmp_path):
    from dftfig.molecules import MoleculeSpec
    cfg = make_cfg(**{"nmr.enabled": True, "nmr.nuclei": "H,C", "nmr.functional": "PBE0 D3BJ",
                      "nmr.basis": "pcSseg-2", "theory.ri_approx": "RIJCOSX",
                      "solvation.solvents": ["water"]})
    cfg["execution"]["work_dir"] = str(tmp_path)
    spec = MoleculeSpec("m", Chem.AddHs(Chem.MolFromSmiles("CC")), 0, 1, "sdf")
    inp = orca_io.write_input(cfg, spec, "water", "nmr", geom_xyz="m_opt.xyz")
    text = inp.read_text()
    first = text.splitlines()[0]
    assert first.startswith("! PBE0 D3BJ pcSseg-2") and "RIJCOSX" not in first and " NMR" not in first
    assert text.index("* xyzfile") < text.index("%eprnmr")
    assert "Nuclei = all H { shift }" in text and "Nuclei = all C { shift }" in text
    assert inp.name == "m_water_nmr.inp"


def test_the_nmr_settings_do_not_change_the_main_config_hash(make_cfg):
    from dftfig import provenance
    assert provenance.config_sha(make_cfg()) == provenance.config_sha(
        make_cfg(**{"nmr.enabled": True, "nmr.nuclei": "H,C"}))


def test_a_disabled_stage_does_nothing(make_cfg):
    assert nmr.stage(make_cfg(), {}) is None


@pytest.fixture
def ctx(make_cfg, tmp_path):
    cfg = make_cfg(**{"solvation.solvents": ["water"], "figures.reference_solvent": "water"})
    work = tmp_path / "runs"
    work.mkdir()
    cfg["execution"]["work_dir"] = str(work)
    pd.DataFrame([
        {"molecule": "EtOH", "medium": "water", "environment": "H1", "element": "H", "n_atoms": 3,
         "exchangeable": False, "shift_ppm": 1.0, "atoms_0based": "3 4 5", "source": "single optimized structure"},
        {"molecule": "EtOH", "medium": "water", "environment": "H2", "element": "H", "n_atoms": 2,
         "exchangeable": False, "shift_ppm": 3.5, "atoms_0based": "6 7", "source": "single optimized structure"},
        {"molecule": "EtOH", "medium": "water", "environment": "H3", "element": "H", "n_atoms": 1,
         "exchangeable": True, "shift_ppm": 0.3, "atoms_0based": "8", "source": "single optimized structure"},
    ]).to_csv(work / "nmr_environments.csv", index=False)
    comp = {"EtOH": Compound("EtOH", None, 0, 1, "C2H6O", work / "EtOH")}
    return FigureContext(cfg, comp, pd.DataFrame(), pd.DataFrame(), tmp_path / "fig", {})


def test_line_area_is_proportional_to_the_proton_count():
    grid = np.arange(-2, 12, 0.001)
    y = nmr_spectrum.lines(grid, [1.0, 7.0], [3, 1], 0.02)
    left, right = y[grid < 4].sum(), y[grid >= 4].sum()
    assert left / right == pytest.approx(3.0, rel=0.02)


def test_figure_writes_the_spectrum_and_its_numbers(ctx):
    paths = nmr_spectrum.build(ctx)
    assert {Path(p).name for p in paths} >= {"nmr_spectrum.png", "nmr_spectra.csv"}
    assert set(pd.read_csv(ctx.output_dir / "nmr_spectra.csv")["molecule"]) == {"EtOH"}


def test_figure_without_shifts_writes_nothing(ctx):
    (Path(ctx.config["execution"]["work_dir"]) / "nmr_environments.csv").unlink()
    assert nmr_spectrum.build(ctx) == []
