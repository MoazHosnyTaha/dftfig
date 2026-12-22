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


# ============================================================ Week 3 13C GIAO NMR regressions
OUT_HC = """
--------------------------------
CHEMICAL SHIELDING SUMMARY (ppm)
--------------------------------


  Nucleus  Element    Isotropic     Anisotropy
  -------  -------  ------------   ------------
      0       C          -12.400         95.200
      1       C          165.800         24.100
      2       H           30.500          6.000
      3       H           30.400          6.100
      4       H           30.600          5.900
      5       H           22.100         12.300


NMR shielding tensor and spin rotation calculation done in   0.2 sec
"""


def test_parse_nuclei_handles_canonical_and_aliases():
    assert nmr.parse_nuclei("H") == ["H"]
    assert nmr.parse_nuclei("1H") == ["H"]
    assert nmr.parse_nuclei("C") == ["C"]
    assert nmr.parse_nuclei("13C") == ["C"]
    assert nmr.parse_nuclei("H,C") == ["H", "C"]
    assert nmr.parse_nuclei("C,H") == ["H", "C"]
    assert nmr.parse_nuclei("both") == ["H", "C"]
    assert nmr.parse_nuclei("1H+13C") == ["H", "C"]
    assert nmr.canonical_nuclei("13C") == "C"
    assert nmr.canonical_nuclei("both") == "H,C"


def test_13c_shieldings_parsing_tms_referencing_and_equivalence(make_cfg, tmp_path):
    rows = parsers.shieldings(OUT_HC)
    c_rows = [r for r in rows if r["element"] == "C"]
    assert [r["index"] for r in c_rows] == [0, 1]
    assert c_rows[0]["sigma"] == pytest.approx(-12.4)       # negative carbonyl shielding

    # Symmetric phenol carbons pair up into 4 environments: C-OH (1), ortho (2), meta (2), para (1)
    phenol = Chem.AddHs(Chem.MolFromSmiles("Oc1ccccc1"))
    c_envs = nmr.environments(phenol, "C")
    assert sorted(e["n"] for e in c_envs) == [1, 1, 2, 2]
    assert all(not e["exchangeable"] for e in c_envs)

    # Acetic acid C=O (idx 1) and CH3 (idx 0) referenced against TMS C (sigma=188.0)
    acoh = Chem.AddHs(Chem.MolFromSmiles("CC(=O)O"))
    sigma_ac = {0: 165.8, 1: 10.5, 4: 29.8, 5: 29.7, 6: 29.9, 7: 20.5}
    atoms, envs = nmr.shift_tables(acoh, sigma_ac, {"C": 188.0, "H": 31.8}, "AcOH", "water", "single optimized structure")
    c_env = envs[envs["element"] == "C"].sort_values("shift_ppm", ascending=False)
    assert list(c_env["shift_ppm"]) == pytest.approx([177.5, 22.2])
    assert list(c_env["n_atoms"]) == [1, 1]

    # Molecule with no carbons (H2O) returns empty DataFrames cleanly without crashing
    water = Chem.AddHs(Chem.MolFromSmiles("O"))
    a_empty, e_empty = nmr.shift_tables(water, {0: 300.0, 1: 28.0, 2: 28.0}, {"C": 188.0}, "W", "water", "single")
    assert a_empty.empty and e_empty.empty

    # 13C-only ORCA input emits only C nucleus block
    cfg = make_cfg(**{"nmr.enabled": True, "nmr.nuclei": "C", "solvation.solvents": ["water"]})
    cfg["execution"]["work_dir"] = str(tmp_path)
    from dftfig.molecules import MoleculeSpec
    inp = orca_io.write_input(cfg, MoleculeSpec("AcOH", acoh, 0, 1, "smiles"), "water", "nmr", geom_xyz="a.xyz")
    txt = inp.read_text()
    assert "Nuclei = all C { shift }" in txt and "Nuclei = all H { shift }" not in txt


def test_nmr_13c_only_and_both_spectra_figures(make_cfg, tmp_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    work = tmp_path / "runs"
    work.mkdir()
    cfg = make_cfg(**{"solvation.solvents": ["water"], "figures.reference_solvent": "water",
                      "nmr.enabled": True, "nmr.nuclei": "H,C"})
    cfg["execution"]["work_dir"] = str(work)
    comp = {"AcOH": Compound("AcOH", None, 0, 1, "C2H4O2", work / "AcOH")}

    # 1. Both 1H and 13C present -> emits BOTH nmr_spectrum and nmr_13c_spectrum
    pd.DataFrame([
        {"molecule": "AcOH", "medium": "water", "environment": "H1", "element": "H", "n_atoms": 3,
         "exchangeable": False, "shift_ppm": 2.1, "atoms_0based": "4 5 6", "source": "single optimized structure"},
        {"molecule": "AcOH", "medium": "water", "environment": "H2", "element": "H", "n_atoms": 1,
         "exchangeable": True, "shift_ppm": 11.4, "atoms_0based": "7", "source": "single optimized structure"},
        {"molecule": "AcOH", "medium": "water", "environment": "C1", "element": "C", "n_atoms": 1,
         "exchangeable": False, "shift_ppm": 177.5, "atoms_0based": "1", "source": "single optimized structure"},
        {"molecule": "AcOH", "medium": "water", "environment": "C2", "element": "C", "n_atoms": 1,
         "exchangeable": False, "shift_ppm": 22.2, "atoms_0based": "0", "source": "single optimized structure"},
    ]).to_csv(work / "nmr_environments.csv", index=False)
    ctx_both = FigureContext(cfg, comp, pd.DataFrame(), pd.DataFrame(), tmp_path / "fig_both", {})
    before = set(plt.get_fignums())
    paths_both = nmr_spectrum.build(ctx_both)
    assert set(plt.get_fignums()) == before
    names_both = {Path(p).name for p in paths_both}
    assert {"nmr_spectrum.png", "nmr_spectra.csv", "nmr_13c_spectrum.png", "nmr_13c_spectra.csv"} <= names_both
    c13_df = pd.read_csv(tmp_path / "fig_both" / "nmr_13c_spectra.csv")
    assert c13_df["shift_ppm"].min() == pytest.approx(-5.0)
    assert c13_df["shift_ppm"].max() == pytest.approx(220.0)
    # Peak maximum near carbonyl 177.5 ppm and methyl 22.2 ppm should have equal proton-decoupled intensity
    p_co = c13_df[(c13_df["shift_ppm"] > 175) & (c13_df["shift_ppm"] < 180)]["intensity"].max()
    p_me = c13_df[(c13_df["shift_ppm"] > 20) & (c13_df["shift_ppm"] < 25)]["intensity"].max()
    assert p_co == pytest.approx(p_me, rel=0.05)

    # 2. 13C only -> emits only nmr_13c_spectrum without spurious empty return
    pd.DataFrame([
        {"molecule": "AcOH", "medium": "water", "environment": "C1", "element": "C", "n_atoms": 1,
         "exchangeable": False, "shift_ppm": 177.5, "atoms_0based": "1", "source": "single optimized structure"},
    ]).to_csv(work / "nmr_environments.csv", index=False)
    ctx_c = FigureContext(cfg, comp, pd.DataFrame(), pd.DataFrame(), tmp_path / "fig_c", {})
    paths_c = nmr_spectrum.build(ctx_c)
    names_c = {Path(p).name for p in paths_c}
    assert {"nmr_13c_spectrum.png", "nmr_13c_spectra.csv"} <= names_c
    assert "nmr_spectrum.png" not in names_c


def test_estimate_nmr_job_count_unchanged_for_13c(make_cfg):
    from dftfig import config as C
    ests = [
        C.estimate(make_cfg(**{"molecules.definitions": {"A": "CCO", "B": "CC(=O)O"},
                               "solvation.solvents": ["water"], "nmr.enabled": True, "nmr.nuclei": nuc}))
        for nuc in ("H", "C", "H,C")
    ]
    assert ests[0]["nmr_jobs"] == ests[1]["nmr_jobs"] == ests[2]["nmr_jobs"]
    assert ests[0]["total_orca_jobs"] == ests[1]["total_orca_jobs"] == ests[2]["total_orca_jobs"]
