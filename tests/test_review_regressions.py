"""Regression tests for scientific, pipeline, and packaging fixes."""
from __future__ import annotations

import os
import subprocess
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from rdkit import Chem

from dftfig import (
    __main__ as pipeline,
    descriptors,
    ensemble,
    figstyle,
    labels,
    mlp,
    molecules,
    orca_io,
    params,
    parsers,
    pka,
    pka_pkasso,
    properties,
    provenance,
    refine,
    render,
    report,
    runner,
)

FIXTURES = Path(__file__).parent / "fixtures"


def test_runner_detects_changed_keywords_on_real_orca_output_with_banner(tmp_path):
    """Real ORCA outputs start with '****' banner lines before INPUT FILE."""
    real_out = FIXTURES / "ANIL_water_sp.out"
    have = runner._keyword_line_of(real_out)
    assert have is not None and have.startswith("!")

    inp = tmp_path / "ANIL_water_sp.inp"
    inp.write_text("! wB97X-D4 def2-TZVP SP TightSCF\n* xyzfile 0 1 ANIL_water_opt.xyz\n")
    changed = runner._keywords_changed(inp, real_out)
    assert changed is not None
    assert "wB97X-D4" in changed[1]


def test_runner_detects_changed_smd_solvent_block(tmp_path):
    inp = tmp_path / "m.inp"
    out = tmp_path / "m.out"
    inp.write_text(
        '! B3LYP def2-SVP Opt\n%cpcm\n  smd true\n  SMDsolvent "DMSO"\nend\n*xyz 0 1\nH 0 0 0\n*\n'
    )
    out.write_text(
        "  *****************\n  * O   R   C   A *\n  *****************\n"
        "INPUT FILE\n"
        "|  1> ! B3LYP def2-SVP Opt\n"
        "|  2> %cpcm\n"
        '|  3>   smd true\n'
        '|  4>   SMDsolvent "Water"\n'
        "|  5> end\n"
        "|  6> *xyz 0 1\n"
        "****END OF INPUT****\n"
        "****ORCA TERMINATED NORMALLY****\n"
    )
    changed = runner._keywords_changed(inp, out)
    assert changed is not None and "Water" in changed[0] and "DMSO" in changed[1]


def test_crashed_saddle_restart_is_never_promoted(tmp_path, monkeypatch):
    work = tmp_path / "runs" / "X" / "water"
    work.mkdir(parents=True)
    cfg = {
        "execution": {"work_dir": str(tmp_path / "runs")},
        "theory": {"saddle_step_angstrom": 0.30, "saddle_small_mode_cm": 50.0,
                   "saddle_max_attempts": 1, "run_freq": True, "imaginary_cutoff": -10.0},
        "solvation": {"solvents": ["water"]},
    }
    spec = SimpleNamespace(name="X")
    refine.write_xyz(work / "X_water_opt.xyz", ["O", "H", "H"],
                     np.array([[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]]))
    (work / "X_water_opt.out").write_text(
        "VIBRATIONAL FREQUENCIES\n     0:      -300.00 cm**-1\n     1:       150.00 cm**-1\n"
        "NORMAL MODES\nIR SPECTRUM\n****ORCA TERMINATED NORMALLY****\n"
    )

    def fake_write_input(cfg_, spec_, solvent, stage, geom_xyz=None, extra_keywords=None,
                         basename=None):
        p = work / f"{basename}.inp"
        p.write_text("! fake\n")
        return p

    def fake_run_many(cfg_, jobs):
        for inp, _ in jobs:
            (work / f"{inp.stem}.out").write_text("SCF NOT CONVERGED\n")
        return []

    monkeypatch.setattr(orca_io, "write_input", fake_write_input)
    monkeypatch.setattr(runner, "run_many", fake_run_many)

    outcome = refine.Outcome(name="X", solvent="water")
    outcome.attempts.append(refine.Attempt(0, "as optimized", 1, -300.0))
    res = pipeline._retry_until_minimum(cfg, spec, "water", outcome, 1, -10.0)
    assert not res.resolved
    assert "ORCA TERMINATED NORMALLY" in (work / "X_water_opt.out").read_text()


def test_cns_mpo_gives_full_pka_desirability_for_neutral_and_acidic_compounds():
    out = properties.cns_mpo(clogP=2.0, clogD=1.0, MW=300.0, TPSA=60.0, HBD=0.0, pKa_basic=np.nan)
    assert out["d_pKa"] == pytest.approx(1.0)
    assert out["cns_mpo"] == pytest.approx(6.0)

    empty = properties.cns_mpo(np.nan, np.nan, np.nan, np.nan, np.nan, np.nan)
    assert np.isnan(empty["cns_mpo"])


def test_pka_smarts_fixes_and_permanent_charge():
    # N-acetylmorpholine (amide) and N-phenylmorpholine (arylamine) are not aliphatic morpholine bases
    assert pka.predict(Chem.MolFromSmiles("CC(=O)N1CCOCC1"))["pKa_basic"] == []
    assert pka.predict(Chem.MolFromSmiles("c1ccccc1N2CCOCC2"))["pKa_basic"] != [8.4]
    # M7 (v1.2.1): Phosphonic acid models sequential polyprotic ionizations (~2.0 and ~6.5)
    assert pka.predict(Chem.MolFromSmiles("CP(=O)(O)O"))["pKa_acidic"] == [6.5, 2.0]
    # Permanent cations beyond degree-4 quaternary ammonium
    assert pka.permanent_charge(Chem.MolFromSmiles("C[n+]1ccccc1")) == 1
    assert pka.permanent_charge(Chem.MolFromSmiles("C[S+](C)C")) == 1
    assert pka.permanent_charge(Chem.MolFromSmiles("C[P+](C)(C)C")) == 1


def test_pkasso_classifies_protonated_amine_against_permanent_charge(monkeypatch, tmp_path):
    mol = Chem.AddHs(Chem.MolFromSmiles("C[NH3+]"))
    monkeypatch.setattr(pka_pkasso, "versions",
                        lambda: pka_pkasso.Versions("0.6.5", "0.3.1"))
    monkeypatch.setattr(pka_pkasso, "checkpoint_cached", lambda *a, **k: True)
    monkeypatch.setattr(
        pka_pkasso, "run_scan",
        lambda *a, **k: pd.DataFrame([{"idx": 0, "q0": 0, "q1": 1, "pka": 10.6}]),
    )
    res = pka_pkasso.predict(mol, cache_path=tmp_path / "cache.json")
    assert res["permanent_charge"] == 0
    assert res["pKa_basic"] == [10.6]
    assert res["pKa_acidic"] == []


def test_global_descriptors_guards_negative_hardness():
    out = descriptors.global_descriptors(ie=2.0, ea=4.0)
    assert np.isnan(out["S_eV-1"]) and np.isnan(out["omega_eV"]) and np.isnan(out["epsilon_eV-1"])


def test_mlp_pdb_aligns_columns_and_two_letter_elements(tmp_path):
    p = mlp.write_pdb_with_bfactors(
        "chlorobenzene", ["C", "Cl", "Br"],
        [(0.0, 0.0, 0.0), (1.7, 0.0, 0.0), (-1.9, 0.0, 0.0)],
        [0.12, 0.68, -1.25], tmp_path / "m.pdb",
    )
    hetatms = [ln for ln in p.read_text().splitlines() if ln.startswith("HETATM")]
    assert hetatms[0][16] == " " and hetatms[0][17:20] == "LIG"
    assert hetatms[1][76:78] == "Cl"
    assert hetatms[2][76:78] == "Br"


def test_labels_single_isolated_point_needs_no_leader():
    out = labels.place([(100.0, 100.0)], [(30.0, 12.0)], [5.0], labels.Box(0, 0, 300, 200))
    assert len(out) == 1
    assert out[0].leader is False


def test_panel_label_supports_more_than_eight_panels():
    assert [figstyle.panel_label(i) for i in (0, 7, 8, 25, 26)] == ["A", "H", "I", "Z", "AA"]


def test_ensemble_weight_table_excludes_saddle_before_dedup(make_cfg):
    cfg = make_cfg(**{"ensemble.enabled": True, "theory.temperature": 298.15})
    a = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    # c01 is a slightly lower-G saddle point with the same geometry as minimum c02
    tab = pd.DataFrame({
        "conformer": ["m_c01", "m_c02"],
        "G_Eh": [-100.0001, -100.0000],
        "n_imaginary": [1, 0],
    })
    out = ensemble.weight_table(tab, cfg, {"m_c01": a, "m_c02": a}, np.array([True, True, True]))
    assert list(out["used"]) == [False, True]
    assert out["weight"].iloc[1] == pytest.approx(1.0)


def test_provenance_verify_catches_config_change_and_scratch_ancestor(make_cfg, tmp_path):
    work = tmp_path / "runs"
    work.mkdir()
    (work / "descriptors.csv").write_text("molecule,medium\nA,water\n")
    cfg = make_cfg()
    cfg["execution"]["work_dir"] = str(work)
    cfg["execution"]["scratch_dir"] = str(tmp_path)  # ancestor of work_dir!
    provenance.write(cfg)

    r_ok = provenance.verify(cfg)
    assert r_ok["ok"] == 1 and not r_ok["config_changed"]

    cfg_edited = make_cfg(**{"theory.functional": "PBE0"})
    cfg_edited["execution"]["work_dir"] = str(work)
    cfg_edited["execution"]["scratch_dir"] = str(tmp_path)
    r_mod = provenance.verify(cfg_edited)
    assert r_mod["config_changed"] is True
    assert provenance.verify_report(cfg_edited) == 1


def test_report_markdown_relative_images_and_wb97xd4_citation(make_cfg, tmp_path):
    work = tmp_path / "runs"
    (work / "figures").mkdir(parents=True)
    img = work / "figures" / "frontier_orbitals.png"
    img.write_bytes(b"fake")
    pd.DataFrame([
        {"molecule": 176870, "medium": "water", "e_homo_eV": -6.0, "e_lumo_eV": -2.0,
         "gap_eV": 4.0, "is_minimum": np.nan, "saddle_restarts": 0, "orca_version": "6.1.0"},
    ]).to_csv(work / "descriptors.csv", index=False)
    cfg = make_cfg(**{"theory.functional": "wB97X-D4", "theory.dispersion": "none"})
    cfg["execution"]["work_dir"] = str(work)
    blocks, cite = report.build_blocks(cfg)
    md = report.to_markdown(blocks, base_dir=work)
    assert "(figures/frontier_orbitals.png)" in md
    assert "2562-2576" in md  # Najibi & Goerigk 2020 for wB97X-D4
    assert "| 176870 |" in md
    assert "| - |" in md


def test_render_pml_escapes_injection_and_invalidates_stale_cache(make_cfg, tmp_path, monkeypatch):
    work = tmp_path / "runs" / "M" / "water"
    work.mkdir(parents=True)
    (work / "M_water_sp.xyz").write_text("1\n\nH 0 0 0\n")
    cfg = make_cfg(**{"execution.resume": True})
    cfg["execution"]["work_dir"] = str(tmp_path / "runs")
    cfg["render"]["orbital_colors"] = 'blue"); import os; #'

    calls = []

    def fake_pymol(c, script, expect, label):
        calls.append(script.read_text())
        Path(expect).write_bytes(b"png")
        return True

    monkeypatch.setattr(render, "_run_pymol", fake_pymol)
    assert render.render_geometry(cfg, "M", "water") is not None
    assert len(calls) == 1
    # Identical script -> cache hit
    assert render.render_geometry(cfg, "M", "water") is not None
    assert len(calls) == 1
    # Changed width -> cache invalidated
    cfg["render"]["width"] = 1800
    assert render.render_geometry(cfg, "M", "water") is not None
    assert len(calls) == 2


def test_dft_wrapper_handles_unset_conda_prefix():
    env = {k: v for k, v in os.environ.items() if k != "CONDA_PREFIX"}
    proc = subprocess.run(["bash", str(Path(__file__).parents[1] / "dft"), "--version"],
                          env=env, capture_output=True, text=True)
    assert "CONDA_PREFIX: unbound variable" not in proc.stderr


def test_vmd_removed_from_params():
    assert "render.vmd_path" not in params.ALL_PARAMS
    engine_choices = [c.value for c in params.ALL_PARAMS["render.engine"].choices]
    assert "vmd" not in engine_choices
    assert engine_choices == ["pymol", "none"]


def test_provenance_text_skips_empty_library_versions():
    data = {
        "manifest": {
            "dftfig_version": "0.1.0",
            "config_sha": "abc123",
            "orca_version": "6.1.0",
            "generated_utc": "2026-01-01T00:00:00Z",
            "libraries": {
                "rdkit": "2025.03.3",
                "morfeus": "",
                "pymol": None,
                "scipy": "   ",
                "pandas": "2.2.0",
            },
        },
        "verify": None,
    }
    text = report.provenance_text(data)
    assert "rdkit 2025.03.3" in text
    assert "pandas 2.2.0" in text
    assert "morfeus" not in text
    assert "pymol" not in text
    assert "scipy" not in text


def test_molecules_count_multi_record_files(tmp_path):
    struct_dir = tmp_path / "structures"
    struct_dir.mkdir()
    (struct_dir / "batch.smi").write_text(
        "# comment line\nCCO ETOH\n\nCN MEAM\n",
        encoding="utf-8",
    )
    (struct_dir / "table.csv").write_text(
        "name,smiles\nA,CCO\nB,CCC\n",
        encoding="utf-8",
    )
    (struct_dir / "pair.sdf").write_text(
        "mol1\n\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n$$$$\n"
        "mol2\n\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n$$$$\n",
        encoding="utf-8",
    )

    cfg = params.defaults()
    cfg["molecules"]["sdf_dir"] = str(struct_dir)
    cfg["molecules"]["structure_source"] = "auto"
    assert molecules.count(cfg) == 6

    cfg["molecules"]["structure_source"] = "sdf"
    cfg["molecules"]["sdf_pattern"] = "*.sdf"
    assert molecules.count(cfg) == 2


def test_no_legacy_paper_preset_or_reference_set():
    from dftfig import config

    assert not hasattr(params, "TAG_PAPER")
    assert not hasattr(params, "REFERENCE_SET")
    cfg = params.defaults()
    assert cfg["theory"]["functional"] == "wB97X-D4"
    assert cfg["theory"]["basis_opt"] == "def2-SVP"
    assert cfg["solvation"]["model"] == "SMD"
    assert cfg["render"]["esp_palette"] == "rwb"
    assert cfg["figures"]["mlp_palette"] == "conventional"

    # Legacy configs using retired "paper" palette names migrate cleanly
    cfg["render"]["esp_palette"] = "paper"
    cfg["figures"]["mlp_palette"] = "paper"
    fixes = config.repair(cfg)
    assert cfg["render"]["esp_palette"] == "spectral"
    assert cfg["figures"]["mlp_palette"] == "rwb"
    assert any("esp_palette" in f or "spectral" in f for f in fixes)

    # Defaults validate cleanly for SMILES/auto input
    cfg["molecules"]["structure_source"] = "smiles"
    cfg["molecules"]["definitions"] = {"ETOH": "CCO"}
    cfg["execution"]["nprocs"] = 1
    config.validate(cfg)


def test_expanded_solvents_double_hybrids_and_dispersion_rules(tmp_path):
    cfg = params.defaults()
    cfg["execution"]["work_dir"] = str(tmp_path)
    spec = SimpleNamespace(
        name="MOL", charge=0, multiplicity=1, homo_index=lambda: 0, ion=lambda d: (-d, 2)
    )

    # All 18 solvents generate valid CPCM and SMD inputs without KeyError
    all_solvs = [c.value for c in params.ALL_PARAMS["solvation.solvents"].choices]
    assert len(all_solvs) == 18
    for solv in all_solvs:
        cfg["solvation"]["model"] = "CPCM"
        kw_cpcm = orca_io.keyword_line(cfg, "opt", solv)
        if solv != "gas":
            assert f"CPCM({orca_io.SOLVENT_NAME[solv]})" in kw_cpcm
        cfg["solvation"]["model"] = "SMD"
        blocks_smd = "\n".join(orca_io._blocks(cfg, "opt", solv, spec))
        if solv == "octanol":
            assert 'SMDsolvent "1-Octanol"' in blocks_smd
        elif solv == "dcm":
            assert 'SMDsolvent "Dichloromethane"' in blocks_smd
        elif solv == "hexane":
            assert 'SMDsolvent "n-Hexane"' in blocks_smd
        elif solv == "dioxane":
            assert 'SMDsolvent "1,4-Dioxane"' in blocks_smd

    # Dispersion-carrying variants recognised properly
    for fn in ("wB97X-D3", "wB97X-V", "wB97M-V", "B97-3c", "PBEh-3c", "HF-3c"):
        assert orca_io.carries_dispersion(fn) is True
    for fn in ("B3LYP", "LC-BLYP", "M062X"):
        assert orca_io.carries_dispersion(fn) is False

    # Double hybrids append AutoAux automatically
    for dh in ("B2PLYP D3BJ", "revDSD-PBEP86-D4/2021", "wB97X-2"):
        cfg["property"]["functional_sp"] = dh
        sp_kw = orca_io.keyword_line(cfg, "sp", "water")
        assert "AutoAux" in sp_kw


def test_population_schemes_qrrho_and_tddft_options(tmp_path):
    cfg = params.defaults()
    cfg["execution"]["work_dir"] = str(tmp_path)
    cfg["cubes"]["enabled"] = False
    spec = SimpleNamespace(
        name="MOL", charge=0, multiplicity=1, homo_index=lambda: 0, ion=lambda d: (-d, 2)
    )

    for scheme in ("MBIS", "CHELPG", "RESP"):
        cfg["property"]["population"] = scheme
        assert f" {scheme}" in orca_io.keyword_line(cfg, "sp", "water")
        blk = "\n".join(orca_io._blocks(cfg, "sp", "water", spec))
        assert f"Print[P_{scheme}]" not in blk

    mbis_out = """
------------------
MBIS ANALYSIS
------------------

  ATOM     CHARGE    POPULATION     SPIN
   0 O   -0.870118    8.870118    0.000000
   1 H    0.435061    0.564939    0.000000
   2 H    0.435061    0.564939    0.000000
"""
    assert parsers.populations(mbis_out, "MBIS") == {0: -0.870118, 1: 0.435061, 2: 0.435061}

    chelpg_out = """
CHELPG Charges
--------------------------------
  0   O   :      -0.771878
  1   H   :       0.385537
  2   H   :       0.386341
--------------------------------
Total charge:     0.000000
"""
    assert parsers.populations(chelpg_out, "CHELPG") == {0: -0.771878, 1: 0.385537, 2: 0.386341}

    resp_out = chelpg_out.replace("CHELPG", "RESP")
    assert parsers.populations(resp_out, "RESP") == {0: -0.771878, 1: 0.385537, 2: 0.386341}

    cfg["theory"]["quasi_rrho"] = False
    freq_blk = "\n".join(orca_io._blocks(cfg, "opt", "water", spec))
    assert "QuasiRRHO false" in freq_blk

    cfg["uvvis"]["triplets"] = True
    cfg["uvvis"]["solvent_eq"] = "eq"
    uv_blk = "\n".join(orca_io._blocks(cfg, "uv", "water", spec))
    assert "triplets true" in uv_blk
    assert "cpcmeq true" in uv_blk
