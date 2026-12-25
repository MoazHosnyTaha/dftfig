"""`dft report`: the Methods text must say what the run did and nothing it did not.

The fixtures here are a hand-built run folder - a manifest, a descriptors table, properties and
a figure - so every claim in the generated text can be traced to a value the test put in.
"""
from __future__ import annotations

import json

import pandas as pd
import pytest

from dftfig import cli, report
from dftfig import config as C

KW = "! B3LYP D3BJ def2-TZVP RIJCOSX def2/J Opt FREQ TightSCF DefGrid2"
KW2 = "! B3LYP D3BJ def2-TZVP RIJCOSX def2/J FREQ TightSCF DefGrid3 TightOpt"


@pytest.fixture
def run(make_cfg, tmp_path):
    cfg = make_cfg(**{"theory.functional": "B3LYP", "theory.dispersion": "D3BJ",
                      "theory.basis_opt": "def2-TZVP", "theory.ri_approx": "RIJCOSX",
                      "solvation.model": "SMD", "solvation.solvents": ["water"],
                      "property.functional_sp": "wB97X-D4", "property.basis_sp": "def2-TZVP",
                      "figures.reference_solvent": "water"})
    work = tmp_path / "runs"
    (work / "figures").mkdir(parents=True)
    desc = pd.DataFrame([
        dict(molecule="CAFF", medium="water", e_homo_eV=-8.63, e_lumo_eV=1.09, gap_eV=9.72,
             IE_eV_koopmans=8.63, IE_eV_deltascf=6.31, EA_eV_deltascf=1.41, dipole_D=6.09,
             **{"lowest_freq_cm-1": 65.0}, is_minimum=True, saddle_restarts=2,
             orca_keywords_opt=KW2, orca_version="6.1.0", warnings="LUMO above vacuum level"),
        dict(molecule="FLUO", medium="water", e_homo_eV=-9.36, e_lumo_eV=0.82, gap_eV=10.18,
             IE_eV_koopmans=9.36, IE_eV_deltascf=6.93, EA_eV_deltascf=1.83, dipole_D=6.40,
             **{"lowest_freq_cm-1": 124.9}, is_minimum=True, saddle_restarts=0,
             orca_keywords_opt=KW, orca_version="6.1.0", warnings=""),
    ])
    desc.to_csv(work / "descriptors.csv", index=False)
    pd.DataFrame([{"molecule": "CAFF", "formula": "C8H10N4O2", "charge": 0},
                  {"molecule": "FLUO", "formula": "C4H3FN2O2", "charge": 0}]).to_csv(
        work / "molecules.csv", index=False)
    pd.DataFrame([{"molecule": "CAFF", "pKa_acidic": None, "pKa_basic": "0.88", "clogP_rdkit": -1.03,
                       "logD74": -1.03, "TPSA": 61.8, "cns_mpo": 6.0, "pKa_source": "pkasso:unipka"},
                  {"molecule": "FLUO", "pKa_acidic": "7.76; 9.65", "pKa_basic": None, "clogP_rdkit": -0.8,
                       "logD74": -0.96, "TPSA": 65.7, "cns_mpo": 4.5, "pKa_source": "pkasso:unipka"}]).to_csv(
        work / "figures" / "properties_resolved.csv", index=False)
    from PIL import Image
    Image.new("RGB", (80, 60), "white").save(work / "figures" / "frontier_orbitals.png")
    manifest = {"dftfig_version": "0.11.0", "dftfig_commit": "abcdef1234567", "dftfig_commit_dirty": False,
                "orca_version": "6.1.0", "generated_utc": "2026-12-01T10:00:00Z",
                "libraries": {"rdkit": "2025.03.3", "pymol": "3.1.0", "morfeus": "0.8.0",
                              "pkasso": "0.6.5"},
                "config_sha": "8f9b0dbb2ad9", "config": cfg, "files": []}
    (work / "manifest.json").write_text(json.dumps(manifest))
    return cfg, work


def _text(cfg):
    blocks, cite = report.build_blocks(cfg)
    return blocks, cite, " ".join(b[1] for b in blocks if b[0] == "p")


def test_the_methods_name_the_level_of_theory_the_run_used(run):
    cfg, _ = run
    _, _, text = _text(cfg)
    assert "with the D3BJ dispersion correction" in text and "the def2-TZVP basis set" in text
    assert "the RIJCOSX approximation" in text and "SMD implicit solvent" in text and "B3LYP [" in text
    assert "ORCA 6.1.0" in text and "wB97X-D4/def2-TZVP" in text
    assert "Hirshfeld" in text


def test_the_keyword_lines_are_reported_as_ran_not_as_intended(run):
    cfg, _ = run
    _, _, text = _text(cfg)
    assert KW in text and KW2 in text
    assert "for 1 molecule" in text


def test_restarts_and_minima_come_from_the_table(run):
    cfg, _ = run
    _, _, text = _text(cfg)
    assert "2 of 2 optimized structures are minima" in text
    assert "CAFF: 2 restarts" in text and "FLUO" not in text.split("restarts")[1][:40]


def test_a_positive_lumo_is_reported_with_its_consequence(run):
    cfg, _ = run
    _, _, text = _text(cfg)
    assert "positive at this level for 2 of 2 molecules" in text
    assert "not an excitation energy" in text


def test_the_pka_source_and_its_citations_are_the_ones_used(run):
    cfg, _ = run
    _, cite, text = _text(cfg)
    assert "pKasso with the unipka model" in text
    assert "unipka" in cite.order and "pkasso" in cite.order and "molgpka" not in cite.order


def test_citation_numbers_match_the_reference_list(run):
    cfg, _ = run
    blocks, cite, text = _text(cfg)
    refs = next(b for b in blocks if b[0] == "list" and b[1] == cite.references())
    assert len(refs[1]) == len(cite.order)
    import re
    cited = {int(n) for grp in re.findall(r"\[([\d, \-]+)\]", text)
             for n in re.split(r",\s*", grp) if n.isdigit()}
    assert cited and max(cited) <= len(cite.order)


def test_an_unfamiliar_functional_leaves_a_visible_todo_not_an_invented_citation(run):
    cfg, work = run
    man = json.loads((work / "manifest.json").read_text())
    man["config"]["theory"]["functional"] = "CustomFunc-X"
    man["config"]["theory"]["basis_opt"] = "def2-mTZVPP"
    (work / "manifest.json").write_text(json.dumps(man))
    blocks, cite, _ = _text(cfg)
    todo = next(b for b in blocks if b[0] == "h2" and b[1].startswith("To complete"))
    items = next(b for b in blocks[blocks.index(todo):] if b[0] == "list")[1]
    assert any("CustomFunc-X" in t for t in items)


def test_modern_functionals_bases_and_populations_cite_without_todos(run):
    cfg, work = run
    man = json.loads((work / "manifest.json").read_text())
    man["config"]["theory"]["functional"] = "r2SCAN-3c"
    man["config"]["theory"]["dispersion"] = "none"
    man["config"]["property"]["functional_sp"] = "wB97X-D4"
    man["config"]["property"]["basis_sp"] = "ma-def2-TZVP"
    man["config"]["property"]["population"] = "MBIS"
    man["config"]["nmr"]["functional"] = "PBE0"
    man["config"]["nmr"]["basis"] = "pcSseg-2"
    (work / "manifest.json").write_text(json.dumps(man))
    pd.DataFrame([
        {"molecule": "CAFF", "medium": "water", "environment": "H1", "element": "H", "n_atoms": 3,
         "exchangeable": False, "shift_ppm": 3.31, "atoms_0based": "1 2 3", "source": "single optimized structure"},
    ]).to_csv(work / "nmr_environments.csv", index=False)

    blocks, cite, text = _text(cfg)
    assert not cite.todo
    assert not any(b[0] == "h2" and b[1].startswith("To complete") for b in blocks)
    assert "r2SCAN-3c" in text and "MBIS" in text and "pcSseg-2" in text


def test_the_provenance_paragraph_reports_commit_hash_and_versions(run):
    cfg, _ = run
    _, _, text = _text(cfg)
    assert "commit abcdef1" in text and "8f9b0dbb2ad9" in text and "rdkit 2025.03.3" in text


def test_no_nan_or_none_leaks_into_the_text(run):
    cfg, _ = run
    blocks, _, text = _text(cfg)
    md = report.to_markdown(blocks)
    import re
    assert not re.search(r"\b(nan|None)\b", md)


def test_markdown_report_is_written(run, tmp_path):
    cfg, work = run
    out = tmp_path / "r.md"
    assert report.run(cfg, out, "md") == 0
    body = out.read_text()
    assert body.startswith("# dftfig report") and "## Methods" in body and "frontier_orbitals.png" in body


def test_word_report_opens_and_has_the_tables_and_the_figure(run, tmp_path):
    docx = pytest.importorskip("docx")
    cfg, _ = run
    out = tmp_path / "r.docx"
    assert report.run(cfg, out, "docx") == 0
    d = docx.Document(str(out))
    assert len(d.tables) >= 3 and len(d.inline_shapes) == 1
    assert any("ORCA 6.1.0" in p.text for p in d.paragraphs)


def test_a_run_folder_without_results_is_refused(make_cfg, tmp_path):
    cfg = make_cfg()
    (tmp_path / "runs").mkdir(exist_ok=True)
    assert report.run(cfg, tmp_path / "x.md", "md") == 2


def test_the_cli_passes_output_and_format(run, tmp_path, monkeypatch):
    cfg, _ = run
    monkeypatch.setattr(C, "load", lambda p: cfg)
    cfgfile = tmp_path / "config.yaml"
    cfgfile.write_text("x: 1\n")
    out = tmp_path / "cli.md"
    assert cli._report(cfgfile, ["-o", str(out), "--format", "md"]) == 0 and out.exists()
    assert cli._report(cfgfile, ["--format", "pdf"]) == 2


def test_ensemble_results_appear_in_the_methods_and_as_a_table(run):
    cfg, work = run
    pd.DataFrame([{"molecule": "CAFF", "n_goat_in_window": 4, "n_dft": 3, "n_distinct": 2,
                   "effective_n": 1.4, "lowest_conformer": "CAFF_c01", "gap_eV": 9.7, "gap_eV_sd": 0.05,
                   "gap_eV_input_structure": 9.72, "dipole_D": 6.0, "dipole_D_sd": 0.4,
                   "dipole_D_input_structure": 6.09}]).to_csv(work / "ensemble_summary.csv", index=False)
    blocks, _, text = _text(cfg)
    assert "GOAT algorithm" in text and "GFN2-xTB" in text and "Boltzmann-weighted means" in text
    table = next(b for b in blocks if b[0] == "table" and b[1][-1].startswith("Dipole, input"))
    assert table[2][0][5] == "9.70 \u00b1 0.05" and "Effective n" in table[1]


def test_no_ensemble_paragraph_without_ensemble_results(run):
    cfg, _ = run
    assert "GOAT" not in _text(cfg)[2]


def test_uvvis_results_appear_in_the_methods_and_as_a_table(run):
    cfg, work = run
    pd.DataFrame([{"molecule": "CAFF", "medium": "water", "n_states": 20, "lowest_nm": 290.0,
                   "lowest_fosc": 0.001, "first_bright_nm": 262.0, "first_bright_fosc": 0.21,
                   "strongest_nm": 262.0, "strongest_fosc": 0.21, "last_state_nm": 171.0}]).to_csv(
        work / "uvvis_summary.csv", index=False)
    blocks, _, text = _text(cfg)
    assert "time-dependent density functional theory at wB97X-D4/def2-TZVP" in text
    assert "Tamm-Dancoff approximation [" in text and "vibronic" in text
    table = next(b for b in blocks if b[0] == "table" and b[1][-1].startswith("Last computed"))
    assert table[2][0][2] == "262 (0.210)"


def test_nmr_results_appear_in_the_methods_and_as_a_table(run):
    cfg, work = run
    pd.DataFrame([
        {"molecule": "CAFF", "medium": "water", "environment": "H1", "element": "H", "n_atoms": 3,
         "exchangeable": False, "shift_ppm": 3.31, "atoms_0based": "1 2 3", "source": "single optimized structure"},
        {"molecule": "CAFF", "medium": "water", "environment": "H2", "element": "H", "n_atoms": 1,
         "exchangeable": True, "shift_ppm": 0.25, "atoms_0based": "4", "source": "single optimized structure"},
    ]).to_csv(work / "nmr_environments.csv", index=False)
    blocks, _, text = _text(cfg)
    assert "gauge-including atomic orbital (GIAO)" in text and "no spin-spin coupling" in text
    assert "single optimized structure" in text
    table = next(b for b in blocks if b[0] == "table" and b[1][-1].startswith("Computed 1H"))
    assert table[2][0][1] == "3.31 (3H); 0.25 (1H, exchangeable)"


def _ran_with(work, model, solvents):
    """Rewrite the manifest, which is where the report reads the run's settings from."""
    manifest = json.loads((work / "manifest.json").read_text())
    manifest["config"]["solvation"].update(model=model, solvents=solvents)
    manifest["config"]["figures"]["reference_solvent"] = solvents[0]
    (work / "manifest.json").write_text(json.dumps(manifest))


@pytest.mark.parametrize("model", ["SMD", "CPCM", "none"])
def test_a_gas_phase_run_is_not_described_as_using_a_solvation_model(run, model):
    cfg, work = run
    _ran_with(work, model, ["gas"])
    _, _, text = _text(cfg)
    assert "calculated in the gas phase with" in text
    assert "implicit solvent" not in text


def test_a_run_in_gas_and_water_names_the_model_for_water_only(run):
    cfg, work = run
    _ran_with(work, "SMD", ["gas", "water"])
    _, _, text = _text(cfg)
    assert "in the gas phase and in water with" in text
    assert "using the SMD implicit solvent model in water" in text


def test_microsolvation_tables_and_spin_density_title_in_report(run):
    import re
    from PIL import Image

    cfg, work = run
    man = json.loads((work / "manifest.json").read_text())
    man["config"]["nmr"]["explicit_solvent"] = 4
    (work / "manifest.json").write_text(json.dumps(man))

    pd.DataFrame([
        {"molecule": "CAFF", "medium": "water", "environment": "H1", "element": "H", "n_atoms": 3,
         "exchangeable": False, "shift_ppm": 3.31, "atoms_0based": "1 2 3", "source": "single optimized structure"},
    ]).to_csv(work / "nmr_environments.csv", index=False)
    pd.DataFrame([
        {"molecule": "CAFF", "medium": "water", "environment": "H1", "element": "H", "n_atoms": 3,
         "exchangeable": False, "shift_ppm": 3.45, "atoms_0based": "1 2 3", "source": "cluster-continuum"},
        {"molecule": "CAFF", "medium": "water", "environment": "H2", "element": "H", "n_atoms": 1,
         "exchangeable": True, "shift_ppm": 9.12, "atoms_0based": "4", "source": "cluster-continuum"},
    ]).to_csv(work / "nmr_environments_microsolv.csv", index=False)
    pd.DataFrame([
        {"molecule": "CAFF", "solvent": "water", "n_atoms": 36, "xtb_preopt": True,
         "cycles": 18, "converged": True, "state": "converged"},
        {"molecule": "FLUO", "solvent": "water", "n_atoms": 42, "xtb_preopt": True,
         "cycles": 100, "converged": False, "state": "not converged (step limit)"},
    ]).to_csv(work / "cluster_opt_microsolv.csv", index=False)
    cfg["figures"]["which"] = list(cfg["figures"]["which"]) + ["spin_density"]
    Image.new("RGB", (80, 60), "white").save(work / "figures" / "spin_density.png")

    blocks, _, _ = _text(cfg)
    ms_tbl = next(b for b in blocks if b[0] == "table" and "Cluster-continuum 1H shifts" in b[1][-1])
    assert ms_tbl[2][0] == ["CAFF", "water", "9.12 (1H, exchangeable); 3.45 (3H)"]

    co_tbl = next(b for b in blocks if b[0] == "table" and b[1] == [
        "Molecule", "Solvent", "Cluster atoms", "xTB pre-opt", "Restarts", "Cycles", "Converged", "Status",
    ])
    assert co_tbl[2][0] == ["CAFF", "water", "36", "yes", "0", "18", "yes", "converged"]
    assert co_tbl[2][1] == ["FLUO", "water", "42", "yes", "0", "100", "NO", "not converged (step limit)"]

    spin_img = next(b for b in blocks if b[0] == "image" and b[1].endswith("spin_density.png"))
    assert "Atomic spin populations of open-shell molecules." in spin_img[2]
    assert "spin density." not in spin_img[2]

    md = report.to_markdown(blocks)
    assert not re.search(r"\b(nan|None)\b", md)


def test_gas_phase_wording_in_nmr_uvvis_and_descriptors_caption(run):
    cfg, work = run
    _ran_with(work, "none", ["gas"])
    cfg["solvation"]["model"] = "none"
    cfg["solvation"]["solvents"] = ["gas"]
    cfg["figures"]["reference_solvent"] = "gas"

    desc = pd.read_csv(work / "descriptors.csv")
    desc["medium"] = "gas"
    desc.to_csv(work / "descriptors.csv", index=False)
    pd.DataFrame([
        {"molecule": "CAFF", "medium": "gas", "environment": "H1", "element": "H", "n_atoms": 3,
         "exchangeable": False, "shift_ppm": 3.31, "atoms_0based": "1 2 3", "source": "single optimized structure"},
    ]).to_csv(work / "nmr_environments.csv", index=False)
    pd.DataFrame([
        {"molecule": "CAFF", "medium": "gas", "n_states": 20, "lowest_nm": 280.0,
         "lowest_fosc": 0.02, "first_bright_nm": 280.0, "first_bright_fosc": 0.02,
         "strongest_nm": 260.0, "strongest_fosc": 0.25, "last_state_nm": 170.0},
    ]).to_csv(work / "uvvis_summary.csv", index=False)

    blocks, _, text = _text(cfg)
    assert "optimized geometries in the gas phase in ORCA" in text
    assert "optimized geometries in the gas phase, with 20 singlet states" in text
    desc_tbl = next(b for b in blocks if b[0] == "table" and "Electronic descriptors" in b[3])
    assert desc_tbl[3].endswith("in the gas phase.")
    assert "in gas" not in report.to_markdown(blocks)


def test_ecp_citations_match_element_groups_and_pp_bases(run):
    cfg, work = run

    def _run_case(mol_name, formula, core, basis_sp):
        man = json.loads((work / "manifest.json").read_text())
        man["config"]["property"]["basis_sp"] = basis_sp
        (work / "manifest.json").write_text(json.dumps(man))
        pd.DataFrame([
            dict(molecule=mol_name, medium="water", e_homo_eV=-7.5, e_lumo_eV=-1.0, gap_eV=6.5,
                 IE_eV_koopmans=7.5, dipole_D=2.1, **{"lowest_freq_cm-1": 80.0},
                 is_minimum=True, saddle_restarts=0, orca_keywords_opt=KW, orca_version="6.1.0",
                 ecp_core_electrons=core, warnings=""),
        ]).to_csv(work / "descriptors.csv", index=False)
        pd.DataFrame([{"molecule": mol_name, "formula": formula, "charge": 0}]).to_csv(
            work / "molecules.csv", index=False)
        return _text(cfg)

    # 1. def2 + Iodine (group 17): Peterson 2003, not Metz 2000, no TODO.
    _, cite_i, text_i = _run_case("IODO", "C7H7IO", 28, "def2-TZVP")
    assert "def2 effective core potentials" in text_i
    assert "weigend2005" in cite_i.order and "peterson2003" in cite_i.order
    assert "metz2000" not in cite_i.order and not cite_i.todo

    # 2. def2 + Lead (group 14): Metz 2000, no TODO.
    _, cite_pb, _ = _run_case("PBME", "C4H12Pb", 60, "def2-TZVP")
    assert "weigend2005" in cite_pb.order and "metz2000" in cite_pb.order
    assert "peterson2003" not in cite_pb.order and not cite_pb.todo

    # 3. def2 + Platinum (5d TM): auto-cites Andrae 1990, no TODO.
    _, cite_pt, _ = _run_case("CISPT", "Cl2H6N2Pt", 60, "def2-TZVP")
    assert "weigend2005" in cite_pt.order and "andrae1990" in cite_pt.order
    assert "metz2000" not in cite_pt.order and not cite_pt.todo

    # 4. cc-pVTZ-PP + Bromine (row-4 group 17): accurate PP wording, Peterson 2003, no def2 mention.
    _, cite_br_pp, text_br_pp = _run_case("MEBR", "CH3Br", 10, "cc-pVTZ-PP")
    assert "def2 effective core potentials" not in text_br_pp
    assert "effective core potentials paired with the cc-pVTZ-PP basis set" in text_br_pp
    assert "peterson2003" in cite_br_pp.order and "metz2000" not in cite_br_pp.order
    assert not cite_br_pp.todo

    # 5. cc-pVTZ-PP + Gallium (row-4 group 13): Metz 2000, no def2 mention.
    _, cite_ga_pp, text_ga_pp = _run_case("MEGA", "CH5Ga", 10, "cc-pVTZ-PP")
    assert "def2 effective core potentials" not in text_ga_pp
    assert "metz2000" in cite_ga_pp.order and not cite_ga_pp.todo

    # 6. cc-pVTZ-PP + Platinum (TM outside groups 13-18): no def2 mention, targeted PP TODO.
    _, cite_pt_pp, text_pt_pp = _run_case("PTPP", "Cl2H6N2Pt", 60, "cc-pVTZ-PP")
    assert "def2 effective core potentials" not in text_pt_pp
    assert any("cc-pVTZ-PP" in t for t in cite_pt_pp.todo)


def test_week3_report_cluster_restarts_13c_tables_and_protonation_provenance(run):
    from PIL import Image

    cfg, work = run
    man = json.loads((work / "manifest.json").read_text())
    man["config"]["nmr"]["explicit_solvent"] = 4
    man["config"]["nmr"]["nuclei"] = "H,C"
    man["config"]["molecules"]["protonation_ph"] = 7.4
    (work / "manifest.json").write_text(json.dumps(man))

    pd.DataFrame([{
        "molecule": "CAFF", "formula": "C8H10N4O2", "charge": -1,
        "input_charge": 0, "protonation_ph": 7.4, "protonation_engine": "pkasso:unipka",
        "protonation_changed": True,
    }]).to_csv(work / "molecules.csv", index=False)

    pd.DataFrame([
        {"molecule": "CAFF", "medium": "water", "environment": "H1", "element": "H", "n_atoms": 3,
         "exchangeable": False, "shift_ppm": 3.31, "atoms_0based": "1 2 3", "source": "single optimized structure"},
        {"molecule": "CAFF", "medium": "water", "environment": "C1", "element": "C", "n_atoms": 1,
         "exchangeable": False, "shift_ppm": 155.4, "atoms_0based": "0", "source": "single optimized structure"},
        {"molecule": "CAFF", "medium": "water", "environment": "C2", "element": "C", "n_atoms": 2,
         "exchangeable": False, "shift_ppm": 29.8, "atoms_0based": "4 5", "source": "single optimized structure"},
    ]).to_csv(work / "nmr_environments.csv", index=False)

    pd.DataFrame([
        {"molecule": "CAFF", "medium": "water", "environment": "C1", "element": "C", "n_atoms": 1,
         "exchangeable": False, "shift_ppm": 156.2, "atoms_0based": "0", "source": "cluster-continuum"},
    ]).to_csv(work / "nmr_environments_microsolv.csv", index=False)

    pd.DataFrame([
        {"molecule": "CAFF", "solvent": "water", "n_atoms": 36, "xtb_preopt": True,
         "cycles": 14, "total_cycles": 64, "restarts": 2, "strategy": "Cartesian L-BFGS",
         "converged": True, "state": "converged"},
    ]).to_csv(work / "cluster_opt_microsolv.csv", index=False)

    cfg["figures"]["which"] = list(cfg["figures"]["which"]) + ["nmr_spectrum"]
    Image.new("RGB", (80, 60), "white").save(work / "figures" / "nmr_13c_spectrum.png")

    blocks, cite, text = _text(cfg)
    # 1. Protonation provenance in Methods + citations + Molecules table
    assert "dominant protonation microspecies at pH 7.4" in text
    assert "CAFF (0 to -1)" in text
    assert "not double-counted" in text
    assert "pkasso" in cite.order and "unipka" in cite.order
    mol_tbl = next(b for b in blocks if b[0] == "table" and b[1][:3] == ["Molecule", "Formula", "Charge"])
    assert mol_tbl[2][0][2] == "-1 (from 0 at pH 7.4)"

    # 2. 13C NMR Methods, tables (implicit + microsolv), and figure caption
    assert "1H and 13C NMR isotropic shieldings" in text
    assert "broadband proton-decoupled singlets" in text
    c13_tbl = next(b for b in blocks if b[0] == "table" and "Computed 13C shifts" in b[1][-1])
    assert c13_tbl[2][0] == ["CAFF", "155.4 (1C); 29.8 (2C)"]
    ms_c13 = next(b for b in blocks if b[0] == "table" and "Cluster-continuum 13C shifts" in b[1][-1])
    assert ms_c13[2][0] == ["CAFF", "water", "156.2 (1C)"]
    img_13c = next(b for b in blocks if b[0] == "image" and b[1].endswith("nmr_13c_spectrum.png"))
    assert "13C NMR spectra (GIAO chemical shifts)." in img_13c[2]

    # 3. Cluster continuation restarts in Methods + convergence table
    assert "1 after automatic continuation: CAFF/water: 2 restarts" in text
    co_tbl = next(b for b in blocks if b[0] == "table" and "Cluster atoms" in b[1])
    assert co_tbl[2][0] == ["CAFF", "water", "36", "yes", "2", "64", "yes", "converged"]


def test_medchem_bridges_report_tables_methods_and_citations(run):
    from PIL import Image

    cfg, work = run
    desc = pd.read_csv(work / "descriptors.csv")
    desc["esp_vs_max_kcal"] = 34.25
    desc["esp_vs_min_kcal"] = -41.80
    desc["esp_area_total_A2"] = 212.4
    desc["esp_pi_kcal"] = 14.32
    desc["esp_var_tot_kcal2"] = 188.50
    desc["esp_nu"] = 0.214
    desc["most_electrophilic_atom"] = "C3"
    desc["max_omega_plus_eV"] = 1.15
    desc.to_csv(work / "descriptors.csv", index=False)

    pd.DataFrame([{
        "molecule": "CAFF", "medium": "water", "relax_hydrogens": True, "energy_level": "sp",
        "E_pose_Eh": -680.244, "E_ref_Eh": -680.250, "pose_strain_kcal": 3.76,
        "E_ens_min_Eh": -680.252, "pose_strain_vs_ensemble_kcal": 5.02,
        "pose_heavy_rmsd_A": 0.412, "pose_strain_class": "moderate", "status": "ok",
    }]).to_csv(work / "pose_strain.csv", index=False)

    (work / "charges").mkdir(parents=True, exist_ok=True)
    pd.DataFrame([{
        "molecule": "CAFF", "medium": "water", "scheme": "RESP", "symmetry_averaged": True,
        "n_atoms": 24, "net_charge": 0, "raw_sum": -0.000012, "conserved_sum": 0.0,
        "max_abs_adjustment_e": 0.0001, "formats": "mol2,pqr,sdf",
        "files": "CAFF_water.mol2;CAFF_water.pqr;CAFF_water.sdf",
    }]).to_csv(work / "charges" / "charges_summary.csv", index=False)

    cfg["figures"]["which"] = list(cfg["figures"]["which"]) + ["covalent_reactivity"]
    Image.new("RGB", (80, 60), "white").save(work / "figures" / "covalent_reactivity.png")

    blocks, cite, text = _text(cfg)
    assert "Politzer-Murray" in text
    assert "politzer2001" in cite.order and "murray2011" in cite.order
    assert "Bioactive pose conformational strain" in text
    assert "perola2004" in cite.order
    assert "local electrophilicity" in text
    assert "parr1999" in cite.order and "chattaraj2003" in cite.order and "morell2005" in cite.order
    assert "exact integer net-charge conservation" in text

    esp_tbl = next(b for b in blocks if b[0] == "table" and "Vs,max (kcal/mol)" in b[1])
    assert esp_tbl[2][0][0] == "CAFF" and esp_tbl[2][0][1] == "34.25"
    strain_tbl = next(b for b in blocks if b[0] == "table" and "Delta E_strain (kcal/mol)" in b[1])
    assert strain_tbl[2][0][2] == "3.76" and "vs GOAT ensemble (kcal/mol)" in strain_tbl[1]
    chg_tbl = next(b for b in blocks if b[0] == "table" and "Exported sum" in b[1])
    assert chg_tbl[2][0][2] == "RESP" and chg_tbl[2][0][5] == "0.000000"
    cov_img = next(b for b in blocks if b[0] == "image" and b[1].endswith("covalent_reactivity.png"))
    assert "Covalent reactivity: local electrophilicity and dual descriptor." in cov_img[2]
