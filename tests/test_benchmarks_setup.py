"""Tests for the reproducible 3-part manuscript benchmark scaffolder and analyzer."""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from benchmarks import analyze_benchmarks, setup_benchmarks


def test_scaffold_and_analyze_benchmarks_end_to_end(tmp_path, monkeypatch):
    # Simulate a headless CI runner with no ORCA or PyMOL installed.
    monkeypatch.setattr("dftfig.discover.report", lambda: {"orca": "", "pymol": ""})
    dest = tmp_path / "bench"
    jobs = setup_benchmarks.scaffold_benchmarks(dest, nprocs=2, maxcore_mb=300)
    assert len(jobs) == 8
    assert (dest / "run_benchmarks.sh").is_file()
    assert (dest / "analyze_results.py").is_file()

    from dftfig import cli as CLI
    runner_txt = (dest / "run_benchmarks.sh").read_text(encoding="utf-8")
    for st in ("build", "opt", "sp", "fukui", "uvvis", "cubes", "descriptors", "nmr", "figures"):
        assert st in CLI.STAGES
        assert st in runner_txt

    # Verify mixed formal charges are preserved in 3A SDFs
    from dftfig import config as C
    from dftfig import molecules as M

    s3a = dest / "03_robustness_stress_test" / "3a_mixed_charges_multisolvent"
    monkeypatch.chdir(s3a)
    cfg_3a = C.load("config.yaml")
    specs_3a = M.load_molecules(cfg_3a)
    assert specs_3a["Choline_cation"].charge == 1
    assert specs_3a["Ethanol_neutral"].charge == 0
    assert specs_3a["Benzoate_anion"].charge == -1
    assert specs_3a["Glycine_zwitterion"].charge == 0

    # Write synthetic finished CSVs for Suite 2A & 2B and verify analyzer metrics/plots
    t3_runs = dest / "02_method_accuracy_speed" / "2a_nist_ie_dipole_tiers" / "tier3_wb97xd4" / "runs"
    t4_runs = dest / "02_method_accuracy_speed" / "2a_nist_ie_dipole_tiers" / "tier4_diffuse_6311ppgdp" / "runs"
    t3_runs.mkdir(parents=True)
    t4_runs.mkdir(parents=True)

    ref_nist = pd.read_csv(dest / "02_method_accuracy_speed" / "2a_nist_ie_dipole_tiers" / "reference_nist.csv")
    pd.DataFrame({
        "molecule": ref_nist["molecule"],
        "medium": "gas",
        "IE_eV_deltascf": ref_nist["exp_vertical_ie_ev"] + 0.08,
        "IE_eV_koopmans": ref_nist["exp_vertical_ie_ev"] - 0.15,
        "dipole_D": ref_nist["exp_dipole_d"] + 0.05,
        "e_homo_eV": -ref_nist["exp_vertical_ie_ev"],
        "e_lumo_eV": -0.65,
        "gap_eV": 8.5,
        "warnings": "",
    }).to_csv(t3_runs / "descriptors.csv", index=False)

    pd.DataFrame({
        "molecule": ref_nist["molecule"],
        "medium": "gas",
        "IE_eV_deltascf": ref_nist["exp_vertical_ie_ev"] + 0.09,
        "IE_eV_koopmans": ref_nist["exp_vertical_ie_ev"] - 0.14,
        "dipole_D": ref_nist["exp_dipole_d"] + 0.06,
        "e_homo_eV": -ref_nist["exp_vertical_ie_ev"],
        "e_lumo_eV": 0.42,
        "gap_eV": 9.8,
        "warnings": "LUMO above vacuum level",
    }).to_csv(t4_runs / "descriptors.csv", index=False)

    nmr_base = dest / "02_method_accuracy_speed" / "2b_nmr_1h_cdcl3_fulmer2010"
    ref_nmr = pd.read_csv(nmr_base / "reference_nmr_1h.csv")
    (nmr_base / "runs").mkdir(parents=True)
    pd.DataFrame({
        "molecule": ref_nmr["molecule"],
        "medium": "chloroform",
        "environment": [f"H{i + 1}" for i in range(len(ref_nmr))],
        "element": "H",
        "n_atoms": 3,
        "exchangeable": False,
        "shift_ppm": ref_nmr["exp_shift_ppm"] + 0.11,
    }).to_csv(nmr_base / "runs" / "nmr_environments.csv", index=False)

    rep_md = analyze_benchmarks.run_analysis(dest)
    assert rep_md.is_file()
    summary_dir = Path(dest) / "manuscript_summary"
    assert (summary_dir / "Table2_NIST_Method_Accuracy_and_Speed.csv").is_file()
    assert (summary_dir / "Table3_1H_NMR_Fulmer2010_Validation.csv").is_file()
    assert (summary_dir / "Fig_Benchmark_Overview.png").is_file()
    assert (summary_dir / "Fig_Benchmark_Overview.pdf").is_file()

    t2 = pd.read_csv(summary_dir / "Table2_NIST_Method_Accuracy_and_Speed.csv")
    assert set(t2["Unbound_LUMOs_gt_0eV"]) == {"0/6", "6/6"}
