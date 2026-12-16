"""UV-Vis: the TDDFT table parser, the spectrum maths, the extra job's input, the figure."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from dftfig import orca_io, parsers, uvvis
from dftfig.figureapi import Compound, FigureContext
from dftfig.figures import uv_spectrum

EXCERPT = (Path(__file__).parent / "tddft_excerpt.txt").read_text()   # real ORCA 6.1.0 output


def test_the_electric_dipole_table_is_read_and_the_velocity_table_ignored():
    rows = parsers.tddft_transitions(EXCERPT)
    assert [r["state"] for r in rows] == [1, 2, 3, 4, 5, 6]
    assert rows[0] == {"state": 1, "energy_eV": 7.559276, "energy_cm": 60969.7,
                       "wavelength_nm": 164.0, "fosc": 0.006051551, "d2_au": 0.03268}
    assert rows[4]["fosc"] == pytest.approx(0.113872918)


def test_no_table_means_no_rows():
    assert parsers.tddft_transitions("nothing here") == []


def test_the_gaussian_bands_integrate_back_to_the_oscillator_strength():
    nm = np.linspace(100, 2000, 40001)
    eps = uvvis.spectrum(nm, [40000.0], [0.25], fwhm_ev=0.35)
    nu = 1e7 / nm
    integral = -np.trapezoid(eps, nu)                    # nu falls as nm rises
    assert uvvis.F_OVER_INTEGRAL * integral == pytest.approx(0.25, rel=2e-3)


def test_a_band_peaks_at_its_wavelength():
    nm = np.arange(150, 400, 0.1)
    eps = uvvis.spectrum(nm, [1e7 / 250.0], [0.1], 0.3)
    assert nm[np.argmax(eps)] == pytest.approx(250.0, abs=0.2)


def test_summary_picks_the_first_bright_and_the_strongest_state():
    df = pd.DataFrame({"molecule": "m", "medium": "water", "state": [1, 2, 3],
                       "energy_eV": [4.0, 5.0, 6.0], "wavelength_nm": [310.0, 248.0, 207.0],
                       "fosc": [0.001, 0.05, 0.4]})
    s = uvvis.summary(df).iloc[0]
    assert s["first_bright_nm"] == 248.0 and s["strongest_nm"] == 207.0
    assert s["lowest_nm"] == 310.0 and s["last_state_nm"] == 207.0 and s["n_states"] == 3


def test_summary_without_a_bright_state_says_so():
    df = pd.DataFrame({"molecule": "m", "medium": "water", "state": [1], "energy_eV": [7.0],
                       "wavelength_nm": [177.0], "fosc": [0.001]})
    assert np.isnan(uvvis.summary(df).iloc[0]["first_bright_nm"])


def test_the_tddft_job_runs_at_the_property_level_with_the_requested_roots(make_cfg, tmp_path):
    from dftfig.molecules import MoleculeSpec
    from rdkit import Chem
    cfg = make_cfg(**{"uvvis.enabled": True, "uvvis.nroots": 12, "uvvis.tda": False,
                      "property.functional_sp": "wB97X-D4", "property.basis_sp": "def2-TZVP",
                      "solvation.solvents": ["water"]})
    cfg["execution"]["work_dir"] = str(tmp_path)
    spec = MoleculeSpec("m", Chem.AddHs(Chem.MolFromSmiles("CC")), 0, 1, "sdf")
    (tmp_path / "m").mkdir()
    (tmp_path / "m" / "m_opt.xyz").write_text("2\n\nC 0 0 0\nC 0 0 1.5\n")
    inp = orca_io.write_input(cfg, spec, "water", "uv", geom_xyz="m_opt.xyz")
    text = inp.read_text()
    assert text.splitlines()[0].startswith("! wB97X-D4 def2-TZVP") and "SP" in text.splitlines()[0]
    assert "%tddft\n  nroots 12\n  tda false\nend" in text
    assert inp.name == "m_water_uv.inp"


def test_the_uvvis_settings_do_not_change_the_main_config_hash(make_cfg):
    from dftfig import provenance
    assert provenance.config_sha(make_cfg()) == provenance.config_sha(
        make_cfg(**{"uvvis.enabled": True, "uvvis.nroots": 40}))


def test_a_disabled_stage_does_nothing(make_cfg):
    from dftfig.__main__ import stage_uvvis
    assert stage_uvvis(make_cfg(), {}) == []


@pytest.fixture
def ctx(make_cfg, tmp_path):
    cfg = make_cfg(**{"solvation.solvents": ["water"], "figures.reference_solvent": "water",
                      "uvvis.enabled": True, "uvvis.nroots": 6})
    work = tmp_path / "runs"
    work.mkdir()
    cfg["execution"]["work_dir"] = str(work)
    rows = parsers.tddft_transitions(EXCERPT)
    pd.DataFrame([{"molecule": "WAT", "medium": "water", **r} for r in rows]).to_csv(
        work / "uvvis_transitions.csv", index=False)
    comp = {"WAT": Compound("WAT", None, 0, 1, "H2O", work / "WAT")}
    return FigureContext(cfg, comp, pd.DataFrame(), pd.DataFrame(), tmp_path / "fig", {})


def test_figure_writes_the_spectrum_and_its_numbers(ctx):
    paths = uv_spectrum.build(ctx)
    assert {Path(p).name for p in paths} >= {"uv_spectrum.png", "uv_spectra.csv"}
    curve = pd.read_csv(ctx.output_dir / "uv_spectra.csv")
    assert set(curve["molecule"]) == {"WAT"} and curve["epsilon_L_mol_cm"].max() > 0


def test_figure_without_tddft_results_writes_nothing(ctx):
    (Path(ctx.config["execution"]["work_dir"]) / "uvvis_transitions.csv").unlink()
    assert uv_spectrum.build(ctx) == []


def test_the_footnote_of_a_gas_phase_spectrum_names_no_solvent(ctx, monkeypatch):
    work = Path(ctx.config["execution"]["work_dir"])
    table = pd.read_csv(work / "uvvis_transitions.csv").assign(medium="gas")
    table.to_csv(work / "uvvis_transitions.csv", index=False)
    ctx.config["solvation"]["solvents"] = ["gas"]
    ctx.config["figures"]["reference_solvent"] = "gas"
    seen: list[str] = []
    monkeypatch.setattr(uv_spectrum, "footnote", lambda fig, fields, **kw: seen.extend(fields))
    assert uv_spectrum.build(ctx)
    note = " ".join(seen)
    assert "gas phase" in note and "SMD" not in note and "in gas" not in note
