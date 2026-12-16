"""IR spectra read from the .hess file: the maths, and the figure on a hand-built run."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from dftfig import hessfile, ir
from dftfig.figureapi import Compound, FigureContext
from dftfig.figures import ir_spectrum

from hess_helper import SYMS, _hess


def test_an_isolated_band_peaks_at_its_intensity_and_halves_at_half_width():
    grid = np.array([1000.0, 1010.0, 1100.0])
    y = ir.lorentzian_sum(grid, [1000.0], [80.0], fwhm=20.0)
    assert y[0] == pytest.approx(80.0)
    assert y[1] == pytest.approx(40.0)            # half maximum at +-fwhm/2
    assert y[2] < 2.0


def test_modes_are_scaled_and_rigid_body_zeros_are_dropped(tmp_path):
    _hess(tmp_path / "x.hess")
    m = ir.read_modes(tmp_path / "x.hess", scale=0.97)
    assert list(m["frequency_cm-1"]) == [1650.0, 3700.0, 3800.0]
    assert m["scaled_frequency_cm-1"].iloc[0] == pytest.approx(1650.0 * 0.97)
    assert list(m["intensity_km_mol"]) == [70.0, 5.0, 45.0]


def test_imaginary_modes_are_left_out_of_the_curve():
    modes = pd.DataFrame({"frequency_cm-1": [-50.0, 1600.0], "scaled_frequency_cm-1": [-50.0, 1600.0],
                          "intensity_km_mol": [900.0, 10.0]})
    grid, y = ir.curve(modes, 400, 4000, 20.0)
    assert y.max() == pytest.approx(10.0, rel=1e-3)


def test_strongest_respects_the_window():
    modes = pd.DataFrame({"frequency_cm-1": [300.0, 1600.0, 3500.0],
                          "scaled_frequency_cm-1": [300.0, 1600.0, 3500.0],
                          "intensity_km_mol": [999.0, 50.0, 10.0]})
    top = ir.strongest(modes, 1, 400, 4000)
    assert float(top["frequency_cm-1"].iloc[0]) == 1600.0


@pytest.fixture
def ctx(make_cfg, tmp_path):
    cfg = make_cfg(**{"solvation.solvents": ["water"], "figures.reference_solvent": "water"})
    work = tmp_path / "runs"
    d = work / "WAT" / "water"
    d.mkdir(parents=True)
    _hess(d / "WAT_water_opt.hess")
    cfg["execution"]["work_dir"] = str(work)
    comp = {"WAT": Compound("WAT", None, 0, 1, "H2O", work / "WAT")}
    return FigureContext(cfg, comp, pd.DataFrame(), pd.DataFrame(), tmp_path / "fig", {})


def test_figure_writes_png_and_the_numbers_behind_it(ctx):
    paths = ir_spectrum.build(ctx)
    names = {Path(p).name for p in paths}
    assert {"ir_spectrum.png", "ir_peaks.csv", "ir_spectra.csv"} <= names
    peaks = pd.read_csv(ctx.output_dir / "ir_peaks.csv")
    assert list(peaks["frequency_cm-1"]) == [1650.0, 3700.0, 3800.0]
    curves = pd.read_csv(ctx.output_dir / "ir_spectra.csv")
    assert curves["intensity_km_mol"].max() > 60


def test_figure_without_a_hess_file_writes_nothing(ctx):
    (Path(ctx.config["execution"]["work_dir"]) / "WAT" / "water" / "WAT_water_opt.hess").unlink()
    assert ir_spectrum.build(ctx) == []


def test_hess_reader_returns_the_vibrations_and_drops_rigid_body_modes(tmp_path):
    _hess(tmp_path / "x.hess")
    v = hessfile.read(tmp_path / "x.hess")
    assert v.symbols == SYMS and len(v.vibrational) == 3
    assert list(v.frequencies[v.vibrational]) == [1650.0, 3700.0, 3800.0]
    assert v.modes.shape == (9, 3, 3)


def test_hess_reader_rejects_a_file_without_a_frequency_job(tmp_path):
    p = tmp_path / "x.hess"
    p.write_text("$orca_hessian_file\n$hessian\n1\n")
    with pytest.raises(ValueError, match="frequency job"):
        hessfile.read(p)


@pytest.mark.parametrize("with_property", [True, False])
def test_the_footnote_of_a_gas_phase_spectrum_names_no_solvent(ctx, monkeypatch, with_property):
    d = Path(ctx.config["execution"]["work_dir"]) / "WAT" / "gas"
    d.mkdir(parents=True)
    _hess(d / "WAT_gas_opt.hess")
    ctx.config["solvation"]["solvents"] = ["gas"]
    ctx.config["figures"]["reference_solvent"] = "gas"
    ctx.config["property"]["enabled"] = with_property
    seen: list[str] = []
    monkeypatch.setattr(ir_spectrum, "footnote", lambda fig, fields, **kw: seen.extend(fields))
    assert ir_spectrum.build(ctx)
    note = " ".join(seen)
    assert " in gas;" in note and "SMD" not in note and "gas phase" not in note
