"""Infrared spectra from the harmonic analysis ORCA already did.

No calculation is run here: the frequencies and IR intensities are read from the ``.hess``
file the optimization's frequency job wrote.  The spectrum is a sum of Lorentzians whose
peak heights are the intensities (km/mol), so a band's peak height is its intensity in km/mol.

Harmonic wavenumbers overestimate the observed fundamentals and the error depends on the
method, so ``scale`` is a user setting that defaults to 1.0 (no scaling).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import hessfile


def lorentzian_sum(grid, freqs, intensities, fwhm: float):
    """Sum of Lorentzians of width ``fwhm`` (cm-1) whose peak height equals the band intensity.

    Drawn this way an isolated band reaches exactly its stick (km/mol), so sticks and curve
    share one axis; the area is then intensity x pi x fwhm / 2.
    """
    g = fwhm / 2.0
    x = np.asarray(grid, float)[:, None]
    f = np.asarray(freqs, float)[None, :]
    w = np.asarray(intensities, float)[None, :]
    return (w * g ** 2 / ((x - f) ** 2 + g ** 2)).sum(axis=1)


def read_modes(hess_path: str | Path, scale: float = 1.0) -> pd.DataFrame:
    """One row per vibration: mode number, harmonic and scaled wavenumber, intensity."""
    v = hessfile.read(hess_path)
    keep = v.vibrational
    df = pd.DataFrame({"mode": keep, "frequency_cm-1": v.frequencies[keep],
                       "intensity_km_mol": v.intensities[keep]})
    df["scaled_frequency_cm-1"] = df["frequency_cm-1"] * scale
    return df


def curve(modes: pd.DataFrame, lo: float, hi: float, fwhm: float, step: float = 1.0):
    """(wavenumber grid, intensity curve) from the real modes of ``modes``."""
    grid = np.arange(lo, hi + step, step)
    real = modes[modes["frequency_cm-1"] > 0]
    return grid, lorentzian_sum(grid, real["scaled_frequency_cm-1"], real["intensity_km_mol"], fwhm)


def strongest(modes: pd.DataFrame, n: int = 3, lo: float = 0.0, hi: float = 1e9) -> pd.DataFrame:
    real = modes[(modes["frequency_cm-1"] > 0) & modes["scaled_frequency_cm-1"].between(lo, hi)]
    return real.sort_values("intensity_km_mol", ascending=False).head(n)
