"""UV-Vis from a TDDFT single point: the extra job, the table of excitations, the spectrum maths.

The job is one single point per molecule and solvent at the optimized geometry (``uvvis.enabled``).
Excitation energies and oscillator strengths are read from the output; nothing is estimated.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import parsers

#: f = F * integral of epsilon d(nu), epsilon in L mol-1 cm-1 and nu in cm-1 (the standard
#: relation between the oscillator strength and the integrated molar absorptivity).
F_OVER_INTEGRAL = 4.319e-9


def collect(cfg: dict) -> pd.DataFrame:
    """Every excitation of every finished TDDFT job, one row each, written to uvvis_transitions.csv."""
    from . import molecules as _M
    work = Path(cfg["execution"]["work_dir"])
    rows = []
    for name in _M.names(cfg):
        for solvent in cfg["solvation"]["solvents"]:
            out = work / name / solvent / f"{name}_{solvent}_uv.out"
            if not out.exists() or not parsers.terminated_normally(out):
                continue
            for r in parsers.tddft_transitions(out):
                rows.append({"molecule": name, "medium": solvent, **r})
    df = pd.DataFrame(rows)
    if not df.empty:
        df.to_csv(work / "uvvis_transitions.csv", index=False, float_format="%.6f")
    return df


def spectrum(wavelength_grid_nm, energies_cm, fosc, fwhm_ev: float):
    """Molar absorptivity (L mol-1 cm-1) on a wavelength grid from Gaussian-broadened excitations.

    The Gaussians are in wavenumber, with ``fwhm_ev`` converted at 8065.544 cm-1/eV, and normalized
    to unit area so that the integral of the curve reproduces f / 4.319e-9 for each band.
    """
    nu = 1.0e7 / np.asarray(wavelength_grid_nm, float)
    sigma = fwhm_ev * 8065.544 / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    nu0 = np.asarray(energies_cm, float)[None, :]
    f = np.asarray(fosc, float)[None, :]
    g = np.exp(-0.5 * ((nu[:, None] - nu0) / sigma) ** 2) / (sigma * np.sqrt(2.0 * np.pi))
    return (f / F_OVER_INTEGRAL * g).sum(axis=1)


def summary(df: pd.DataFrame, bright: float = 0.01) -> pd.DataFrame:
    """Per molecule: the lowest excitation, the first bright one (f >= ``bright``) and the strongest."""
    rows = []
    for (mol, med), g in df.groupby(["molecule", "medium"], sort=False):
        g = g.sort_values("energy_eV")
        b = g[g["fosc"] >= bright]
        s = g.loc[g["fosc"].idxmax()]
        rows.append({"molecule": mol, "medium": med, "n_states": len(g),
                     "lowest_nm": g.iloc[0]["wavelength_nm"], "lowest_fosc": g.iloc[0]["fosc"],
                     "first_bright_nm": b.iloc[0]["wavelength_nm"] if len(b) else float("nan"),
                     "first_bright_fosc": b.iloc[0]["fosc"] if len(b) else float("nan"),
                     "strongest_nm": s["wavelength_nm"], "strongest_fosc": s["fosc"],
                     "last_state_nm": g.iloc[-1]["wavelength_nm"]})
    return pd.DataFrame(rows)
