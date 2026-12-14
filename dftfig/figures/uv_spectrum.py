"""UV-Vis absorption spectra from the TDDFT excitations (``uvvis.enabled``).

Vertical excitations, Gaussian-broadened: no vibronic structure, no solvent shifts beyond what the
implicit model gives.  Writes ``uv_spectra.csv`` (the drawn curves) next to the figure.
"""
from __future__ import annotations

import math

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .. import uvvis
from ..figstyle import footnote
from ..figureapi import REQ_DESCRIPTORS, FigureContext

NAME = "uv_spectrum"
TITLE = "UV-Vis absorption spectra (TDDFT vertical excitations)"
REQUIRES = (REQ_DESCRIPTORS,)

HUES = ["#7C4DFF", "#00A5A5", "#FF8A3D", "#C2185B", "#2E7D32", "#5D4037"]


def build(ctx: FigureContext) -> list:
    ctx.apply_style()
    lo, hi = (float(x) for x in str(ctx.param("figures.uv_range_nm", "190,450")).split(","))
    fwhm = float(ctx.param("figures.uv_fwhm_ev", 0.35))
    medium = ctx.reference_solvent
    found = {n: t for n in ctx.names if (t := ctx.uvvis_transitions(n, medium)) is not None}
    if not found:
        from ..theme import warn
        warn("uv_spectrum: no TDDFT results found - set uvvis.enabled and run the uvvis stage")
        return []

    grid = np.arange(lo, hi + 0.5, 0.5)
    ncol = min(4, len(found))
    nrow = math.ceil(len(found) / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.0 * ncol + 0.5, 2.3 * nrow + 1.0), squeeze=False)
    curves, truncated = [], []
    for k, (n, tab) in enumerate(found.items()):
        ax = axes[k // ncol][k % ncol]
        eps = uvvis.spectrum(grid, tab["energy_cm"], tab["fosc"], fwhm)
        colour = HUES[k % len(HUES)]
        ax.plot(grid, eps / 1e3, color=colour, lw=1.3)
        ax.set_xlim(lo, hi)
        ax.set_ylim(0, max(float(eps.max()) / 1e3, 1e-3) * 1.15)
        ax2 = ax.twinx()
        inside = tab[tab["wavelength_nm"].between(lo, hi)]
        ax2.vlines(inside["wavelength_nm"], 0, inside["fosc"], color="#B8B8B8", lw=0.7)
        ax2.set_ylim(0, max(float(tab["fosc"].max()), 1e-3) * 1.15)
        ax2.tick_params(labelsize=6.5, colors="#909090")
        ax.set_title(ctx.label(n), fontsize=9)
        ax.tick_params(labelsize=7)
        if float(eps.max()) < 1.0:
            ax.set_ylim(0, 1)
            ax.text(0.5, 0.5, "no absorption in this range", transform=ax.transAxes, ha="center",
                    fontsize=7.5, color="#707070")
        last = float(tab["wavelength_nm"].min())
        if last > lo:
            truncated.append((ctx.label(n), last))
            ax.axvspan(lo, last, color="#FFF3E0", zorder=0)
        curves.append(pd.DataFrame({"molecule": n, "wavelength_nm": grid, "epsilon_L_mol_cm": eps}))
    for k in range(len(found), nrow * ncol):
        axes[k // ncol][k % ncol].set_visible(False)
    for j in range(ncol):
        axes[nrow - 1][j].set_xlabel("wavelength (nm)", fontsize=8)
    for i in range(nrow):
        axes[i][0].set_ylabel("$\\varepsilon$ (10$^3$ L mol$^{-1}$ cm$^{-1}$)", fontsize=8)
    fig.subplots_adjust(left=0.07, right=0.97, top=0.93, bottom=0.2 if nrow > 1 else 0.32,
                        hspace=0.55, wspace=0.55)
    nroots = int(ctx.param("uvvis.nroots", 0) or 0)
    note = [f"TDDFT vertical excitations, {ctx.level_of_theory().split(' opt // ')[-1]}"
            + ("" if medium == "gas" else f", in {medium}")       # the level already says so
            + (f", {nroots} states" if nroots else "")
            + f"; Gaussian width {fwhm:g} eV; grey sticks: oscillator strength (right axis)",
            "no vibronic structure; TDDFT excitation energies typically differ from experiment by a few tenths of an eV"]
    if truncated:
        note.append("shaded: below the last computed state, the spectrum is incomplete ("
                    + ", ".join(f"{n}: {w:.0f} nm" for n, w in truncated) + ") - raise uvvis.nroots")
    footnote(fig, note)

    ctx.output_dir.mkdir(parents=True, exist_ok=True)
    pd.concat(curves).to_csv(ctx.output_dir / "uv_spectra.csv", index=False, float_format="%.6g")
    paths = ctx.save(fig, "uv_spectrum")
    plt.close(fig)
    return [*paths, ctx.output_dir / "uv_spectra.csv"]
