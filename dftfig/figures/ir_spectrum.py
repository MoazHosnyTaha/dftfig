"""Harmonic infrared spectra from the frequency job of the optimization.

Needs no extra calculation: wavenumbers and intensities are read from the ``.hess`` file.
Writes ``ir_peaks.csv`` (every band) and ``ir_spectra.csv`` (the drawn curves) next to the
figure, so the numbers behind it can be re-plotted or checked.
"""
from __future__ import annotations

import math

import matplotlib.pyplot as plt
import pandas as pd

from .. import ir
from ..figstyle import footnote
from ..figureapi import REQ_DESCRIPTORS, FigureContext

NAME = "ir_spectrum"
TITLE = "Harmonic infrared spectra (from the optimization's frequency job)"
REQUIRES = (REQ_DESCRIPTORS,)

HUES = ["#7C4DFF", "#00A5A5", "#FF8A3D", "#C2185B", "#2E7D32", "#5D4037"]


def build(ctx: FigureContext) -> list:
    ctx.apply_style()
    lo, hi = (float(x) for x in str(ctx.param("figures.ir_range", "400,4000")).split(","))
    fwhm = float(ctx.param("figures.ir_fwhm", 20.0))
    scale = float(ctx.param("figures.ir_scale", 1.0))
    medium = ctx.reference_solvent

    found = {}
    for n in ctx.names:
        path = ctx.hessian_file(n, medium)
        if path is not None:
            found[n] = ir.read_modes(path, scale)
    if not found:
        from ..theme import warn
        warn("ir_spectrum: no .hess file found - was the frequency job run (theory.run_freq)?")
        return []

    ncol = min(4, len(found))
    nrow = math.ceil(len(found) / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.0 * ncol + 0.4, 2.2 * nrow + 0.9),
                             squeeze=False)
    peaks, curves, flagged = [], [], []
    for k, (n, modes) in enumerate(found.items()):
        ax = axes[k // ncol][k % ncol]
        grid, y = ir.curve(modes, lo, hi, fwhm)
        colour = HUES[k % len(HUES)]
        real = modes[modes["frequency_cm-1"] > 0]
        inside = real[real["scaled_frequency_cm-1"].between(lo, hi)]
        ax.vlines(inside["scaled_frequency_cm-1"], 0, inside["intensity_km_mol"],
                  color="#B8B8B8", lw=0.6)
        ax.plot(grid, y, color=colour, lw=1.3)
        shown = []
        for r in ir.strongest(modes, 6, lo, hi).itertuples():
            if len(shown) == 2 or any(abs(r[4] - s) < 150 for s in shown):
                continue                              # keep labels from overprinting
            shown.append(r[4])
            ax.annotate(f"{r[4]:.0f}", xy=(r[4], r.intensity_km_mol), xytext=(0, 3),
                        textcoords="offset points", ha="center", fontsize=6.5, color="#505050")
        ax.set_xlim(hi, lo)                          # IR convention: wavenumber decreases right
        ax.set_ylim(0, max(float(y.max()), float(inside["intensity_km_mol"].max()
                                                 if len(inside) else 0)) * 1.25 or 1.0)
        ax.set_title(ctx.label(n), fontsize=9)
        ax.tick_params(labelsize=7)
        cutoff = float(ctx.param("theory.imaginary_cutoff", -10.0))
        n_imag = int((modes["frequency_cm-1"] < cutoff).sum())
        if n_imag:
            flagged.append(n)
            ax.text(0.03, 0.9, f"{n_imag} imaginary mode{'s' if n_imag > 1 else ''}",
                    transform=ax.transAxes, fontsize=7, color="#C62828")
        df = modes.copy()
        df.insert(0, "medium", medium)
        df.insert(0, "molecule", n)
        peaks.append(df)
        curves.append(pd.DataFrame({"molecule": n, "wavenumber_cm-1": grid,
                                    "intensity_km_mol": y}))
    for k in range(len(found), nrow * ncol):
        axes[k // ncol][k % ncol].set_visible(False)
    for j in range(ncol):
        axes[nrow - 1][j].set_xlabel("wavenumber (cm$^{-1}$)", fontsize=8)
    for i in range(nrow):
        axes[i][0].set_ylabel("IR intensity (km mol$^{-1}$)", fontsize=8)
    fig.subplots_adjust(left=0.07, right=0.985, top=0.93, bottom=0.17 if nrow > 1 else 0.3,
                        hspace=0.5, wspace=0.28)
    level = ctx.level_of_theory().split(" opt")[0].removesuffix(", gas phase")
    note = [f"Harmonic approximation, {level} in {medium}; "
            f"Lorentzian width {fwhm:g} cm$^{{-1}}$; "
            + ("wavenumbers unscaled" if scale == 1.0 else f"wavenumbers scaled by {scale:g}")
            + "; grey sticks are the bands (curve height = band intensity); labels mark the strongest bands"]
    if flagged:
        note.append("not a minimum: " + ", ".join(ctx.label(n) for n in flagged))
    footnote(fig, note)

    ctx.output_dir.mkdir(parents=True, exist_ok=True)
    pd.concat(peaks).to_csv(ctx.output_dir / "ir_peaks.csv", index=False, float_format="%.4f")
    pd.concat(curves).to_csv(ctx.output_dir / "ir_spectra.csv", index=False, float_format="%.6g")
    paths = ctx.save(fig, "ir_spectrum")
    plt.close(fig)
    return [*paths, ctx.output_dir / "ir_peaks.csv", ctx.output_dir / "ir_spectra.csv"]
