"""1H NMR spectra from the computed GIAO shifts (``nmr.enabled``).

One Lorentzian per proton environment, area proportional to the number of protons.  There is no
spin-spin coupling, so a triplet or a quartet is drawn as one line.  Exchangeable protons (OH, NH, SH)
are drawn dashed: an implicit solvent cannot describe the hydrogen bonding that sets their shifts.
Writes ``nmr_spectra.csv`` (the drawn curves) next to the figure.
"""
from __future__ import annotations

import math

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from ..figstyle import footnote
from ..figureapi import REQ_DESCRIPTORS, FigureContext

NAME = "nmr_spectrum"
TITLE = "1H NMR spectra (GIAO shifts, one line per proton environment)"
REQUIRES = (REQ_DESCRIPTORS,)

HUES = ["#7C4DFF", "#00A5A5", "#FF8A3D", "#C2185B", "#2E7D32", "#5D4037"]


def lines(grid, shifts, counts, fwhm):
    """Sum of Lorentzians of unit peak area x count (so line area is proportional to the proton count)."""
    g = fwhm / 2.0
    x = np.asarray(grid, float)[:, None]
    return (np.asarray(counts, float)[None, :] * (g / np.pi) / ((x - np.asarray(shifts, float)[None, :]) ** 2 + g ** 2)).sum(axis=1)


def build(ctx: FigureContext) -> list:
    ctx.apply_style()
    lo, hi = (float(x) for x in str(ctx.param("figures.nmr_range_ppm", "-0.5,10")).split(","))
    fwhm = float(ctx.param("figures.nmr_fwhm_ppm", 0.02))
    medium = ctx.reference_solvent
    found = {}
    for n in ctx.names:
        t = ctx.nmr_environments(n, medium)
        if t is not None and (t["element"] == "H").any():
            found[n] = t[t["element"] == "H"].reset_index(drop=True)
    if not found:
        from ..theme import warn
        warn("nmr_spectrum: no proton shifts found - set nmr.enabled and run the nmr stage")
        return []

    grid = np.arange(lo, hi + 0.001, 0.002)
    ncol = min(3, len(found))
    nrow = math.ceil(len(found) / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.6 * ncol + 0.4, 2.2 * nrow + 1.0), squeeze=False)
    curves, outside, sources = [], [], set()
    for k, (n, t) in enumerate(found.items()):
        ax = axes[k // ncol][k % ncol]
        colour = HUES[k % len(HUES)]
        solid, dashed = t[~t["exchangeable"]], t[t["exchangeable"]]
        y_all = lines(grid, t["shift_ppm"], t["n_atoms"], fwhm)
        for part, ls in ((solid, "-"), (dashed, "--")):
            if len(part):
                ax.plot(grid, lines(grid, part["shift_ppm"], part["n_atoms"], fwhm), color=colour, lw=1.2, ls=ls)
        top = float(y_all.max()) or 1.0
        for r in t.itertuples():
            if lo <= r.shift_ppm <= hi:
                ax.annotate(f"{r.n_atoms}H", xy=(r.shift_ppm, float(lines([r.shift_ppm], t["shift_ppm"], t["n_atoms"], fwhm)[0])),
                            xytext=(0, 3), textcoords="offset points", ha="center", fontsize=6.5, color="#505050")
            else:
                outside.append(f"{ctx.label(n)} {r.environment}: {r.shift_ppm:.1f}")
        ax.set_xlim(hi, lo)
        ax.set_ylim(0, top * 1.2)
        ax.set_yticks([])
        ax.set_title(ctx.label(n), fontsize=9)
        ax.tick_params(labelsize=7)
        sources.add(str(t["source"].iloc[0]).split(" over ")[0])
        curves.append(pd.DataFrame({"molecule": n, "shift_ppm": grid, "intensity": y_all}))
    for k in range(len(found), nrow * ncol):
        axes[k // ncol][k % ncol].set_visible(False)
    for j in range(ncol):
        axes[nrow - 1][j].set_xlabel("$\\delta$ (ppm)", fontsize=8)
    fig.subplots_adjust(left=0.04, right=0.985, top=0.93, bottom=0.2 if nrow > 1 else 0.33, hspace=0.6, wspace=0.12)
    note = [f"GIAO shielding referenced to {ctx.param('nmr.reference_smiles', 'the reference compound')} computed at the same level, "
            f"in {medium}; {' / '.join(sorted(sources))}; line width {fwhm:g} ppm, area proportional to the proton count",
            "no spin-spin coupling (each environment is one line); dashed: OH/NH/SH protons, whose shifts an implicit solvent cannot describe"]
    if outside:
        note.append("outside the plotted range: " + "; ".join(outside))
    footnote(fig, note)
    ctx.output_dir.mkdir(parents=True, exist_ok=True)
    pd.concat(curves).to_csv(ctx.output_dir / "nmr_spectra.csv", index=False, float_format="%.6g")
    paths = ctx.save(fig, "nmr_spectrum")
    plt.close(fig)
    return [*paths, ctx.output_dir / "nmr_spectra.csv"]
