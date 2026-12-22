"""1H and 13C NMR spectra from the computed GIAO shifts (``nmr.enabled``).

For 1H: one Lorentzian per proton environment, area proportional to the number of protons.
There is no spin-spin coupling, so a triplet or a quartet is drawn as one line. Exchangeable
protons (OH, NH, SH) are drawn dashed: an implicit solvent cannot describe the hydrogen bonding
that sets their shifts. Writes ``nmr_spectra.csv`` next to ``nmr_spectrum.png``.

For 13C (when ``nmr.nuclei`` includes ``C``): one proton-decoupled Lorentzian singlet per
carbon environment on a 220 -> -5 ppm axis with uniform peak intensity (since broadband
decoupled 13C{1H} intensities are non-quantitative), annotating symmetry-equivalent carbon
multiplicities (e.g. ``2C``). Writes ``nmr_13c_spectra.csv`` next to ``nmr_13c_spectrum.png``.
"""
from __future__ import annotations

import math

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from ..figstyle import footnote
from ..figureapi import REQ_DESCRIPTORS, FigureContext

NAME = "nmr_spectrum"
TITLE = "1H and 13C NMR spectra (GIAO shifts)"
REQUIRES = (REQ_DESCRIPTORS,)

HUES = ["#7C4DFF", "#00A5A5", "#FF8A3D", "#C2185B", "#2E7D32", "#5D4037"]


def lines(grid, shifts, counts, fwhm):
    """Sum of Lorentzians of unit peak area x count."""
    g = fwhm / 2.0
    x = np.asarray(grid, float)[:, None]
    return (np.asarray(counts, float)[None, :] * (g / np.pi) / ((x - np.asarray(shifts, float)[None, :]) ** 2 + g ** 2)).sum(axis=1)


def _parse_range(raw: str, default: tuple[float, float]) -> tuple[float, float]:
    try:
        lo, hi = (float(x) for x in str(raw).split(","))
        return (lo, hi) if lo < hi else (hi, lo)
    except Exception:
        return default


def _render_nucleus(
    ctx: FigureContext,
    found: dict[str, pd.DataFrame],
    *,
    element: str,
    stem: str,
    csv_name: str,
    lo: float,
    hi: float,
    fwhm: float,
    grid_step: float,
    medium: str,
) -> list:
    is_carbon = element == "C"
    grid = np.arange(lo, hi + grid_step * 0.5, grid_step)
    ncol = min(3, len(found))
    nrow = math.ceil(len(found) / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.6 * ncol + 0.4, 2.2 * nrow + 1.0), squeeze=False)
    try:
        curves, outside, sources = [], [], set()
        min_sep = (hi - lo) * 0.045 if is_carbon else 0.0
        for k, (n, t) in enumerate(found.items()):
            ax = axes[k // ncol][k % ncol]
            colour = HUES[k % len(HUES)]
            weights = np.ones(len(t), dtype=float) if is_carbon else t["n_atoms"].to_numpy(dtype=float)
            y_all = lines(grid, t["shift_ppm"], weights, fwhm)
            if is_carbon:
                ax.plot(grid, y_all, color=colour, lw=1.15, ls="-")
            else:
                solid, dashed = t[~t["exchangeable"]], t[t["exchangeable"]]
                for part, ls in ((solid, "-"), (dashed, "--")):
                    if len(part):
                        ax.plot(grid, lines(grid, part["shift_ppm"], part["n_atoms"], fwhm),
                                color=colour, lw=1.2, ls=ls)
            top = float(y_all.max()) or 1.0
            placed_x: list[float] = []
            # For 13C, prioritize higher-multiplicity environments when suppressing crowded labels.
            order = t.sort_values(["n_atoms", "shift_ppm"], ascending=[False, False]) if is_carbon else t
            for r in order.itertuples():
                if lo <= r.shift_ppm <= hi:
                    if is_carbon and any(abs(r.shift_ppm - px) < min_sep for px in placed_x):
                        continue
                    placed_x.append(float(r.shift_ppm))
                    y_pk = float(lines([r.shift_ppm], t["shift_ppm"], weights, fwhm)[0])
                    lbl = (f"{int(r.n_atoms)}C" if int(r.n_atoms) > 1 else f"{r.shift_ppm:.0f}") if is_carbon else f"{r.n_atoms}H"
                    ax.annotate(lbl, xy=(r.shift_ppm, y_pk),
                                xytext=(0, 3), textcoords="offset points", ha="center",
                                fontsize=6.2 if is_carbon else 6.5, color="#505050")
                else:
                    outside.append(f"{ctx.label(n)} {r.environment}: {r.shift_ppm:.1f}")
            ax.set_xlim(hi, lo)
            ax.set_ylim(0, top * 1.22)
            ax.set_yticks([])
            ax.set_title(ctx.label(n), fontsize=9)
            ax.tick_params(labelsize=7)
            sources.add(str(t["source"].iloc[0]).split(" over ")[0])
            curves.append(pd.DataFrame({"molecule": n, "shift_ppm": grid, "intensity": y_all}))
        for k in range(len(found), nrow * ncol):
            axes[k // ncol][k % ncol].set_visible(False)
        for j in range(ncol):
            xlabel = "$\\delta$ ($^{13}$C, ppm)" if is_carbon else "$\\delta$ (ppm)"
            axes[nrow - 1][j].set_xlabel(xlabel, fontsize=8)
        fig.subplots_adjust(left=0.04, right=0.985, top=0.93, bottom=0.2 if nrow > 1 else 0.33, hspace=0.6, wspace=0.12)
        ref_smi = ctx.param("nmr.reference_smiles", "the reference compound")
        med_str = "the gas phase" if medium == "gas" else medium
        if is_carbon:
            note = [
                f"13C GIAO shielding referenced to {ref_smi} computed at the same level, in {med_str}; "
                f"{' / '.join(sorted(sources))}; line width {fwhm:g} ppm",
                "proton-decoupled 13C{1H} singlets drawn at uniform per-environment intensity (2C etc. marks symmetry-equivalent carbons)",
            ]
        else:
            note = [
                f"GIAO shielding referenced to {ref_smi} computed at the same level, "
                f"in {med_str}; {' / '.join(sorted(sources))}; line width {fwhm:g} ppm, area proportional to the proton count",
                "no spin-spin coupling (each environment is one line); dashed: OH/NH/SH protons, whose shifts an implicit solvent cannot describe",
            ]
        if outside:
            note.append("outside the plotted range: " + "; ".join(outside))
        footnote(fig, note)
        ctx.output_dir.mkdir(parents=True, exist_ok=True)
        csv_path = ctx.output_dir / csv_name
        pd.concat(curves).to_csv(csv_path, index=False, float_format="%.6g")
        paths = ctx.save(fig, stem)
        return [*paths, csv_path]
    finally:
        plt.close(fig)


def build(ctx: FigureContext) -> list:
    ctx.apply_style()
    medium = ctx.reference_solvent
    found_h: dict[str, pd.DataFrame] = {}
    found_c: dict[str, pd.DataFrame] = {}
    for n in ctx.names:
        t = ctx.nmr_environments(n, medium)
        if t is None or "element" not in t.columns:
            continue
        if (t["element"] == "H").any():
            found_h[n] = t[t["element"] == "H"].reset_index(drop=True)
        if (t["element"] == "C").any():
            found_c[n] = t[t["element"] == "C"].reset_index(drop=True)
    if not found_h and not found_c:
        from ..theme import warn
        warn("nmr_spectrum: no NMR shifts found - set nmr.enabled and run the nmr stage")
        return []

    out: list = []
    if found_h:
        lo_h, hi_h = _parse_range(ctx.param("figures.nmr_range_ppm", "-0.5,10"), (-0.5, 10.0))
        fwhm_h = float(ctx.param("figures.nmr_fwhm_ppm", 0.02))
        out.extend(_render_nucleus(
            ctx, found_h, element="H", stem="nmr_spectrum", csv_name="nmr_spectra.csv",
            lo=lo_h, hi=hi_h, fwhm=fwhm_h, grid_step=0.002, medium=medium,
        ))
    if found_c:
        lo_c, hi_c = _parse_range(ctx.param("figures.nmr_13c_range_ppm", "-5,220"), (-5.0, 220.0))
        fwhm_c = float(ctx.param("figures.nmr_13c_fwhm_ppm", 0.5))
        out.extend(_render_nucleus(
            ctx, found_c, element="C", stem="nmr_13c_spectrum", csv_name="nmr_13c_spectra.csv",
            lo=lo_c, hi=hi_c, fwhm=fwhm_c, grid_step=0.05, medium=medium,
        ))
    return out
