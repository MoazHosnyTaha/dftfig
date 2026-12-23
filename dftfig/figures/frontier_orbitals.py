"""Optimized geometries, frontier orbitals with the gap, and MEP surfaces.

Reference implementation of the plugin contract for the hardest case: three rows of 3D
panels, a shared colour scale measured from the data, and a provenance stamp. Everything
it reads comes from the :class:`~dftfig.figureapi.FigureContext`.
"""
from __future__ import annotations

import math

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec

from ..figstyle import (band_letter, cell_caption, footnote, footnote_step,
                        pad_to_common_aspect, show_image, shrink_to_width, wrap_fields,
                        wrap_text)
from ..figureapi import REQ_CUBES, REQ_DESCRIPTORS, REQ_RENDERING, FigureContext
from ..theme import warn

NAME = "frontier_orbitals"
TITLE = "Optimized geometry, frontier orbitals and electrostatic potential"
REQUIRES = (REQ_RENDERING, REQ_CUBES, REQ_DESCRIPTORS)


def build(ctx: FigureContext) -> list:
    """Render every panel, then assemble the figure."""
    ctx.apply_style()
    names = ctx.names
    solvent = ctx.reference_solvent

    # --- MEP colour range -------------------------------------------------------------
    # The potential around an ion is dominated by its monopole: a +1 cation is positive
    # essentially everywhere and far outside the +-0.05 a.u. that suits neutral organics,
    # so a fixed range renders it as a saturated, featureless blob. Measure the surface
    # potential and scale accordingly.
    mode = ctx.param("render.esp_scale", "auto_shared")
    if ctx.param("render.esp_autoscale"):          # legacy flag still honoured
        mode = "per_panel"
    r0 = float(ctx.param("render.esp_range"))
    stats = {n: ctx.surface_esp_stats(n) for n in names}
    measured = {n: (s["v_lo"], s["v_hi"]) for n, s in stats.items() if s}

    def _round(lo, hi):
        span = hi - lo
        q = 10 ** (math.floor(math.log10(span)) - 1) if span > 0 else 0.001
        return math.floor(lo / q) * q, math.ceil(hi / q) * q

    vrange = (-r0, r0)
    per_panel_range: dict[str, tuple[float, float]] = {}
    if mode == "per_panel" and measured:
        per_panel_range = {n: _round(*v) for n, v in measured.items()}
    elif mode == "auto_shared" and measured:
        vrange = _round(min(v[0] for v in measured.values()),
                        max(v[1] for v in measured.values()))
    elif mode == "fixed" and measured:
        over = [n for n, v in measured.items()
                if v[0] < -r0 * 1.3 or v[1] > r0 * 1.3]
        if over:
            warn(f"the MEP surface of {', '.join(over)} runs well beyond the fixed range "
                 f"+-{r0} a.u., so those panels saturate and lose all detail. This is what "
                 f"happens to charged species - a +1 cation is positive everywhere. "
                 f"Set render.esp_scale: auto_shared.")

    # The context writes the geometry the renderer reads and trims the white border when
    # the background is transparent - both used to be repeated here by hand.
    panels: dict[str, dict] = {}
    for n in names:
        panels[n] = {
            "geom": ctx.image(n, "geometry"),
            "homo": ctx.image(n, "homo"),
            "lumo": ctx.image(n, "lumo"),
            "mep": ctx.image(n, "mep", vrange=per_panel_range.get(n, vrange)),
        }

    # Equalize panel aspect within each row so the labels align across columns.
    for role in ("geom", "homo", "lumo", "mep"):
        pad_to_common_aspect([panels[n][role] for n in names])

    # --- energies ---------------------------------------------------------------------
    en: dict[str, dict] = {}
    for n in names:
        r = ctx.descriptor_row(n, solvent)
        if r is None:
            continue
        # Open shell: homo_lumo() gives the alpha set, so e_homo_eV is the alpha SOMO and
        # e_lumo_eV the alpha LUMO - the two orbitals the cubes show (orca_io._plots_block).
        open_shell = bool(r.get("open_shell")) if not pd.isna(r.get("open_shell", np.nan)) else False
        homo_e, lumo_e = r.get("e_homo_eV"), r.get("e_lumo_eV")
        en[n] = {
            "homo": homo_e, "lumo": lumo_e, "open_shell": open_shell,
            "gap": r.get("gap_eV"),
            "n_imag": r.get("n_imaginary"),
            "is_min": r.get("is_minimum"),
            "restarts": int(r.get("saddle_restarts") or 0),
            "flat_mode": bool(r.get("flat_mode")),
            "lowest_freq": r.get("lowest_freq_cm-1"),
            "lumo_unbound": (lumo_e is not None and not pd.isna(lumo_e) and lumo_e > 0),
        }

    ncol = len(names)
    fig = plt.figure(figsize=(2.0 * ncol + 0.9, 8.2))

    # The method footnote wraps to the figure width, and with few molecules that is
    # narrow enough to need a second line. Measure the wrap now: the lines live in the
    # bottom margin, and a margin sized for one line would put the second through the
    # colour-bar label.
    mep_note = ("scaled per panel" if mode == "per_panel"
                else f"range {vrange[0]:+.3f} to {vrange[1]:+.3f} a.u., shared")
    method_fields = [
        ctx.level_of_theory(),
        f"orbital isosurface $\\pm${ctx.param('render.orbital_isovalue')} a.u.",
        f"density isosurface {ctx.param('render.density_isovalue')} a.u.",
        f"MEP {mep_note}",
    ]
    n_lines = len(wrap_fields(fig, method_fields, size=6.5))

    # The title and the colour-bar label wrap on a narrow canvas too, and both sit in a
    # margin. Measure them here, before the layout is fixed, for the same reason the
    # footnote is measured here: a margin sized for one line puts the second line of the
    # title through the panel titles and the second line of the label through the
    # footnote. At one molecule both of them wrap, and both collisions happened.
    medium_txt = "in the gas phase" if solvent == "gas" else f"in {solvent}"
    title_text = (f"Optimized geometry, frontier orbitals and electrostatic potential "
                  f"{medium_txt} ($\\epsilon$ = {ctx.dielectric():g})")
    title = fig.suptitle(title_text, fontsize=9.5, y=0.985, x=0.055, ha="left")
    # Shrink first, then wrap if the floor was not enough: a one-line title reads better,
    # but at a single molecule the canvas is 2.9 in and this sentence is 4.3 in even at
    # the 7 pt floor, and a silently widened canvas is the worse outcome.
    title_size = shrink_to_width(fig, title)
    title.set_text(wrap_text(fig, title_text, size=title_size))
    title_lines = title.get_text().count("\n") + 1

    scale_note = {"per_panel": "   (each panel scaled separately - NOT comparable)",
                  "auto_shared": "   (range measured from the surfaces, shared by all "
                                 "panels)",
                  "fixed": ""}.get(mode, "")
    cbar_label = wrap_text(fig, "electrostatic potential V(r) / a.u." + scale_note,
                           size=7)
    cbar_lines = cbar_label.count("\n") + 1

    bottom = (0.075 + (n_lines - 1) * footnote_step(fig, 6.5)
              + (cbar_lines - 1) * footnote_step(fig, 7))
    top = 0.945 - (title_lines - 1) * footnote_step(fig, title_size)

    gs = GridSpec(5, ncol, figure=fig,
                  height_ratios=[1.05, 1.0, 1.0, 1.15, 0.085],
                  hspace=0.16, wspace=0.03,
                  left=0.055, right=0.985, top=top, bottom=bottom)
    label_style = ctx.param("figures.panel_label_style")

    # Row A - optimized geometries, flagged if they are not true minima
    for j, n in enumerate(names):
        ax = fig.add_subplot(gs[0, j])
        e = en.get(n, {})
        nim = e.get("n_imag")
        suspect = bool(nim) and not pd.isna(nim)
        show_image(ax, panels[n]["geom"], title=ctx.label(n))
        if suspect and e.get("flat_mode"):
            # A few tens of wavenumbers on a methyl or hydroxyl rotor is a flat coordinate,
            # not a reaction saddle. Calling it "NOT A MINIMUM" in red overstates it.
            lo = e.get("lowest_freq")
            has_lo = lo is not None and not pd.isna(lo)
            txt = ("flat mode " + (f"{float(lo):.0f} cm$^{{-1}}$" if has_lo else "")
                   + " - free internal rotation")
            cell_caption(fig, ax, txt, size=7, color="#C77800")
        elif suspect:
            badge = cell_caption(fig, ax, f"NOT A MINIMUM - {int(nim)} imaginary mode(s)",
                                 size=7.5, color="white",
                                 bbox={"boxstyle": "round,pad=0.25", "fc": "#C62828",
                                           "ec": "none"})
            if badge is not None:
                badge.set_fontweight("bold")
        elif e.get("is_min") is True and e.get("restarts"):
            # The structure is a genuine minimum, but it is not the one the first
            # optimization returned - say so rather than let the restart disappear.
            # This counter used to be called `n`, shadowing the compound name for the rest
            # of the iteration; it survived only because nothing read `n` after it.
            k = e["restarts"]
            cell_caption(fig, ax, f"minimum after {k} restart{'s' if k > 1 else ''}",
                         size=7, color="#2F6FA8")
        elif e.get("is_min") is True:
            cell_caption(fig, ax, "minimum confirmed", size=7, color="#2E7D32")

    # Row B - LUMO above HOMO, with the gap between them
    for j, n in enumerate(names):
        axl = fig.add_subplot(gs[1, j])
        e = en.get(n, {})
        lname, hname = ("α-LUMO", "α-SOMO") if e.get("open_shell") else ("LUMO", "HOMO")
        lab = lname if pd.isna(e.get("lumo", np.nan)) else f"{lname}  {e['lumo']:.3f} eV"
        show_image(axl, panels[n]["lumo"], title=lab, title_size=8)

        hlab = hname if pd.isna(e.get("homo", np.nan)) else f"{hname}  {e['homo']:.3f} eV"
        axh = fig.add_subplot(gs[2, j])
        show_image(axh, panels[n]["homo"], below=hlab, below_size=8)

        if not pd.isna(e.get("gap", np.nan)):
            unbound = bool(e.get("lumo_unbound"))
            # The box hangs below the LUMO panel into the gap above the HOMO panel, and the
            # HOMO axes are created after this one, so they are drawn on top: their white
            # image padding hid the second line of an unbound-LUMO warning, leaving only
            # the first and last letters showing at the box edges. Raise this axes above
            # the next row so the annotation is drawn over it.
            axl.set_zorder(axh.get_zorder() + 1)
            # Two short lines rather than one long one: at four molecules the long line was
            # as wide as the whole column, so neighbouring boxes touched.
            axl.annotate(
                f"$\\Delta E_{{gap}}$ = {e['gap']:.3f} eV"
                + ("\nLUMO unbound:\nnot an excitation energy" if unbound else ""),
                xy=(0.5, -0.06), xycoords="axes fraction", ha="center", va="top",
                fontsize=8 if not unbound else 7,
                color="#8A4B00" if unbound else "black",
                bbox={"boxstyle": "round,pad=0.22",
                          "fc": "#FFF6E5" if unbound else "#F2EEFF",
                          "ec": "#C77800" if unbound else "#7C4DFF", "lw": 0.7})

    # Row C - MEP
    for j, n in enumerate(names):
        ax = fig.add_subplot(gs[3, j])
        t = ""
        if n in per_panel_range:
            t = f"{per_panel_range[n][0]:+.3f} to {per_panel_range[n][1]:+.3f} a.u."
        show_image(ax, panels[n]["mep"], title=t, title_size=7)

    # Shared MEP colour bar
    cax = fig.add_subplot(gs[4, :])
    grad = np.linspace(-1, 1, 512)[None, :]
    cax.imshow(grad, aspect="auto", cmap=ctx.esp_colormap(),
               extent=(vrange[0], vrange[1], 0, 1))
    cax.set_yticks([])
    if per_panel_range:
        cax.set_xticks([])
    else:
        ticks = np.linspace(vrange[0], vrange[1], 5)
        cax.set_xticks(ticks)
        cax.set_xticklabels([f"{t:+.3f}" for t in ticks])
    cax.set_xlabel(cbar_label, fontsize=7, labelpad=1)
    for s in ("top", "right", "left"):
        cax.spines[s].set_visible(False)
    cax.text(vrange[0], 1.35, "electron-rich", fontsize=6.5, ha="left", va="bottom")
    cax.text(vrange[1], 1.35, "electron-poor", fontsize=6.5, ha="right", va="bottom")

    band_letter(fig, "A", 0.952, label_style)
    band_letter(fig, "B", 0.755, label_style)
    band_letter(fig, "C", 0.330, label_style)

    footnote(fig, method_fields, x=0.055, y=0.021, size=6.5, color="#707070")
    # Provenance on its own line rather than appended to the method line: that line is
    # already near the figure width at print size, and the two identifiers below are what
    # a reader needs to find the run - the config hash matches the config_sha column in
    # descriptors.csv and the one in runs/manifest.json. Two short fields, no date and no
    # file paths: anything longer stops being read.
    fig.text(0.055, 0.006,
             f"dftfig {ctx.provenance['dftfig_version']}"
             + (f" ({ctx.provenance['dftfig_commit']})" if ctx.provenance.get("dftfig_commit") else "")
             + "   |   "
             f"config {ctx.provenance['config_sha']}",
             fontsize=6.5, ha="left", va="bottom", color="#707070")

    return ctx.save(fig, "frontier_orbitals")
