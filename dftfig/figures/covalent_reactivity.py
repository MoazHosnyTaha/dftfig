"""Covalent reactivity: local electrophilicity (omega_k+) and dual descriptor (Delta f_k).

Opt-in built-in figure (not enabled in default ``figures.which``) designed for
covalent inhibitor design (Michael acceptors, nitriles, chloroacetamides,
sulfonyl fluorides) using condensed Fukui indices already computed by ORCA:

  * Row A: Heavy-atom 2D map of local electrophilicity omega_k+ = omega * f_k+ (eV)
    on a shared [0, vmax] sequential colour scale, highlighting candidate covalent
    warhead sites and annotating the top electrophilic atom.
  * Row B: Heavy-atom 2D diverging map of the dual descriptor Delta f_k = f_k+ - f_k-
    on a symmetric shared [-vmax, +vmax] scale (red = electrophilic, blue = nucleophilic).
"""
from __future__ import annotations

import io
import textwrap

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import cm, colormaps
from matplotlib.colors import LinearSegmentedColormap, Normalize
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import SimilarityMaps, rdMolDraw2D

from ..figstyle import panel_label
from ..figureapi import REQ_DESCRIPTORS, REQ_FUKUI, FigureContext
from ..molecules import heavy_atom_mol
from ..theme import warn

NAME = "covalent_reactivity"
TITLE = "Covalent reactivity: local electrophilicity and dual descriptor"
REQUIRES = (REQ_DESCRIPTORS, REQ_FUKUI)

DIV_CMAP = "bwr"


def _make_positive_cmap() -> tuple[LinearSegmentedColormap, LinearSegmentedColormap]:
    """Sequential white->yellow->orange->red colormap, plus a 0-centred twin for RDKit.

    RDKit's ``SimilarityMaps.GetSimilarityMapFromWeights`` always maps weight 0.0 to
    position 0.5 of the colormap. Padding ``[0.0, 0.5]`` with pure white ensures zero
    electrophilicity renders white while ``[0, +vmax]`` maps smoothly across ``[0.5, 1.0]``.
    """
    base = colormaps["YlOrRd"]
    pos_colors = [(1.0, 1.0, 1.0, 1.0)] + [base(x) for x in np.linspace(0.12, 0.95, 127)]
    bar_cmap = LinearSegmentedColormap.from_list("dftfig_omega_bar", pos_colors, N=256)

    centered = [(1.0, 1.0, 1.0, 1.0)] * 128 + pos_colors
    rdkit_cmap = LinearSegmentedColormap.from_list("dftfig_omega_rdkit", centered, N=256)
    return bar_cmap, rdkit_cmap


_BAR_CMAP, _RDKIT_POS_CMAP = _make_positive_cmap()


def folded_covalent_weights(
    mol: Chem.Mol,
    fk: pd.DataFrame,
    omega_ev: float | None = None,
) -> tuple[np.ndarray | None, np.ndarray | None, list[Chem.Atom], bool, str | None]:
    """Fold ``omega_k+`` and ``Delta f_k`` onto heavy atoms in ``heavy_atom_mol`` order.

    Returns ``(omega_plus_heavy, dual_heavy, heavy_atoms, clamped_any, err)``.
    """
    if fk is None or fk.empty:
        return None, None, [], False, "no Fukui data"
    n_atoms = mol.GetNumAtoms()
    if len(fk) != n_atoms:
        return None, None, [], False, f"atom count mismatch ({len(fk)} vs {n_atoms})"

    heavy_atoms = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    if not heavy_atoms:
        return None, None, [], False, "all-hydrogen species"

    heavy_ids = [a.GetIdx() for a in heavy_atoms]
    has_el = "element" in fk.columns
    fp_full = np.full(n_atoms, np.nan, dtype=float)
    fm_full = np.full(n_atoms, np.nan, dtype=float)
    df_full = np.full(n_atoms, np.nan, dtype=float)
    wp_full = np.full(n_atoms, np.nan, dtype=float)

    for _, r in fk.iterrows():
        i = int(r["atom_index_0based"])
        if not (0 <= i < n_atoms):
            return None, None, [], False, f"atom index {i} out of range"
        if has_el and str(r["element"]).strip().capitalize() != mol.GetAtomWithIdx(i).GetSymbol():
            return None, None, [], False, f"atom order mismatch at index {i}"
        if "f_plus" in fk.columns and pd.notna(r["f_plus"]):
            fp_full[i] = float(r["f_plus"])
        if "f_minus" in fk.columns and pd.notna(r["f_minus"]):
            fm_full[i] = float(r["f_minus"])
        if "dual_descriptor" in fk.columns and pd.notna(r["dual_descriptor"]):
            df_full[i] = float(r["dual_descriptor"])
        elif np.isfinite(fp_full[i]) and np.isfinite(fm_full[i]):
            df_full[i] = fp_full[i] - fm_full[i]
        if "omega_plus_eV" in fk.columns and pd.notna(r["omega_plus_eV"]):
            wp_full[i] = float(r["omega_plus_eV"])
        elif omega_ev is not None and np.isfinite(omega_ev) and np.isfinite(fp_full[i]):
            wp_full[i] = float(omega_ev) * fp_full[i]

    def _fold(arr: np.ndarray) -> np.ndarray | None:
        if not np.any(np.isfinite(arr)):
            return None
        safe = np.nan_to_num(arr, nan=0.0)
        folded = {hid: float(safe[hid]) for hid in heavy_ids}
        for a in mol.GetAtoms():
            if a.GetAtomicNum() == 1:
                for nb in a.GetNeighbors():
                    if nb.GetIdx() in folded:
                        folded[nb.GetIdx()] += float(safe[a.GetIdx()])
        return np.array([folded[hid] for hid in heavy_ids], dtype=float)

    # Prefer precomputed folded columns from descriptors.fukui() when present and valid.
    w_plus: np.ndarray | None = None
    if "omega_plus_folded_eV" in fk.columns:
        by_idx = {int(r["atom_index_0based"]): r["omega_plus_folded_eV"] for _, r in fk.iterrows()}
        vals = [float(by_idx.get(hid, np.nan)) for hid in heavy_ids]
        if any(np.isfinite(vals)):
            w_plus = np.nan_to_num(np.array(vals, dtype=float), nan=0.0)
    if w_plus is None:
        w_plus = _fold(wp_full)

    dual: np.ndarray | None = None
    if "dual_descriptor_folded" in fk.columns:
        by_idx = {int(r["atom_index_0based"]): r["dual_descriptor_folded"] for _, r in fk.iterrows()}
        vals = [float(by_idx.get(hid, np.nan)) for hid in heavy_ids]
        if any(np.isfinite(vals)):
            dual = np.nan_to_num(np.array(vals, dtype=float), nan=0.0)
    if dual is None:
        dual = _fold(df_full)

    clamped = bool(w_plus is not None and np.any(w_plus < 0.0))
    return w_plus, dual, heavy_atoms, clamped, None


def _draw_map(
    mol: Chem.Mol,
    weights: np.ndarray,
    *,
    scale: float,
    cmap,
    positive_only: bool = False,
    size: tuple[int, int] = (420, 320),
) -> np.ndarray:
    """Render a 2D heavy-atom property map, with single-heavy-atom disc fallback."""
    import PIL.Image

    m = heavy_atom_mol(mol)
    rdDepictor.Compute2DCoords(m)
    d = rdMolDraw2D.MolDraw2DCairo(*size)
    d.drawOptions().baseFontSize = 0.6
    d.drawOptions().useBWAtomPalette()

    disp = np.maximum(weights, 0.0) if positive_only else weights
    top = float(scale) if (scale and scale > 0.0) else max(float(np.abs(disp).max()), 1e-9)

    if m.GetNumAtoms() < 2:
        if positive_only:
            frac = float(np.clip(disp[0] / top, 0.0, 1.0))
            rgba = _BAR_CMAP(frac)
        else:
            frac = float(np.clip(0.5 + 0.5 * disp[0] / top, 0.0, 1.0))
            rgba = colormaps[DIV_CMAP](frac)
        rgb = tuple(float(c) for c in rgba[:3])
        d.drawOptions().setHighlightColour(rgb)
        rdMolDraw2D.PrepareAndDrawMolecule(
            d, m,
            highlightAtoms=[0],
            highlightAtomColors={0: rgb},
            highlightAtomRadii={0: 0.42},
        )
        d.FinishDrawing()
        return np.array(PIL.Image.open(io.BytesIO(d.GetDrawingText())))

    SimilarityMaps.GetSimilarityMapFromWeights(
        m,
        [float(x) for x in disp],
        draw2d=d,
        colorMap=cmap,
        scale=top,
        contourLines=0,
        alpha=0.68,
    )
    d.FinishDrawing()
    return np.array(PIL.Image.open(io.BytesIO(d.GetDrawingText())))


def _row_letter(index: int, style: str) -> str:
    if style == "none":
        return ""
    letter = panel_label(index)
    return {"upper": letter.upper(), "lower": letter.lower(),
            "paren_upper": f"({letter.upper()})"}.get(style, letter.upper())


def build(ctx: FigureContext) -> list:
    ctx.apply_style()
    solvent = ctx.reference_solvent
    label_style = str(ctx.param("figures.panel_label_style", "upper"))

    entries: list[dict] = []
    skipped_all_h: list[str] = []
    any_data = False
    any_clamped = False
    any_open_shell = False

    for name in ctx.names:
        comp = ctx.compound(name)
        if comp is None:
            continue
        if not any(a.GetAtomicNum() > 1 for a in comp.mol.GetAtoms()):
            skipped_all_h.append(name)
            continue

        fk = ctx.fukui(name, solvent)
        omega = ctx.descriptor(name, "omega_eV_deltascf", solvent)
        if omega is None:
            omega = ctx.descriptor(name, "omega_eV_koopmans", solvent)
        if ctx.descriptor(name, "open_shell", solvent) or comp.multiplicity != 1:
            any_open_shell = True

        w_plus, dual, heavy_atoms, clamped, err = folded_covalent_weights(comp.mol, fk, omega)
        if w_plus is not None or dual is not None:
            any_data = True
        if clamped:
            any_clamped = True
        entries.append({
            "name": name,
            "mol": comp.mol,
            "w_plus": w_plus,
            "dual": dual,
            "heavy": heavy_atoms,
            "err": err,
        })

    if skipped_all_h:
        warn(f"covalent_reactivity: skipped all-hydrogen species ({', '.join(skipped_all_h)}) - "
             "no heavy atoms to map")
    if not entries or not any_data:
        warn("covalent_reactivity: no Fukui data available for any compound - figure skipped")
        return []

    vmax_w = max(
        (float(np.maximum(e["w_plus"], 0.0).max()) for e in entries
         if e["w_plus"] is not None and len(e["w_plus"])),
        default=0.0,
    )
    if vmax_w <= 1e-9:
        vmax_w = 1.0
    vmax_df = max(
        (float(np.abs(e["dual"]).max()) for e in entries
         if e["dual"] is not None and len(e["dual"])),
        default=0.0,
    )
    if vmax_df <= 1e-9:
        vmax_df = 0.5

    n = len(entries)
    width = max(2.9 * n + 1.0, 7.6)
    fig, axes = plt.subplots(2, n, figsize=(width, 7.4), squeeze=False)

    try:
        for j, ent in enumerate(entries):
            name = ent["name"]
            mol = ent["mol"]
            heavy = ent["heavy"]

            # --- Row A: Local electrophilicity omega_k+ (eV) ---
            ax_a = axes[0, j]
            ax_a.set_axis_off()
            ax_a.set_title(ctx.label(name), fontsize=9, loc="center", pad=4)
            w_plus = ent["w_plus"]
            if w_plus is None or not len(w_plus):
                ax_a.text(0.5, 0.5, f"no ω+ data\n({ent['err'] or 'global ω unavailable'})",
                          transform=ax_a.transAxes, ha="center", va="center",
                          fontsize=7.5, color="#888888")
            else:
                ax_a.imshow(_draw_map(mol, w_plus, scale=vmax_w, cmap=_RDKIT_POS_CMAP,
                                      positive_only=True))
                top_i = int(np.argmax(w_plus))
                atom_lbl = f"{heavy[top_i].GetSymbol()}{heavy[top_i].GetIdx() + 1}"
                ax_a.text(0.5, -0.04, f"top site: {atom_lbl} (ω+ = {w_plus[top_i]:.2f} eV)",
                          transform=ax_a.transAxes, ha="center", va="top", fontsize=7.2)

            # --- Row B: Dual descriptor Delta f_k = f_k+ - f_k- ---
            ax_b = axes[1, j]
            ax_b.set_axis_off()
            dual = ent["dual"]
            if dual is None or not len(dual):
                ax_b.text(0.5, 0.5, f"no Fukui data\n({ent['err'] or 'missing'})",
                          transform=ax_b.transAxes, ha="center", va="center",
                          fontsize=7.5, color="#888888")
            else:
                ax_b.imshow(_draw_map(mol, dual, scale=vmax_df, cmap=DIV_CMAP,
                                      positive_only=False))
                hi_i = int(np.argmax(dual))
                lo_i = int(np.argmin(dual))
                hi_lbl = f"{heavy[hi_i].GetSymbol()}{heavy[hi_i].GetIdx() + 1}"
                lo_lbl = f"{heavy[lo_i].GetSymbol()}{heavy[lo_i].GetIdx() + 1}"
                ax_b.text(
                    0.5, -0.04,
                    f"elec: {hi_lbl} ({dual[hi_i]:+.2f})  |  nuc: {lo_lbl} ({dual[lo_i]:+.2f})",
                    transform=ax_b.transAxes, ha="center", va="top", fontsize=6.9,
                )

        # Row labels A and B on the left margin
        lbl_a = _row_letter(0, label_style)
        lbl_b = _row_letter(1, label_style)
        if lbl_a:
            fig.text(0.015, 0.87, lbl_a, fontsize=11, fontweight="bold", va="top", ha="left")
            fig.text(0.015, 0.48, lbl_b, fontsize=11, fontweight="bold", va="top", ha="left")

        med_txt = "in the gas phase" if solvent == "gas" else f"in {solvent}"
        title = (f"Covalent reactivity indices {med_txt} (hydrogens folded onto heavy atoms): "
                 f"local electrophilicity ω+ (top) and dual descriptor Δf = f+ − f− (bottom)")
        fig.suptitle(textwrap.fill(title, int(width * 13)), fontsize=8.8, x=0.04, y=0.985, ha="left")

        fig.subplots_adjust(left=0.055, right=0.98, top=0.89, bottom=0.175, hspace=0.38, wspace=0.08)

        # Shared horizontal colorbars placed cleanly below each row
        cax_a = fig.add_axes((0.27, 0.515, 0.46, 0.016))
        cb_a = fig.colorbar(cm.ScalarMappable(Normalize(0.0, vmax_w), cmap=_BAR_CMAP),
                            cax=cax_a, orientation="horizontal")
        cb_a.set_label("local electrophilicity ω+ = ω·f+ (eV), shared scale", fontsize=7)
        cb_a.ax.tick_params(labelsize=6.5)

        cax_b = fig.add_axes((0.27, 0.115, 0.46, 0.016))
        cb_b = fig.colorbar(cm.ScalarMappable(Normalize(-vmax_df, vmax_df), cmap=DIV_CMAP),
                            cax=cax_b, orientation="horizontal")
        cb_b.set_label("dual descriptor Δf = f+ − f− (red = electrophilic, blue = nucleophilic)",
                       fontsize=7)
        cb_b.ax.tick_params(labelsize=6.5)

        notes = [
            "Electronic reactivity indices only; steric accessibility, warhead pKa and "
            "protein-pocket positioning govern experimental covalent kinetics."
        ]
        if any_clamped:
            notes.append("Negative condensed ω+ display values clamped to 0 (signed values preserved in CSV).")
        if any_open_shell:
            notes.append("Open-shell species use UKS vertical spin-state condensed Fukui indices.")
        commit = ctx.provenance.get("dftfig_commit")
        ver_stamp = (
            f"dftfig {ctx.provenance['dftfig_version']}"
            + (f" ({commit})" if commit else "")
        )
        note_line = textwrap.fill(" ".join(notes), int(width * 17))
        prov_line = (
            f"{ctx.level_of_theory()}   |   {ver_stamp}"
            f"   |   config {ctx.provenance['config_sha']}"
        )
        fig.text(0.02, 0.012, f"{note_line}\n{prov_line}", fontsize=6.3,
                 color="#666666", ha="left", va="bottom")

        return ctx.save(fig, NAME)
    finally:
        plt.close(fig)
