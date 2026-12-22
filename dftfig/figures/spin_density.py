"""Atomic spin populations of open-shell molecules, mapped on the 2D structure.

Where the unpaired electron sits is the first thing one reads from a radical or a triplet:
it decides which atom reacts, where a hydrogen is abstracted and what an EPR spectrum
shows. ORCA prints Mulliken and Loewdin spin populations (alpha minus beta electrons per
atom) for every unrestricted calculation; this figure maps the Loewdin values, with each
hydrogen folded onto the atom it is bonded to, on one signed colour scale shared by all
panels. Closed-shell molecules have no spin density and are left out with a note.
"""
from __future__ import annotations

import io

import matplotlib.pyplot as plt
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import SimilarityMaps, rdMolDraw2D

from .. import parsers
from ..figstyle import panel_label
from ..figureapi import REQ_DESCRIPTORS, FigureContext
from ..molecules import heavy_atom_mol
from ..theme import warn

CMAP = "bwr"          # blue (negative) - white - red (positive), matplotlib name
NAME = "spin_density"
TITLE = "Atomic spin populations of open-shell molecules"
REQUIRES = (REQ_DESCRIPTORS,)


def folded_spin(mol: Chem.Mol, spin: dict[int, float]) -> np.ndarray | None:
    """Per-heavy-atom spin population (hydrogen values added to their heavy atom)."""
    n = mol.GetNumAtoms()
    if not spin or max(spin) >= n:
        return None
    full = np.array([spin.get(i, 0.0) for i in range(n)])
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    if not heavy:
        return None
    folded = {i: full[i] for i in heavy}
    for a in mol.GetAtoms():
        if a.GetAtomicNum() == 1:
            for nb in a.GetNeighbors():
                if nb.GetIdx() in folded:
                    folded[nb.GetIdx()] += full[a.GetIdx()]
    return np.array([folded[i] for i in heavy])


def _image(mol: Chem.Mol, weights: np.ndarray, scale: float | None = None, size=(420, 340)):
    """Signed spin map: red = alpha excess, blue = beta excess, one scale for every panel."""
    m = heavy_atom_mol(mol)
    rdDepictor.Compute2DCoords(m)
    d = rdMolDraw2D.MolDraw2DCairo(*size)
    d.drawOptions().baseFontSize = 0.6
    d.drawOptions().useBWAtomPalette()      # element colours (red O, blue N) would read as spin
    if m.GetNumAtoms() < 2:
        # RDKit's similarity map needs at least two atoms (a methyl radical has one heavy
        # atom): draw the atom with a disc coloured from the same signed scale.
        from matplotlib import colormaps
        top = float(scale or 0) or max(abs(float(weights[0])), 1e-9)
        rgba = colormaps[CMAP](0.5 + 0.5 * float(weights[0]) / top)
        d.drawOptions().setHighlightColour(tuple(rgba[:3]))
        rdMolDraw2D.PrepareAndDrawMolecule(d, m, highlightAtoms=[0],
                                           highlightAtomColors={0: tuple(rgba[:3])},
                                           highlightAtomRadii={0: 0.4})
        d.FinishDrawing()
        import PIL.Image
        return np.array(PIL.Image.open(io.BytesIO(d.GetDrawingText())))
    SimilarityMaps.GetSimilarityMapFromWeights(
        m, [float(x) for x in weights], draw2d=d, colorMap=CMAP, scale=float(scale or 0) or -1,
        contourLines=0, alpha=0.65)
    d.FinishDrawing()
    import PIL.Image
    return np.array(PIL.Image.open(io.BytesIO(d.GetDrawingText())))


def _panel_prefix(k: int, style: str) -> str:
    """Format the panel letter prefix honoring figures.panel_label_style without wrapping at 12."""
    if style == "none":
        return ""
    letter = panel_label(k)
    txt = {"upper": letter.upper(), "lower": letter.lower(),
           "paren_upper": f"({letter.upper()})"}.get(style, letter.upper())
    return f"{txt}  "


def compose(panels, label_of, solvent: str, footer: str, *,
            scheme: str = "Loewdin", label_style: str = "upper"):
    """The figure: one signed spin map per open-shell molecule, one scale, one colour bar.

    `panels` is a list of (name, mol, heavy-atom weights, <S^2> dict).
    """
    import textwrap

    from matplotlib import cm
    from matplotlib.colors import Normalize
    valid = [(name, mol, w, s2) for name, mol, w, s2 in panels if len(w)]
    n = len(valid)
    scale = max((float(np.abs(w).max()) for _, _, w, _ in valid), default=0.0)   # shared by all panels
    if scale <= 0.0:
        scale = 1e-6
    width = max(2.9 * n + 0.8, 7.4)                                      # room for title and bar
    fig, axes = plt.subplots(1, n, figsize=(width, 4.6), squeeze=False)
    for k, (ax, (name, mol, w, s2)) in enumerate(zip(axes[0], valid)):
        ax.imshow(_image(mol, w, scale))
        ax.set_axis_off()
        heavy = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
        big = int(np.argmax(np.abs(w)))
        atom = f"{heavy[big].GetSymbol()}{heavy[big].GetIdx() + 1}"
        ax.set_title(f"{_panel_prefix(k, label_style)}{label_of(name)}", fontsize=9, loc="left")
        cap = f"largest: {atom} ({w[big]:+.2f})"
        if s2:
            cap += f"\n<S²> {s2['S2']:.3f} (ideal {s2['S2_ideal']:.3f})"
        ax.text(0.5, -0.03, cap, transform=ax.transAxes, ha="center", va="top", fontsize=7)
    scheme_label = {"Loewdin": "Löwdin", "Mulliken": "Mulliken"}.get(scheme, scheme)
    medium_txt = "in the gas phase" if solvent == "gas" else f"in {solvent}"
    title = (f"{scheme_label} spin populations (α − β) {medium_txt}; each hydrogen is added to its "
             f"heavy atom; red = α excess, blue = β excess")
    fig.suptitle(textwrap.fill(title, int(width * 13)), fontsize=8.5, x=0.02, ha="left")
    fig.text(0.02, 0.012, textwrap.fill(footer, int(width * 17)), fontsize=6.5, color="#707070",
             ha="left", va="bottom")
    fig.tight_layout(rect=(0, 0.27, 1, 0.90))
    cax = fig.add_axes((0.30, 0.17, 0.40, 0.022))
    cb = fig.colorbar(cm.ScalarMappable(Normalize(-scale, scale), cmap=CMAP), cax=cax,
                      orientation="horizontal")
    cb.set_label("atomic spin population (α − β electrons), same scale in every panel", fontsize=7)
    cb.ax.tick_params(labelsize=6.5)
    return fig


def build(ctx: FigureContext) -> list:
    ctx.apply_style()
    solvent = ctx.reference_solvent
    panels = []
    schemes: set[str] = set()
    skipped_no_heavy: list[str] = []
    for name in ctx.names:
        sp = ctx.run_dir(name, solvent) / f"{name}_{solvent}_sp.out"
        if not sp.exists() or not parsers.is_unrestricted(sp):
            continue
        spin = parsers.spin_populations(sp, "Loewdin")
        used = "Loewdin"
        if not spin:
            spin = parsers.spin_populations(sp, "Mulliken")
            used = "Mulliken"
        if not spin:
            continue
        comp = ctx.compound(name)
        if comp is None:
            continue
        w = folded_spin(comp.mol, spin)
        if w is None:
            if not any(a.GetAtomicNum() > 1 for a in comp.mol.GetAtoms()):
                skipped_no_heavy.append(name)
            continue
        s2 = parsers.s_squared(sp)
        schemes.add(used)
        panels.append((name, comp.mol, w, s2))
    if skipped_no_heavy:
        warn(f"spin_density: skipped all-hydrogen species ({', '.join(skipped_no_heavy)}) - "
             "no heavy atoms to fold spin onto")
    if not panels:
        return []          # no plottable open-shell molecule in this run; nothing to draw

    scheme_name = (
        "Löwdin" if schemes == {"Loewdin"}
        else ("Mulliken" if schemes == {"Mulliken"} else "Löwdin/Mulliken")
    )
    label_style = str(ctx.param("figures.panel_label_style", "upper"))
    fig = compose(panels, ctx.label, solvent,
                  f"{ctx.level_of_theory()}   |   dftfig {ctx.provenance['dftfig_version']}"
                  f"   |   config {ctx.provenance['config_sha']}",
                  scheme=scheme_name, label_style=label_style)
    try:
        return ctx.save(fig, NAME)
    finally:
        plt.close(fig)
