"""Figure rendering smoke tests.

Figures 2 and 13 place 3D panels rendered by PyMOL and need cube files from a real run;
figures 12 and 14 are drawn entirely by matplotlib and RDKit, so they can be rendered
from a checked-in results table on any machine. That is what is tested here: the figure
code runs end to end and writes a PNG with content in it. These are smoke tests - they
assert that a figure is produced, not what it looks like.

The molecule set (aniline, phenol) is the one in fixtures/descriptors.csv, so the table
and the structures refer to the same compounds, as they would after a real run.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import pytest

matplotlib.use("Agg")

from dftfig import figureapi                                          # noqa: E402
from dftfig import mlp as mlpmod                                      # noqa: E402
from dftfig import molecules as M                                     # noqa: E402
from dftfig import properties                                         # noqa: E402

#: Smallest plausible size for a real multi-panel PNG. A figure that fails to draw its
#: panels still writes a valid, nearly empty file of a few kB, so "exists" is not enough.
MIN_PNG_BYTES = 20_000


@pytest.fixture
def figure_project(make_cfg, fixtures, tmp_path):
    """A config, the molecule set and the resolved property table for the figures."""
    cfg = make_cfg(**{
        "molecules.definitions": {"ANIL": "Nc1ccccc1", "PHEN": "Oc1ccccc1"},
        "figures.formats": ["png"],       # the PDF of the same figure doubles the runtime
        "figures.dpi": 110,
        "figures.which": ["speciation", "mpo_metabolism"],
        "conformers.n_confs": 5,
    })
    specs = M.load_molecules(cfg)
    mols = {n: s.mol for n, s in specs.items()}
    rd = {n: mlpmod.rdkit_properties(m) for n, m in mols.items()}
    prop_df = properties.load_properties(cfg, rd, mols=mols)
    return cfg, specs, mols, prop_df


@pytest.fixture
def figure_ctx(figure_project, descriptors):
    """The contract object a figure is handed, built the way the pipeline builds it."""
    cfg, specs, _, prop_df = figure_project
    return figureapi.build_context(cfg, specs, descriptors, prop_df)


@pytest.fixture
def descriptors(fixtures) -> pd.DataFrame:
    return pd.read_csv(fixtures / "descriptors.csv")


def _assert_real_png(paths):
    assert len(paths) == 1
    png = Path(paths[0])
    assert png.suffix == ".png" and png.is_file()
    assert png.stat().st_size > MIN_PNG_BYTES, f"{png.name} is {png.stat().st_size} bytes"
    assert png.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
    import PIL.Image
    with PIL.Image.open(png) as im:
        assert im.width > 300 and im.height > 300
        # More than one colour: a figure that raised inside every panel would still
        # write a uniformly white image.
        assert len(im.convert("RGB").getcolors(maxcolors=1 << 20)) > 50


def test_fig12_renders_from_the_structures_and_the_property_table(figure_ctx):
    from dftfig.figures import speciation

    _assert_real_png(speciation.build(figure_ctx))


def test_fig14_renders_from_the_structures_and_the_property_table(figure_ctx):
    from dftfig.figures import mpo_metabolism

    _assert_real_png(mpo_metabolism.build(figure_ctx))


def test_fig12_shows_the_predicted_pka_of_each_compound(figure_project):
    """Aniline is a weak base and phenol a weak acid; the panel is built from those."""
    _, _, mols, prop_df = figure_project
    from dftfig import pka

    assert pka.predict(mols["PHEN"])["pKa_acidic"] == [10.0]
    assert pka.predict(mols["ANIL"])["pKa_basic"] == [4.6]


def test_the_figures_stage_writes_png_and_the_resolved_property_table(figure_project,
                                                                      descriptors):
    from dftfig import __main__ as cli

    cfg, specs, _, _ = figure_project
    made = cli.stage_figures(cfg, specs, descriptors)
    out = Path(cfg["execution"]["work_dir"]) / "figures"
    assert (out / "properties_resolved.csv").is_file()
    assert sorted(p.name for p in made) == ["mpo_metabolism.png", "speciation.png"]
    for p in made:
        assert Path(p).stat().st_size > MIN_PNG_BYTES


def test_an_unknown_format_is_not_silently_produced(figure_ctx):
    from dftfig.figures import mpo_metabolism

    assert all(Path(p).suffix == ".png" for p in mpo_metabolism.build(figure_ctx))


# -------------------------------------------------------------------- PyMOL-dependent
@pytest.mark.pymol
def test_pymol_renders_a_geometry_panel(make_cfg, fixtures, tmp_path):
    """Figure 2's row A: the 3D panel that needs a real PyMOL.

    Also covers the reason render.py checks for the output file rather than the exit
    code - a PyMOL launcher whose Python cannot import pymol exits 0 and renders nothing.
    """
    from dftfig import render

    cfg = make_cfg(**{"render.ray_trace": False, "render.width": 400,
                      "render.height": 300, "execution.resume": False})
    work = Path(cfg["execution"]["work_dir"]) / "ANIL" / "water"
    work.mkdir(parents=True)
    (work / "ANIL_water_opt.xyz").write_text((fixtures / "ANIL_start.xyz").read_text())

    png = render.render_geometry(cfg, "ANIL", "water")
    assert png is not None and png.is_file()
    assert png.stat().st_size > 2_000
    # The .pml is written next to the image so a panel can be re-rendered or edited.
    assert (work / "render_geom_ANIL.pml").is_file()


def test_speciation_captions_of_neighbouring_panels_do_not_overlap(make_cfg, descriptors,
                                                                   monkeypatch, tmp_path):
    """A compound with both acidic and basic pKa values has the longest caption.

    On one line it ran into the next panel's caption ("(predicted)acidic pKa ..."), seen on
    the pKasso case-study figure with four compounds. Measured on the rendered figure,
    because the text exists in the artist tree whether or not it overlaps.
    """
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    from dftfig.figures import speciation

    csv = tmp_path / "properties.csv"
    csv.write_text("molecule,pKa_acidic,pKa_basic\n"
                   "A1,12.8; 13.9; 14.0,7.8; 2.1; 1.0\nA2,12.0; 13.1; 13.9,2.6; 12.0; 1.1\n"
                   "A3,11.9; 13.3; 14.0,9.5; 3.2; 1.0\nA4,10.9; 12.2; 13.7,1.1; 3.4; 0.9\n")
    cfg = make_cfg(**{
        "molecules.definitions": {"A1": "Nc1ccccc1", "A2": "Oc1ccccc1",
                                  "A3": "Nc1ccccc1C", "A4": "Oc1ccccc1C"},
        "figures.formats": ["png"], "figures.dpi": 80, "figures.which": ["speciation"],
        "figures.pka_source": "csv", "figures.properties_csv": str(csv),
        "conformers.n_confs": 2,
    })
    specs = M.load_molecules(cfg)
    mols = {n: s.mol for n, s in specs.items()}
    rd = {n: mlpmod.rdkit_properties(m) for n, m in mols.items()}
    prop_df = properties.load_properties(cfg, rd, mols=mols)
    ctx = figureapi.build_context(cfg, specs, descriptors, prop_df)

    captured = {}
    real_save = type(ctx).save

    def grab(self, fig, stem):
        captured["fig"] = fig
        return real_save(self, fig, stem)

    monkeypatch.setattr(type(ctx), "save", grab)
    speciation.build(ctx)
    fig = captured["fig"]
    renderer = FigureCanvasAgg(fig).get_renderer()
    boxes = []
    for ax in fig.axes[:4]:                 # the four structure panels of row A
        for txt in ax.texts:
            if "K_a" in txt.get_text():
                boxes.append(txt.get_window_extent(renderer))
    assert len(boxes) == 4
    for a in range(4):
        for b in range(a + 1, 4):
            assert not boxes[a].overlaps(boxes[b]), f"captions {a} and {b} overlap"


#: logD(7.4) and TPSA of the three four-compound groups of the case study. Their labels
#: collided with a marker or with each other under the old fixed-offset placement.
LAYOUTS = {
    "heterocycles": [(-1.03, 61.82), (-0.80, 65.72), (-0.31, 68.01), (-0.08, 86.18)],
    "acids": [(-2.74, 63.60), (-1.04, 72.68), (1.35, 49.33), (0.07, 37.30)],
    "bases": [(-5.25, 91.49), (0.53, 41.49), (2.05, 32.34), (1.27, 16.13)],
}


@pytest.mark.parametrize("group", sorted(LAYOUTS))
def test_mpo_labels_overlap_neither_markers_nor_each_other(group, make_cfg, descriptors,
                                                           monkeypatch, tmp_path):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.text import Text

    from dftfig.figures import mpo_metabolism

    pts = LAYOUTS[group]
    names = ["A1", "A2", "A3", "A4"]
    csv = tmp_path / "properties.csv"
    csv.write_text("molecule,logD74,TPSA\n" + "\n".join(
        f"{n},{x},{y}" for n, (x, y) in zip(names, pts)) + "\n")
    cfg = make_cfg(**{
        "molecules.definitions": {"A1": "Nc1ccccc1", "A2": "Oc1ccccc1",
                                  "A3": "Nc1ccccc1C", "A4": "Oc1ccccc1C"},
        "figures.formats": ["png"], "figures.dpi": 80, "figures.which": ["mpo_metabolism"],
        "figures.pka_source": "csv", "figures.properties_csv": str(csv),
        "conformers.n_confs": 2,
    })
    specs = M.load_molecules(cfg)
    mols = {n: s.mol for n, s in specs.items()}
    rd = {n: mlpmod.rdkit_properties(m) for n, m in mols.items()}
    ctx = figureapi.build_context(cfg, specs, descriptors,
                                  properties.load_properties(cfg, rd, mols=mols))
    captured = {}
    real_save = type(ctx).save
    monkeypatch.setattr(type(ctx), "save",
                        lambda self, fig, stem: captured.update(fig=fig) or real_save(self, fig, stem))
    mpo_metabolism.build(ctx)
    fig = captured["fig"]
    r = FigureCanvasAgg(fig).get_renderer()
    axa = fig.axes[0]
    anns = [t for t in axa.texts if "MPO" in t.get_text()]
    for t in anns:
        t.update_positions(r)          # an annotation sits at the origin until positioned
    labels = [Text.get_window_extent(t, r) for t in anns]    # the text alone, not its leader
    assert len(labels) == 4
    inside = axa.get_window_extent(r)
    px_per_pt = fig.dpi / 72.0
    centres = axa.transData.transform(axa.collections[0].get_offsets())
    radius = (90.0 / np.pi) ** 0.5 * px_per_pt
    for a in range(4):
        assert inside.x0 <= labels[a].x0 and labels[a].x1 <= inside.x1, "label leaves the axes"
        assert inside.y0 <= labels[a].y0 and labels[a].y1 <= inside.y1, "label leaves the axes"
        for b in range(a + 1, 4):
            assert not labels[a].overlaps(labels[b]), f"labels {a} and {b} overlap"
        for cx, cy in centres:
            nx = min(max(cx, labels[a].x0), labels[a].x1)
            ny = min(max(cy, labels[a].y0), labels[a].y1)
            assert np.hypot(nx - cx, ny - cy) > radius, f"label {a} sits on a marker"


def _four_compound_ctx(make_cfg, descriptors, tmp_path, csv_text, **overrides):
    cfg = make_cfg(**{
        "molecules.definitions": {"A1": "Nc1ccccc1", "A2": "Oc1ccccc1",
                                  "A3": "Nc1ccccc1C", "A4": "Oc1ccccc1C"},
        "figures.formats": ["png"], "figures.dpi": 80, "figures.which": ["speciation"],
        "figures.pka_source": "csv", "conformers.n_confs": 2, **overrides,
    })
    csv = tmp_path / "properties.csv"
    csv.write_text(csv_text)
    cfg["figures"]["properties_csv"] = str(csv)
    specs = M.load_molecules(cfg)
    mols = {n: s.mol for n, s in specs.items()}
    rd = {n: mlpmod.rdkit_properties(m) for n, m in mols.items()}
    return figureapi.build_context(cfg, specs, descriptors,
                                   properties.load_properties(cfg, rd, mols=mols))


def _figure_texts(builder, ctx, monkeypatch):
    captured = {}
    real_save = type(ctx).save
    monkeypatch.setattr(type(ctx), "save",
                        lambda self, fig, stem: captured.update(fig=fig) or real_save(self, fig, stem))
    builder(ctx)
    fig = captured["fig"]
    return fig, [t.get_text() for t in fig.texts] + [t.get_text() for ax in fig.axes for t in ax.texts]


def test_limit_transitions_keeps_the_ionization_nearest_the_neutral_species():
    # acidic values rise with each further deprotonation, basic values fall with each protonation
    assert properties.limit_transitions([9.7, 7.8], [1.1, 3.5], 1) == ([7.8], [3.5])
    assert properties.limit_transitions([9.7, 7.8], [1.1, 3.5], 2) == ([7.8, 9.7], [1.1, 3.5])
    assert properties.limit_transitions([9.7, 7.8], [1.1, 3.5], 0) == ([7.8, 9.7], [1.1, 3.5])
    assert properties.limit_transitions([], [], 1) == ([], [])


def test_speciation_shows_only_the_primary_ionization_when_asked(make_cfg, descriptors,
                                                                monkeypatch, tmp_path):
    from dftfig.figures import speciation

    csv = ("molecule,pKa_acidic,pKa_basic\nA1,7.8; 9.7,1.1; 3.5\nA2,10.5; 10.9,\n"
           "A3,,2.0; 9.0\nA4,4.0,\n")
    ctx = _four_compound_ctx(make_cfg, descriptors, tmp_path, csv,
                             **{"figures.pka_max_transitions": 1})
    _, texts = _figure_texts(speciation.build, ctx, monkeypatch)
    joined = "\n".join(texts)
    assert "7.8" in joined and "9.7" not in joined      # second acidic value dropped
    assert "3.5" in joined and "1.1" not in joined      # lower basic value dropped
    assert "10.5" in joined and "10.9" not in joined
    assert "9.0" in joined and "2.0" not in joined
    assert "4 further model values" in joined


def test_speciation_shows_everything_by_default(make_cfg, descriptors, monkeypatch, tmp_path):
    from dftfig.figures import speciation

    ctx = _four_compound_ctx(make_cfg, descriptors, tmp_path,
                             "molecule,pKa_acidic,pKa_basic\nA1,7.8; 9.7,1.1; 3.5\nA2,10.5,\nA3,,2.0\nA4,4.0,\n")
    _, texts = _figure_texts(speciation.build, ctx, monkeypatch)
    joined = "\n".join(texts)
    assert "9.7" in joined and "1.1" in joined
    assert "further model value" not in joined


def test_permeability_legend_appears_only_with_permeability_data(make_cfg, descriptors,
                                                                  monkeypatch, tmp_path):
    from dftfig.figures import mpo_metabolism

    base = "molecule,logD74,TPSA{extra}\nA1,-1.0,60{p1}\nA2,0.5,45{p2}\nA3,1.5,80{p3}\nA4,2.5,30{p4}\n"
    without = base.format(extra="", p1="", p2="", p3="", p4="")
    with_papp = base.format(extra=",Papp_MDCK", p1=",2e-5", p2=",5e-5", p3=",1e-5", p4=",8e-5")
    for text, expect in ((without, False), (with_papp, True)):
        ctx = _four_compound_ctx(make_cfg, descriptors, tmp_path, text,
                                 **{"figures.which": ["mpo_metabolism"]})
        _, texts = _figure_texts(mpo_metabolism.build, ctx, monkeypatch)
        assert any("bubble area" in t for t in texts) is expect
