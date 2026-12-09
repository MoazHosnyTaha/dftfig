"""Tests for the dftfig PySide6 desktop GUI and theme subsystem."""
from __future__ import annotations

import builtins
import os
import sys
from pathlib import Path

import pytest

from dftfig import cli, params as P
from dftfig.gui import main as gui_main
from dftfig.gui import themes


def test_themes_dark_and_light_qss_build_cleanly():
    dark_qss = themes.build_qss("dark")
    light_qss = themes.build_qss("light")
    assert "#12161F" in dark_qss
    assert "#F4F6F9" in light_qss
    assert dark_qss != light_qss
    assert themes.get_palette("unknown")["name"] == "dark"


def test_cli_gui_help_works_without_importing_qt(capsys):
    rc = cli.main(["gui", "--help"])
    assert rc == 0
    out = capsys.readouterr().out
    assert "desktop GUI" in out


def test_gui_missing_pyside6_returns_friendly_error(monkeypatch, capsys):
    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name == "PySide6" or name.startswith("PySide6."):
            raise ImportError("No module named 'PySide6'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)
    rc = gui_main([])
    assert rc == 2
    out = capsys.readouterr().out
    assert "PySide6" in out
    assert "dftfig[gui]" in out


# ------------------------------------------------------------------ PySide6 offscreen tests
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


def _qapp():
    QtWidgets = pytest.importorskip("PySide6.QtWidgets")
    app = QtWidgets.QApplication.instance()
    if app is None:
        app = QtWidgets.QApplication(sys.argv[:1])
    return app


def test_main_window_pages_and_theme_toggle(tmp_path):
    _qapp()
    from dftfig.gui.main_window import DftfigMainWindow

    proj = tmp_path / "proj"
    proj.mkdir()
    win = DftfigMainWindow(project_dir=proj, theme_name="dark")
    try:
        assert win.theme_name == "dark"
        assert win._stack.count() == 7
        for i in range(7):
            win.switch_page(i)
            assert win._stack.currentIndex() == i

        win.toggle_theme()
        assert win.theme_name == "light"
        win.toggle_theme()
        assert win.theme_name == "dark"

        win.save_config()
        assert (proj / "config.yaml").is_file()
    finally:
        win.close()


def test_param_editor_has_all_params_and_live_gating():
    _qapp()
    from dftfig.gui.param_editor import ParamEditorWidget

    cfg = P.defaults()
    editor = ParamEditorWidget(cfg)
    assert len(editor._cards) == len(P.ALL_PARAMS) == 128

    # Test updating all 8 parameter kinds cleanly
    editor._cards["theory.functional"].set_value("wB97X-D4")
    editor._on_param_edited("theory.functional", "wB97X-D4")
    editor._cards["uvvis.enabled"].set_value(True)
    editor._on_param_edited("uvvis.enabled", True)
    editor._cards["uvvis.nroots"].set_value(25)
    editor._on_param_edited("uvvis.nroots", 25)
    editor._cards["conformers.prune_rms"].set_value(0.25)
    editor._on_param_edited("conformers.prune_rms", 0.25)
    editor._cards["molecules.only"].set_value("ETOH")
    editor._on_param_edited("molecules.only", "ETOH")
    editor._cards["molecules.sdf_dir"].set_value("ligands")
    editor._on_param_edited("molecules.sdf_dir", "ligands")
    editor._cards["solvation.solvents"].set_value(["water", "gas"])
    editor._on_param_edited("solvation.solvents", ["water", "gas"])
    editor._cards["molecules.definitions"].set_value({"ETOH": "CCO"})
    editor._on_param_edited("molecules.definitions", {"ETOH": "CCO"})

    out = editor.config()
    assert out["theory"]["functional"] == "wB97X-D4"
    assert out["uvvis"]["enabled"] is True
    assert out["uvvis"]["nroots"] == 25
    assert out["conformers"]["prune_rms"] == 0.25
    assert out["molecules"]["only"] == "ETOH"
    assert out["molecules"]["sdf_dir"] == "ligands"
    assert out["solvation"]["solvents"] == ["water", "gas"]
    assert out["molecules"]["definitions"] == {"ETOH": "CCO"}

    # Gating check: uvvis.nroots becomes relevant when uvvis.enabled is True
    assert editor._cards["uvvis.nroots"]._relevant is True
    editor._on_param_edited("uvvis.enabled", False)
    assert editor._cards["uvvis.nroots"]._relevant is False

    # Search filter check
    editor._search.setText("render.density_isovalue")
    assert editor._cards["render.density_isovalue"].matches("render.density_isovalue") is True
    assert editor._cards["theory.functional"].matches("render.density_isovalue") is False


def test_molecules_page_loads_and_adds_smiles(tmp_path):
    _qapp()
    from dftfig.gui.views import MoleculesPage

    proj = tmp_path / "mol_proj"
    (proj / "molecules").mkdir(parents=True)
    (proj / "molecules" / "initial.smi").write_text("CCO ETOH\n", encoding="utf-8")

    cfg = P.defaults()
    cfg["molecules"]["structure_source"] = "auto"
    cfg["molecules"]["sdf_dir"] = "molecules"

    page = MoleculesPage()
    page.set_context(cfg, proj, "dark")
    assert "ETOH" in page._cards

    ok_flag, _ = page.add_smiles_compound("MEAM", "CN")
    assert ok_flag is True
    assert "MEAM" in page._cards

    # Invalid SMILES must be rejected cleanly
    bad_flag, msg = page.add_smiles_compound("BAD", "not_a_smiles!!!")
    assert bad_flag is False
    assert "SMILES" in msg


def test_results_page_gallery_table_and_report(tmp_path):
    _qapp()
    from PIL import Image

    from dftfig import demo
    from dftfig.gui.views import ResultsPage

    dest = demo.unpack(tmp_path / "demo_proj")
    work = dest / "runs"
    (work / "figures").mkdir(parents=True, exist_ok=True)
    Image.new("RGB", (320, 200), (30, 80, 120)).save(work / "figures" / "frontier_orbitals.png")
    (work / "descriptors.csv").write_text(
        "molecule,solvent,homo_ev,warnings\nPHEN,water,-5.91,\nANIL,water,-5.42,sample\n",
        encoding="utf-8",
    )

    from dftfig import config as C
    cfg = C.load(str(dest / "config.yaml"))
    page = ResultsPage()
    page.set_context(cfg, Path(dest))

    assert len(page._fig_paths) == 1
    assert page._table.rowCount() == 2
    page._filter_table("ANIL")
    assert page._table.rowCount() == 1

    # Verify manifest (missing/unlisted details OK, must not raise)
    page._run_verify()
    assert "manifest.json" in page._verify_box.text() or "Verified" in page._verify_box.text()


def test_str_params_with_curated_choices_presets_and_custom_orca_keywords():
    _qapp()
    from dftfig import config as C
    from dftfig import wizard as W
    from dftfig.gui.param_editor import ParamEditorWidget

    cfg = P.defaults()
    editor = ParamEditorWidget(cfg)

    for key in ("nmr.functional", "nmr.basis", "theory.aux_basis"):
        card = editor._cards[key]
        assert hasattr(card, "_combo") and card._combo.isEditable()

    assert W._recommendation(P.ALL_PARAMS["nmr.functional"]) == "Same as property step"
    assert W._recommendation(P.ALL_PARAMS["nmr.basis"]) == "Same as property step"
    assert W._recommendation(P.ALL_PARAMS["theory.aux_basis"]) == "def2/J"

    # Curated presets available in dropdowns
    nmr_funcs = [editor._cards["nmr.functional"]._combo.itemData(i)
                 for i in range(editor._cards["nmr.functional"]._combo.count())]
    nmr_bases = [editor._cards["nmr.basis"]._combo.itemData(i)
                 for i in range(editor._cards["nmr.basis"]._combo.count())]
    aux_bases = [editor._cards["theory.aux_basis"]._combo.itemData(i)
                 for i in range(editor._cards["theory.aux_basis"]._combo.count())]
    assert {"", "PBE0", "B3LYP", "r2SCAN-3c"} <= set(nmr_funcs)
    assert {"", "pcSseg-2", "def2-TZVP", "6-311+G(2d,p)"} <= set(nmr_bases)
    assert {"def2/J", "def2/JK", "AutoAux"} <= set(aux_bases)

    # Selecting a curated option works
    card_f = editor._cards["nmr.functional"]
    card_f._combo.setCurrentIndex(card_f._combo.findData("PBE0"))
    card_b = editor._cards["nmr.basis"]
    card_b._combo.setCurrentIndex(card_b._combo.findData("pcSseg-2"))
    assert editor.config()["nmr"]["functional"] == "PBE0"
    assert editor.config()["nmr"]["basis"] == "pcSseg-2"

    # Typing a custom unlisted ORCA keyword works and passes config.validate
    card_f._combo.setCurrentIndex(-1)
    card_f._combo.setEditText("mPW1PW91")
    card_f._on_str_choice_changed()
    assert editor.config()["nmr"]["functional"] == "mPW1PW91"

    out = editor.config()
    out["molecules"]["structure_source"] = "smiles"
    out["molecules"]["definitions"] = {"ETOH": "CCO"}
    C.validate(out)


def test_can_launch_gui_respects_headless_and_flags(monkeypatch):
    import importlib.util

    from dftfig import gui

    monkeypatch.delenv("DFTFIG_NO_GUI", raising=False)
    monkeypatch.delenv("DFTFIG_NO_TUI", raising=False)
    monkeypatch.setenv("DISPLAY", ":0")
    monkeypatch.setattr(importlib.util, "find_spec", lambda name: object() if name == "PySide6" else None)
    assert gui.can_launch_gui() is True

    monkeypatch.setenv("DFTFIG_NO_GUI", "1")
    assert gui.can_launch_gui() is False
    monkeypatch.delenv("DFTFIG_NO_GUI", raising=False)

    monkeypatch.setenv("DFTFIG_NO_TUI", "1")
    assert gui.can_launch_gui() is False
    monkeypatch.delenv("DFTFIG_NO_TUI", raising=False)

    if sys.platform.startswith("linux"):
        monkeypatch.delenv("DISPLAY", raising=False)
        monkeypatch.delenv("WAYLAND_DISPLAY", raising=False)
        assert gui.can_launch_gui() is False
        monkeypatch.setenv("WAYLAND_DISPLAY", "wayland-0")
        assert gui.can_launch_gui() is True

    monkeypatch.setattr(importlib.util, "find_spec", lambda _name: None)
    assert gui.can_launch_gui() is False


def test_cli_no_args_is_gui_first_with_headless_fallback(monkeypatch, tmp_path):
    from dftfig import gui

    calls = []
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(gui, "can_launch_gui", lambda: True)
    monkeypatch.setattr(gui, "main", lambda args: calls.append(("gui", args)) or 0)
    monkeypatch.setattr(cli, "guided", lambda cfg_path: calls.append(("cli", cfg_path)) or 0)

    assert cli.main([]) == 0
    assert calls == [("gui", [])]

    calls.clear()
    monkeypatch.setattr(gui, "can_launch_gui", lambda: False)
    assert cli.main([]) == 0
    assert len(calls) == 1 and calls[0][0] == "cli"


def test_install_and_uninstall_desktop_entry(tmp_path):
    from dftfig.gui import install_desktop_entry

    apps = tmp_path / "applications"
    icons = tmp_path / "icons"
    assert install_desktop_entry(app_dir=apps, icon_dir=icons) == 0

    desktop = apps / "dftfig.desktop"
    icon = icons / "dftfig.svg"
    assert desktop.is_file()
    assert icon.is_file()
    txt = desktop.read_text(encoding="utf-8")
    assert "Terminal=false" in txt
    assert "-m dftfig.gui" in txt
    assert f"Icon={icon}" in txt

    assert install_desktop_entry(app_dir=apps, icon_dir=icons, uninstall=True) == 0
    assert not desktop.exists()
    assert not icon.exists()


def test_results_page_qvf_export_and_doctor_qvf_check(tmp_path, monkeypatch):
    _qapp()
    from dftfig import config as C
    from dftfig import demo, qvf_export
    from dftfig.gui.views import DoctorPage, ResultsPage
    from dftfig.gui.workers import gather_machine_info

    info = gather_machine_info(check_orca_version=False)
    qvf_rows = [p for p in info["packages"] if p["module"] == "qvf.writer"]
    assert len(qvf_rows) == 1
    assert qvf_rows[0]["required"] is False

    doc_page = DoctorPage()
    doc_page.update_info(info)
    modules_in_table = [
        doc_page._pkg_table.item(r, 1).text()
        for r in range(doc_page._pkg_table.rowCount())
    ]
    assert "qvf.writer" in modules_in_table

    dest = demo.unpack(tmp_path / "demo_qvf")
    cfg = C.load(str(dest / "config.yaml"))
    page = ResultsPage()
    page.set_context(cfg, Path(dest))
    assert hasattr(page, "_btn_qvf")

    # Missing qvf.writer path shows install hint inline
    def _missing_writer():
        raise qvf_export.QvfUnavailable(qvf_export.INSTALL_HINT)

    monkeypatch.setattr(qvf_export, "_writer", _missing_writer)
    page._btn_qvf.click()
    assert "vibe-qc/qvf" in page._verify_box.text()

    # Successful export path reports generated .qvf file inline
    monkeypatch.setattr(qvf_export, "_writer", lambda: object())

    def _fake_qvf_run(_cfg, molecule=None, outdir=None):
        out_path = Path(outdir)
        out_path.mkdir(parents=True, exist_ok=True)
        (out_path / "ANIL_water.qvf").write_bytes(b"QVF")
        return 0

    monkeypatch.setattr(qvf_export, "run", _fake_qvf_run)
    page._btn_qvf.click()
    txt = page._verify_box.text()
    assert "PASS" in txt
    assert "ANIL_water.qvf" in txt

    # Missing work_dir path reports clean guidance message
    cfg["execution"]["work_dir"] = str(tmp_path / "missing_runs")
    page.set_context(cfg, Path(dest))
    rc = page._run_qvf_export()
    assert rc == 1
    assert "does not exist yet" in page._verify_box.text()


def test_guide_page_sections_theme_and_settings_jump(tmp_path):
    _qapp()
    from dftfig.gui.guide_page import GUIDE_TABS, build_guide_html
    from dftfig.gui.main_window import DftfigMainWindow

    # Pure HTML builder renders all 5 sections cleanly for dark and light themes
    required_terms = {
        "mission": ("drug discovery", "HOMO", "LUMO", "Fukui", "CNS MPO"),
        "workflow": ("Dashboard", "Diagnostics", "Molecules", "Settings", "Run Pipeline", "Results"),
        "functional": ("theory.functional", "property.functional_sp", "wB97X-D4", "r2SCAN-3c",
                       "B3LYP D3BJ", "M062X", "revDSD-PBEP86-D4/2021"),
        "dispersion": ("theory.dispersion", "D3BJ", "D4", "none", "Never Double-Count Dispersion"),
        "basis": ("theory.basis_opt", "property.basis_sp", "theory.aux_basis", "def2-SVP",
                  "def2-TZVP", "ma-def2-TZVP", "pcSseg-2", "6-311++G(d,p)"),
    }
    for sec_id, _lbl in GUIDE_TABS:
        dark_html = build_guide_html(sec_id, "dark")
        light_html = build_guide_html(sec_id, "light")
        assert "#21293A" in dark_html
        assert "#FFFFFF" in light_html
        assert dark_html != light_html
        for term in required_terms[sec_id]:
            assert term.lower() in dark_html.lower()

    proj = tmp_path / "guide_proj"
    proj.mkdir()
    win = DftfigMainWindow(project_dir=proj, theme_name="dark")
    try:
        win.switch_page(6)
        assert win._stack.currentWidget() is win.guide_page
        assert win.guide_page._tabs.count() == 5

        assert win.guide_page.select_tab("functional") is True
        assert win.guide_page.find_in_current("wB97X-D4") is True

        # Jumping directly from GuidePage to Settings parameter groups works cleanly
        win.guide_page.openSettingsGroupRequested.emit("theory")
        assert win._stack.currentIndex() == 2
        assert win.settings_page.editor._group_list.currentRow() == 2

        win.guide_page.openSettingsGroupRequested.emit("property")
        assert win._stack.currentIndex() == 2
        assert win.settings_page.editor._group_list.currentRow() == 4
    finally:
        win._dirty = False
        win.close()


def test_doctor_page_install_missing_buttons_and_recheck(monkeypatch):
    _qapp()
    from PySide6 import QtWidgets

    from dftfig.gui.views import DoctorPage

    doc_page = DoctorPage()
    info = {
        "orca": "/opt/orca/orca",
        "orca_version": "6.1.0",
        "pymol": "/opt/pymol/bin/pymol",
        "cpu_count": 8,
        "ram_gb": 16.0,
        "morfeus_ok": False,
        "morfeus_why": "morfeus-ml is not installed",
        "pkasso_ok": False,
        "pkasso_why": "pKasso is not installed.",
        "python": sys.executable,
        "packages": [
            {"module": "rdkit", "label": "RDKit", "required": True,
             "pip_spec": "rdkit>=2022.09", "ok": True, "version": "2025.03"},
            {"module": "morfeus", "label": "MORFEUS (3D steric descriptors)", "required": False,
             "pip_spec": "morfeus-ml>=0.7", "ok": False, "version": ""},
            {"module": "docx", "label": "python-docx (.docx reports)", "required": False,
             "pip_spec": "python-docx>=1.0", "ok": False, "version": ""},
            {"module": "qvf.writer", "label": "qvf (.qvf 3D archives)", "required": False,
             "pip_spec": "git+https://github.com/vibe-qc/qvf#subdirectory=python",
             "ok": False, "version": ""},
        ],
    }

    doc_page.update_info(info)
    assert doc_page._pkg_table.columnCount() == 5
    assert doc_page._pkg_table.cellWidget(0, 4) is None
    docx_btn = doc_page._pkg_table.cellWidget(2, 4)
    assert isinstance(docx_btn, QtWidgets.QPushButton)
    assert doc_page._install_morf_btn.isVisibleTo(doc_page) is True
    assert doc_page._install_pkasso_btn.isVisibleTo(doc_page) is True
    assert doc_page._install_all_btn.isEnabled() is True
    assert doc_page._install_all_btn.text() == "Install Missing (4)"

    dispatched: list[list[tuple[str, list[str]]]] = []
    rechecks: list[int] = []
    doc_page.recheckRequested.connect(lambda: rechecks.append(1))

    def _fake_install_tasks(tasks):
        dispatched.append(list(tasks))
        doc_page._installer.logLine.emit("Installing...")
        doc_page._installer.finishedInstall.emit(True, "Done")

    monkeypatch.setattr(doc_page._installer, "install_tasks", _fake_install_tasks)

    # Row Install button triggers single package pip install + recheck
    docx_btn.click()
    assert dispatched[0] == [("python-docx (.docx reports)", ["-m", "pip", "install", "python-docx>=1.0"])]
    assert "Installing..." in doc_page._install_log.toPlainText()
    assert len(rechecks) == 1

    # Top "Install Missing (4)" button batches missing pip specs + pKasso
    doc_page._install_all_btn.click()
    batch = dispatched[1]
    assert batch[0][1][:3] == ["-m", "pip", "install"]
    assert set(batch[0][1][3:]) == {
        "morfeus-ml>=0.7",
        "python-docx>=1.0",
        "git+https://github.com/vibe-qc/qvf#subdirectory=python",
    }
    assert batch[1] == ("pKasso", ["-m", "dftfig.cli", "install-pkasso"])
    assert len(rechecks) == 2

    # Once everything is installed, buttons disable/hide cleanly
    info["morfeus_ok"] = True
    info["morfeus_why"] = "MORFEUS present"
    info["pkasso_ok"] = True
    info["pkasso_why"] = "pKasso 0.6.5"
    for p in info["packages"]:
        p["ok"] = True
        p["version"] = "installed"
    doc_page.update_info(info)
    assert doc_page._install_all_btn.isEnabled() is False
    assert doc_page._install_all_btn.text() == "All Packages Installed"
    assert doc_page._install_morf_btn.isVisibleTo(doc_page) is False
    assert doc_page._install_pkasso_btn.isVisibleTo(doc_page) is False
