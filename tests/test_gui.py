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
    # dftfig is not on PyPI, so the hint names the package itself, not the `dftfig[gui]` extra.
    assert 'pip install "PySide6>=6.6"' in out
    assert "dftfig[gui]" not in out


# ------------------------------------------------------------------ PySide6 offscreen tests
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


def _qapp():
    QtWidgets = pytest.importorskip("PySide6.QtWidgets")
    app = QtWidgets.QApplication.instance()
    if app is None:
        app = QtWidgets.QApplication(sys.argv[:1])
    return app


@pytest.fixture(scope="session", autouse=True)
def _qt_session_cleanup():
    """Close lingering offscreen widgets and flush DeferredDelete before QApplication exits."""
    yield
    try:
        from PySide6 import QtCore, QtWidgets
    except ImportError:
        return
    app = QtWidgets.QApplication.instance()
    if app is None:
        return
    import gc

    for w in list(app.topLevelWidgets()):
        try:
            if hasattr(w, "_dirty"):
                w._dirty = False
            if hasattr(w, "wait_for_tasks"):
                w.wait_for_tasks(2000)
            w.close()
            w.deleteLater()
        except RuntimeError:
            pass
    app.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)
    app.processEvents()
    gc.collect()
    app.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)
    app.processEvents()


def test_main_window_pages_and_theme_toggle(tmp_path):
    _qapp()
    from dftfig.gui.main_window import DftfigMainWindow

    proj = tmp_path / "proj"
    proj.mkdir()
    win = DftfigMainWindow(project_dir=proj, theme_name="dark")
    try:
        assert win.theme_name == "dark"
        assert win.minimumSize().height() <= 720
        assert win._stack.count() == 6
        for i in range(6):
            win.switch_page(i)
            assert win._stack.currentIndex() == i

        win.open_guide()
        assert win._stack.currentIndex() == 5
        assert win.tools_page._tabs.currentWidget() is win.guide_page
        win.open_diagnostics()
        assert win.tools_page._tabs.currentWidget() is win.doctor_page

        win.toggle_theme()
        assert win.theme_name == "light"
        win.toggle_theme()
        assert win.theme_name == "dark"

        win.save_config()
        assert (proj / "config.yaml").is_file()
    finally:
        win._dirty = False
        win.wait_for_tasks()
        win.close()


def test_param_editor_has_all_params_and_live_gating():
    _qapp()
    from dftfig.gui.param_editor import ParamEditorWidget

    cfg = P.defaults()
    editor = ParamEditorWidget(cfg)
    assert len(editor._cards) == len(P.ALL_PARAMS) == 147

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
    page.wait_for_tasks()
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


def test_install_and_uninstall_desktop_entry(tmp_path, monkeypatch):
    import stat
    import subprocess

    from dftfig import gui
    from dftfig.gui import install_desktop_entry

    apps = tmp_path / "applications"
    icons = tmp_path / "icons"
    desk = tmp_path / "Desktop"

    gio_calls: list[list[str]] = []
    real_run = subprocess.run

    def _spy_run(cmd, *args, **kwargs):
        if cmd and Path(str(cmd[0])).name == "gio":
            gio_calls.append([str(c) for c in cmd])
            return subprocess.CompletedProcess(cmd, 0, "", "")
        if cmd and Path(str(cmd[0])).name in ("update-desktop-database", "gtk-update-icon-cache"):
            return subprocess.CompletedProcess(cmd, 0, "", "")
        return real_run(cmd, *args, **kwargs)

    monkeypatch.setattr(subprocess, "run", _spy_run)
    monkeypatch.setattr(gui.shutil, "which", lambda name: f"/usr/bin/{name}" if name == "gio" else None)

    assert install_desktop_entry(
        app_dir=apps, icon_dir=icons, desktop_dir=desk, desktop_shortcut=True
    ) == 0

    desktop = apps / "dftfig.desktop"
    desk_shortcut = desk / "dftfig.desktop"
    icon = icons / "dftfig.svg"
    assert desktop.is_file()
    assert desk_shortcut.is_file()
    assert icon.is_file()
    assert "<svg" in icon.read_text(encoding="utf-8")

    # Executable permissions + GNOME trust mark
    assert stat.S_IMODE(desktop.stat().st_mode) & 0o111
    assert stat.S_IMODE(desk_shortcut.stat().st_mode) & 0o111
    assert gio_calls == [["/usr/bin/gio", "set", str(desk_shortcut), "metadata::trusted", "true"]]

    txt = desktop.read_text(encoding="utf-8")
    assert "Terminal=false" in txt
    assert "StartupWMClass=dftfig" in txt
    assert f"Icon={icon}" in txt
    # Environment-safe absolute Exec= points either to sibling `dft` or `sys.executable -m dftfig.gui`
    exec_line = next(ln for ln in txt.splitlines() if ln.startswith("Exec="))
    assert ('" gui' in exec_line) or ('-m dftfig.gui' in exec_line)
    assert Path(exec_line.split('"')[1]).is_absolute()

    # CLI flags `--help`, `--desktop`, `--uninstall` route cleanly
    assert cli.main(["install-desktop", "--help"]) == 0
    routed: list[tuple[bool, bool]] = []
    monkeypatch.setattr(
        gui,
        "install_desktop_entry",
        lambda *, desktop_shortcut=False, uninstall=False, **_kw: routed.append((desktop_shortcut, uninstall)) or 0,
    )
    assert cli.main(["install-desktop", "--desktop"]) == 0
    assert cli.main(["install-desktop", "--uninstall"]) == 0
    assert routed == [(True, False), (False, True)]

    # Uninstall removes app-menu entry, icon, and Desktop shortcut
    assert install_desktop_entry(
        app_dir=apps, icon_dir=icons, desktop_dir=desk, desktop_shortcut=True, uninstall=True
    ) == 0
    assert not desktop.exists()
    assert not desk_shortcut.exists()
    assert not icon.exists()

    # DoctorPage one-click Install Desktop Icon runs asynchronously off UI thread
    _qapp()
    from dftfig.gui.views import DoctorPage

    doc = DoctorPage()
    routed.clear()
    doc.install_desktop_icon()
    doc.wait_for_tasks()
    assert routed == [(True, False)]
    assert "PASS" in doc._desktop_status_lbl.text()

    # GUI env bootstrap prepends active env bin directory to PATH
    env_bin = str(Path(os.path.abspath(sys.executable)).parent)
    monkeypatch.setenv("PATH", "/usr/bin:/bin")
    gui._bootstrap_gui_environment()
    assert env_bin in os.environ["PATH"].split(os.pathsep)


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
    page.wait_for_tasks()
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
        win.open_guide()
        assert win._stack.currentWidget() is win.tools_page
        assert win.tools_page._tabs.currentWidget() is win.guide_page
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
        win.wait_for_tasks()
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


def _write_test_qvf_archive(path: Path) -> None:
    """Create a valid self-contained .qvf zip archive for offline 3D viewer tests."""
    import json
    import zipfile

    import numpy as np

    nx, ny, nz = 12, 12, 12
    xs = np.linspace(-3.0, 3.0, nx, dtype=np.float32)
    xx, yy, zz = np.meshgrid(xs, xs, xs, indexing="ij")
    # Orbital dipole-like lobe along z so both + and - lobes exist
    orb = (zz * np.exp(-0.5 * (xx ** 2 + yy ** 2 + zz ** 2))).astype("<f4")
    # Gaussian density peaking at origin
    dens = np.exp(-0.6 * (xx ** 2 + yy ** 2 + zz ** 2)).astype("<f4")
    # Electrostatic potential varying along x
    pot = (0.15 * xx * np.exp(-0.2 * (xx ** 2 + yy ** 2 + zz ** 2))).astype("<f4")

    grid_meta = json.dumps({
        "origin": [-3.0, -3.0, -3.0],
        "voxel_vectors": [[6.0 / (nx - 1), 0.0, 0.0],
                          [0.0, 6.0 / (ny - 1), 0.0],
                          [0.0, 0.0, 6.0 / (nz - 1)]],
        "shape": [nx, ny, nz],
    }).encode("utf-8")

    st = json.dumps({
        "atoms": [
            {"symbol": "O", "position": [0.0, 0.0, 0.11], "atomic_number": 8},
            {"symbol": "H", "position": [0.76, 0.0, -0.46], "atomic_number": 1},
            {"symbol": "H", "position": [-0.76, 0.0, -0.46], "atomic_number": 1},
        ],
        "pbc": [False, False, False],
    }).encode("utf-8")
    bd = json.dumps({"pairs": [{"i": 0, "j": 1, "order": 1.0}, {"i": 0, "j": 2, "order": 1.0}]}).encode("utf-8")
    vib_meta = json.dumps({
        "frequencies": [1645.2, 3655.1],
        "ir_intensities": [71.0, 22.0],
        "symbols": ["O", "H", "H"],
        "atom_masses_amu": [16.0, 1.0, 1.0],
        "n_modes": 2,
    }).encode("utf-8")

    disp = np.zeros((2, 3, 3), dtype="<f8")
    disp[0, 1, 0] = 0.25
    disp[0, 2, 0] = -0.25
    hirsh = np.array([-0.34, 0.17, 0.17], dtype="<f8")
    f0 = np.array([0.52, 0.24, 0.24], dtype="<f8")

    manifest = {
        "qvf_version": 1,
        "byte_order": "little",
        "source": {"program": "dftfig", "version": "1.0.0", "calculation": "H2O_water"},
        "provenance": {"functional": "wB97X-D4", "basis": "def2-TZVP",
                       "solvent": "water", "solvation_model": "SMD", "scf_energy_eh": -76.4321},
        "dipole_moment": {"total_debye": 1.85},
        "sections": [
            {"id": "structure", "kind": "structure",
             "members": {"structure": {"path": "structure/structure.json", "format": "json"}}},
            {"id": "bonds", "kind": "bonds",
             "members": {"bonds": {"path": "bonds/connectivity.json", "format": "json"}}},
            {"id": "atom_properties", "kind": "atom_properties", "members": {
                "hirshfeld_charge": {"path": "atom_properties/hirshfeld.bin", "format": "binary",
                                     "dtype": "float64", "shape": [3]},
                "fukui_zero": {"path": "atom_properties/fukui0.bin", "format": "binary",
                               "dtype": "float64", "shape": [3]},
            }},
            {"id": "vibrations", "kind": "vibrations", "members": {
                "metadata": {"path": "vibrations/metadata.json", "format": "json"},
                "displacements": {"path": "vibrations/disp.bin", "format": "binary",
                                  "dtype": "float64", "shape": [2, 3, 3]},
            }},
            {"id": "orb", "kind": "volume.orbital", "label": "HOMO", "members": {
                "grid": {"path": "volumes/orb_grid.json", "format": "json"},
                "data": {"path": "volumes/orb.dat", "format": "binary", "dtype": "float32", "shape": [nx, ny, nz]},
            }},
            {"id": "dens", "kind": "volume.density", "label": "Electron density", "members": {
                "grid": {"path": "volumes/dens_grid.json", "format": "json"},
                "data": {"path": "volumes/dens.dat", "format": "binary", "dtype": "float32", "shape": [nx, ny, nz]},
            }},
            {"id": "pot", "kind": "volume.potential", "label": "Electrostatic potential", "members": {
                "grid": {"path": "volumes/pot_grid.json", "format": "json"},
                "data": {"path": "volumes/pot.dat", "format": "binary", "dtype": "float32", "shape": [nx, ny, nz]},
            }},
        ],
    }

    path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("manifest.json", json.dumps(manifest).encode("utf-8"))
        zf.writestr("structure/structure.json", st)
        zf.writestr("bonds/connectivity.json", bd)
        zf.writestr("vibrations/metadata.json", vib_meta)
        zf.writestr("vibrations/disp.bin", disp.tobytes())
        zf.writestr("atom_properties/hirshfeld.bin", hirsh.tobytes())
        zf.writestr("atom_properties/fukui0.bin", f0.tobytes())
        zf.writestr("volumes/orb_grid.json", grid_meta)
        zf.writestr("volumes/orb.dat", orb.tobytes())
        zf.writestr("volumes/dens_grid.json", grid_meta)
        zf.writestr("volumes/dens.dat", dens.tobytes())
        zf.writestr("volumes/pot_grid.json", grid_meta)
        zf.writestr("volumes/pot.dat", pot.tobytes())


def test_qvf_3d_viewer_loads_archive_surfaces_vibrations_and_auto_opens(tmp_path, monkeypatch):
    _qapp()
    from PySide6 import QtCore

    from dftfig import config as C
    from dftfig import demo, qvf_export
    from dftfig.gui.qvf_viewer import extract_isosurface, load_qvf_archive
    from dftfig.gui.views import ResultsPage

    qvf_file = tmp_path / "H2O_water.qvf"
    _write_test_qvf_archive(qvf_file)

    data = load_qvf_archive(qvf_file)
    assert data.calculation == "H2O_water"
    assert len(data.symbols) == 3
    assert len(data.bonds) == 2
    assert "hirshfeld_charge" in data.atom_properties
    assert len(data.frequencies) == 2
    assert len(data.volumes) == 3

    # Verify Marching Tetrahedra mesh extraction on HOMO + MEP
    homo_grid = data.volumes["volume.orbital:HOMO"]
    dens_grid = data.volumes["volume.density:Electron density"]
    pot_grid = data.volumes["volume.potential:Electrostatic potential"]
    m_orb = extract_isosurface(homo_grid, 0.05)
    m_mep = extract_isosurface(dens_grid, 0.05, color_grid=pot_grid)
    assert m_orb is not None and len(m_orb.tris) > 0
    assert m_mep is not None and len(m_mep.tris) > 0 and m_mep.scalar_range is not None

    # ResultsPage exposes dedicated 3D icon button + 3D icon tab and auto-opens on QVF export
    dest = demo.unpack(tmp_path / "demo_3d")
    cfg = C.load(str(dest / "config.yaml"))
    page = ResultsPage()
    page.set_context(cfg, Path(dest))

    assert not page._btn_3d_viewer.icon().isNull()
    assert not page._tabs.tabIcon(page._qvf_tab_idx).isNull()
    assert page._tabs.tabText(page._qvf_tab_idx) == "3D QVF Viewer"

    monkeypatch.setattr(qvf_export, "_writer", lambda: object())

    def _fake_export(_cfg, molecule=None, outdir=None):
        _write_test_qvf_archive(Path(outdir) / "H2O_water.qvf")
        return 0

    monkeypatch.setattr(qvf_export, "run", _fake_export)
    rc = page._run_qvf_export()
    page.wait_for_tasks()
    assert rc == 0
    assert page._tabs.currentWidget() is page.qvf_viewer
    assert "H2O_water" in page.qvf_viewer._info_box.text()

    # Exercise surface switch, atom coloring, vibration vectors, theme toggle, and offscreen grab
    mep_idx = page.qvf_viewer._surf_combo.findText("MEP", QtCore.Qt.MatchFlag.MatchContains)
    assert mep_idx >= 0
    page.qvf_viewer._surf_combo.setCurrentIndex(mep_idx)
    charge_idx = page.qvf_viewer._color_combo.findData("hirshfeld_charge")
    assert charge_idx >= 0
    page.qvf_viewer._color_combo.setCurrentIndex(charge_idx)
    page.qvf_viewer._mode_combo.setCurrentIndex(1)
    page.qvf_viewer._vec_chk.setChecked(True)
    page.qvf_viewer.canvas.advance_phase(0.5)
    page.set_theme("light")
    pix = page.qvf_viewer.canvas.grab()
    assert not pix.isNull() and pix.width() >= 460
    page.qvf_viewer.stop_animation()


def test_qvf_surface_smoothness_control_and_taubin_fairing(tmp_path):
    _qapp()
    import numpy as np

    from dftfig.gui.qvf_viewer import QvfViewerWidget, extract_isosurface, load_qvf_archive

    qvf_file = tmp_path / "H2O_water.qvf"
    _write_test_qvf_archive(qvf_file)
    data = load_qvf_archive(qvf_file)
    dens_grid = data.volumes["volume.density:Electron density"]

    m_raw = extract_isosurface(dens_grid, 0.25, smoothness=0)
    m_smooth = extract_isosurface(dens_grid, 0.25, smoothness=75)
    m_ultra = extract_isosurface(dens_grid, 0.25, smoothness=100)
    assert m_raw is not None and m_smooth is not None and m_ultra is not None
    assert np.isfinite(m_smooth.tris).all() and np.isfinite(m_smooth.normals).all()
    assert np.isfinite(m_ultra.tris).all() and np.isfinite(m_ultra.normals).all()

    # 81..100% Ultra smoothness trilinearly upsamples the 12^3 grid for finer curved surfaces
    assert len(m_ultra.tris) > len(m_raw.tris)

    # On a spherical Gaussian density centered at 0, Taubin fairing reduces radial roughness
    # while preserving the physical mean radius (shrink-free)
    r_raw = np.linalg.norm(m_raw.tris.reshape(-1, 3), axis=1)
    r_smooth = np.linalg.norm(m_smooth.tris.reshape(-1, 3), axis=1)
    assert r_smooth.std() < r_raw.std()
    assert abs(float(r_smooth.mean()) - float(r_raw.mean())) < 0.06

    viewer = QvfViewerWidget(theme_name="dark")
    assert viewer._smooth_slider.value() == 75
    assert viewer.load_archive(qvf_file) is True

    viewer._smooth_slider.setValue(0)
    assert viewer._smooth_lbl.text() == "Smoothness: 0%"
    viewer._smooth_slider.setValue(95)
    assert viewer._smooth_lbl.text() == "Smoothness: 95%"
    pix = viewer.canvas.grab()
    assert not pix.isNull()
    viewer.stop_animation()


def test_param_editor_int_kvlist_coercion_headers_and_config_sha_parity():
    _qapp()
    from PySide6 import QtWidgets

    from dftfig import provenance
    from dftfig.gui.param_editor import ParamEditorWidget

    cfg = P.defaults()
    editor = ParamEditorWidget(cfg)

    def headers(key):
        tbl = editor._cards[key]._kv_table
        return [tbl.horizontalHeaderItem(c).text() for c in range(tbl.columnCount())]

    assert headers("molecules.definitions") == ["Molecule", "SMILES"]
    assert headers("molecules.charges") == ["Molecule", "Charge (int)"]
    assert headers("molecules.multiplicities") == ["Molecule", "Multiplicity (2S+1)"]
    assert headers("figures.labels") == ["Molecule", "Display Label"]

    # Charges: intermediate "-", "+", "", invalid "abc" are handled gracefully and omitted;
    # valid integer "-1" coerces to int and hashes identically to hand-written YAML.
    c_card = editor._cards["molecules.charges"]
    c_card._add_kv_row()
    c_card._kv_table.item(0, 0).setText("Acetate")
    assert editor.config()["molecules"]["charges"] == {}
    for bad_txt in ("-", "+", "abc", "1.5"):
        c_card._kv_table.item(0, 1).setText(bad_txt)
        assert editor.config()["molecules"]["charges"] == {}
        assert c_card._kv_table.item(0, 1).text() == bad_txt
    c_card._kv_table.item(0, 1).setText("-1")
    assert editor.config()["molecules"]["charges"] == {"Acetate": -1}
    assert isinstance(editor.config()["molecules"]["charges"]["Acetate"], int)

    # Multiplicities: reject <= 0, coerce valid "3" to int, and match hand-written YAML config_sha.
    m_card = editor._cards["molecules.multiplicities"]
    m_card._add_kv_row()
    m_card._kv_table.item(0, 0).setText("O2")
    m_card._kv_table.item(0, 1).setText("0")
    assert editor.config()["molecules"]["multiplicities"] == {}
    m_card._kv_table.item(0, 1).setText("3")
    assert editor.config()["molecules"]["multiplicities"] == {"O2": 3}
    assert isinstance(editor.config()["molecules"]["multiplicities"]["O2"], int)

    yaml_cfg = P.defaults()
    yaml_cfg["molecules"]["charges"] = {"Acetate": -1}
    yaml_cfg["molecules"]["multiplicities"] = {"O2": 3}
    assert provenance.config_sha(editor.config()) == provenance.config_sha(yaml_cfg)

    # Non-int kvlist (definitions) stays str.
    d_card = editor._cards["molecules.definitions"]
    d_card._add_kv_row()
    d_card._kv_table.item(0, 0).setText("ETOH")
    d_card._kv_table.item(0, 1).setText("CCO")
    assert editor.config()["molecules"]["definitions"] == {"ETOH": "CCO"}
    assert isinstance(d_card._kv_table, QtWidgets.QTableWidget)


def test_qvf_viewer_transition_metal_bonds_and_open_shell_spin_density(tmp_path):
    _qapp()
    import json
    import zipfile

    import numpy as np
    from PySide6 import QtCore

    from dftfig.gui.qvf_viewer import (
        _COV_RADII,
        _CPK_COLORS,
        QvfViewerWidget,
        _infer_bonds,
    )

    # Standard 3d/4d/5d transition metals are covered in covalent radii & CPK colors.
    for el in ("TI", "V", "CR", "MN", "FE", "CO", "NI", "CU", "ZN",
               "MO", "RU", "RH", "PD", "AG", "W", "IR", "PT", "AU"):
        assert el in _COV_RADII and el in _CPK_COLORS

    # Cisplatin Pt(NH3)2Cl2 without explicit bonds: Pt-Cl (2.32 A) and Pt-N (2.05 A) must bond.
    pt_syms = ["Pt", "Cl", "Cl", "N", "N"]
    pt_pos = np.array([
        [0.0, 0.0, 0.0],
        [2.32, 0.0, 0.0],
        [0.0, 2.32, 0.0],
        [-2.05, 0.0, 0.0],
        [0.0, -2.05, 0.0],
    ], dtype=np.float64)
    pt_pairs = {(i, j) for i, j, _ in _infer_bonds(pt_syms, pt_pos)}
    assert {(0, 1), (0, 2), (0, 3), (0, 4)} <= pt_pairs

    # CuCl2 (2.15 A) and Pd(PH3)2 (2.30 A) infer metal-ligand bonds cleanly.
    cu_pairs = {(i, j) for i, j, _ in _infer_bonds(["Cu", "Cl", "Cl"], np.array([
        [0.0, 0.0, 0.0], [2.15, 0.0, 0.0], [-2.15, 0.0, 0.0],
    ]))}
    assert cu_pairs == {(0, 1), (0, 2)}
    pd_pairs = {(i, j) for i, j, _ in _infer_bonds(["Pd", "P", "P"], np.array([
        [0.0, 0.0, 0.0], [2.30, 0.0, 0.0], [-2.30, 0.0, 0.0],
    ]))}
    assert pd_pairs == {(0, 1), (0, 2)}

    # Open-shell gas-phase archive with volume.spin, alpha-SOMO, and QVF-canonical scf_energy dict.
    nx, ny, nz = 10, 10, 10
    xs = np.linspace(-2.5, 2.5, nx, dtype=np.float32)
    xx, yy, zz = np.meshgrid(xs, xs, xs, indexing="ij")
    somo = (zz * np.exp(-0.5 * (xx ** 2 + yy ** 2 + zz ** 2))).astype("<f4")
    spin = (0.05 * xx * np.exp(-0.4 * (xx ** 2 + yy ** 2 + zz ** 2))).astype("<f4")
    grid_meta = json.dumps({
        "origin": [-2.5, -2.5, -2.5],
        "voxel_vectors": [[5.0 / (nx - 1), 0.0, 0.0],
                          [0.0, 5.0 / (ny - 1), 0.0],
                          [0.0, 0.0, 5.0 / (nz - 1)]],
        "shape": [nx, ny, nz],
    }).encode("utf-8")
    st = json.dumps({
        "atoms": [
            {"symbol": "Cu", "position": [0.0, 0.0, 0.0], "atomic_number": 29},
            {"symbol": "Cl", "position": [2.15, 0.0, 0.0], "atomic_number": 17},
            {"symbol": "Cl", "position": [-2.15, 0.0, 0.0], "atomic_number": 17},
        ],
        "pbc": [False, False, False],
    }).encode("utf-8")
    manifest = {
        "qvf_version": 1,
        "byte_order": "little",
        "source": {"program": "dftfig", "version": "1.2.0", "calculation": "CuCl2_gas"},
        "provenance": {
            "functional": "wB97X-D4",
            "basis": "def2-TZVP",
            "solvent": "gas",
            "multiplicity": 2,
            "scf_energy": {"value": -2560.123456, "units": "hartree"},
        },
        "sections": [
            {"id": "structure", "kind": "structure",
             "members": {"structure": {"path": "structure/structure.json", "format": "json"}}},
            {"id": "orb", "kind": "volume.orbital", "label": "α-SOMO", "members": {
                "grid": {"path": "volumes/orb_grid.json", "format": "json"},
                "data": {"path": "volumes/orb.dat", "format": "binary", "dtype": "float32", "shape": [nx, ny, nz]},
            }},
            {"id": "spin", "kind": "volume.spin", "label": "Spin density", "members": {
                "grid": {"path": "volumes/spin_grid.json", "format": "json"},
                "data": {"path": "volumes/spin.dat", "format": "binary", "dtype": "float32", "shape": [nx, ny, nz]},
            }},
        ],
    }
    qvf_path = tmp_path / "CuCl2_gas.qvf"
    with zipfile.ZipFile(qvf_path, "w") as zf:
        zf.writestr("manifest.json", json.dumps(manifest).encode("utf-8"))
        zf.writestr("structure/structure.json", st)
        zf.writestr("volumes/orb_grid.json", grid_meta)
        zf.writestr("volumes/orb.dat", somo.tobytes())
        zf.writestr("volumes/spin_grid.json", grid_meta)
        zf.writestr("volumes/spin.dat", spin.tobytes())

    viewer = QvfViewerWidget(theme_name="dark")
    assert viewer.load_archive(qvf_path) is True
    assert len(viewer._data.bonds) == 2
    assert "α-SOMO" in viewer._surf_combo.currentText()
    assert "in the gas phase" in viewer._info_box.text()
    assert "SCF Energy: -2560.123456 Eh" in viewer._info_box.text()

    spin_idx = viewer._surf_combo.findText("Spin Density", QtCore.Qt.MatchFlag.MatchContains)
    assert spin_idx >= 0
    viewer._surf_combo.setCurrentIndex(spin_idx)
    assert viewer._iso_slider.value() == 4
    assert len(viewer.canvas._meshes) == 2
    pix = viewer.canvas.grab()
    assert not pix.isNull()
    viewer.stop_animation()


def test_gui_nullable_float_protonation_ph_matches_yaml_config_sha():
    _qapp()
    from dftfig import provenance
    from dftfig.gui.param_editor import ParamEditorWidget

    cfg = P.defaults()
    base_sha = provenance.config_sha(cfg)
    editor = ParamEditorWidget(cfg)
    card = editor._cards["molecules.protonation_ph"]

    # Default is disabled (None) -> spinbox disabled, config_sha matches default
    assert card._null_chk is not None and not card._null_chk.isChecked()
    assert not card._dspin.isEnabled()
    assert editor.config()["molecules"]["protonation_ph"] is None
    assert provenance.config_sha(editor.config()) == base_sha

    # Enable checkbox -> emits 7.4, matching hand-written YAML config_sha
    card._null_chk.setChecked(True)
    assert card._dspin.isEnabled()
    assert editor.config()["molecules"]["protonation_ph"] == 7.4
    yaml_cfg = P.defaults()
    yaml_cfg["molecules"]["protonation_ph"] = 7.4
    assert provenance.config_sha(editor.config()) == provenance.config_sha(yaml_cfg)

    # Adjust value to 5.5 -> updates config cleanly
    card._dspin.setValue(5.5)
    assert editor.config()["molecules"]["protonation_ph"] == 5.5

    # Disable checkbox again -> returns to None and restores base_sha
    card._null_chk.setChecked(False)
    assert editor.config()["molecules"]["protonation_ph"] is None
    assert provenance.config_sha(editor.config()) == base_sha


def test_workflow_presets_apply_valid_configs_and_preserve_project_paths():
    _qapp()
    from dftfig import config as C
    from dftfig import orca_io
    from dftfig.gui.presets import (
        PRESERVED_KEYS,
        WORKFLOW_PRESETS,
        active_preset_id,
        apply_workflow_preset,
    )
    from dftfig.gui.views import WorkflowPage

    base = P.defaults()
    base["molecules"]["structure_source"] = "smiles"
    base["molecules"]["definitions"] = {"Ibuprofen": "CC(C)Cc1ccc(C(C)C(=O)O)cc1"}
    base["molecules"]["only"] = "Ibuprofen"
    base["molecules"]["charges"] = {"Custom": -1}
    base["molecules"]["multiplicities"] = {"Rad": 2}
    base["execution"]["work_dir"] = "custom_runs"
    base["execution"]["orca_path"] = "/opt/orca/orca"
    base["execution"]["nprocs"] = 1
    base["execution"]["maxcore_mb"] = 1500
    base["render"]["pymol_path"] = "/opt/pymol/bin/pymol"

    assert len(WORKFLOW_PRESETS) == 7
    for preset in WORKFLOW_PRESETS:
        out = apply_workflow_preset(base, preset.id)
        C.validate(out)
        assert active_preset_id(out) == preset.id
        for key in PRESERVED_KEYS:
            if key in preset.overrides:
                continue
            assert C.get(out, key) == C.get(base, key), f"{preset.id} clobbered {key}"

    # Guardrail #4: Preset 4 (charge_prep) wires property.population=RESP alongside export.charges
    chg_cfg = apply_workflow_preset(base, "charge_prep")
    assert chg_cfg["property"]["enabled"] is True
    assert chg_cfg["property"]["population"] == "RESP"
    assert chg_cfg["export"]["charges"] is True
    assert chg_cfg["export"]["charge_scheme"] == "RESP"
    assert chg_cfg["export"]["symmetry_average"] is True
    assert chg_cfg["export"]["formats"] == ["mol2", "pqr", "sdf"]
    assert "RESP" in orca_io.KEYWORD_POPULATIONS

    # WorkflowPage preset click + one-click Undo restores previous config
    page = WorkflowPage()
    page._cfg = base
    emitted: list[dict] = []
    page.configChanged.connect(emitted.append)

    page.apply_preset("physiological_ph")
    assert emitted[-1]["molecules"]["protonation_ph"] == 7.4
    assert page._undo_banner.isVisibleTo(page) is True

    page._undo_btn.click()
    assert emitted[-1]["molecules"]["protonation_ph"] is None
    assert page._undo_banner.isVisibleTo(page) is False


def test_param_editor_basic_advanced_toggle_diff_badge_and_reset():
    _qapp()
    from dftfig import provenance
    from dftfig.gui.param_editor import ParamEditorWidget

    cfg = P.defaults()
    base_sha = provenance.config_sha(cfg)
    editor = ParamEditorWidget(cfg)

    # Default mode is Basic: advanced params hidden, basic params visible
    assert editor._btn_basic.isChecked() is True
    assert editor._cards["theory.stability_check"].isHidden() is True
    assert editor._cards["theory.functional"].isHidden() is False

    # Guardrail #2: searching in Basic mode still finds & shows matching Advanced parameters
    editor._search.setText("theory.stability_check")
    assert editor._cards["theory.stability_check"].isHidden() is False
    editor._search.clear()
    assert editor._cards["theory.stability_check"].isHidden() is True

    # Switching to All reveals advanced parameters
    editor.set_advanced_visible(True)
    assert editor._cards["theory.stability_check"].isHidden() is False

    # Editing a parameter sets Modified state, updates Modified(1) counter, and Reset restores default
    card = editor._cards["theory.functional"]
    card.set_value("r2SCAN-3c")
    editor._on_param_edited("theory.functional", "r2SCAN-3c")
    assert card.is_modified is True
    assert editor.modified_count() == 1
    assert "Modified (1)" in editor._btn_modified.text()

    editor._btn_modified.setChecked(True)
    assert card.isHidden() is False
    assert editor._cards["theory.grid"].isHidden() is True

    card._reset_btn.click()
    assert card.is_modified is False
    assert editor.modified_count() == 0
    assert provenance.config_sha(editor.config()) == base_sha


def test_molecules_page_live_protonation_ph_preview(tmp_path):
    _qapp()
    import time

    from dftfig.gui.views import MoleculesPage
    from dftfig.gui.workers import WorkerTracker

    proj = tmp_path / "ph_proj"
    proj.mkdir()
    cfg = P.defaults()
    cfg["molecules"]["structure_source"] = "smiles"
    cfg["molecules"]["definitions"] = {
        "Ibuprofen": "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
        "Lidocaine": "CCN(CC)CC(=O)Nc1c(C)cccc1C",
    }
    cfg["figures"]["pka_source"] = "builtin"

    page = MoleculesPage()
    page.set_context(cfg, proj, "dark")
    assert page._cards["Ibuprofen"].spec.charge == 0
    assert page._cards["Lidocaine"].spec.charge == 0

    # Enable protonation at pH 7.4 -> async worker runs off UI thread (Guardrail #1)
    page._ph_chk.setChecked(True)
    page.wait_for_tasks()
    assert page._cards["Ibuprofen"].spec.charge == -1
    assert page._cards["Ibuprofen"].spec.protonation_changed is True
    assert page._cards["Lidocaine"].spec.charge == 1
    assert page._cards["Lidocaine"].spec.protonation_changed is True
    assert "2 shifted" in page._ph_summary.text()

    # Changing spinbox starts debounce timer; editingFinished commits immediately
    page._ph_spin.setValue(2.0)
    assert page._ph_timer.isActive() is True
    page._ph_spin.editingFinished.emit()
    page.wait_for_tasks()
    assert page._cards["Ibuprofen"].spec.charge == 0
    assert page._cards["Lidocaine"].spec.charge == 1

    # Guardrail #1/#3: WorkerTracker drops superseded stale responses cleanly
    tracker = WorkerTracker(page)
    delivered: list[str] = []
    tracker.launch(lambda: (time.sleep(0.08), "stale")[1], lambda _ok, val, _e: delivered.append(str(val)), key="k")
    tracker.launch(lambda: "fresh", lambda _ok, val, _e: delivered.append(str(val)), key="k")
    tracker.wait_all()
    assert delivered == ["fresh"]
    assert tracker.has_running() is False


def test_run_page_preflight_strain_gating_and_searchable_log(tmp_path):
    _qapp()
    from dftfig.gui.views import RunPage
    from dftfig.gui.workers import PipelineRunner

    cfg = P.defaults()
    cfg["molecules"]["structure_source"] = "smiles"
    cfg["molecules"]["definitions"] = {"ETOH": "CCO"}
    cfg["strain"]["enabled"] = False

    runner = PipelineRunner()
    page = RunPage(runner)
    page.set_context(cfg, tmp_path / "config.yaml", tmp_path)
    assert page._stage_badges["strain"].text() == "Disabled"

    cfg["strain"]["enabled"] = True
    cfg["molecules"]["structure_source"] = "auto"
    page.set_context(cfg, tmp_path / "config.yaml", tmp_path)
    assert page._stage_badges["strain"].text() == "Pending"
    assert "ORCA Jobs:" in page._preflight_lbl.text()

    # Resume checkbox emits configChanged cleanly
    emitted: list[dict] = []
    page.configChanged.connect(emitted.append)
    page._resume_chk.setChecked(False)
    assert emitted[-1]["execution"]["resume"] is False

    # Searchable live log filters non-destructively
    for line in ("=== [opt] started ===", "OK ETOH converged", "WARN slow SCF", "=== done ==="):
        page._append_log(line)
    assert len(page._raw_log_lines) == 4
    page._log_filter.setText("warn")
    assert page._console.toPlainText().strip() == "WARN slow SCF"
    page._log_filter.clear()
    assert "OK ETOH converged" in page._console.toPlainText()
    assert "WARN slow SCF" in page._console.toPlainText()


def test_results_workspace_medchem_tables_and_async_charge_export(tmp_path):
    _qapp()
    from dftfig import provenance
    from dftfig.gui.views import DoctorPage, ResultsPage

    proj = tmp_path / "res_proj"
    work = proj / "runs"
    (work / "ETOH" / "water").mkdir(parents=True)

    # Minimal valid completed ORCA SP output for ethanol (9 atoms: C2H6O)
    sp_text = (
        "CARTESIAN COORDINATES (ANGSTROEM)\n"
        "---------------------------------\n"
        "  C     0.000000    0.000000    0.000000\n"
        "  C     1.520000    0.000000    0.000000\n"
        "  O     2.050000    1.300000    0.000000\n"
        "  H    -0.380000    1.020000    0.000000\n"
        "  H    -0.380000   -0.510000    0.880000\n"
        "  H    -0.380000   -0.510000   -0.880000\n"
        "  H     1.900000   -0.510000    0.880000\n"
        "  H     1.900000   -0.510000   -0.880000\n"
        "  H     3.010000    1.280000    0.000000\n"
        "\n"
        "------------------\n"
        "HIRSHFELD ANALYSIS\n"
        "------------------\n"
        "Total integrated alpha density = 13.0\n"
        "Total integrated beta density  = 13.0\n"
        "  ATOM     CHARGE      SPIN\n"
        "   0 C   -0.080123   0.000000\n"
        "   1 C    0.045456   0.000000\n"
        "   2 O   -0.290789   0.000000\n"
        "   3 H    0.032000   0.000000\n"
        "   4 H    0.033000   0.000000\n"
        "   5 H    0.031000   0.000000\n"
        "   6 H    0.029000   0.000000\n"
        "   7 H    0.030000   0.000000\n"
        "   8 H    0.170456   0.000000\n"
        "\n"
        "****ORCA TERMINATED NORMALLY****\n"
    )
    (work / "ETOH" / "water" / "ETOH_water_sp.out").write_text(sp_text, encoding="utf-8")

    # Populate all 4 MedChem CSV datasets
    (work / "descriptors.csv").write_text(
        "molecule,solvent,esp_vs_max_kcal,max_omega_plus_eV,warnings\n"
        "ETOH,water,32.4,0.42,\n"
        "ACRL,water,24.1,1.85,check\n",
        encoding="utf-8",
    )
    (work / "pose_strain.csv").write_text(
        "molecule,medium,delta_e_strain_kcal,heavy_atom_rmsd_A,pose_strain_class\n"
        "ETOH,water,1.25,0.22,low\n"
        "ACRL,water,6.40,1.18,high\n",
        encoding="utf-8",
    )
    (work / "atom_descriptors.csv").write_text(
        "molecule,atom_index,element,omega_plus_eV,sigma_hole_max_kcal\n"
        "ETOH,1,C,0.12,\n"
        "BrPh,7,Br,0.25,22.4\n",
        encoding="utf-8",
    )
    (work / "nmr_environments.csv").write_text(
        "molecule,solvent,element,shift_ppm\nETOH,water,H,3.62\nETOH,water,C,58.1\n",
        encoding="utf-8",
    )

    cfg = P.defaults()
    cfg["molecules"]["structure_source"] = "smiles"
    cfg["molecules"]["definitions"] = {"ETOH": "CCO"}
    cfg["solvation"]["solvents"] = ["water"]
    cfg["execution"]["work_dir"] = str(work)
    provenance.write(cfg)

    page = ResultsPage(theme_name="dark")
    page.set_context(cfg, proj)

    assert page.tables.descriptors_table.rowCount() == 2
    assert page.tables.strain_table.rowCount() == 2
    assert page.tables.atoms_table.rowCount() == 2
    assert page.tables.nmr_table.rowCount() == 2

    # Switch to Pose Strain & Light theme cleanly
    page.tables.select_dataset("strain")
    page.set_theme("light")
    page.tables.filter_active("high")
    assert page.tables.strain_table.rowCount() == 1

    # One-click async partial-charge export (.mol2 / .pqr / .sdf)
    page._btn_export_charges.click()
    page.wait_for_tasks()
    assert "PASS" in page._charge_status.text()
    assert (work / "charges" / "ETOH_water.mol2").is_file()
    assert (work / "charges" / "ETOH_water.pqr").is_file()
    assert (work / "charges" / "ETOH_water.sdf").is_file()
    assert (work / "charges" / "charges_summary.csv").is_file()

    # DoctorPage active-project manifest verification card runs async & verifies manifest
    doc = DoctorPage(theme_name="light")
    doc.set_project_context(cfg, proj)
    doc.verify_project_manifest()
    doc.wait_for_tasks()
    assert doc._manifest_badge.text() in ("VERIFIED", "NOTICE")
    assert provenance.config_sha(cfg) in doc._manifest_detail.text()


# ============================================================ v1.2.1 GUI audit regressions
def test_v121_corrupt_config_preserved_and_deep_merge_handles_none(tmp_path, monkeypatch):
    """B4: Unloadable config.yaml is never silently overwritten on Save/Run; deep_merge treats None section as {}."""
    from dftfig import config as C

    merged = C.deep_merge(P.defaults(), {"nmr": None, "theory": {"functional": "PBE0"}})
    assert isinstance(merged["nmr"], dict) and merged["nmr"]["enabled"] is False
    assert merged["theory"]["functional"] == "PBE0"

    _qapp()
    from PySide6 import QtWidgets
    from dftfig.gui.main_window import DftfigMainWindow
    proj = tmp_path / "broken_proj"
    proj.mkdir()
    bad_cfg = proj / "config.yaml"
    original_text = "theory:\n  functional: [unterminated\n"
    bad_cfg.write_text(original_text, encoding="utf-8")

    crit_calls: list[str] = []
    monkeypatch.setattr(
        QtWidgets.QMessageBox, "critical",
        lambda *args, **kwargs: (crit_calls.append(str(args[1])), QtWidgets.QMessageBox.StandardButton.Ok)[1],
    )

    win = DftfigMainWindow(config_path=bad_cfg, project_dir=proj, theme_name="dark")
    try:
        win.wait_for_tasks()
        assert win._config_load_error is not None
        assert win._cfg_error_banner.isVisibleTo(win) is True
        # Both Save and Run._ensure_saved MUST refuse and preserve the original file intact!
        assert win.save_config() is False
        assert win.run_page._ensure_saved() is False
        assert bad_cfg.read_text(encoding="utf-8") == original_text
        assert len(crit_calls) >= 2
    finally:
        win._dirty = False
        win.close()


def test_v121_presets_preserve_charge_spin_and_ph_keys():
    """B5: PRESERVED_KEYS retains charge_mode, charge, multiplicity_mode, multiplicity, and protonation_ph."""
    from dftfig.gui.presets import PRESERVED_KEYS, apply_workflow_preset

    for key in (
        "molecules.charge_mode",
        "molecules.charge",
        "molecules.multiplicity_mode",
        "molecules.multiplicity",
        "molecules.protonation_ph",
    ):
        assert key in PRESERVED_KEYS

    cfg = P.defaults()
    cfg["molecules"]["charge_mode"] = "fixed"
    cfg["molecules"]["charge"] = -1
    cfg["molecules"]["multiplicity_mode"] = "fixed"
    cfg["molecules"]["multiplicity"] = 3
    cfg["molecules"]["protonation_ph"] = 6.8

    # Presets that do not explicitly override protonation_ph preserve all five keys
    out = apply_workflow_preset(cfg, "pose_strain")
    assert out["molecules"]["charge_mode"] == "fixed"
    assert out["molecules"]["charge"] == -1
    assert out["molecules"]["multiplicity_mode"] == "fixed"
    assert out["molecules"]["multiplicity"] == 3
    assert out["molecules"]["protonation_ph"] == 6.8

    # Preset that intentionally overrides protonation_ph still sets 7.4 while preserving charge/spin
    out_ph = apply_workflow_preset(cfg, "physiological_ph")
    assert out_ph["molecules"]["protonation_ph"] == 7.4
    assert out_ph["molecules"]["charge_mode"] == "fixed"
    assert out_ph["molecules"]["charge"] == -1
    assert out_ph["molecules"]["multiplicity_mode"] == "fixed"
    assert out_ph["molecules"]["multiplicity"] == 3


def test_v121_close_event_refuses_when_worker_running_and_waits_runner(tmp_path, monkeypatch):
    """B1 + B12 + Guard 2: closeEvent calls wait_stopped() on PipelineRunner and ignores close if QThread is alive."""
    _qapp()
    from PySide6 import QtGui, QtWidgets
    from dftfig.gui.main_window import DftfigMainWindow

    proj = tmp_path / "close_proj"
    proj.mkdir()
    win = DftfigMainWindow(project_dir=proj, theme_name="dark")
    try:
        win.wait_for_tasks()
        win._dirty = False

        # Simulate active PipelineRunner -> Yes -> stop() + wait_stopped() called
        stopped_calls: list[str] = []
        monkeypatch.setattr(win._runner, "is_running", lambda: True)
        monkeypatch.setattr(win._runner, "stop", lambda: stopped_calls.append("stop"))
        monkeypatch.setattr(win._runner, "wait_stopped", lambda timeout_ms=5000: (stopped_calls.append("wait"), True)[1])
        monkeypatch.setattr(
            QtWidgets.QMessageBox, "question",
            lambda *args, **kwargs: QtWidgets.QMessageBox.StandardButton.Yes,
        )

        # Also simulate a background QThread still alive after grace timeout -> warning + event.ignore()
        warn_calls: list[str] = []
        monkeypatch.setattr(win, "has_running_tasks", lambda: True)
        monkeypatch.setattr(
            QtWidgets.QMessageBox, "warning",
            lambda *args, **kwargs: (warn_calls.append(str(args[1])), QtWidgets.QMessageBox.StandardButton.Ok)[1],
        )

        ev = QtGui.QCloseEvent()
        win.closeEvent(ev)
        assert stopped_calls == ["stop", "wait"]
        assert len(warn_calls) == 1
        assert ev.isAccepted() is False

        # Once worker finishes, closeEvent accepts cleanly
        monkeypatch.setattr(win, "has_running_tasks", lambda: False)
        monkeypatch.setattr(win._runner, "is_running", lambda: False)
        ev2 = QtGui.QCloseEvent()
        win.closeEvent(ev2)
        assert ev2.isAccepted() is True
    finally:
        win._dirty = False


def test_v121_gui_medium_fixes_debounce_undo_qvf_launcher_and_merged_csv(tmp_path, monkeypatch):
    """M13, M14, M15, M16, M17: pH debounce, dirty/undo sync, QVF lock, non-root launcher, merged NMR CSV export."""
    _qapp()
    import copy
    import csv
    import os
    from PySide6 import QtWidgets
    from dftfig.gui import install_desktop_entry, safe_default_project_dir
    from dftfig.gui.main_window import DftfigMainWindow
    from dftfig.gui.results_tables import MedChemTablesWidget

    proj = tmp_path / "m_proj"
    proj.mkdir()

    # M16: filesystem root `/` redirects to safe writable home path & desktop entry includes Path=
    if os.name == "posix":
        safe_dir = safe_default_project_dir(Path("/"))
        assert safe_dir != Path("/")
        assert safe_dir.is_relative_to(Path.home())
    apps_dir = tmp_path / "apps"
    icons_dir = tmp_path / "icons"
    assert install_desktop_entry(app_dir=apps_dir, icon_dir=icons_dir) == 0
    desktop_txt = (apps_dir / "dftfig.desktop").read_text(encoding="utf-8")
    assert f"Path={Path.home()}" in desktop_txt

    # M17: MedChemTablesWidget.write_active_csv writes ALL merged NMR rows (implicit + microsolv + convergence)
    work = proj / "runs"
    work.mkdir()
    (work / "nmr_environments.csv").write_text(
        "molecule,medium,element,shift_ppm\nEtOH,dmso,H,3.44\n", encoding="utf-8"
    )
    (work / "nmr_environments_microsolv.csv").write_text(
        "molecule,medium,element,shift_ppm\nEtOH,dmso,H,4.35\n", encoding="utf-8"
    )
    (work / "cluster_opt_microsolv.csv").write_text(
        "molecule,solvent,converged,state\nEtOH,dmso,True,converged\n", encoding="utf-8"
    )
    tbl = MedChemTablesWidget(theme_name="dark")
    tbl.load_directory(work, project_dir=proj)
    tbl.select_dataset("nmr")
    exported = tmp_path / "merged_nmr.csv"
    n_rows = tbl.write_active_csv(exported)
    assert n_rows == 3
    with exported.open(encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    assert len(rows) == 4  # header + 3 merged rows across all 3 CSVs
    assert rows[0][0] == "dataset"

    # M13, M14, M15 inside MainWindow
    win = DftfigMainWindow(project_dir=proj, theme_name="dark")
    try:
        win.wait_for_tasks()

        # M13: pH-only edit from Parameters page debounces via _ext_ph_timer instead of firing immediately
        reload_calls: list[int] = []
        monkeypatch.setattr(win.molecules_page, "reload_molecules", lambda: reload_calls.append(1))
        cfg2 = copy.deepcopy(win._cfg)
        cfg2["molecules"]["protonation_ph"] = 7.4
        win.molecules_page.set_context(cfg2, proj, "dark", force_reload=False)
        assert win.molecules_page._ext_ph_timer.isActive() is True
        assert reload_calls == []
        win.molecules_page._ext_ph_timer.stop()

        # M14: Applying preset shows Undo banner; manual edit from another page clears Undo banner;
        #      RunPage._ensure_saved() clears _dirty pill!
        win.workflow_page.apply_preset("pose_strain")
        assert win.workflow_page._undo_banner.isVisibleTo(win.workflow_page) is True
        assert win._dirty is True
        # Simulate manual edit arriving from settings page
        win.settings_page.configChanged.emit(copy.deepcopy(win._cfg))
        assert win.workflow_page._undo_banner.isVisibleTo(win.workflow_page) is False
        assert win.run_page._ensure_saved() is True
        assert win._dirty is False
        assert win._dirty_pill.isVisibleTo(win) is False

        # M15: _run_qvf_export disables both _btn_qvf and _btn_3d_viewer and guards concurrent launches
        launched: list[int] = []
        monkeypatch.setattr(
            win.results_page._workers, "launch",
            lambda fn, on_done, key=None: launched.append(1),
        )
        from dftfig import qvf_export
        monkeypatch.setattr(qvf_export, "_writer", lambda: object())
        win.results_page._run_qvf_export(work / "qvf")
        assert win.results_page._qvf_running is True
        assert win.results_page._btn_qvf.isEnabled() is False
        assert win.results_page._btn_3d_viewer.isEnabled() is False
        # Second rapid click is ignored while running
        win.results_page._open_3d_viewer()
        assert len(launched) == 1
        win.results_page._qvf_running = False
    finally:
        win._dirty = False
        monkeypatch.setattr(
            QtWidgets.QMessageBox, "question",
            lambda *args, **kwargs: QtWidgets.QMessageBox.StandardButton.Discard,
        )
        win.close()


def test_v121_gui_low_fixes_min_size_lightbox_clamp_and_qvf_debounce_lru(tmp_path, monkeypatch):
    """L11 & L12: 960x600 min size, Lightbox <=90% screen clamp, QVF slider debounce & 24-entry LRU cache."""
    _qapp()
    from PIL import Image
    from PySide6 import QtCore, QtGui, QtWidgets
    from dftfig.gui.main_window import DftfigMainWindow
    from dftfig.gui.qvf_viewer import QvfViewerWidget, SurfaceMesh
    from dftfig.gui.widgets import FigureLightboxDialog

    # L11: DftfigMainWindow minimum size fits 1280x720 cleanly
    proj = tmp_path / "l11_proj"
    proj.mkdir()
    win = DftfigMainWindow(project_dir=proj, theme_name="dark")
    try:
        win.wait_for_tasks()
        assert win.minimumWidth() <= 960
        assert win.minimumHeight() <= 600
    finally:
        win._dirty = False
        win.close()

    # L11: FigureLightboxDialog clamps to <=90% of availableGeometry
    img_p = tmp_path / "fig.png"
    Image.new("RGB", (200, 150), "white").save(img_p)

    class _SmallScreen:
        def availableGeometry(self):
            return QtCore.QRect(0, 0, 800, 600)

    monkeypatch.setattr(FigureLightboxDialog, "screen", lambda self: _SmallScreen())
    monkeypatch.setattr(QtGui.QGuiApplication, "primaryScreen", staticmethod(lambda: _SmallScreen()))
    dlg = FigureLightboxDialog([img_p])
    assert dlg.width() <= int(800 * 0.90)
    assert dlg.height() <= int(600 * 0.90)
    dlg.close()

    # L12: QvfViewerWidget slider debounces via _surf_debounce, rebuilds immediately on sliderReleased,
    #      and caps _mesh_cache at _MESH_CACHE_MAX (24) entries via LRU eviction.
    viewer = QvfViewerWidget(theme_name="dark")
    rebuilds: list[int] = []
    monkeypatch.setattr(viewer, "_rebuild_surface", lambda: rebuilds.append(1))
    viewer._iso_slider.setValue(45)
    assert viewer._surf_debounce.isActive() is True
    assert rebuilds == []
    viewer._iso_slider.sliderReleased.emit()
    assert viewer._surf_debounce.isActive() is False
    assert len(rebuilds) == 1

    # Verify LRU eviction cap (24 entries)
    import numpy as np
    from dftfig.gui.qvf_viewer import QvfData
    viewer._data = QvfData(
        path=tmp_path / "dummy.qvf",
        calculation="dummy",
        program="dftfig",
        version="1.2.1",
        provenance={},
        dipole_debye=None,
        symbols=["H"],
        atomic_numbers=[1],
        positions_ang=np.zeros((1, 3)),
        bonds=[],
    )
    dummy_mesh = SurfaceMesh(
        label="dummy",
        tris=np.zeros((0, 3, 3), dtype=np.float32),
        normals=np.zeros((0, 3), dtype=np.float32),
        colors=np.zeros((0, 3), dtype=np.uint8),
        opacity=0.5,
    )
    for k in range(30):
        key = ("none", round(0.001 * (k + 1), 4), 0.55, 75)
        viewer._mesh_cache[key] = [dummy_mesh]
        viewer._mesh_cache.move_to_end(key)
        while len(viewer._mesh_cache) > viewer._MESH_CACHE_MAX:
            viewer._mesh_cache.popitem(last=False)
    assert len(viewer._mesh_cache) == 24
    # Calling _build_meshes_for with a new key keeps cache <= 24
    viewer._build_meshes_for("dens|missing", 0.050, 0.55, 75)
    assert len(viewer._mesh_cache) <= 24
    viewer.stop_animation()
    viewer.close()
    assert QtWidgets.QApplication.instance() is not None


