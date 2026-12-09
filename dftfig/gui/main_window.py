"""Main PySide6 window shell tying navigation, project lifecycle, theme switching, and all 7 pages."""
from __future__ import annotations

import copy
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets

from .. import __version__
from .. import cli as CLI
from .. import config as C
from .. import params as P
from .themes import build_qss
from .views import (
    DashboardPage,
    DoctorPage,
    GuidePage,
    MoleculesPage,
    ResultsPage,
    RunPage,
    SettingsPage,
)
from .workers import DoctorWorker, PipelineRunner


class DftfigMainWindow(QtWidgets.QMainWindow):
    """Main desktop window for dftfig."""

    def __init__(self, config_path: Path | None = None,
                 project_dir: Path | None = None,
                 theme_name: str | None = None,
                 parent=None) -> None:
        super().__init__(parent)
        self._settings = QtCore.QSettings("dftfig", "desktop")
        saved_theme = str(self._settings.value("theme", "dark"))
        self._theme = theme_name if theme_name in ("dark", "light") else (
            saved_theme if saved_theme in ("dark", "light") else "dark"
        )

        self._project_dir = (project_dir or (config_path.parent if config_path else Path.cwd())).resolve()
        self._cfg_path = (config_path or (self._project_dir / "config.yaml")).resolve()
        self._dirty = False
        self._cfg = self._load_or_default_cfg(self._cfg_path)
        self._runner = PipelineRunner(self)
        self._doctor_thread: DoctorWorker | None = None

        self.setWindowTitle(f"dftfig v{__version__} — Automated DFT & Publication Figure Studio")
        icon_file = Path(__file__).with_name("icon.svg")
        if icon_file.is_file():
            self.setWindowIcon(QtGui.QIcon(str(icon_file)))
        self.setMinimumSize(1160, 740)
        self.resize(1380, 860)

        self._build_ui()
        self.apply_theme(self._theme)
        self._sync_all_pages()
        self._start_doctor_check()

    def _load_or_default_cfg(self, path: Path) -> dict:
        if path.is_file():
            try:
                return C.load(str(path))
            except Exception:
                pass
        cfg = P.defaults()
        cfg["molecules"]["structure_source"] = "auto"
        return cfg

    def _build_ui(self) -> None:
        root = QtWidgets.QWidget()
        root_lay = QtWidgets.QVBoxLayout(root)
        root_lay.setContentsMargins(0, 0, 0, 0)
        root_lay.setSpacing(0)

        # Top header bar
        topbar = QtWidgets.QFrame()
        topbar.setObjectName("TopBar")
        topbar.setFixedHeight(58)
        tb = QtWidgets.QHBoxLayout(topbar)
        tb.setContentsMargins(18, 8, 18, 8)
        tb.setSpacing(10)

        brand = QtWidgets.QLabel("dftfig")
        brand.setObjectName("BrandTitle")
        ver = QtWidgets.QLabel(f"v{__version__}  |  ORCA DFT & Figure Studio")
        ver.setObjectName("BrandSub")
        tb.addWidget(brand)
        tb.addWidget(ver)
        tb.addStretch(1)

        self._proj_chip = QtWidgets.QLabel()
        self._proj_chip.setProperty("badge", "accent")
        tb.addWidget(self._proj_chip)

        self._dirty_pill = QtWidgets.QLabel("Unsaved changes")
        self._dirty_pill.setProperty("badge", "warn")
        self._dirty_pill.setVisible(False)
        tb.addWidget(self._dirty_pill)

        open_btn = QtWidgets.QPushButton("Open Project...")
        open_btn.setShortcut(QtGui.QKeySequence.StandardKey.Open)
        open_btn.clicked.connect(self._open_project_dialog)
        tb.addWidget(open_btn)

        self._save_btn = QtWidgets.QPushButton("Save Config")
        self._save_btn.setProperty("kind", "primary")
        self._save_btn.setShortcut(QtGui.QKeySequence.StandardKey.Save)
        self._save_btn.clicked.connect(self.save_config)
        tb.addWidget(self._save_btn)

        self._theme_btn = QtWidgets.QPushButton()
        self._theme_btn.setProperty("kind", "ghost")
        self._theme_btn.setShortcut(QtGui.QKeySequence("Ctrl+T"))
        self._theme_btn.clicked.connect(self.toggle_theme)
        tb.addWidget(self._theme_btn)

        root_lay.addWidget(topbar)

        # Body: left sidebar rail + stacked pages
        body = QtWidgets.QWidget()
        body.setObjectName("MainContentArea")
        bl = QtWidgets.QHBoxLayout(body)
        bl.setContentsMargins(0, 0, 0, 0)
        bl.setSpacing(0)

        sidebar = QtWidgets.QFrame()
        sidebar.setObjectName("Sidebar")
        sidebar.setFixedWidth(218)
        sl = QtWidgets.QVBoxLayout(sidebar)
        sl.setContentsMargins(12, 16, 12, 14)
        sl.setSpacing(6)

        nav_title = QtWidgets.QLabel("WORKSPACE")
        nav_title.setProperty("role", "muted")
        nav_title.setStyleSheet("font-size: 11px; font-weight: 700; padding-left: 8px;")
        sl.addWidget(nav_title)

        self._nav_group = QtWidgets.QButtonGroup(self)
        self._nav_group.setExclusive(True)
        self._nav_buttons: list[QtWidgets.QPushButton] = []
        nav_items = [
            "Dashboard",
            "Molecules",
            f"Settings ({len(P.ALL_PARAMS)})",
            "Run Pipeline",
            "Results && Figures",
            "Diagnostics",
            "Guide && DFT Primer",
        ]
        for idx, text in enumerate(nav_items):
            btn = QtWidgets.QPushButton(text)
            btn.setProperty("nav", True)
            btn.setCheckable(True)
            btn.clicked.connect(lambda _=False, i=idx: self.switch_page(i))
            self._nav_group.addButton(btn, idx)
            self._nav_buttons.append(btn)
            sl.addWidget(btn)

        sl.addStretch(1)
        foot = QtWidgets.QLabel("CLI compatible:\ndft run  |  dft gui")
        foot.setObjectName("SidebarFooter")
        sl.addWidget(foot)
        bl.addWidget(sidebar)

        # Main stack
        stack_wrap = QtWidgets.QWidget()
        swl = QtWidgets.QVBoxLayout(stack_wrap)
        swl.setContentsMargins(16, 14, 16, 10)
        self._stack = QtWidgets.QStackedWidget()

        self.dashboard_page = DashboardPage()
        self.molecules_page = MoleculesPage()
        self.settings_page = SettingsPage()
        self.run_page = RunPage(self._runner)
        self.results_page = ResultsPage()
        self.doctor_page = DoctorPage()
        self.guide_page = GuidePage(theme_name=self._theme)

        for page in (self.dashboard_page, self.molecules_page, self.settings_page,
                     self.run_page, self.results_page, self.doctor_page, self.guide_page):
            self._stack.addWidget(page)

        swl.addWidget(self._stack, 1)
        bl.addWidget(stack_wrap, 1)
        root_lay.addWidget(body, 1)
        self.setCentralWidget(root)

        self._status_bar = self.statusBar()
        self._status_bar.showMessage("Ready")

        # Signals
        self.dashboard_page.navigateRequested.connect(self.switch_page)
        self.dashboard_page.openProjectRequested.connect(self._open_project_dialog)
        self.dashboard_page.initProjectRequested.connect(self._init_project)
        self.dashboard_page.demoRequested.connect(self._launch_demo_from_dashboard)
        self.dashboard_page.saveRequested.connect(self.save_config)

        self.molecules_page.configChanged.connect(self._on_cfg_modified)
        self.settings_page.configChanged.connect(self._on_cfg_modified)
        self.settings_page.saveRequested.connect(self.save_config)

        self.run_page.runFinished.connect(self._on_run_finished)
        self.run_page.demoCompleted.connect(self._on_demo_completed)

        self.doctor_page.recheckRequested.connect(self._start_doctor_check)
        self.doctor_page.pathRemembered.connect(self._on_path_remembered)

        self.guide_page.navigateRequested.connect(self.switch_page)
        self.guide_page.openSettingsGroupRequested.connect(self._open_settings_group)
        self.guide_page.demoRequested.connect(self._launch_demo_from_dashboard)

        self._nav_buttons[0].setChecked(True)

    # ------------------------------------------------------------------ theme
    @property
    def theme_name(self) -> str:
        return self._theme

    def apply_theme(self, theme_name: str) -> None:
        self._theme = "light" if theme_name == "light" else "dark"
        self._settings.setValue("theme", self._theme)
        qss = build_qss(self._theme)
        app = QtWidgets.QApplication.instance()
        if app is not None:
            app.setStyleSheet(qss)
        else:
            self.setStyleSheet(qss)
        self._theme_btn.setText("Switch to Light Theme" if self._theme == "dark" else "Switch to Dark Theme")
        self.molecules_page.set_theme(self._theme)
        self.results_page.set_theme(self._theme)
        self.guide_page.set_theme(self._theme)

    def toggle_theme(self) -> None:
        self.apply_theme("light" if self._theme == "dark" else "dark")

    # ------------------------------------------------------------------ navigation & state
    def switch_page(self, index: int) -> None:
        if 0 <= index < self._stack.count():
            self._stack.setCurrentIndex(index)
            self._nav_buttons[index].setChecked(True)
            if index == 0:
                self.dashboard_page.refresh(self._cfg, self._cfg_path, self._project_dir, self._dirty)
            elif index == 1:
                self.molecules_page.reload_molecules()
            elif index == 4:
                self.results_page.refresh()

    def _open_settings_group(self, group_name: str) -> None:
        self.switch_page(2)
        self.settings_page.editor.select_group(group_name)

    def _sync_all_pages(self) -> None:
        self._proj_chip.setText(f"Project: {self._project_dir.name}")
        self._proj_chip.setToolTip(str(self._project_dir))
        self._dirty_pill.setVisible(self._dirty)

        self.settings_page.editor.set_config(self._cfg)
        self.molecules_page.set_context(self._cfg, self._project_dir, self._theme)
        self.run_page.set_context(self._cfg, self._cfg_path, self._project_dir)
        self.results_page.set_context(self._cfg, self._project_dir)
        self.dashboard_page.refresh(self._cfg, self._cfg_path, self._project_dir, self._dirty)

    def _on_cfg_modified(self, new_cfg: dict) -> None:
        self._cfg = copy.deepcopy(new_cfg)
        self._dirty = True
        self._dirty_pill.setVisible(True)
        sender = self.sender()
        if sender is not self.settings_page:
            self.settings_page.editor.set_config(self._cfg)
        if sender is not self.molecules_page:
            self.molecules_page.set_context(self._cfg, self._project_dir, self._theme)
        self.run_page.set_context(self._cfg, self._cfg_path, self._project_dir)
        self.results_page.set_context(self._cfg, self._project_dir)
        self.dashboard_page.refresh(self._cfg, self._cfg_path, self._project_dir, self._dirty)

    def save_config(self) -> None:
        self._cfg_path.parent.mkdir(parents=True, exist_ok=True)
        C.save(self._cfg, self._cfg_path)
        self._dirty = False
        self._dirty_pill.setVisible(False)
        self.dashboard_page.refresh(self._cfg, self._cfg_path, self._project_dir, self._dirty)
        self._status_bar.showMessage(f"Saved {self._cfg_path}", 4000)

    def open_project(self, path: Path) -> None:
        path = Path(path).resolve()
        if path.is_file():
            self._cfg_path = path
            self._project_dir = path.parent
        else:
            self._project_dir = path
            self._cfg_path = path / "config.yaml"
        self._dirty = False
        self._cfg = self._load_or_default_cfg(self._cfg_path)
        self._sync_all_pages()
        self._status_bar.showMessage(f"Opened project: {self._project_dir}", 4000)

    def _open_project_dialog(self) -> None:
        folder = QtWidgets.QFileDialog.getExistingDirectory(
            self, "Open Project Folder (or Folder with config.yaml)", str(self._project_dir)
        )
        if folder:
            self.open_project(Path(folder))

    def _init_project(self) -> None:
        folder = QtWidgets.QFileDialog.getExistingDirectory(
            self, "Choose Folder to Initialize Project", str(self._project_dir)
        )
        if not folder:
            return
        target = Path(folder).resolve()
        old_cwd = Path.cwd()
        try:
            import os
            os.chdir(target)
            CLI._init(target / "config.yaml")
        finally:
            os.chdir(old_cwd)
        self.open_project(target / "config.yaml")

    def _launch_demo_from_dashboard(self) -> None:
        self.switch_page(3)
        self.run_page._run_demo()

    def _on_demo_completed(self, demo_cfg: Path) -> None:
        self.open_project(demo_cfg)
        self.switch_page(4)

    def _on_run_finished(self, ok_flag: bool, msg: str) -> None:
        self._status_bar.showMessage(msg, 6000)
        if ok_flag:
            self.results_page.refresh()

    def _on_path_remembered(self, key: str, value: str) -> None:
        sec, name = key.split(".", 1)
        self._cfg.setdefault(sec, {})[name] = value
        self._on_cfg_modified(self._cfg)

    def _start_doctor_check(self) -> None:
        if self._doctor_thread and self._doctor_thread.isRunning():
            return
        self._doctor_thread = DoctorWorker(check_orca_version=True, parent=self)
        self._doctor_thread.finishedInfo.connect(self._on_doctor_info)
        self._doctor_thread.start()

    def _on_doctor_info(self, info: dict) -> None:
        self.dashboard_page.update_machine_info(info)
        self.doctor_page.update_info(info)

    def closeEvent(self, event: QtGui.QCloseEvent) -> None:
        if self._runner.is_running():
            ans = QtWidgets.QMessageBox.question(
                self, "Pipeline Still Running",
                "A pipeline job is still running. Stop it and exit?",
                QtWidgets.QMessageBox.StandardButton.Yes | QtWidgets.QMessageBox.StandardButton.No,
            )
            if ans != QtWidgets.QMessageBox.StandardButton.Yes:
                event.ignore()
                return
            self._runner.stop()
        if self._dirty:
            ans = QtWidgets.QMessageBox.question(
                self, "Unsaved Configuration",
                f"Save changes to {self._cfg_path.name} before closing?",
                QtWidgets.QMessageBox.StandardButton.Save
                | QtWidgets.QMessageBox.StandardButton.Discard
                | QtWidgets.QMessageBox.StandardButton.Cancel,
            )
            if ans == QtWidgets.QMessageBox.StandardButton.Save:
                self.save_config()
            elif ans == QtWidgets.QMessageBox.StandardButton.Cancel:
                event.ignore()
                return
        self.results_page.qvf_viewer.stop_animation()
        if self.doctor_page.is_installing():
            self.doctor_page.stop_install()
        if self._doctor_thread and self._doctor_thread.isRunning():
            self._doctor_thread.wait(2000)
        event.accept()


__all__ = ["DftfigMainWindow"]
