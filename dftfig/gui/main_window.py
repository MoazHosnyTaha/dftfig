"""Main PySide6 window shell tying workflow-first navigation, project lifecycle, and themes."""
from __future__ import annotations

import copy
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets

from .. import __version__
from .. import cli as CLI
from .. import config as C
from .. import params as P
from .icons import make_icon
from .themes import build_qss, get_palette
from .views import (
    MoleculesPage,
    ResultsPage,
    RunPage,
    SettingsPage,
    ToolsPage,
    WorkflowPage,
)
from .workers import DoctorWorker, PipelineRunner

_NAV_SPECS: tuple[tuple[str, str], ...] = (
    ("molecules", "Project && Molecules"),
    ("workflow", "Workflow && Presets"),
    ("parameters", "Parameters"),
    ("run", "Run && Monitor"),
    ("results", "Results"),
    ("tools", "Diagnostics && Guide"),
)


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

        if project_dir is not None:
            self._project_dir = Path(project_dir).resolve()
        elif config_path is not None:
            self._project_dir = Path(config_path).resolve().parent
        else:
            from . import safe_default_project_dir
            self._project_dir = safe_default_project_dir()
        self._cfg_path = (Path(config_path).resolve() if config_path else (self._project_dir / "config.yaml")).resolve()
        self._dirty = False
        self._config_load_error: str | None = None
        self._cfg_mtime: int | None = None
        self._cfg = self._load_or_default_cfg(self._cfg_path)
        self._runner = PipelineRunner(self)
        self._doctor_thread: DoctorWorker | None = None
        self._compound_count = 0
        self._figure_count = 0

        self.setWindowTitle(f"dftfig v{__version__} — Automated DFT & Publication Figure Studio")
        icon_file = Path(__file__).with_name("icon.svg")
        if icon_file.is_file():
            self.setWindowIcon(QtGui.QIcon(str(icon_file)))
        self.setMinimumSize(1024, 660)
        self.resize(1380, 860)

        self._build_ui()
        self.apply_theme(self._theme)
        self._sync_all_pages()
        self._update_config_error_banner()
        self._start_doctor_check()

    def _load_or_default_cfg(self, path: Path) -> dict:
        self._config_load_error = None
        self._cfg_mtime = None
        if path.is_file():
            try:
                self._cfg_mtime = path.stat().st_mtime_ns
            except OSError:
                self._cfg_mtime = None
            try:
                return C.load(str(path))
            except Exception as exc:
                self._config_load_error = str(exc)
        cfg = P.defaults()
        cfg["molecules"]["structure_source"] = "auto"
        return cfg

    def _build_ui(self) -> None:
        root = QtWidgets.QWidget()
        root_lay = QtWidgets.QVBoxLayout(root)
        root_lay.setContentsMargins(0, 0, 0, 0)
        root_lay.setSpacing(0)

        # Top header bar (54px)
        topbar = QtWidgets.QFrame()
        topbar.setObjectName("TopBar")
        topbar.setFixedHeight(54)
        tb = QtWidgets.QHBoxLayout(topbar)
        tb.setContentsMargins(16, 6, 16, 6)
        tb.setSpacing(9)

        icon_file = Path(__file__).with_name("icon.svg")
        if icon_file.is_file():
            logo_lbl = QtWidgets.QLabel()
            logo_pm = QtGui.QIcon(str(icon_file)).pixmap(24, 24)
            logo_lbl.setPixmap(logo_pm)
            tb.addWidget(logo_lbl)

        brand = QtWidgets.QLabel("dftfig")
        brand.setObjectName("BrandTitle")
        ver = QtWidgets.QLabel(f"v{__version__}  |  ORCA DFT & MedChem Studio")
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

        open_btn = QtWidgets.QPushButton("Open...")
        open_btn.setShortcut(QtGui.QKeySequence.StandardKey.Open)
        open_btn.clicked.connect(self._open_project_dialog)
        tb.addWidget(open_btn)

        init_btn = QtWidgets.QPushButton("Init")
        init_btn.setToolTip("Initialize a new dftfig project folder.")
        init_btn.clicked.connect(self._init_project)
        tb.addWidget(init_btn)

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

        # Persistent non-blocking error banner when an existing config.yaml cannot be loaded (B4)
        self._cfg_error_banner = QtWidgets.QFrame()
        self._cfg_error_banner.setProperty("subcard", True)
        ebl = QtWidgets.QHBoxLayout(self._cfg_error_banner)
        ebl.setContentsMargins(14, 7, 14, 7)
        ebl.setSpacing(8)
        self._cfg_error_lbl = QtWidgets.QLabel()
        self._cfg_error_lbl.setWordWrap(True)
        self._cfg_error_lbl.setProperty("badge", "bad")
        reload_cfg_btn = QtWidgets.QPushButton("Reload config.yaml")
        reload_cfg_btn.clicked.connect(lambda: self.open_project(self._cfg_path))
        reset_cfg_btn = QtWidgets.QPushButton("Overwrite with Defaults...")
        reset_cfg_btn.setProperty("kind", "danger")
        reset_cfg_btn.clicked.connect(self._reset_broken_config)
        ebl.addWidget(self._cfg_error_lbl, 1)
        ebl.addWidget(reload_cfg_btn)
        ebl.addWidget(reset_cfg_btn)
        self._cfg_error_banner.setVisible(False)
        root_lay.addWidget(self._cfg_error_banner)

        # Body: left workflow-first icon rail + stacked pages
        body = QtWidgets.QWidget()
        body.setObjectName("MainContentArea")
        bl = QtWidgets.QHBoxLayout(body)
        bl.setContentsMargins(0, 0, 0, 0)
        bl.setSpacing(0)

        sidebar = QtWidgets.QFrame()
        sidebar.setObjectName("Sidebar")
        sidebar.setFixedWidth(228)
        sl = QtWidgets.QVBoxLayout(sidebar)
        sl.setContentsMargins(10, 14, 10, 12)
        sl.setSpacing(5)

        nav_title = QtWidgets.QLabel("WORKFLOW")
        nav_title.setProperty("role", "muted")
        nav_title.setStyleSheet("font-size: 11px; font-weight: 700; padding-left: 8px; letter-spacing: 0.6px;")
        sl.addWidget(nav_title)

        self._nav_group = QtWidgets.QButtonGroup(self)
        self._nav_group.setExclusive(True)
        self._nav_buttons: list[QtWidgets.QPushButton] = []
        for idx, (_icon_kind, label) in enumerate(_NAV_SPECS):
            btn = QtWidgets.QPushButton(label)
            btn.setProperty("nav", True)
            btn.setCheckable(True)
            btn.setIconSize(QtCore.QSize(17, 17))
            btn.clicked.connect(lambda _=False, i=idx: self.switch_page(i))
            self._nav_group.addButton(btn, idx)
            self._nav_buttons.append(btn)
            sl.addWidget(btn)

        sl.addStretch(1)
        foot = QtWidgets.QLabel("CLI compatible:\ndft run  |  dft export-charges")
        foot.setObjectName("SidebarFooter")
        sl.addWidget(foot)
        bl.addWidget(sidebar)

        # Main stack (Option A: 6 workflow-first pages)
        stack_wrap = QtWidgets.QWidget()
        swl = QtWidgets.QVBoxLayout(stack_wrap)
        swl.setContentsMargins(14, 12, 14, 10)
        self._stack = QtWidgets.QStackedWidget()

        self.molecules_page = MoleculesPage()
        self.workflow_page = WorkflowPage()
        self.dashboard_page = self.workflow_page  # Backwards-compatible alias
        self.settings_page = SettingsPage(theme_name=self._theme)
        self.run_page = RunPage(self._runner)
        self.results_page = ResultsPage(theme_name=self._theme)
        self.tools_page = ToolsPage(theme_name=self._theme)
        self.doctor_page = self.tools_page.doctor_page
        self.guide_page = self.tools_page.guide_page

        for page in (
            self.molecules_page,
            self.workflow_page,
            self.settings_page,
            self.run_page,
            self.results_page,
            self.tools_page,
        ):
            self._stack.addWidget(page)

        swl.addWidget(self._stack, 1)
        bl.addWidget(stack_wrap, 1)
        root_lay.addWidget(body, 1)
        self.setCentralWidget(root)

        self._status_bar = self.statusBar()
        self._status_bar.showMessage("Ready")

        # Signals
        self.molecules_page.configChanged.connect(self._on_cfg_modified)
        self.molecules_page.openProjectRequested.connect(self._open_project_dialog)
        self.molecules_page.initProjectRequested.connect(self._init_project)
        self.molecules_page.demoRequested.connect(self._launch_demo_from_dashboard)
        self.molecules_page.compoundsChanged.connect(self._on_compounds_changed)

        self.workflow_page.navigateRequested.connect(self.switch_page)
        self.workflow_page.openProjectRequested.connect(self._open_project_dialog)
        self.workflow_page.initProjectRequested.connect(self._init_project)
        self.workflow_page.demoRequested.connect(self._launch_demo_from_dashboard)
        self.workflow_page.saveRequested.connect(self.save_config)
        self.workflow_page.configChanged.connect(self._on_cfg_modified)

        self.settings_page.configChanged.connect(self._on_cfg_modified)
        self.settings_page.saveRequested.connect(self.save_config)

        self.run_page.runFinished.connect(self._on_run_finished)
        self.run_page.demoCompleted.connect(self._on_demo_completed)
        self.run_page.configChanged.connect(self._on_cfg_modified)
        self.run_page.set_save_handler(self.save_config)

        self.results_page.figuresChanged.connect(self._on_figures_changed)

        self.doctor_page.recheckRequested.connect(self._start_doctor_check)
        self.doctor_page.pathRemembered.connect(self._on_path_remembered)

        self.guide_page.navigateRequested.connect(self.switch_page)
        self.guide_page.openSettingsGroupRequested.connect(self._open_settings_group)
        self.guide_page.demoRequested.connect(self._launch_demo_from_dashboard)

        self._nav_buttons[0].setChecked(True)

    # ------------------------------------------------------------------ theme & nav icons
    @property
    def theme_name(self) -> str:
        return self._theme

    def _refresh_nav_icons(self) -> None:
        pal = get_palette(self._theme)
        cur = self._stack.currentIndex()
        for idx, ((icon_kind, _label), btn) in enumerate(zip(_NAV_SPECS, self._nav_buttons)):
            col = pal["accent"] if idx == cur else pal["text_muted"]
            btn.setIcon(make_icon(icon_kind, col, size=17))

    def _refresh_nav_badges(self) -> None:
        mol_lbl = f"Project && Molecules ({self._compound_count})" if self._compound_count > 0 else "Project && Molecules"
        self._nav_buttons[0].setText(mol_lbl)
        n_mod = self.settings_page.editor.modified_count()
        param_lbl = f"Parameters ({n_mod} edited)" if n_mod > 0 else "Parameters"
        self._nav_buttons[2].setText(param_lbl)
        res_lbl = f"Results ({self._figure_count})" if self._figure_count > 0 else "Results"
        self._nav_buttons[4].setText(res_lbl)

    def _on_compounds_changed(self, count: int) -> None:
        self._compound_count = count
        self._refresh_nav_badges()

    def _on_figures_changed(self, count: int) -> None:
        self._figure_count = count
        self._refresh_nav_badges()

    def apply_theme(self, theme_name: str) -> None:
        self._theme = "light" if theme_name == "light" else "dark"
        self._settings.setValue("theme", self._theme)
        qss = build_qss(self._theme)
        app = QtWidgets.QApplication.instance()
        if app is not None:
            app.setStyleSheet(qss)
        else:
            self.setStyleSheet(qss)
        pal = get_palette(self._theme)
        if self._theme == "dark":
            self._theme_btn.setText("Light Mode")
            self._theme_btn.setIcon(make_icon("sun", pal["warn"], size=16))
        else:
            self._theme_btn.setText("Dark Mode")
            self._theme_btn.setIcon(make_icon("moon", pal["accent"], size=16))

        self.molecules_page.set_theme(self._theme)
        self.settings_page.set_theme(self._theme)
        self.results_page.set_theme(self._theme)
        self.tools_page.set_theme(self._theme)
        self._refresh_nav_icons()

    def toggle_theme(self) -> None:
        self.apply_theme("light" if self._theme == "dark" else "dark")

    # ------------------------------------------------------------------ navigation & state
    def switch_page(self, index: int) -> None:
        if 0 <= index < self._stack.count():
            self._stack.setCurrentIndex(index)
            self._nav_buttons[index].setChecked(True)
            self._refresh_nav_icons()
            if index == 0:
                self.molecules_page.set_context(self._cfg, self._project_dir, self._theme, force_reload=False)
            elif index == 1:
                self.workflow_page.refresh(self._cfg, self._cfg_path, self._project_dir, self._dirty)
            elif index == 4:
                self.results_page.refresh()

    def open_guide(self) -> None:
        """Navigate to Diagnostics & Guide and activate the Researcher Guide tab."""
        self.switch_page(5)
        self.tools_page.open_guide()

    def open_diagnostics(self) -> None:
        """Navigate to Diagnostics & Guide and activate the Toolchain Diagnostics tab."""
        self.switch_page(5)
        self.tools_page.open_diagnostics()

    def _open_settings_group(self, group_name: str) -> None:
        self.switch_page(2)
        self.settings_page.editor.select_group(group_name)

    def _sync_all_pages(self) -> None:
        self._proj_chip.setText(f"Project: {self._project_dir.name}")
        self._proj_chip.setToolTip(str(self._project_dir))
        self._dirty_pill.setVisible(self._dirty)

        self.settings_page.editor.set_config(self._cfg)
        self.molecules_page.set_context(self._cfg, self._project_dir, self._theme, force_reload=True)
        self.run_page.set_context(self._cfg, self._cfg_path, self._project_dir)
        self.results_page.set_context(self._cfg, self._project_dir)
        self.workflow_page.refresh(self._cfg, self._cfg_path, self._project_dir, self._dirty)
        self.doctor_page.set_project_context(self._cfg, self._project_dir)
        self._refresh_nav_badges()

    def _on_cfg_modified(self, new_cfg: dict) -> None:
        self._cfg = copy.deepcopy(new_cfg)
        self._dirty = True
        self._dirty_pill.setVisible(True)
        sender = self.sender()
        if sender is not self.workflow_page:
            self.workflow_page.clear_undo()
        if sender is not self.settings_page:
            self.settings_page.editor.set_config(self._cfg)
        if sender is not self.molecules_page:
            self.molecules_page.set_context(self._cfg, self._project_dir, self._theme, force_reload=False)
        self.run_page.set_context(self._cfg, self._cfg_path, self._project_dir)
        self.results_page.set_context(self._cfg, self._project_dir)
        self.workflow_page.refresh(self._cfg, self._cfg_path, self._project_dir, self._dirty)
        self.doctor_page.set_project_context(self._cfg, self._project_dir)
        self._refresh_nav_badges()

    def _update_config_error_banner(self) -> None:
        if self._config_load_error:
            self._cfg_error_lbl.setText(
                f"Could not load {self._cfg_path.name}: {self._config_load_error} — "
                "Save and Run are blocked to prevent overwriting your existing file."
            )
            self._cfg_error_banner.setVisible(True)
        else:
            self._cfg_error_banner.setVisible(False)

    def _reset_broken_config(self) -> None:
        if not self._config_load_error:
            return
        ans = QtWidgets.QMessageBox.warning(
            self,
            "Overwrite Broken config.yaml?",
            f"Overwrite the existing unloadable file {self._cfg_path} with default settings?",
            QtWidgets.QMessageBox.StandardButton.Yes | QtWidgets.QMessageBox.StandardButton.No,
        )
        if ans == QtWidgets.QMessageBox.StandardButton.Yes:
            self.save_config(force=True)

    def save_config(self, *, force: bool = False) -> bool:
        if self._config_load_error and not force:
            QtWidgets.QMessageBox.critical(
                self,
                "Cannot Save — Existing config.yaml Failed to Load",
                f"{self._cfg_path} could not be parsed or validated:\n\n"
                f"{self._config_load_error}\n\n"
                "Fix the file on disk and click 'Reload config.yaml', open another project, "
                "or click 'Overwrite with Defaults...' to replace it explicitly.",
            )
            return False
        if not force and self._cfg_mtime is not None and self._cfg_path.is_file():
            try:
                cur_mtime = self._cfg_path.stat().st_mtime_ns
            except OSError:
                cur_mtime = self._cfg_mtime
            if cur_mtime != self._cfg_mtime:
                ans = QtWidgets.QMessageBox.question(
                    self,
                    "External Modification Detected",
                    f"{self._cfg_path.name} was modified on disk after it was loaded.\n"
                    "Overwrite the external changes?",
                    QtWidgets.QMessageBox.StandardButton.Yes | QtWidgets.QMessageBox.StandardButton.No,
                )
                if ans != QtWidgets.QMessageBox.StandardButton.Yes:
                    return False
        self._cfg_path.parent.mkdir(parents=True, exist_ok=True)
        C.save(self._cfg, self._cfg_path)
        try:
            self._cfg_mtime = self._cfg_path.stat().st_mtime_ns
        except OSError:
            self._cfg_mtime = None
        self._config_load_error = None
        self._update_config_error_banner()
        self._dirty = False
        self._dirty_pill.setVisible(False)
        self.workflow_page.refresh(self._cfg, self._cfg_path, self._project_dir, self._dirty)
        self._status_bar.showMessage(f"Saved {self._cfg_path}", 4000)
        return True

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
        self._update_config_error_banner()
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
        self.workflow_page.update_machine_info(info)
        self.doctor_page.update_info(info)

    def has_running_tasks(self) -> bool:
        """True if any background QThread worker is currently running."""
        return (
            self.molecules_page.has_running_tasks()
            or self.results_page.has_running_tasks()
            or self.doctor_page.has_running_tasks()
            or bool(self._doctor_thread and self._doctor_thread.isRunning())
        )

    def wait_for_tasks(self, timeout_ms: int = 10_000) -> None:
        """Wait cleanly for all background worker threads across pages."""
        self.molecules_page.wait_for_tasks(timeout_ms)
        self.results_page.wait_for_tasks(timeout_ms)
        self.doctor_page.wait_for_tasks(timeout_ms)
        if self._doctor_thread and self._doctor_thread.isRunning():
            self._doctor_thread.wait(min(timeout_ms, 5000))
        QtCore.QCoreApplication.processEvents()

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
            self._runner.wait_stopped(5000)
        if self._dirty:
            ans = QtWidgets.QMessageBox.question(
                self, "Unsaved Configuration",
                f"Save changes to {self._cfg_path.name} before closing?",
                QtWidgets.QMessageBox.StandardButton.Save
                | QtWidgets.QMessageBox.StandardButton.Discard
                | QtWidgets.QMessageBox.StandardButton.Cancel,
            )
            if ans == QtWidgets.QMessageBox.StandardButton.Save:
                if not self.save_config():
                    event.ignore()
                    return
            elif ans == QtWidgets.QMessageBox.StandardButton.Cancel:
                event.ignore()
                return
        self.results_page.qvf_viewer.stop_animation()
        if self.doctor_page.is_installing():
            self.doctor_page.stop_install()
        self.molecules_page.wait_for_tasks(2500)
        self.results_page.wait_for_tasks(2500)
        self.doctor_page.wait_for_tasks(2500)
        if self._doctor_thread and self._doctor_thread.isRunning():
            self._doctor_thread.wait(2500)
        if self.has_running_tasks():
            QtWidgets.QMessageBox.warning(
                self,
                "Background Task Still Running",
                "A background task is still running. Please wait a moment for it to finish before closing.",
            )
            event.ignore()
            return
        event.accept()


__all__ = ["DftfigMainWindow"]
