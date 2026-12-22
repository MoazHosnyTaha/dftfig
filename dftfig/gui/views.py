"""The six main workspace pages of the dftfig desktop GUI."""
from __future__ import annotations

import copy
import csv
import shutil
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets

from .. import cli as CLI
from .. import config as C
from .. import discover
from .. import molecules as M
from .. import params as P
from .. import provenance, qvf_export, report
from .guide_page import GuidePage
from .param_editor import ParamEditorWidget
from .qvf_viewer import QvfViewerWidget, make_3d_viewer_icon
from .themes import get_palette
from .widgets import DropZoneFrame, FigureLightboxDialog, MetricCard, MoleculeCard
from .workers import PackageInstaller


def _clear_layout(lay: QtWidgets.QLayout) -> None:
    while lay.count():
        item = lay.takeAt(0)
        w = item.widget()
        if w is not None:
            w.deleteLater()
        elif item.layout() is not None:
            _clear_layout(item.layout())


def _resolve_dir(raw: str, project_dir: Path) -> Path:
    p = Path(raw).expanduser()
    return p if p.is_absolute() else (project_dir / p)


# ============================================================================== Dashboard
class DashboardPage(QtWidgets.QWidget):
    """Project overview, live cost estimates, validation checks, and quick actions."""

    navigateRequested = QtCore.Signal(int)
    openProjectRequested = QtCore.Signal()
    initProjectRequested = QtCore.Signal()
    demoRequested = QtCore.Signal()
    saveRequested = QtCore.Signal()

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        body = QtWidgets.QWidget()
        body.setProperty("scrollbody", True)
        lay = QtWidgets.QVBoxLayout(body)
        lay.setContentsMargins(6, 4, 12, 16)
        lay.setSpacing(14)

        # Page title
        title = QtWidgets.QLabel("Project Dashboard")
        title.setProperty("role", "page-title")
        sub = QtWidgets.QLabel("Summary of the active project, ORCA/PyMOL status, job cost, and settings validation.")
        sub.setProperty("role", "muted")
        lay.addWidget(title)
        lay.addWidget(sub)

        # Project card
        proj_card = QtWidgets.QFrame()
        proj_card.setProperty("card", True)
        pl = QtWidgets.QHBoxLayout(proj_card)
        pl.setContentsMargins(16, 14, 16, 14)
        pl.setSpacing(12)

        info_col = QtWidgets.QVBoxLayout()
        info_col.setSpacing(4)
        self._proj_lbl = QtWidgets.QLabel()
        self._proj_lbl.setStyleSheet("font-size: 14px; font-weight: 700;")
        self._proj_lbl.setWordWrap(True)
        self._cfg_lbl = QtWidgets.QLabel()
        self._cfg_lbl.setProperty("role", "muted")
        self._cfg_lbl.setWordWrap(True)
        info_col.addWidget(self._proj_lbl)
        info_col.addWidget(self._cfg_lbl)
        pl.addLayout(info_col, 1)

        btn_open = QtWidgets.QPushButton("Open...")
        btn_init = QtWidgets.QPushButton("Init Folder")
        btn_demo = QtWidgets.QPushButton("Try Demo (No ORCA)")
        btn_save = QtWidgets.QPushButton("Save Config")
        btn_save.setProperty("kind", "primary")
        btn_open.clicked.connect(self.openProjectRequested.emit)
        btn_init.clicked.connect(self.initProjectRequested.emit)
        btn_demo.clicked.connect(self.demoRequested.emit)
        btn_save.clicked.connect(self.saveRequested.emit)
        for b in (btn_open, btn_init, btn_demo, btn_save):
            pl.addWidget(b)
        lay.addWidget(proj_card)

        # Machine status strip
        env_card = QtWidgets.QFrame()
        env_card.setProperty("card", True)
        el = QtWidgets.QHBoxLayout(env_card)
        el.setContentsMargins(16, 12, 16, 12)
        el.setSpacing(10)
        el.addWidget(QtWidgets.QLabel("Environment:"))
        self._orca_pill = QtWidgets.QLabel("ORCA: checking...")
        self._pymol_pill = QtWidgets.QLabel("PyMOL: checking...")
        self._hw_pill = QtWidgets.QLabel("Hardware: checking...")
        self._sterics_pill = QtWidgets.QLabel("MORFEUS: checking...")
        for pill in (self._orca_pill, self._pymol_pill, self._hw_pill, self._sterics_pill):
            pill.setProperty("badge", "muted")
            el.addWidget(pill)
        el.addStretch(1)
        doc_btn = QtWidgets.QPushButton("Open Diagnostics")
        doc_btn.clicked.connect(lambda: self.navigateRequested.emit(5))
        el.addWidget(doc_btn)
        lay.addWidget(env_card)

        # Estimate KPI row
        sec_est = QtWidgets.QLabel("Estimated Workload & Resources")
        sec_est.setProperty("role", "section-title")
        lay.addWidget(sec_est)

        kpi_grid = QtWidgets.QGridLayout()
        kpi_grid.setSpacing(10)
        self._m_mols = MetricCard("Compounds", "0", "selected to run")
        self._m_solv = MetricCard("Solvents", "1", "media per compound")
        self._m_jobs = MetricCard("ORCA Jobs", "0", "opt + sp + optional")
        self._m_cubes = MetricCard("Cube Files", "0", "orbitals + density + ESP")
        self._m_disk = MetricCard("Cube Disk", "0 MB", "uncompressed grid storage")
        self._m_ram = MetricCard("Peak RAM", "0 GB", "maxcore x nprocs x parallel")
        for idx, card in enumerate((self._m_mols, self._m_solv, self._m_jobs,
                                    self._m_cubes, self._m_disk, self._m_ram)):
            kpi_grid.addWidget(card, idx // 3, idx % 3)
        lay.addLayout(kpi_grid)

        # Validation & advisories
        val_card = QtWidgets.QFrame()
        val_card.setProperty("card", True)
        vl = QtWidgets.QVBoxLayout(val_card)
        vl.setContentsMargins(16, 14, 16, 14)
        vl.setSpacing(8)
        vh = QtWidgets.QHBoxLayout()
        vtitle = QtWidgets.QLabel("Configuration Health & Scientific Advisories")
        vtitle.setProperty("role", "section-title")
        self._val_badge = QtWidgets.QLabel("Checking")
        self._val_badge.setProperty("badge", "muted")
        vh.addWidget(vtitle)
        vh.addWidget(self._val_badge)
        vh.addStretch(1)
        vl.addLayout(vh)

        self._val_box = QtWidgets.QLabel()
        self._val_box.setWordWrap(True)
        self._val_box.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        vl.addWidget(self._val_box)
        lay.addWidget(val_card)

        # Workflow shortcuts
        act_card = QtWidgets.QFrame()
        act_card.setProperty("card", True)
        al = QtWidgets.QHBoxLayout(act_card)
        al.setContentsMargins(16, 14, 16, 14)
        al.setSpacing(10)
        al.addWidget(QtWidgets.QLabel("Quick workflow:"))
        for label, page_idx, primary in (
            ("1. Load && Inspect Molecules", 1, False),
            (f"2. Configure Parameters ({len(P.ALL_PARAMS)})", 2, False),
            ("3. Launch ORCA Pipeline", 3, True),
            ("4. Browse Figures && Reports", 4, False),
            ("5. Guide && DFT Primer", 6, False),
        ):
            btn = QtWidgets.QPushButton(label)
            if primary:
                btn.setProperty("kind", "primary")
            btn.clicked.connect(lambda _=False, p=page_idx: self.navigateRequested.emit(p))
            al.addWidget(btn)
        al.addStretch(1)
        lay.addWidget(act_card)

        lay.addStretch(1)
        scroll.setWidget(body)
        outer = QtWidgets.QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.addWidget(scroll)

    def refresh(self, cfg: dict, cfg_path: Path, project_dir: Path, dirty: bool) -> None:
        self._proj_lbl.setText(f"Active Project: {project_dir}")
        exists = cfg_path.exists()
        state = "saved on disk" if (exists and not dirty) else ("unsaved edits" if dirty else "not yet saved")
        self._cfg_lbl.setText(f"Config file: {cfg_path} ({state})")

        try:
            est = C.estimate(cfg)
            self._m_mols.set_data(str(est["molecules"]), f"source: {cfg['molecules']['structure_source']}")
            self._m_solv.set_data(str(est["solvents"]), ", ".join(cfg["solvation"]["solvents"]))
            job_parts = [
                f"opt={est['opt_freq_jobs']}",
                f"sp={est['property_jobs']}",
                f"fukui={est['fukui_jobs']}",
            ]
            for k, lbl in (("xtb_preopt_jobs", "xtb"), ("uvvis_jobs", "uv"),
                           ("nmr_jobs", "nmr"), ("nmr_microsolv_jobs", "microsolv"),
                           ("ensemble_jobs_max", "ens")):
                if est.get(k):
                    job_parts.append(f"{lbl}={est[k]}")
            self._m_jobs.set_data(str(est["total_orca_jobs"]), ", ".join(job_parts))
            self._m_cubes.set_data(str(est["cube_files"]), f"{cfg['cubes']['grid_points']}^3 grid")
            self._m_disk.set_data(f"{est['cube_disk_mb']:.1f} MB",
                                  "keep cubes" if cfg["cubes"]["keep_cubes"] else "deleted after render")
            self._m_ram.set_data(f"{est['peak_ram_gb']:.1f} GB",
                                 f"{cfg['execution']['nprocs']} cores x {cfg['execution']['max_parallel_jobs']} parallel")
        except Exception as exc:
            self._m_jobs.set_data("!", str(exc), tone="bad")

        issues: list[str] = []
        valid = True
        try:
            C.validate(cfg)
        except C.ConfigError as exc:
            valid = False
            issues.append(f"Validation error: {exc}")

        try:
            adv = C.advisories(cfg)
        except Exception as exc:
            adv = []
            issues.append(f"Advisory check error: {exc}")

        if valid and not adv and not issues:
            self._val_badge.setText("Ready")
            self._val_badge.setProperty("badge", "ok")
            self._val_box.setText("Configuration passes schema validation with no advisories.")
        elif valid:
            self._val_badge.setText(f"{len(adv)} Advisory" + ("" if len(adv) == 1 else "s"))
            self._val_badge.setProperty("badge", "warn")
            self._val_box.setText("\n\n".join(f"• {a}" for a in adv))
        else:
            self._val_badge.setText("Needs Attention")
            self._val_badge.setProperty("badge", "bad")
            lines = issues + adv
            self._val_box.setText("\n\n".join(f"• {x}" for x in lines))

        self._val_badge.style().unpolish(self._val_badge)
        self._val_badge.style().polish(self._val_badge)

    def update_machine_info(self, info: dict) -> None:
        orca = info.get("orca") or ""
        ver = info.get("orca_version") or ""
        self._orca_pill.setText(f"ORCA: {ver or 'found'}" if orca else "ORCA: not found")
        self._orca_pill.setProperty("badge", "ok" if orca else "warn")

        pymol = info.get("pymol") or ""
        self._pymol_pill.setText("PyMOL: ready" if pymol else "PyMOL: missing")
        self._pymol_pill.setProperty("badge", "ok" if pymol else "warn")

        ram = info.get("ram_gb") or 0
        self._hw_pill.setText(f"{info.get('cpu_count', 1)} cores / {ram} GB RAM" if ram else f"{info.get('cpu_count', 1)} cores")
        self._hw_pill.setProperty("badge", "accent")

        morf_ok = bool(info.get("morfeus_ok"))
        self._sterics_pill.setText("MORFEUS: ready" if morf_ok else "MORFEUS: missing")
        self._sterics_pill.setProperty("badge", "ok" if morf_ok else "warn")

        for pill in (self._orca_pill, self._pymol_pill, self._hw_pill, self._sterics_pill):
            pill.style().unpolish(pill)
            pill.style().polish(pill)


# ============================================================================== Molecules
class MoleculesPage(QtWidgets.QWidget):
    """Import structures, inspect RDKit 2D cards, quick-add SMILES, and filter selection."""

    configChanged = QtCore.Signal(dict)

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._cfg: dict = {}
        self._project_dir: Path = Path.cwd()
        self._theme: str = "dark"
        self._specs: dict = {}
        self._cards: dict[str, MoleculeCard] = {}

        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(6, 4, 12, 12)
        lay.setSpacing(12)

        top = QtWidgets.QHBoxLayout()
        t_col = QtWidgets.QVBoxLayout()
        title = QtWidgets.QLabel("Molecules & Chemical Inputs")
        title.setProperty("role", "page-title")
        self._sub = QtWidgets.QLabel("Inspect detected formulas, automatic formal charges, multiplicities, and 2D structures.")
        self._sub.setProperty("role", "muted")
        t_col.addWidget(title)
        t_col.addWidget(self._sub)
        top.addLayout(t_col, 1)

        btn_sel_all = QtWidgets.QPushButton("Select All")
        btn_clr = QtWidgets.QPushButton("Clear Selection")
        btn_ref = QtWidgets.QPushButton("Reload")
        btn_sel_all.clicked.connect(self._select_all)
        btn_clr.clicked.connect(self._clear_all)
        btn_ref.clicked.connect(self.reload_molecules)
        for b in (btn_sel_all, btn_clr, btn_ref):
            top.addWidget(b)
        lay.addLayout(top)

        # Drop zone
        self._drop = DropZoneFrame()
        self._drop.filesDropped.connect(self.import_files)
        self._drop.clicked.connect(self._browse_import)
        lay.addWidget(self._drop)

        # Quick add SMILES bar
        smi_card = QtWidgets.QFrame()
        smi_card.setProperty("card", True)
        sl = QtWidgets.QHBoxLayout(smi_card)
        sl.setContentsMargins(14, 10, 14, 10)
        sl.setSpacing(8)
        sl.addWidget(QtWidgets.QLabel("Quick Add SMILES:"))
        self._name_in = QtWidgets.QLineEdit()
        self._name_in.setPlaceholderText("Compound name (e.g. ETOH)")
        self._name_in.setMaximumWidth(200)
        self._smi_in = QtWidgets.QLineEdit()
        self._smi_in.setPlaceholderText("SMILES string (e.g. CCO)")
        add_btn = QtWidgets.QPushButton("Add Compound")
        add_btn.setProperty("kind", "primary")
        add_btn.clicked.connect(self._on_add_smiles_clicked)
        sl.addWidget(self._name_in)
        sl.addWidget(self._smi_in, 1)
        sl.addWidget(add_btn)
        lay.addWidget(smi_card)

        self._status = QtWidgets.QLabel()
        self._status.setProperty("role", "muted")
        lay.addWidget(self._status)

        # Scrollable 3-column card grid
        self._scroll = QtWidgets.QScrollArea()
        self._scroll.setWidgetResizable(True)
        self._grid_host = QtWidgets.QWidget()
        self._grid_host.setProperty("scrollbody", True)
        self._grid = QtWidgets.QGridLayout(self._grid_host)
        self._grid.setContentsMargins(2, 2, 6, 12)
        self._grid.setSpacing(12)
        self._scroll.setWidget(self._grid_host)
        lay.addWidget(self._scroll, 1)

    def set_context(self, cfg: dict, project_dir: Path, theme_name: str) -> None:
        self._cfg = copy.deepcopy(cfg)
        self._project_dir = project_dir
        self._theme = theme_name
        self.reload_molecules()

    def set_theme(self, theme_name: str) -> None:
        self._theme = theme_name
        for card in self._cards.values():
            card.set_theme(theme_name)

    def reload_molecules(self) -> None:
        _clear_layout(self._grid)
        self._cards.clear()
        self._specs.clear()
        if not self._cfg:
            return

        # load_molecules obeys molecules.only — temporarily clear `only` to show every
        # available compound so the user can toggle checkboxes freely.
        probe_cfg = copy.deepcopy(self._cfg)
        probe_cfg["molecules"]["only"] = ""
        # Resolve relative sdf_dir / xyz_dir against project_dir cleanly
        for k in ("sdf_dir", "xyz_dir"):
            probe_cfg["molecules"][k] = str(_resolve_dir(probe_cfg["molecules"][k], self._project_dir))

        try:
            self._specs = M.load_molecules(probe_cfg)
        except Exception as exc:
            self._status.setText(f"No compounds loaded yet: {exc}")
            empty = QtWidgets.QFrame()
            empty.setProperty("card", True)
            el = QtWidgets.QVBoxLayout(empty)
            el.setContentsMargins(24, 24, 24, 24)
            msg = QtWidgets.QLabel(
                "Drop .sdf, .mol, .smi, .csv, or .xyz files above — or add a compound by SMILES — to begin."
            )
            msg.setProperty("role", "muted")
            msg.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
            el.addWidget(msg)
            self._grid.addWidget(empty, 0, 0, 1, 3)
            return

        wanted = set(M.selected_names(self._cfg))
        active_names = set(self._specs) if not wanted else wanted
        self._status.setText(
            f"Loaded {len(self._specs)} compound(s) from source={self._cfg['molecules']['structure_source']}  "
            f"|  selected to run: {len(active_names & set(self._specs))}"
        )

        cols = 3
        for idx, (name, spec) in enumerate(self._specs.items()):
            card = MoleculeCard(spec, selected=(name in active_names), theme_name=self._theme)
            card.toggled.connect(self._on_card_toggled)
            self._cards[name] = card
            self._grid.addWidget(card, idx // cols, idx % cols)
        self._grid.setRowStretch((len(self._specs) // cols) + 1, 1)

    def _sync_only_field(self) -> None:
        all_names = list(self._specs)
        picked = [n for n in all_names if self._cards[n].checkbox.isChecked()]
        if len(picked) == len(all_names):
            self._cfg["molecules"]["only"] = ""
        else:
            self._cfg["molecules"]["only"] = ", ".join(picked)
        self._status.setText(
            f"Loaded {len(all_names)} compound(s)  |  selected to run: {len(picked)}"
        )
        self.configChanged.emit(copy.deepcopy(self._cfg))

    def _on_card_toggled(self, _name: str, _on: bool) -> None:
        self._sync_only_field()

    def _select_all(self) -> None:
        for card in self._cards.values():
            card.set_checked(True)
        self._sync_only_field()

    def _clear_all(self) -> None:
        for card in self._cards.values():
            card.set_checked(False)
        self._sync_only_field()

    def _browse_import(self) -> None:
        filt = "Structure Files (*.sdf *.sd *.mol *.mol2 *.pdb *.xyz *.smi *.smiles *.csv);;All Files (*)"
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Import Ligand Structure Files", str(self._project_dir), filt
        )
        if files:
            self.import_files(files)

    def import_files(self, paths: list[str]) -> None:
        target_dir = _resolve_dir(self._cfg["molecules"]["sdf_dir"], self._project_dir)
        target_dir.mkdir(parents=True, exist_ok=True)
        non_sdf = False
        copied = 0
        for raw in paths:
            src = Path(raw)
            if not src.is_file():
                continue
            dst = target_dir / src.name
            if src.resolve() != dst.resolve():
                shutil.copy2(src, dst)
            if src.suffix.lower() not in (".sdf", ".sd"):
                non_sdf = True
            copied += 1
        if non_sdf and self._cfg["molecules"]["structure_source"] == "sdf":
            self._cfg["molecules"]["structure_source"] = "auto"
            self.configChanged.emit(copy.deepcopy(self._cfg))
        elif copied:
            self.configChanged.emit(copy.deepcopy(self._cfg))
        self.reload_molecules()

    def add_smiles_compound(self, name: str, smi: str) -> tuple[bool, str]:
        """Validate and add a SMILES compound cleanly to the active project."""
        from rdkit import Chem

        clean_name = "".join(c if (c.isalnum() or c in "-_") else "_" for c in name.strip())
        clean_smi = smi.strip()
        if not clean_name or not clean_smi:
            return False, "Both compound name and SMILES are required."
        if Chem.MolFromSmiles(clean_smi) is None:
            return False, f"RDKit cannot parse SMILES: {clean_smi}"

        src_mode = self._cfg["molecules"]["structure_source"]
        if src_mode in ("smiles", "xyz"):
            defs = dict(self._cfg["molecules"].get("definitions") or {})
            defs[clean_name] = clean_smi
            self._cfg["molecules"]["definitions"] = defs
        else:
            moldir = _resolve_dir(self._cfg["molecules"]["sdf_dir"], self._project_dir)
            moldir.mkdir(parents=True, exist_ok=True)
            smi_file = moldir / "gui_added.smi"
            existing = smi_file.read_text(encoding="utf-8") if smi_file.exists() else ""
            sep = "\n" if (existing and not existing.endswith("\n")) else ""
            smi_file.write_text(f"{existing}{sep}{clean_smi} {clean_name}\n", encoding="utf-8")
            if src_mode == "sdf":
                self._cfg["molecules"]["structure_source"] = "auto"
        self.configChanged.emit(copy.deepcopy(self._cfg))
        self.reload_molecules()
        return True, f"Added {clean_name}."

    def _on_add_smiles_clicked(self) -> None:
        ok_flag, msg = self.add_smiles_compound(self._name_in.text(), self._smi_in.text())
        if not ok_flag:
            QtWidgets.QMessageBox.warning(self, "Invalid Compound", msg)
            return
        self._name_in.clear()
        self._smi_in.clear()


# ============================================================================== Settings
class SettingsPage(QtWidgets.QWidget):
    """Wrapper page hosting the full interactive parameter editor."""

    configChanged = QtCore.Signal(dict)
    saveRequested = QtCore.Signal()

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(6, 4, 12, 12)
        lay.setSpacing(10)

        title = QtWidgets.QLabel("Pipeline Settings & Parameter Reference")
        title.setProperty("role", "page-title")
        sub = QtWidgets.QLabel(
            f"Every one of the {len(P.ALL_PARAMS)} parameters across all {len(P.GROUPS)} stages, "
            f"with explanations, recommendations, and live gating."
        )
        sub.setProperty("role", "muted")
        lay.addWidget(title)
        lay.addWidget(sub)

        self.editor = ParamEditorWidget()
        self.editor.configChanged.connect(self.configChanged.emit)
        self.editor.saveRequested.connect(self.saveRequested.emit)
        lay.addWidget(self.editor, 1)


# ============================================================================== Run Pipeline
class RunPage(QtWidgets.QWidget):
    """Select pipeline stages, launch/stop ORCA runs, and watch live streaming logs."""

    runFinished = QtCore.Signal(bool, str)
    demoCompleted = QtCore.Signal(Path)

    def __init__(self, runner, parent=None) -> None:
        super().__init__(parent)
        self._runner = runner
        self._cfg: dict = {}
        self._cfg_path: Path = Path("config.yaml")
        self._project_dir: Path = Path.cwd()
        self._stage_checks: dict[str, QtWidgets.QCheckBox] = {}
        self._stage_badges: dict[str, QtWidgets.QLabel] = {}
        self._running_demo_dest: Path | None = None

        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(6, 4, 12, 12)
        lay.setSpacing(12)

        title = QtWidgets.QLabel("Run Pipeline & Live Execution Monitor")
        title.setProperty("role", "page-title")
        sub = QtWidgets.QLabel("Select stages to run sequentially, inspect live output, or run the bundled ORCA-free demo.")
        sub.setProperty("role", "muted")
        lay.addWidget(title)
        lay.addWidget(sub)

        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        split.setChildrenCollapsible(False)

        # Left: stages checklist
        left_card = QtWidgets.QFrame()
        left_card.setProperty("card", True)
        left_card.setMinimumWidth(340)
        left_card.setMaximumWidth(450)
        ll = QtWidgets.QVBoxLayout(left_card)
        ll.setContentsMargins(14, 12, 14, 12)
        ll.setSpacing(8)

        lh = QtWidgets.QLabel("Pipeline Stages (Execution Order)")
        lh.setProperty("role", "section-title")
        ll.addWidget(lh)

        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        shost = QtWidgets.QWidget()
        shost.setProperty("scrollbody", True)
        slay = QtWidgets.QVBoxLayout(shost)
        slay.setContentsMargins(0, 0, 4, 0)
        slay.setSpacing(6)
        for s in CLI.STAGES:
            row = QtWidgets.QFrame()
            row.setProperty("subcard", True)
            rl = QtWidgets.QHBoxLayout(row)
            rl.setContentsMargins(10, 8, 10, 8)
            rl.setSpacing(8)

            chk = QtWidgets.QCheckBox(s)
            chk.setChecked(True)
            chk.setStyleSheet("font-weight: 700; min-width: 105px;")
            blurb = QtWidgets.QLabel(CLI.STAGE_BLURB.get(s, ""))
            blurb.setProperty("role", "muted")
            blurb.setStyleSheet("font-size: 11px;")
            blurb.setWordWrap(True)

            badge = QtWidgets.QLabel("Pending")
            badge.setProperty("badge", "muted")

            rl.addWidget(chk)
            rl.addWidget(blurb, 1)
            rl.addWidget(badge)
            self._stage_checks[s] = chk
            self._stage_badges[s] = badge
            slay.addWidget(row)
        slay.addStretch(1)
        scroll.setWidget(shost)
        ll.addWidget(scroll, 1)

        split.addWidget(left_card)

        # Right: controls + progress + console
        right_col = QtWidgets.QWidget()
        rl_outer = QtWidgets.QVBoxLayout(right_col)
        rl_outer.setContentsMargins(8, 0, 0, 0)
        rl_outer.setSpacing(10)

        ctrl_card = QtWidgets.QFrame()
        ctrl_card.setProperty("card", True)
        cl = QtWidgets.QVBoxLayout(ctrl_card)
        cl.setContentsMargins(14, 12, 14, 12)
        cl.setSpacing(8)

        btn_row = QtWidgets.QHBoxLayout()
        self._btn_run_sel = QtWidgets.QPushButton("Run Selected Stages")
        self._btn_run_sel.setProperty("kind", "primary")
        self._btn_run_all = QtWidgets.QPushButton("Run All Stages")
        self._btn_figs = QtWidgets.QPushButton("Rebuild Figures Only")
        self._btn_demo = QtWidgets.QPushButton("Run Bundled Demo")
        self._btn_stop = QtWidgets.QPushButton("Stop Run")
        self._btn_stop.setProperty("kind", "danger")
        self._btn_stop.setEnabled(False)

        self._btn_run_sel.clicked.connect(self._run_selected)
        self._btn_run_all.clicked.connect(lambda: self._start_stages(list(CLI.STAGES)))
        self._btn_figs.clicked.connect(lambda: self._start_stages(["figures"]))
        self._btn_demo.clicked.connect(self._run_demo)
        self._btn_stop.clicked.connect(self._runner.stop)

        for b in (self._btn_run_sel, self._btn_run_all, self._btn_figs, self._btn_demo, self._btn_stop):
            btn_row.addWidget(b)
        btn_row.addStretch(1)
        cl.addLayout(btn_row)

        prog_row = QtWidgets.QHBoxLayout()
        self._prog_lbl = QtWidgets.QLabel("Idle — ready to run.")
        self._prog_lbl.setProperty("role", "muted")
        self._prog = QtWidgets.QProgressBar()
        self._prog.setRange(0, 100)
        self._prog.setValue(0)
        self._prog.setFixedWidth(220)
        prog_row.addWidget(self._prog_lbl, 1)
        prog_row.addWidget(self._prog)
        cl.addLayout(prog_row)
        rl_outer.addWidget(ctrl_card)

        # Log console
        log_card = QtWidgets.QFrame()
        log_card.setProperty("card", True)
        log_l = QtWidgets.QVBoxLayout(log_card)
        log_l.setContentsMargins(14, 12, 14, 12)
        log_l.setSpacing(8)

        lh2 = QtWidgets.QHBoxLayout()
        lt = QtWidgets.QLabel("Live Output Log")
        lt.setProperty("role", "section-title")
        lh2.addWidget(lt)
        lh2.addStretch(1)
        clr = QtWidgets.QPushButton("Clear")
        cpy = QtWidgets.QPushButton("Copy")
        sve = QtWidgets.QPushButton("Save Log...")
        clr.clicked.connect(lambda: self._console.clear())
        cpy.clicked.connect(lambda: QtWidgets.QApplication.clipboard().setText(self._console.toPlainText()))
        sve.clicked.connect(self._save_log)
        for b in (clr, cpy, sve):
            lh2.addWidget(b)
        log_l.addLayout(lh2)

        self._console = QtWidgets.QPlainTextEdit()
        self._console.setProperty("console", True)
        self._console.setReadOnly(True)
        log_l.addWidget(self._console, 1)
        rl_outer.addWidget(log_card, 1)

        split.addWidget(right_col)
        split.setStretchFactor(1, 1)
        lay.addWidget(split, 1)

        # Connect runner signals
        self._runner.stageStarted.connect(self._on_stage_started)
        self._runner.stageFinished.connect(self._on_stage_finished)
        self._runner.logLine.connect(self._append_log)
        self._runner.allFinished.connect(self._on_all_finished)
        self._total_queued = 0
        self._completed_count = 0

    def set_context(self, cfg: dict, cfg_path: Path, project_dir: Path) -> None:
        self._cfg = copy.deepcopy(cfg)
        self._cfg_path = cfg_path
        self._project_dir = project_dir
        self._refresh_optional_defaults()

    def _refresh_optional_defaults(self) -> None:
        for opt_stage in ("uvvis", "nmr", "ensemble"):
            en = bool(self._cfg.get(opt_stage, {}).get("enabled"))
            badge = self._stage_badges[opt_stage]
            if not self._runner.is_running() and badge.text() in ("Pending", "Disabled"):
                badge.setText("Pending" if en else "Disabled")
                badge.setProperty("badge", "muted")
                badge.style().unpolish(badge)
                badge.style().polish(badge)

    def _ensure_saved(self) -> bool:
        self._cfg_path.parent.mkdir(parents=True, exist_ok=True)
        C.save(self._cfg, self._cfg_path)
        return True

    def _run_selected(self) -> None:
        stages = [s for s in CLI.STAGES if self._stage_checks[s].isChecked()]
        if not stages:
            QtWidgets.QMessageBox.information(self, "No Stages Selected", "Select at least one stage to run.")
            return
        self._start_stages(stages)

    def _start_stages(self, stages: list[str]) -> None:
        self._ensure_saved()
        self._running_demo_dest = None
        self._total_queued = len(stages)
        self._completed_count = 0
        self._prog.setRange(0, self._total_queued)
        self._prog.setValue(0)
        for s in stages:
            self._set_badge(s, "Queued", "accent")
        self._set_busy(True)
        self._runner.start_stages(stages, self._cfg_path, cwd=self._project_dir)

    def _run_demo(self) -> None:
        dest = self._project_dir / "dftfig-demo"
        self._running_demo_dest = dest
        self._total_queued = 1
        self._completed_count = 0
        self._prog.setRange(0, 0)  # indeterminate during demo
        self._set_busy(True)
        self._prog_lbl.setText(f"Running bundled demo into {dest}...")
        self._runner.start_cli("demo", ["demo", str(dest)], cwd=self._project_dir)

    def _set_busy(self, busy: bool) -> None:
        for b in (self._btn_run_sel, self._btn_run_all, self._btn_figs, self._btn_demo):
            b.setEnabled(not busy)
        self._btn_stop.setEnabled(busy)

    def _set_badge(self, stage: str, text: str, tone: str) -> None:
        b = self._stage_badges.get(stage)
        if b is None:
            return
        b.setText(text)
        b.setProperty("badge", tone)
        b.style().unpolish(b)
        b.style().polish(b)

    def _on_stage_started(self, stage: str) -> None:
        self._set_badge(stage, "Running", "warn")
        self._prog_lbl.setText(f"Running stage: {stage}...")

    def _on_stage_finished(self, stage: str, code: int) -> None:
        if code == 0:
            self._set_badge(stage, "Done", "ok")
            self._completed_count += 1
            if self._prog.maximum() > 0:
                self._prog.setValue(self._completed_count)
        else:
            self._set_badge(stage, f"Failed ({code})", "bad")

    def _on_all_finished(self, ok_flag: bool, msg: str) -> None:
        self._set_busy(False)
        if self._prog.maximum() == 0:
            self._prog.setRange(0, 1)
            self._prog.setValue(1 if ok_flag else 0)
        self._prog_lbl.setText(msg)
        self._append_log(f"=== {msg} ===")
        if ok_flag and self._running_demo_dest is not None:
            demo_cfg = self._running_demo_dest / "config.yaml"
            if demo_cfg.exists():
                self.demoCompleted.emit(demo_cfg)
        self.runFinished.emit(ok_flag, msg)

    def _append_log(self, line: str) -> None:
        self._console.appendPlainText(line)

    def _save_log(self) -> None:
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save Execution Log", str(self._project_dir / "dftfig_run.log"), "Log Files (*.log *.txt)"
        )
        if path:
            Path(path).write_text(self._console.toPlainText(), encoding="utf-8")


# ============================================================================== Results
class ResultsPage(QtWidgets.QWidget):
    """Figures gallery with lightbox zoom, sortable descriptors table, and report/verify tools."""

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._cfg: dict = {}
        self._project_dir: Path = Path.cwd()
        self._fig_paths: list[Path] = []
        self._all_rows: list[list[str]] = []
        self._headers: list[str] = []

        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(6, 4, 12, 12)
        lay.setSpacing(10)

        top = QtWidgets.QHBoxLayout()
        tc = QtWidgets.QVBoxLayout()
        title = QtWidgets.QLabel("Results, Figures & Scientific Report")
        title.setProperty("role", "page-title")
        self._work_lbl = QtWidgets.QLabel()
        self._work_lbl.setProperty("role", "muted")
        tc.addWidget(title)
        tc.addWidget(self._work_lbl)
        top.addLayout(tc, 1)

        self._btn_3d_viewer = QtWidgets.QPushButton("3D QVF Viewer")
        self._btn_3d_viewer.setProperty("kind", "primary")
        self._btn_3d_viewer.setIcon(make_3d_viewer_icon(get_palette("dark")["accent_text"]))
        self._btn_3d_viewer.setToolTip(
            "Open the interactive 3D QVF viewer (exports .qvf archives automatically if needed)."
        )
        ref_btn = QtWidgets.QPushButton("Refresh Results")
        open_btn = QtWidgets.QPushButton("Open Output Folder")
        self._btn_3d_viewer.clicked.connect(self._open_3d_viewer)
        ref_btn.clicked.connect(self.refresh)
        open_btn.clicked.connect(self._open_work_dir)
        top.addWidget(self._btn_3d_viewer)
        top.addWidget(ref_btn)
        top.addWidget(open_btn)
        lay.addLayout(top)

        self._tabs = QtWidgets.QTabWidget()
        lay.addWidget(self._tabs, 1)

        # Tab 1: Figures Gallery
        fig_tab = QtWidgets.QWidget()
        fl = QtWidgets.QVBoxLayout(fig_tab)
        fl.setContentsMargins(10, 10, 10, 10)
        self._fig_scroll = QtWidgets.QScrollArea()
        self._fig_scroll.setWidgetResizable(True)
        self._fig_host = QtWidgets.QWidget()
        self._fig_host.setProperty("scrollbody", True)
        self._fig_grid = QtWidgets.QGridLayout(self._fig_host)
        self._fig_grid.setSpacing(14)
        self._fig_scroll.setWidget(self._fig_host)
        fl.addWidget(self._fig_scroll)
        self._tabs.addTab(fig_tab, "Figures Gallery")

        # Tab 2: Descriptors Table
        desc_tab = QtWidgets.QWidget()
        dl = QtWidgets.QVBoxLayout(desc_tab)
        dl.setContentsMargins(10, 10, 10, 10)
        dl.setSpacing(8)
        dbar = QtWidgets.QHBoxLayout()
        self._desc_search = QtWidgets.QLineEdit()
        self._desc_search.setPlaceholderText("Filter descriptors table by molecule, solvent, or warning...")
        self._desc_search.textChanged.connect(self._filter_table)
        exp_btn = QtWidgets.QPushButton("Export CSV...")
        exp_btn.clicked.connect(self._export_csv)
        dbar.addWidget(self._desc_search, 1)
        dbar.addWidget(exp_btn)
        dl.addLayout(dbar)

        self._table = QtWidgets.QTableWidget()
        self._table.setAlternatingRowColors(True)
        self._table.setSortingEnabled(True)
        self._table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        dl.addWidget(self._table, 1)
        self._tabs.addTab(desc_tab, "Descriptors Table")

        # Tab 3: Report & Manifest Verification
        rep_tab = QtWidgets.QWidget()
        rl = QtWidgets.QVBoxLayout(rep_tab)
        rl.setContentsMargins(10, 10, 10, 10)
        rl.setSpacing(10)

        rbar = QtWidgets.QHBoxLayout()
        btn_ver = QtWidgets.QPushButton("Verify Run Manifest (SHA-256)")
        btn_md = QtWidgets.QPushButton("Generate Markdown Report")
        btn_md.setProperty("kind", "primary")
        btn_docx = QtWidgets.QPushButton("Generate Word (.docx) Report")
        self._btn_qvf = QtWidgets.QPushButton("Export QVF Archives (.qvf)")
        self._btn_qvf.setToolTip(
            "Export finished ORCA single-point runs, vibrations, cube surfaces, and Fukui indices "
            "as .qvf archives (requires optional qvf writer)."
        )
        btn_ver.clicked.connect(self._run_verify)
        btn_md.clicked.connect(lambda: self._run_report("md"))
        btn_docx.clicked.connect(lambda: self._run_report("docx"))
        self._btn_qvf.clicked.connect(lambda _=False: self._run_qvf_export())
        rbar.addWidget(btn_ver)
        rbar.addWidget(btn_md)
        rbar.addWidget(btn_docx)
        rbar.addWidget(self._btn_qvf)
        rbar.addStretch(1)
        rl.addLayout(rbar)

        self._verify_box = QtWidgets.QLabel(
            "Click 'Verify Run Manifest' to check file integrity against manifest.json, "
            "or export reports and QVF (.qvf) 3D archives."
        )
        self._verify_box.setProperty("role", "guidance")
        self._verify_box.setWordWrap(True)
        rl.addWidget(self._verify_box)

        self._report_view = QtWidgets.QTextBrowser()
        self._report_view.setOpenExternalLinks(True)
        rl.addWidget(self._report_view, 1)
        self._tabs.addTab(rep_tab, "Report && Verification")

        # Tab 4: Dedicated Interactive 3D QVF Viewer
        self.qvf_viewer = QvfViewerWidget(theme_name="dark")
        self.qvf_viewer.exportRequested.connect(lambda: self._run_qvf_export())
        self._qvf_tab_idx = self._tabs.addTab(
            self.qvf_viewer,
            make_3d_viewer_icon(get_palette("dark")["accent"]),
            "3D QVF Viewer",
        )

    def set_context(self, cfg: dict, project_dir: Path) -> None:
        self._cfg = copy.deepcopy(cfg)
        self._project_dir = project_dir
        self.refresh()

    def _work_dir(self) -> Path:
        raw = self._cfg.get("execution", {}).get("work_dir", "runs")
        return _resolve_dir(raw, self._project_dir)

    def refresh(self) -> None:
        if not self._cfg:
            return
        work = self._work_dir()
        self._work_lbl.setText(f"Output directory: {work}")
        self._load_figures(work)
        self._load_descriptors(work)
        md_file = work / "report.md"
        if md_file.is_file():
            self._report_view.setSearchPaths([str(work), str(work / "figures")])
            self._report_view.setMarkdown(md_file.read_text(encoding="utf-8", errors="replace"))
        self.qvf_viewer.load_directory(work / "qvf")

    def set_theme(self, theme_name: str) -> None:
        pal = get_palette(theme_name)
        self.qvf_viewer.set_theme(theme_name)
        self._btn_3d_viewer.setIcon(make_3d_viewer_icon(pal["accent_text"]))
        self._tabs.setTabIcon(self._qvf_tab_idx, make_3d_viewer_icon(pal["accent"]))

    def _load_figures(self, work: Path) -> None:
        _clear_layout(self._fig_grid)
        figs_dir = work / "figures"
        self._fig_paths = sorted(figs_dir.glob("*.png")) if figs_dir.is_dir() else []
        if not self._fig_paths:
            msg = QtWidgets.QLabel(
                f"No rendered PNG figures found in {figs_dir}.\nRun the pipeline or `figures` stage first."
            )
            msg.setProperty("role", "muted")
            msg.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
            self._fig_grid.addWidget(msg, 0, 0)
            return

        cols = 2
        for idx, img_path in enumerate(self._fig_paths):
            card = QtWidgets.QFrame()
            card.setProperty("card", True)
            cl = QtWidgets.QVBoxLayout(card)
            cl.setContentsMargins(12, 12, 12, 12)
            cl.setSpacing(8)

            hdr = QtWidgets.QHBoxLayout()
            name_lbl = QtWidgets.QLabel(img_path.stem)
            name_lbl.setStyleSheet("font-size: 14px; font-weight: 700;")
            hdr.addWidget(name_lbl, 1)
            open_btn = QtWidgets.QPushButton("Zoom")
            open_btn.setProperty("kind", "primary")
            open_btn.clicked.connect(lambda _=False, i=idx: self._open_lightbox(i))
            hdr.addWidget(open_btn)
            pdf_path = img_path.with_suffix(".pdf")
            if pdf_path.exists():
                pdf_btn = QtWidgets.QPushButton("PDF")
                pdf_btn.clicked.connect(
                    lambda _=False, p=pdf_path:
                    QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(str(p)))
                )
                hdr.addWidget(pdf_btn)
            cl.addLayout(hdr)

            thumb = QtWidgets.QLabel()
            thumb.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
            pix = QtGui.QPixmap(str(img_path))
            if not pix.isNull():
                thumb.setPixmap(pix.scaled(460, 290, QtCore.Qt.AspectRatioMode.KeepAspectRatio,
                                           QtCore.Qt.TransformationMode.SmoothTransformation))
            else:
                thumb.setText("Cannot preview image")
            cl.addWidget(thumb)

            self._fig_grid.addWidget(card, idx // cols, idx % cols)
        self._fig_grid.setRowStretch((len(self._fig_paths) // cols) + 1, 1)

    def _open_lightbox(self, index: int) -> None:
        if not self._fig_paths:
            return
        dlg = FigureLightboxDialog(self._fig_paths, start_index=index, parent=self)
        dlg.exec()

    def _load_descriptors(self, work: Path) -> None:
        csv_path = work / "descriptors.csv"
        self._headers = []
        self._all_rows = []
        if not csv_path.is_file():
            self._table.setRowCount(0)
            self._table.setColumnCount(1)
            self._table.setHorizontalHeaderLabels(["Status"])
            self._table.setRowCount(1)
            self._table.setItem(0, 0, QtWidgets.QTableWidgetItem(f"No descriptors.csv found in {work}"))
            return
        with csv_path.open(newline="", encoding="utf-8", errors="replace") as fh:
            rows = list(csv.reader(fh))
        if not rows:
            return
        self._headers = rows[0]
        self._all_rows = rows[1:]
        self._populate_table(self._all_rows)

    def _populate_table(self, rows: list[list[str]]) -> None:
        self._table.setSortingEnabled(False)
        self._table.setColumnCount(len(self._headers))
        self._table.setHorizontalHeaderLabels(self._headers)
        self._table.setRowCount(len(rows))
        warn_col = self._headers.index("warnings") if "warnings" in self._headers else -1
        for r_idx, row in enumerate(rows):
            has_warn = warn_col >= 0 and warn_col < len(row) and bool(row[warn_col].strip())
            for c_idx, val in enumerate(row):
                item = QtWidgets.QTableWidgetItem(val)
                if has_warn:
                    item.setForeground(QtGui.QColor("#FBBF24"))
                self._table.setItem(r_idx, c_idx, item)
        self._table.resizeColumnsToContents()
        self._table.setSortingEnabled(True)

    def _filter_table(self, text: str) -> None:
        q = text.strip().lower()
        if not q:
            self._populate_table(self._all_rows)
            return
        filtered = [r for r in self._all_rows if any(q in cell.lower() for cell in r)]
        self._populate_table(filtered)

    def _export_csv(self) -> None:
        src = self._work_dir() / "descriptors.csv"
        if not src.is_file():
            QtWidgets.QMessageBox.information(self, "Export CSV", "No descriptors.csv found yet.")
            return
        dst, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Export Descriptors CSV", str(self._project_dir / "descriptors_export.csv"), "CSV Files (*.csv)"
        )
        if dst:
            shutil.copy2(src, dst)

    def _effective_cfg(self) -> dict:
        cfg = copy.deepcopy(self._cfg)
        cfg["execution"]["work_dir"] = str(self._work_dir())
        cfg["molecules"]["sdf_dir"] = str(_resolve_dir(cfg["molecules"]["sdf_dir"], self._project_dir))
        return cfg

    def _run_verify(self) -> None:
        try:
            res = provenance.verify(self._effective_cfg())
        except Exception as exc:
            self._verify_box.setText(f"Verification unavailable: {exc}")
            return
        man = res["manifest"]
        n_bad = len(res["missing"]) + len(res["changed"])
        summary = (
            f"Verified {res['ok']} file(s) against manifest.json "
            f"(ORCA {man.get('orca_version') or 'unknown'}, config_sha {man.get('config_sha')}).\n"
            f"Missing: {len(res['missing'])} | Changed: {len(res['changed'])} | "
            f"Unlisted: {len(res['unlisted'])} | Config edited since run: {res.get('config_changed', False)}"
        )
        if n_bad == 0 and not res["unlisted"] and not res.get("config_changed"):
            summary = "PASS — " + summary
        else:
            summary = "NOTICE — " + summary
        self._verify_box.setText(summary)

    def _run_report(self, fmt: str) -> None:
        work = self._work_dir()
        out = work / f"report.{fmt}"
        rc = report.run(self._effective_cfg(), output=out, fmt=fmt)
        if rc != 0:
            QtWidgets.QMessageBox.warning(
                self, "Report Generation",
                f"Could not generate {fmt.upper()} report (ensure descriptors.csv exists"
                + (" and python-docx is installed)." if fmt == "docx" else ")."),
            )
            return
        if fmt == "md" and out.is_file():
            self._report_view.setSearchPaths([str(work), str(work / "figures")])
            self._report_view.setMarkdown(out.read_text(encoding="utf-8", errors="replace"))
        elif fmt == "docx":
            QtWidgets.QMessageBox.information(self, "Word Report Written", f"Saved report to:\n{out}")

    def _run_qvf_export(self, outdir: Path | str | None = None) -> int:
        work = self._work_dir()
        dest = Path(outdir) if outdir else (work / "qvf")
        try:
            qvf_export._writer()
        except qvf_export.QvfUnavailable as exc:
            self._verify_box.setText(str(exc))
            return 2

        if not work.is_dir():
            self._verify_box.setText(
                f"QVF export: output directory {work} does not exist yet. Run the DFT pipeline first."
            )
            return 1

        try:
            rc = qvf_export.run(self._effective_cfg(), outdir=str(dest))
        except Exception as exc:
            self._verify_box.setText(f"QVF export failed: {exc}")
            return 1

        if rc == 2:
            self._verify_box.setText(qvf_export.INSTALL_HINT)
        elif rc != 0:
            self._verify_box.setText(
                f"QVF export: no finished single-point ORCA runs (*_sp.out) could be exported from {work}. "
                "Run the pipeline through the property single-point stage first."
            )
        else:
            files = sorted(dest.glob("*.qvf")) if dest.is_dir() else []
            names = ", ".join(p.name for p in files)
            self._verify_box.setText(
                f"PASS — Exported {len(files)} QVF archive(s) to {dest}"
                + (f": {names}" if names else ".")
            )
            if self.qvf_viewer.load_directory(dest) > 0:
                self._tabs.setCurrentIndex(self._qvf_tab_idx)
        return rc

    def _open_3d_viewer(self) -> None:
        qvf_dir = self._work_dir() / "qvf"
        existing = sorted(qvf_dir.glob("*.qvf")) if qvf_dir.is_dir() else []
        if existing:
            self.qvf_viewer.load_directory(qvf_dir)
        elif self._cfg:
            self._run_qvf_export(qvf_dir)
        self._tabs.setCurrentIndex(self._qvf_tab_idx)

    def _open_work_dir(self) -> None:
        w = self._work_dir()
        if w.exists():
            QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(str(w)))


# ============================================================================== Doctor / Diagnostics
class DoctorPage(QtWidgets.QWidget):
    """System diagnostics: ORCA discovery, PyMOL, CPU/RAM, and Python packages."""

    recheckRequested = QtCore.Signal()
    pathRemembered = QtCore.Signal(str, str)

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._installer = PackageInstaller(self)
        self._last_info: dict = {}
        self._installer.logLine.connect(self._append_install_log)
        self._installer.finishedInstall.connect(self._on_install_finished)

        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(6, 4, 12, 12)
        lay.setSpacing(12)

        top = QtWidgets.QHBoxLayout()
        tc = QtWidgets.QVBoxLayout()
        title = QtWidgets.QLabel("System & Toolchain Diagnostics")
        title.setProperty("role", "page-title")
        sub = QtWidgets.QLabel("Inspect ORCA, PyMOL, hardware resources, and installed scientific libraries.")
        sub.setProperty("role", "muted")
        tc.addWidget(title)
        tc.addWidget(sub)
        top.addLayout(tc, 1)

        self._install_all_btn = QtWidgets.QPushButton("Install Missing")
        self._install_all_btn.setProperty("kind", "primary")
        self._install_all_btn.setEnabled(False)
        self._install_all_btn.clicked.connect(self._install_all_missing)
        top.addWidget(self._install_all_btn)

        self._recheck_btn = QtWidgets.QPushButton("Re-check Environment")
        self._recheck_btn.clicked.connect(self.recheckRequested.emit)
        top.addWidget(self._recheck_btn)
        lay.addLayout(top)

        # Executable cards
        exe_card = QtWidgets.QFrame()
        exe_card.setProperty("card", True)
        el = QtWidgets.QGridLayout(exe_card)
        el.setContentsMargins(16, 14, 16, 14)
        el.setSpacing(10)

        self._orca_lbl = QtWidgets.QLabel("Checking...")
        self._pymol_lbl = QtWidgets.QLabel("Checking...")
        self._hw_lbl = QtWidgets.QLabel("Checking...")
        self._morf_lbl = QtWidgets.QLabel("Checking...")
        self._pkasso_lbl = QtWidgets.QLabel("Checking...")
        self._py_lbl = QtWidgets.QLabel("Checking...")

        for lbl in (self._orca_lbl, self._pymol_lbl, self._hw_lbl,
                    self._morf_lbl, self._pkasso_lbl, self._py_lbl):
            lbl.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
            lbl.setWordWrap(True)

        browse_orca = QtWidgets.QPushButton("Browse ORCA...")
        browse_pymol = QtWidgets.QPushButton("Browse PyMOL...")
        browse_orca.clicked.connect(self._pick_orca)
        browse_pymol.clicked.connect(self._pick_pymol)

        self._install_morf_btn = QtWidgets.QPushButton("Install MORFEUS")
        self._install_morf_btn.setVisible(False)
        self._install_morf_btn.clicked.connect(
            lambda: self._start_install([("MORFEUS", ["-m", "pip", "install", "morfeus-ml>=0.7"])])
        )
        self._install_pkasso_btn = QtWidgets.QPushButton("Install pKasso")
        self._install_pkasso_btn.setVisible(False)
        self._install_pkasso_btn.clicked.connect(
            lambda: self._start_install([("pKasso", ["-m", "dftfig.cli", "install-pkasso"])])
        )

        rows = [
            ("ORCA Quantum Chemistry:", self._orca_lbl, browse_orca),
            ("PyMOL 3D Renderer:", self._pymol_lbl, browse_pymol),
            ("CPU & Memory:", self._hw_lbl, None),
            ("MORFEUS Sterics:", self._morf_lbl, self._install_morf_btn),
            ("pKasso (Optional pKa):", self._pkasso_lbl, self._install_pkasso_btn),
            ("Python Interpreter:", self._py_lbl, None),
        ]
        for r, (k, val_lbl, btn) in enumerate(rows):
            kl = QtWidgets.QLabel(k)
            kl.setStyleSheet("font-weight: 700;")
            el.addWidget(kl, r, 0)
            el.addWidget(val_lbl, r, 1)
            if btn is not None:
                el.addWidget(btn, r, 2)
        el.setColumnStretch(1, 1)
        lay.addWidget(exe_card)

        # Packages table
        self._pkg_table = QtWidgets.QTableWidget(0, 5)
        self._pkg_table.setHorizontalHeaderLabels(["Library", "Import Name", "Required", "Version / Status", "Action"])
        self._pkg_table.horizontalHeader().setStretchLastSection(True)
        self._pkg_table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self._pkg_table.setAlternatingRowColors(True)
        lay.addWidget(self._pkg_table, 1)

        # Live installation log card (hidden until user starts an installation)
        self._install_card = QtWidgets.QFrame()
        self._install_card.setProperty("card", True)
        self._install_card.setVisible(False)
        il = QtWidgets.QVBoxLayout(self._install_card)
        il.setContentsMargins(14, 12, 14, 12)
        il.setSpacing(8)

        ibar = QtWidgets.QHBoxLayout()
        self._install_status_lbl = QtWidgets.QLabel("Ready")
        self._install_status_lbl.setStyleSheet("font-weight: 600;")
        ibar.addWidget(self._install_status_lbl, 1)

        self._cancel_install_btn = QtWidgets.QPushButton("Cancel")
        self._cancel_install_btn.setProperty("kind", "danger")
        self._cancel_install_btn.setEnabled(False)
        self._cancel_install_btn.clicked.connect(self._installer.stop)
        ibar.addWidget(self._cancel_install_btn)

        self._hide_log_btn = QtWidgets.QPushButton("Hide Log")
        self._hide_log_btn.clicked.connect(lambda: self._install_card.setVisible(False))
        ibar.addWidget(self._hide_log_btn)
        il.addLayout(ibar)

        self._install_log = QtWidgets.QPlainTextEdit()
        self._install_log.setReadOnly(True)
        self._install_log.setProperty("console", True)
        self._install_log.setMaximumHeight(170)
        il.addWidget(self._install_log)
        lay.addWidget(self._install_card)

    def is_installing(self) -> bool:
        return self._installer.is_running()

    def stop_install(self) -> None:
        self._installer.stop()

    def _missing_items(self, info: dict) -> tuple[list[tuple[str, str]], list[tuple[str, list[str]]], int]:
        """Return ``(missing_pip_pairs, install_tasks, n_missing_items)``."""
        pkgs = info.get("packages") or []
        missing_pips: list[tuple[str, str]] = []
        seen_specs: set[str] = set()
        for p in pkgs:
            spec = str(p.get("pip_spec") or "").strip()
            if not p.get("ok") and spec and spec not in seen_specs:
                seen_specs.add(spec)
                missing_pips.append((str(p.get("label") or p.get("module") or spec), spec))
        if not info.get("morfeus_ok", True) and "morfeus-ml>=0.7" not in seen_specs:
            seen_specs.add("morfeus-ml>=0.7")
            missing_pips.append(("MORFEUS Sterics", "morfeus-ml>=0.7"))

        tasks: list[tuple[str, list[str]]] = []
        if missing_pips:
            labels = ", ".join(lbl for lbl, _ in missing_pips)
            tasks.append((labels, ["-m", "pip", "install", *(spec for _, spec in missing_pips)]))
        need_pkasso = not bool(info.get("pkasso_ok", True))
        if need_pkasso:
            tasks.append(("pKasso", ["-m", "dftfig.cli", "install-pkasso"]))
        n_missing = len(missing_pips) + (1 if need_pkasso else 0)
        return missing_pips, tasks, n_missing

    def update_info(self, info: dict) -> None:
        self._last_info = copy.deepcopy(info)
        busy = self._installer.is_running()

        orca = info.get("orca") or ""
        ver = info.get("orca_version") or ""
        self._orca_lbl.setText(f"{orca}" + (f"  (ORCA {ver})" if ver else "") if orca else "Not found automatically.")
        self._pymol_lbl.setText(info.get("pymol") or "Not found (3D panels will be skipped).")
        self._hw_lbl.setText(f"{info.get('cpu_count', 1)} CPU cores, {info.get('ram_gb', 0)} GB RAM")
        self._morf_lbl.setText(info.get("morfeus_why") or "")
        self._pkasso_lbl.setText(info.get("pkasso_why") or "")
        self._py_lbl.setText(info.get("python") or "")

        self._install_morf_btn.setVisible(not bool(info.get("morfeus_ok", True)))
        self._install_morf_btn.setEnabled(not busy)
        self._install_pkasso_btn.setVisible(not bool(info.get("pkasso_ok", True)))
        self._install_pkasso_btn.setEnabled(not busy)

        pkgs = info.get("packages") or []
        self._pkg_table.setRowCount(len(pkgs))
        for r, p in enumerate(pkgs):
            self._pkg_table.setItem(r, 0, QtWidgets.QTableWidgetItem(p["label"]))
            self._pkg_table.setItem(r, 1, QtWidgets.QTableWidgetItem(p["module"]))
            self._pkg_table.setItem(r, 2, QtWidgets.QTableWidgetItem("Yes" if p["required"] else "Optional"))
            st = p["version"] if p["ok"] else "Missing"
            item = QtWidgets.QTableWidgetItem(st)
            item.setForeground(QtGui.QColor("#4ADE80" if p["ok"] else ("#F87171" if p["required"] else "#FBBF24")))
            self._pkg_table.setItem(r, 3, item)

            spec = str(p.get("pip_spec") or "").strip()
            if not p["ok"] and spec:
                btn = QtWidgets.QPushButton("Install")
                btn.setEnabled(not busy)
                btn.clicked.connect(
                    lambda _=False, s=spec, lbl=p["label"]: self._start_install([(lbl, ["-m", "pip", "install", s])])
                )
                self._pkg_table.setCellWidget(r, 4, btn)
            else:
                self._pkg_table.removeCellWidget(r, 4)
                act = QtWidgets.QTableWidgetItem("Installed" if p["ok"] else "")
                if p["ok"]:
                    act.setForeground(QtGui.QColor("#4ADE80"))
                self._pkg_table.setItem(r, 4, act)
        self._pkg_table.resizeColumnsToContents()

        missing_pips, _tasks, n_missing = self._missing_items(info)
        if n_missing > 0:
            names = [lbl for lbl, _ in missing_pips]
            if not bool(info.get("pkasso_ok", True)):
                names.append("pKasso (optional pKa)")
            self._install_all_btn.setText(f"Install Missing ({n_missing})")
            self._install_all_btn.setEnabled(not busy)
            self._install_all_btn.setToolTip("Install: " + ", ".join(names))
        else:
            self._install_all_btn.setText("All Packages Installed")
            self._install_all_btn.setEnabled(False)
            self._install_all_btn.setToolTip("All Python packages and optional pKasso are installed.")

    def _install_all_missing(self) -> None:
        _missing, tasks, _n = self._missing_items(self._last_info)
        if tasks:
            self._start_install(tasks)

    def _start_install(self, tasks: list[tuple[str, list[str]]]) -> None:
        if self._installer.is_running() or not tasks:
            return
        self._install_card.setVisible(True)
        self._install_log.clear()
        self._install_status_lbl.setText(f"Installing {tasks[0][0]}..." if len(tasks) == 1 else "Installing missing packages...")
        self._install_all_btn.setEnabled(False)
        self._install_morf_btn.setEnabled(False)
        self._install_pkasso_btn.setEnabled(False)
        self._recheck_btn.setEnabled(False)
        self._cancel_install_btn.setEnabled(True)
        self._hide_log_btn.setEnabled(False)
        for r in range(self._pkg_table.rowCount()):
            w = self._pkg_table.cellWidget(r, 4)
            if w is not None:
                w.setEnabled(False)
        self._installer.install_tasks(tasks)

    def _append_install_log(self, line: str) -> None:
        self._install_log.appendPlainText(line)

    def _on_install_finished(self, ok_flag: bool, msg: str) -> None:
        self._install_status_lbl.setText(("OK — " if ok_flag else "Notice — ") + msg)
        self._cancel_install_btn.setEnabled(False)
        self._hide_log_btn.setEnabled(True)
        self._recheck_btn.setEnabled(True)
        if self._last_info:
            self.update_info(self._last_info)
        self.recheckRequested.emit()

    def _pick_orca(self) -> None:
        p, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Select ORCA Binary", str(Path.home()))
        if not p:
            return
        if not discover.is_real_orca(p):
            QtWidgets.QMessageBox.warning(
                self, "Not a Verified ORCA Binary",
                "orca_plot and orca_vpot were not found beside the selected file.\n"
                "Note: /usr/bin/orca on Linux is usually the GNOME screen reader.",
            )
            return
        discover.remember("orca_path", p)
        self.pathRemembered.emit("execution.orca_path", p)
        self.recheckRequested.emit()

    def _pick_pymol(self) -> None:
        p, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Select PyMOL Binary", str(Path.home()))
        if not p:
            return
        discover.remember("pymol_path", p)
        self.pathRemembered.emit("render.pymol_path", p)
        self.recheckRequested.emit()


__all__ = [
    "DashboardPage",
    "DoctorPage",
    "GuidePage",
    "MoleculesPage",
    "ResultsPage",
    "RunPage",
    "SettingsPage",
]
