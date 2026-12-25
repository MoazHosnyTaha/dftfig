"""The six workflow-first workspace pages of the dftfig desktop GUI."""
from __future__ import annotations

import copy
import shutil
import sys
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets

from .. import charge_export
from .. import cli as CLI
from .. import config as C
from .. import discover
from .. import molecules as M
from .. import params as P
from .. import provenance, qvf_export, report
from .guide_page import GuidePage
from .icons import make_icon
from .param_editor import ParamEditorWidget
from .presets import (
    PRESET_BY_ID,
    WORKFLOW_PRESETS,
    active_preset_id,
    apply_workflow_preset,
)
from .qvf_viewer import QvfViewerWidget, make_3d_viewer_icon
from .results_tables import MedChemTablesWidget
from .themes import get_palette
from .widgets import (
    DropZoneFrame,
    FigureLightboxDialog,
    MetricCard,
    MoleculeCard,
    WorkflowPresetCard,
)
from .workers import PackageInstaller, WorkerTracker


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


def _resolved_cfg_for_project(cfg: dict, project_dir: Path) -> dict:
    """Return a copy of ``cfg`` with relative project paths resolved against ``project_dir``."""
    out = copy.deepcopy(cfg)
    mol_sec = out.get("molecules") or {}
    for k in ("sdf_dir", "xyz_dir"):
        if k in mol_sec and mol_sec[k]:
            mol_sec[k] = str(_resolve_dir(str(mol_sec[k]), project_dir))
    exe_sec = out.get("execution") or {}
    if exe_sec.get("work_dir"):
        exe_sec["work_dir"] = str(_resolve_dir(str(exe_sec["work_dir"]), project_dir))
    return out


def _format_job_breakdown(est: dict) -> str:
    parts = [
        f"opt={est['opt_freq_jobs']}",
        f"sp={est['property_jobs']}",
        f"fukui={est['fukui_jobs']}",
    ]
    for k, lbl in (
        ("xtb_preopt_jobs", "xtb"),
        ("strain_jobs", "strain"),
        ("uvvis_jobs", "uv"),
        ("nmr_jobs", "nmr"),
        ("nmr_microsolv_jobs", "microsolv"),
        ("ensemble_jobs_max", "ens"),
    ):
        if est.get(k):
            parts.append(f"{lbl}={est[k]}")
    return ", ".join(parts)


# ============================================================================== 1. Project & Molecules
class MoleculesPage(QtWidgets.QWidget):
    """Project actions, drag-and-drop structure import, 2D cards, and async live pH preview."""

    configChanged = QtCore.Signal(dict)
    openProjectRequested = QtCore.Signal()
    initProjectRequested = QtCore.Signal()
    demoRequested = QtCore.Signal()
    compoundsChanged = QtCore.Signal(int)

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._cfg: dict = {}
        self._project_dir: Path = Path.cwd()
        self._theme: str = "dark"
        self._specs: dict = {}
        self._cards: dict[str, MoleculeCard] = {}
        self._updating_ph: bool = False
        self._last_mol_sig: tuple | None = None
        self._workers = WorkerTracker(self)

        self._ph_timer = QtCore.QTimer(self)
        self._ph_timer.setSingleShot(True)
        self._ph_timer.setInterval(350)
        self._ph_timer.timeout.connect(self._commit_ph_change)
        self._ext_ph_timer = QtCore.QTimer(self)
        self._ext_ph_timer.setSingleShot(True)
        self._ext_ph_timer.setInterval(350)
        self._ext_ph_timer.timeout.connect(self.reload_molecules)

        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(6, 4, 12, 12)
        lay.setSpacing(10)

        # Page header
        top = QtWidgets.QHBoxLayout()
        t_col = QtWidgets.QVBoxLayout()
        t_col.setSpacing(2)
        title = QtWidgets.QLabel("Project & Molecules")
        title.setProperty("role", "page-title")
        self._sub = QtWidgets.QLabel(
            "Load structures, inspect formal charges, spin multiplicities, 3D poses, and preview pH protonation."
        )
        self._sub.setProperty("role", "muted")
        self._sub.setWordWrap(True)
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

        # Compact active project bar
        proj_card = QtWidgets.QFrame()
        proj_card.setProperty("card", True)
        pl = QtWidgets.QHBoxLayout(proj_card)
        pl.setContentsMargins(14, 9, 14, 9)
        pl.setSpacing(8)
        self._proj_lbl = QtWidgets.QLabel(f"Project folder: {self._project_dir}")
        self._proj_lbl.setStyleSheet("font-weight: 600;")
        self._proj_lbl.setWordWrap(True)
        pl.addWidget(self._proj_lbl, 1)

        btn_open = QtWidgets.QPushButton("Open...")
        btn_init = QtWidgets.QPushButton("Init Folder")
        btn_demo = QtWidgets.QPushButton("Try Demo (No ORCA)")
        btn_open.clicked.connect(self.openProjectRequested.emit)
        btn_init.clicked.connect(self.initProjectRequested.emit)
        btn_demo.clicked.connect(self.demoRequested.emit)
        for b in (btn_open, btn_init, btn_demo):
            pl.addWidget(b)
        lay.addWidget(proj_card)

        # Drop zone
        self._drop = DropZoneFrame()
        self._drop.filesDropped.connect(self.import_files)
        self._drop.clicked.connect(self._browse_import)
        lay.addWidget(self._drop)

        # Quick add SMILES + Live pH protonation preview strip
        tools_card = QtWidgets.QFrame()
        tools_card.setProperty("card", True)
        tl = QtWidgets.QVBoxLayout(tools_card)
        tl.setContentsMargins(14, 10, 14, 10)
        tl.setSpacing(8)

        sl = QtWidgets.QHBoxLayout()
        sl.setSpacing(8)
        sl.addWidget(QtWidgets.QLabel("Quick Add SMILES:"))
        self._name_in = QtWidgets.QLineEdit()
        self._name_in.setPlaceholderText("Name (e.g. Ibuprofen)")
        self._name_in.setMinimumWidth(175)
        self._name_in.setMaximumWidth(220)
        self._smi_in = QtWidgets.QLineEdit()
        self._smi_in.setPlaceholderText("SMILES string (e.g. CC(C)Cc1ccc(C(C)C(=O)O)cc1)")
        add_btn = QtWidgets.QPushButton("Add Compound")
        add_btn.setProperty("kind", "primary")
        add_btn.clicked.connect(self._on_add_smiles_clicked)
        sl.addWidget(self._name_in)
        sl.addWidget(self._smi_in, 1)
        sl.addWidget(add_btn)
        tl.addLayout(sl)

        ph_bar = QtWidgets.QFrame()
        ph_bar.setProperty("subcard", True)
        phl = QtWidgets.QHBoxLayout(ph_bar)
        phl.setContentsMargins(10, 7, 10, 7)
        phl.setSpacing(8)

        self._ph_chk = QtWidgets.QCheckBox("Protonate at pH")
        self._ph_chk.setStyleSheet("font-weight: 600;")
        self._ph_chk.setToolTip(
            "Generate the dominant protonation microspecies at the target pH before DFT optimization "
            "(molecules.protonation_ph)."
        )
        self._ph_chk.toggled.connect(self._on_ph_toggled)

        self._ph_spin = QtWidgets.QDoubleSpinBox()
        self._ph_spin.setRange(0.0, 14.0)
        self._ph_spin.setDecimals(2)
        self._ph_spin.setSingleStep(0.1)
        self._ph_spin.setValue(7.4)
        self._ph_spin.setFixedWidth(84)
        self._ph_spin.setEnabled(False)
        self._ph_spin.valueChanged.connect(self._on_ph_value_changed)
        self._ph_spin.editingFinished.connect(self._on_ph_editing_finished)

        self._ph_engine_pill = QtWidgets.QLabel("Engine: auto")
        self._ph_engine_pill.setProperty("badge", "muted")

        self._ph_summary = QtWidgets.QLabel("Using input protonation states as drawn.")
        self._ph_summary.setProperty("role", "muted")
        self._ph_summary.setWordWrap(True)

        phl.addWidget(self._ph_chk)
        phl.addWidget(self._ph_spin)
        phl.addWidget(self._ph_engine_pill)
        phl.addWidget(self._ph_summary, 1)
        tl.addWidget(ph_bar)
        lay.addWidget(tools_card)

        self._status = QtWidgets.QLabel()
        self._status.setProperty("role", "muted")
        lay.addWidget(self._status)

        # Scrollable 3-column card grid
        self._scroll = QtWidgets.QScrollArea()
        self._scroll.setWidgetResizable(True)
        self._grid_host = QtWidgets.QWidget()
        self._grid_host.setProperty("scrollbody", True)
        self._grid = QtWidgets.QGridLayout(self._grid_host)
        self._grid.setContentsMargins(2, 2, 6, 10)
        self._grid.setSpacing(10)
        self._scroll.setWidget(self._grid_host)
        lay.addWidget(self._scroll, 1)

    @staticmethod
    def _mol_signature(cfg: dict, project_dir: Path) -> tuple:
        m = cfg.get("molecules") or {}
        f = cfg.get("figures") or {}
        return (
            str(project_dir),
            m.get("structure_source"),
            m.get("sdf_dir"),
            m.get("sdf_pattern"),
            m.get("xyz_dir"),
            m.get("name_from"),
            tuple(sorted((m.get("definitions") or {}).items())),
            m.get("only"),
            m.get("limit"),
            m.get("charge_mode"),
            m.get("charge"),
            tuple(sorted((m.get("charges") or {}).items())),
            m.get("multiplicity_mode"),
            m.get("multiplicity"),
            tuple(sorted((m.get("multiplicities") or {}).items())),
            m.get("protonation_ph"),
            f.get("pka_source"),
            f.get("pka_model"),
        )

    def set_context(self, cfg: dict, project_dir: Path, theme_name: str, *, force_reload: bool = True) -> None:
        self._cfg = copy.deepcopy(cfg)
        self._project_dir = project_dir
        self._theme = theme_name
        self._proj_lbl.setText(f"Project folder: {project_dir}")
        self._sync_ph_controls()
        sig = self._mol_signature(self._cfg, project_dir)
        prev = self._last_mol_sig
        if force_reload or sig != prev:
            self._last_mol_sig = sig
            # M13: If only protonation_ph / pka_source / pka_model changed (e.g. from the
            # Parameters page spinbox), debounce reloads so pKasso is not spawned per tick.
            if (not force_reload and prev is not None
                    and len(sig) == len(prev)
                    and sig[:-3] == prev[:-3] and sig[-3:] != prev[-3:]):
                self._ext_ph_timer.start(350)
            else:
                self._ext_ph_timer.stop()
                self.reload_molecules()

    def set_theme(self, theme_name: str) -> None:
        self._theme = theme_name
        for card in self._cards.values():
            card.set_theme(theme_name)

    def has_running_tasks(self) -> bool:
        return self._workers.has_running()

    def wait_for_tasks(self, timeout_ms: int = 10_000) -> None:
        """Wait for any asynchronous pH protonation preview worker to finish."""
        if self._ext_ph_timer.isActive():
            self._ext_ph_timer.stop()
            self.reload_molecules()
        self._workers.wait_all(timeout_ms)

    def _sync_ph_controls(self) -> None:
        ph = (self._cfg.get("molecules") or {}).get("protonation_ph")
        pka_src = str((self._cfg.get("figures") or {}).get("pka_source") or "auto").lower()
        eng_lbl = "Engine: Built-in SMARTS" if pka_src == "builtin" else "Engine: pKasso / SMARTS"
        self._ph_engine_pill.setText(eng_lbl)
        self._ph_engine_pill.setProperty("badge", "violet" if ph is not None else "muted")
        self._ph_engine_pill.style().unpolish(self._ph_engine_pill)
        self._ph_engine_pill.style().polish(self._ph_engine_pill)

        self._updating_ph = True
        try:
            self._ph_timer.stop()
            enabled = ph is not None
            self._ph_chk.setChecked(enabled)
            self._ph_spin.setEnabled(enabled)
            if enabled:
                self._ph_spin.setValue(float(ph))
        finally:
            self._updating_ph = False

    def _on_ph_toggled(self, on: bool) -> None:
        self._ph_spin.setEnabled(bool(on))
        if not self._updating_ph:
            self._ph_timer.stop()
            self._commit_ph_change()

    def _on_ph_value_changed(self, _val: float) -> None:
        if not self._updating_ph and self._ph_chk.isChecked():
            self._ph_timer.start(350)

    def _on_ph_editing_finished(self) -> None:
        if not self._updating_ph and self._ph_timer.isActive():
            self._ph_timer.stop()
            self._commit_ph_change()

    def _commit_ph_change(self) -> None:
        if not self._cfg:
            return
        new_ph = round(float(self._ph_spin.value()), 2) if self._ph_chk.isChecked() else None
        if self._cfg["molecules"].get("protonation_ph") == new_ph:
            return
        self._cfg["molecules"]["protonation_ph"] = new_ph
        self._sync_ph_controls()
        self._last_mol_sig = self._mol_signature(self._cfg, self._project_dir)
        self.configChanged.emit(copy.deepcopy(self._cfg))
        self.reload_molecules()

    def _probe_cfg(self) -> dict:
        probe = copy.deepcopy(self._cfg)
        probe["molecules"]["only"] = ""
        for k in ("sdf_dir", "xyz_dir"):
            probe["molecules"][k] = str(_resolve_dir(probe["molecules"][k], self._project_dir))
        return probe

    def reload_molecules(self) -> None:
        if not self._cfg:
            _clear_layout(self._grid)
            self._cards.clear()
            self._specs.clear()
            return

        probe_cfg = self._probe_cfg()
        ph = probe_cfg["molecules"].get("protonation_ph")

        # Run synchronously when protonation_ph is disabled (fast pure-RDKit load);
        # run asynchronously via WorkerTracker whenever protonation_ph is active so
        # pKasso subprocesses never block the GUI thread (Guardrail #1).
        if ph is None:
            try:
                specs = M.load_molecules(probe_cfg)
            except Exception as exc:
                self._render_load_error(str(exc))
                return
            self._render_loaded_specs(specs)
        else:
            self._ph_summary.setText(f"Previewing protonation at pH {ph:g} (running off UI thread)...")
            self._status.setText(f"Loading compounds and computing pH {ph:g} microspecies...")
            self._workers.launch(
                lambda: M.load_molecules(probe_cfg),
                self._on_async_specs_loaded,
                key="mol_load",
            )

    def _on_async_specs_loaded(self, ok_flag: bool, payload: object, err: str) -> None:
        if not ok_flag:
            self._render_load_error(err)
            return
        self._render_loaded_specs(payload if isinstance(payload, dict) else {})

    def _render_load_error(self, err: str) -> None:
        _clear_layout(self._grid)
        self._cards.clear()
        self._specs.clear()
        self._status.setText(f"No compounds loaded yet: {err}")
        self.compoundsChanged.emit(0)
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

    def _render_loaded_specs(self, specs: dict) -> None:
        _clear_layout(self._grid)
        self._cards.clear()
        self._specs = dict(specs)
        self.compoundsChanged.emit(len(self._specs))

        wanted = set(M.selected_names(self._cfg))
        active_names = set(self._specs) if not wanted else wanted
        self._status.setText(
            f"Loaded {len(self._specs)} compound(s) from source={self._cfg['molecules']['structure_source']}  "
            f"|  selected to run: {len(active_names & set(self._specs))}"
        )

        # Update live pH summary banner
        ph = (self._cfg.get("molecules") or {}).get("protonation_ph")
        if ph is None:
            self._ph_summary.setText("Using input protonation states as drawn.")
        else:
            shifted = [
                f"{n} ({f'{s.input_charge:+d}' if s.input_charge != 0 else '0'} → "
                f"{f'{s.charge:+d}' if s.charge != 0 else '0'})"
                for n, s in self._specs.items()
                if getattr(s, "protonation_changed", False) and s.input_charge is not None
            ]
            engines = sorted({getattr(s, "protonation_engine", "") for s in self._specs.values()
                              if getattr(s, "protonation_engine", "")})
            if engines:
                self._ph_engine_pill.setText(f"Engine: {', '.join(engines)}")
            if shifted:
                preview = ", ".join(shifted[:5]) + (f" (+{len(shifted) - 5} more)" if len(shifted) > 5 else "")
                self._ph_summary.setText(f"pH {ph:g} preview: {len(shifted)} shifted — {preview}")
            else:
                self._ph_summary.setText(f"pH {ph:g} preview: no charge shifts across {len(self._specs)} compound(s).")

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
        self._last_mol_sig = self._mol_signature(self._cfg, self._project_dir)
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
        self._last_mol_sig = self._mol_signature(self._cfg, self._project_dir)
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
        self._last_mol_sig = self._mol_signature(self._cfg, self._project_dir)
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


# ============================================================================== 2. Workflow & Presets
class WorkflowPage(QtWidgets.QWidget):
    """Curated medicinal-chemistry workflow cards, live workload KPIs, and config health."""

    navigateRequested = QtCore.Signal(int)
    openProjectRequested = QtCore.Signal()
    initProjectRequested = QtCore.Signal()
    demoRequested = QtCore.Signal()
    saveRequested = QtCore.Signal()
    configChanged = QtCore.Signal(dict)

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._cfg: dict = P.defaults()
        self._prev_cfg: dict | None = None
        self._preset_cards: dict[str, WorkflowPresetCard] = {}

        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        body = QtWidgets.QWidget()
        body.setProperty("scrollbody", True)
        lay = QtWidgets.QVBoxLayout(body)
        lay.setContentsMargins(6, 4, 12, 16)
        lay.setSpacing(12)

        # Header + quick preset actions
        top = QtWidgets.QHBoxLayout()
        tc = QtWidgets.QVBoxLayout()
        tc.setSpacing(2)
        title = QtWidgets.QLabel("Workflow & Presets")
        title.setProperty("role", "page-title")
        sub = QtWidgets.QLabel(
            "Select a medicinal-chemistry workflow recipe, inspect live workload & RAM estimates, and check config health."
        )
        sub.setProperty("role", "muted")
        sub.setWordWrap(True)
        tc.addWidget(title)
        tc.addWidget(sub)
        top.addLayout(tc, 1)

        btn_fast = QtWidgets.QPushButton("Fast Test Preset")
        btn_fast.setToolTip("Apply lightweight r2SCAN-3c fast test preset while preserving molecules & paths.")
        btn_fast.clicked.connect(self._apply_fast_test)
        btn_reset = QtWidgets.QPushButton("Reset Defaults")
        btn_reset.setToolTip("Reset method parameters to v1.2 defaults while preserving molecules & paths.")
        btn_reset.clicked.connect(self._reset_defaults)
        btn_demo = QtWidgets.QPushButton("Try Demo (No ORCA)")
        btn_demo.clicked.connect(self.demoRequested.emit)
        for b in (btn_fast, btn_reset, btn_demo):
            top.addWidget(b)
        lay.addLayout(top)

        # Undo preset banner (hidden until user clicks a preset)
        self._undo_banner = QtWidgets.QFrame()
        self._undo_banner.setProperty("banner", "accent")
        self._undo_banner.setVisible(False)
        ul = QtWidgets.QHBoxLayout(self._undo_banner)
        ul.setContentsMargins(14, 8, 14, 8)
        ul.setSpacing(10)
        self._undo_lbl = QtWidgets.QLabel()
        self._undo_lbl.setWordWrap(True)
        ul.addWidget(self._undo_lbl, 1)
        self._undo_btn = QtWidgets.QPushButton("Undo Preset")
        self._undo_btn.setProperty("kind", "primary")
        self._undo_btn.setProperty("compact", True)
        self._undo_btn.clicked.connect(self._undo_preset)
        dismiss_btn = QtWidgets.QPushButton("Dismiss")
        dismiss_btn.setProperty("kind", "ghost")
        dismiss_btn.setProperty("compact", True)
        dismiss_btn.clicked.connect(lambda: self._undo_banner.setVisible(False))
        ul.addWidget(self._undo_btn)
        ul.addWidget(dismiss_btn)
        lay.addWidget(self._undo_banner)

        # Curated workflow presets grid (2 cols x 3 rows + 7th card spanning full width)
        sec_pre = QtWidgets.QLabel("Curated Medicinal-Chemistry Workflows")
        sec_pre.setProperty("role", "section-title")
        lay.addWidget(sec_pre)

        pgrid = QtWidgets.QGridLayout()
        pgrid.setSpacing(10)
        for idx, preset in enumerate(WORKFLOW_PRESETS):
            card = WorkflowPresetCard(preset)
            card.applied.connect(self.apply_preset)
            self._preset_cards[preset.id] = card
            if idx == len(WORKFLOW_PRESETS) - 1 and len(WORKFLOW_PRESETS) % 2 == 1:
                pgrid.addWidget(card, idx // 2, 0, 1, 2)
            else:
                pgrid.addWidget(card, idx // 2, idx % 2)
        lay.addLayout(pgrid)

        # Compact Environment status strip
        env_card = QtWidgets.QFrame()
        env_card.setProperty("card", True)
        el = QtWidgets.QHBoxLayout(env_card)
        el.setContentsMargins(14, 10, 14, 10)
        el.setSpacing(8)
        el.addWidget(QtWidgets.QLabel("Toolchain:"))
        self._orca_pill = QtWidgets.QLabel("ORCA: checking...")
        self._pymol_pill = QtWidgets.QLabel("PyMOL: checking...")
        self._hw_pill = QtWidgets.QLabel("Hardware: checking...")
        self._sterics_pill = QtWidgets.QLabel("MORFEUS: checking...")
        self._pkasso_pill = QtWidgets.QLabel("pKasso: checking...")
        for pill in (self._orca_pill, self._pymol_pill, self._hw_pill, self._sterics_pill, self._pkasso_pill):
            pill.setProperty("badge", "muted")
            el.addWidget(pill)
        el.addStretch(1)
        doc_btn = QtWidgets.QPushButton("Diagnostics && Guide")
        doc_btn.clicked.connect(lambda: self.navigateRequested.emit(5))
        el.addWidget(doc_btn)
        lay.addWidget(env_card)

        # Live workload KPI row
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

        # Validation & scientific advisories card with inline Auto-Repair
        val_card = QtWidgets.QFrame()
        val_card.setProperty("card", True)
        vl = QtWidgets.QVBoxLayout(val_card)
        vl.setContentsMargins(14, 12, 14, 12)
        vl.setSpacing(8)
        vh = QtWidgets.QHBoxLayout()
        vtitle = QtWidgets.QLabel("Configuration Health & Scientific Advisories")
        vtitle.setProperty("role", "section-title")
        self._val_badge = QtWidgets.QLabel("Checking")
        self._val_badge.setProperty("badge", "muted")
        self._cfg_meta_lbl = QtWidgets.QLabel()
        self._cfg_meta_lbl.setProperty("role", "muted")
        self._repair_btn = QtWidgets.QPushButton("Auto-Repair")
        self._repair_btn.setProperty("compact", True)
        self._repair_btn.setVisible(False)
        self._repair_btn.clicked.connect(self._run_auto_repair)
        vh.addWidget(vtitle)
        vh.addWidget(self._val_badge)
        vh.addStretch(1)
        vh.addWidget(self._cfg_meta_lbl)
        vh.addWidget(self._repair_btn)
        vl.addLayout(vh)

        self._val_box = QtWidgets.QLabel()
        self._val_box.setWordWrap(True)
        self._val_box.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        vl.addWidget(self._val_box)
        lay.addWidget(val_card)

        # Next-step navigation bar
        act_card = QtWidgets.QFrame()
        act_card.setProperty("card", True)
        al = QtWidgets.QHBoxLayout(act_card)
        al.setContentsMargins(14, 11, 14, 11)
        al.setSpacing(8)
        al.addWidget(QtWidgets.QLabel("Next step:"))
        for label, page_idx, primary in (
            ("1. Project && Molecules", 0, False),
            (f"3. Parameters ({len(P.ALL_PARAMS)})", 2, False),
            ("4. Launch ORCA Pipeline", 3, True),
            ("5. Results Workspace", 4, False),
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

    def apply_preset(self, preset_id: str) -> None:
        """Apply a curated workflow preset, keeping project paths & storing undo snapshot."""
        self._prev_cfg = copy.deepcopy(self._cfg)
        new_cfg = apply_workflow_preset(self._cfg, preset_id)
        self._cfg = copy.deepcopy(new_cfg)
        preset = PRESET_BY_ID[preset_id]
        self._undo_lbl.setText(
            f"Applied '{preset.title}' — your molecules, selections, charge/spin overrides, and machine paths were preserved."
        )
        self._undo_banner.setVisible(True)
        self._sync_active_preset()
        self.configChanged.emit(copy.deepcopy(new_cfg))

    def _apply_fast_test(self) -> None:
        from .presets import PRESERVED_KEYS

        self._prev_cfg = copy.deepcopy(self._cfg)
        out = P.preset(P.TAG_FAST)
        for key in PRESERVED_KEYS:
            sec, name = key.split(".", 1)
            if sec in self._cfg and name in self._cfg[sec]:
                out[sec][name] = copy.deepcopy(self._cfg[sec][name])
        C.repair(out)
        self._cfg = copy.deepcopy(out)
        self._undo_lbl.setText("Applied 'Fast Test Preset' — molecules and machine paths were preserved.")
        self._undo_banner.setVisible(True)
        self._sync_active_preset()
        self.configChanged.emit(copy.deepcopy(out))

    def _reset_defaults(self) -> None:
        from .presets import PRESERVED_KEYS

        self._prev_cfg = copy.deepcopy(self._cfg)
        out = P.defaults()
        for key in PRESERVED_KEYS:
            sec, name = key.split(".", 1)
            if sec in self._cfg and name in self._cfg[sec]:
                out[sec][name] = copy.deepcopy(self._cfg[sec][name])
        self._cfg = copy.deepcopy(out)
        self._undo_lbl.setText("Reset method parameters to defaults — molecules and machine paths were preserved.")
        self._undo_banner.setVisible(True)
        self._sync_active_preset()
        self.configChanged.emit(copy.deepcopy(out))

    def clear_undo(self) -> None:
        """Invalidate the single-slot Undo Preset snapshot after manual edits (M14)."""
        self._prev_cfg = None
        self._undo_banner.setVisible(False)

    def _undo_preset(self) -> None:
        if self._prev_cfg is None:
            return
        restored = copy.deepcopy(self._prev_cfg)
        self._prev_cfg = None
        self._undo_banner.setVisible(False)
        self._cfg = copy.deepcopy(restored)
        self._sync_active_preset()
        self.configChanged.emit(restored)

    def _run_auto_repair(self) -> None:
        repaired = copy.deepcopy(self._cfg)
        fixed = C.repair(repaired)
        if fixed:
            self._cfg = copy.deepcopy(repaired)
            self.configChanged.emit(repaired)

    def _sync_active_preset(self) -> None:
        aid = active_preset_id(self._cfg)
        for pid, card in self._preset_cards.items():
            card.set_active(pid == aid)

    def refresh(self, cfg: dict, cfg_path: Path, project_dir: Path, dirty: bool) -> None:
        self._cfg = copy.deepcopy(cfg)
        self._sync_active_preset()
        exists = cfg_path.exists()
        state = "saved" if (exists and not dirty) else ("unsaved edits" if dirty else "not yet saved")
        self._cfg_meta_lbl.setText(f"{cfg_path.name} ({state})")

        probe = _resolved_cfg_for_project(cfg, project_dir)
        try:
            est = C.estimate(probe)
            self._m_mols.set_data(str(est["molecules"]), f"source: {cfg['molecules']['structure_source']}")
            self._m_solv.set_data(str(est["solvents"]), ", ".join(cfg["solvation"]["solvents"]))
            self._m_jobs.set_data(str(est["total_orca_jobs"]), _format_job_breakdown(est))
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
            C.validate(probe)
        except C.ConfigError as exc:
            valid = False
            issues.append(f"Validation error: {exc}")

        try:
            adv = C.advisories(probe)
        except Exception as exc:
            adv = []
            issues.append(f"Advisory check error: {exc}")

        self._repair_btn.setVisible(not valid)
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

        pk_ok = bool(info.get("pkasso_ok"))
        self._pkasso_pill.setText("pKasso: ready" if pk_ok else "pKasso: optional")
        self._pkasso_pill.setProperty("badge", "ok" if pk_ok else "muted")

        for pill in (self._orca_pill, self._pymol_pill, self._hw_pill, self._sterics_pill, self._pkasso_pill):
            pill.style().unpolish(pill)
            pill.style().polish(pill)


# Backwards-compatible alias
DashboardPage = WorkflowPage


# ============================================================================== 3. Parameters
class SettingsPage(QtWidgets.QWidget):
    """Wrapper page hosting the full interactive Basic/Advanced parameter editor."""

    configChanged = QtCore.Signal(dict)
    saveRequested = QtCore.Signal()

    def __init__(self, theme_name: str = "dark", parent=None) -> None:
        super().__init__(parent)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(6, 4, 12, 12)
        lay.setSpacing(10)

        title = QtWidgets.QLabel("Parameters & Method Reference")
        title.setProperty("role", "page-title")
        sub = QtWidgets.QLabel(
            f"All {len(P.ALL_PARAMS)} parameters across {len(P.GROUPS)} groups — Basic view by default, "
            f"full search across Basic & Advanced, active override diff badges, and one-click Reset."
        )
        sub.setProperty("role", "muted")
        sub.setWordWrap(True)
        lay.addWidget(title)
        lay.addWidget(sub)

        self.editor = ParamEditorWidget(theme_name=theme_name)
        self.editor.configChanged.connect(self.configChanged.emit)
        self.editor.saveRequested.connect(self.saveRequested.emit)
        lay.addWidget(self.editor, 1)

    def set_theme(self, theme_name: str) -> None:
        self.editor.set_theme(theme_name)


# ============================================================================== 4. Run & Monitor
class RunPage(QtWidgets.QWidget):
    """Pre-flight cost & safeguard summary, stage stepper, Resume toggle, and searchable live logs."""

    runFinished = QtCore.Signal(bool, str)
    demoCompleted = QtCore.Signal(Path)
    configChanged = QtCore.Signal(dict)

    def __init__(self, runner, parent=None) -> None:
        super().__init__(parent)
        self._runner = runner
        self._cfg: dict = {}
        self._cfg_path: Path = Path("config.yaml")
        self._project_dir: Path = Path.cwd()
        self._stage_checks: dict[str, QtWidgets.QCheckBox] = {}
        self._stage_badges: dict[str, QtWidgets.QLabel] = {}
        self._running_demo_dest: Path | None = None
        self._raw_log_lines: list[str] = []
        self._updating_resume: bool = False
        self._save_handler = None

        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(6, 4, 12, 12)
        lay.setSpacing(10)

        title = QtWidgets.QLabel("Run & Monitor")
        title.setProperty("role", "page-title")
        sub = QtWidgets.QLabel(
            "Verify pre-flight job counts and safeguards, choose pipeline stages, and inspect searchable live logs."
        )
        sub.setProperty("role", "muted")
        sub.setWordWrap(True)
        lay.addWidget(title)
        lay.addWidget(sub)

        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        split.setChildrenCollapsible(False)

        # Left: stages checklist
        left_card = QtWidgets.QFrame()
        left_card.setProperty("card", True)
        left_card.setMinimumWidth(320)
        left_card.setMaximumWidth(430)
        ll = QtWidgets.QVBoxLayout(left_card)
        ll.setContentsMargins(13, 11, 13, 11)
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
            rl.setContentsMargins(9, 7, 9, 7)
            rl.setSpacing(7)

            chk = QtWidgets.QCheckBox(s)
            chk.setChecked(True)
            chk.setStyleSheet("font-weight: 700; min-width: 96px;")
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

        # Right: pre-flight summary + controls + searchable log console
        right_col = QtWidgets.QWidget()
        rl_outer = QtWidgets.QVBoxLayout(right_col)
        rl_outer.setContentsMargins(8, 0, 0, 0)
        rl_outer.setSpacing(10)

        # Pre-Flight Summary Card
        pf_card = QtWidgets.QFrame()
        pf_card.setProperty("card", True)
        pfl = QtWidgets.QVBoxLayout(pf_card)
        pfl.setContentsMargins(14, 10, 14, 10)
        pfl.setSpacing(6)

        pf_top = QtWidgets.QHBoxLayout()
        pf_title = QtWidgets.QLabel("Pre-Flight Summary & Safeguards")
        pf_title.setProperty("role", "section-title")
        pf_top.addWidget(pf_title)
        pf_top.addStretch(1)
        self._resume_chk = QtWidgets.QCheckBox("Resume completed jobs")
        self._resume_chk.setChecked(True)
        self._resume_chk.setToolTip("Reuse already-converged ORCA outputs whose inputs have not changed (execution.resume).")
        self._resume_chk.toggled.connect(self._on_resume_toggled)
        pf_top.addWidget(self._resume_chk)
        pfl.addLayout(pf_top)

        self._preflight_lbl = QtWidgets.QLabel("Estimated jobs: —")
        self._preflight_lbl.setProperty("role", "muted")
        self._preflight_lbl.setWordWrap(True)
        pfl.addWidget(self._preflight_lbl)

        self._safeguards_row = QtWidgets.QHBoxLayout()
        self._safeguards_row.setSpacing(6)
        pfl.addLayout(self._safeguards_row)
        rl_outer.addWidget(pf_card)

        # Run action buttons + progress
        ctrl_card = QtWidgets.QFrame()
        ctrl_card.setProperty("card", True)
        cl = QtWidgets.QVBoxLayout(ctrl_card)
        cl.setContentsMargins(14, 10, 14, 10)
        cl.setSpacing(8)

        btn_row = QtWidgets.QHBoxLayout()
        btn_row.setSpacing(6)
        self._btn_run_sel = QtWidgets.QPushButton("Run Selected Stages")
        self._btn_run_sel.setProperty("kind", "primary")
        self._btn_run_all = QtWidgets.QPushButton("Run All Stages")
        self._btn_figs = QtWidgets.QPushButton("Rebuild Figures")
        self._btn_demo = QtWidgets.QPushButton("Run Demo")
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
        self._prog.setFixedWidth(210)
        prog_row.addWidget(self._prog_lbl, 1)
        prog_row.addWidget(self._prog)
        cl.addLayout(prog_row)
        rl_outer.addWidget(ctrl_card)

        # Searchable Log console
        log_card = QtWidgets.QFrame()
        log_card.setProperty("card", True)
        log_l = QtWidgets.QVBoxLayout(log_card)
        log_l.setContentsMargins(14, 10, 14, 10)
        log_l.setSpacing(8)

        lh2 = QtWidgets.QHBoxLayout()
        lh2.setSpacing(6)
        lt = QtWidgets.QLabel("Live Output Log")
        lt.setProperty("role", "section-title")
        lh2.addWidget(lt)

        self._log_filter = QtWidgets.QLineEdit()
        self._log_filter.setPlaceholderText("Filter log lines (e.g. WARN, ERROR, strain, converged)...")
        self._log_filter.setClearButtonEnabled(True)
        self._log_filter.textChanged.connect(self._refilter_log)
        lh2.addWidget(self._log_filter, 1)

        clr = QtWidgets.QPushButton("Clear")
        cpy = QtWidgets.QPushButton("Copy")
        sve = QtWidgets.QPushButton("Save Log...")
        clr.clicked.connect(self._clear_log)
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
        self._updating_resume = True
        try:
            self._resume_chk.setChecked(bool(self._cfg.get("execution", {}).get("resume", True)))
        finally:
            self._updating_resume = False
        self._refresh_optional_defaults()
        self._refresh_preflight()

    def _on_resume_toggled(self, on: bool) -> None:
        if self._updating_resume or not self._cfg:
            return
        self._cfg.setdefault("execution", {})["resume"] = bool(on)
        self.configChanged.emit(copy.deepcopy(self._cfg))

    def _refresh_optional_defaults(self) -> None:
        for opt_stage in ("uvvis", "nmr", "ensemble", "strain"):
            if opt_stage not in self._stage_badges:
                continue
            en = bool(self._cfg.get(opt_stage, {}).get("enabled"))
            badge = self._stage_badges[opt_stage]
            if not self._runner.is_running() and badge.text() in ("Pending", "Disabled"):
                badge.setText("Pending" if en else "Disabled")
                badge.setProperty("badge", "accent" if en else "muted")
                badge.style().unpolish(badge)
                badge.style().polish(badge)

    def _refresh_preflight(self) -> None:
        if not self._cfg:
            return
        probe = _resolved_cfg_for_project(self._cfg, self._project_dir)
        try:
            est = C.estimate(probe)
            self._preflight_lbl.setText(
                f"ORCA Jobs: {est['total_orca_jobs']} ({_format_job_breakdown(est)})  |  "
                f"Peak RAM: {est['peak_ram_gb']:.1f} GB  |  "
                f"Cube Disk: {est['cube_disk_mb']:.1f} MB ({est['cube_files']} files)"
            )
        except Exception as exc:
            self._preflight_lbl.setText(f"Pre-flight estimate unavailable: {exc}")

        _clear_layout(self._safeguards_row)
        chips: list[tuple[str, str]] = []
        th = self._cfg.get("theory") or {}
        if th.get("run_freq", True):
            chips.append(("Freq minimum check", "ok"))
        else:
            chips.append(("No freq check", "warn"))
        if int(th.get("saddle_max_attempts") or 0) > 0:
            chips.append((f"Saddle recovery ({th['saddle_max_attempts']}x)", "accent"))
        if th.get("stability_check"):
            chips.append(("SCF stability check", "violet"))
        ph = (self._cfg.get("molecules") or {}).get("protonation_ph")
        if ph is not None:
            chips.append((f"Protonation pH {ph:g}", "violet"))
        if (self._cfg.get("strain") or {}).get("enabled"):
            chips.append(("Docked pose strain", "warn"))
        if (self._cfg.get("export") or {}).get("charges"):
            chips.append(("Charge export", "ok"))
        if (self._cfg.get("execution") or {}).get("dry_run"):
            chips.append(("DRY RUN ONLY", "bad"))

        for text, tone in chips:
            lbl = QtWidgets.QLabel(text)
            lbl.setProperty("badge", tone)
            self._safeguards_row.addWidget(lbl)
        self._safeguards_row.addStretch(1)

    def set_save_handler(self, handler) -> None:
        """Wire RunPage pre-run saving through MainWindow.save_config (B4, M14)."""
        self._save_handler = handler

    def _ensure_saved(self) -> bool:
        if self._save_handler is not None:
            return bool(self._save_handler())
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
        if not self._ensure_saved():
            return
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
        self._prog.setRange(0, 0)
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
        self._raw_log_lines.append(line)
        q = self._log_filter.text().strip().lower()
        if not q or q in line.lower():
            self._console.appendPlainText(line)

    def _refilter_log(self, text: str) -> None:
        q = text.strip().lower()
        lines = self._raw_log_lines if not q else [ln for ln in self._raw_log_lines if q in ln.lower()]
        self._console.setPlainText("\n".join(lines))

    def _clear_log(self) -> None:
        self._raw_log_lines.clear()
        self._console.clear()

    def _save_log(self) -> None:
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save Execution Log", str(self._project_dir / "dftfig_run.log"), "Log Files (*.log *.txt)"
        )
        if path:
            Path(path).write_text("\n".join(self._raw_log_lines), encoding="utf-8")


# ============================================================================== 5. Results Workspace
class ResultsPage(QtWidgets.QWidget):
    """Unified Results hub: Figures Gallery, 4 MedChem Data Tables, 3D QVF Viewer, Charges & Reports."""

    figuresChanged = QtCore.Signal(int)

    def __init__(self, theme_name: str = "dark", parent=None) -> None:
        super().__init__(parent)
        self._cfg: dict = {}
        self._project_dir: Path = Path.cwd()
        self._theme: str = "light" if theme_name == "light" else "dark"
        self._fig_paths: list[Path] = []
        self._workers = WorkerTracker(self)
        self._qvf_running: bool = False

        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(6, 4, 12, 12)
        lay.setSpacing(10)

        top = QtWidgets.QHBoxLayout()
        tc = QtWidgets.QVBoxLayout()
        tc.setSpacing(2)
        title = QtWidgets.QLabel("Results Workspace")
        title.setProperty("role", "page-title")
        self._work_lbl = QtWidgets.QLabel()
        self._work_lbl.setProperty("role", "muted")
        self._work_lbl.setSizePolicy(QtWidgets.QSizePolicy.Policy.Ignored, QtWidgets.QSizePolicy.Policy.Preferred)
        tc.addWidget(title)
        tc.addWidget(self._work_lbl)
        top.addLayout(tc, 1)

        pal = get_palette(self._theme)
        self._btn_3d_viewer = QtWidgets.QPushButton("3D QVF Viewer")
        self._btn_3d_viewer.setProperty("kind", "primary")
        self._btn_3d_viewer.setIcon(make_3d_viewer_icon(pal["accent_text"]))
        self._btn_3d_viewer.setToolTip(
            "Open the interactive 3D QVF viewer (exports .qvf archives automatically if needed)."
        )
        self._btn_charges_jump = QtWidgets.QPushButton("Export Charges")
        self._btn_charges_jump.setIcon(make_icon("charges", pal["accent"]))
        self._btn_charges_jump.setToolTip("Jump to one-click .mol2 / .pqr / .sdf partial-charge export.")
        ref_btn = QtWidgets.QPushButton("Refresh Results")
        open_btn = QtWidgets.QPushButton("Open Output Folder")

        self._btn_3d_viewer.clicked.connect(self._open_3d_viewer)
        self._btn_charges_jump.clicked.connect(lambda: self._tabs.setCurrentIndex(self._report_tab_idx))
        ref_btn.clicked.connect(self.refresh)
        open_btn.clicked.connect(self._open_work_dir)
        for b in (self._btn_3d_viewer, self._btn_charges_jump, ref_btn, open_btn):
            top.addWidget(b)
        lay.addLayout(top)

        self._tabs = QtWidgets.QTabWidget()
        lay.addWidget(self._tabs, 1)

        # Tab 0: Figures Gallery
        fig_tab = QtWidgets.QWidget()
        fl = QtWidgets.QVBoxLayout(fig_tab)
        fl.setContentsMargins(10, 10, 10, 10)
        self._fig_scroll = QtWidgets.QScrollArea()
        self._fig_scroll.setWidgetResizable(True)
        self._fig_host = QtWidgets.QWidget()
        self._fig_host.setProperty("scrollbody", True)
        self._fig_grid = QtWidgets.QGridLayout(self._fig_host)
        self._fig_grid.setSpacing(12)
        self._fig_scroll.setWidget(self._fig_host)
        fl.addWidget(self._fig_scroll)
        self._tabs.addTab(fig_tab, "Figures Gallery")

        # Tab 1: Data & MedChem Tables (Descriptors, Pose Strain, Atom Descriptors, NMR Shifts)
        self.tables = MedChemTablesWidget(theme_name=self._theme)
        self._tabs.addTab(self.tables, "Data && MedChem Tables")

        # Tab 2: Dedicated Interactive 3D QVF Viewer
        self.qvf_viewer = QvfViewerWidget(theme_name=self._theme)
        self.qvf_viewer.exportRequested.connect(lambda: self._run_qvf_export())
        self._qvf_tab_idx = self._tabs.addTab(
            self.qvf_viewer,
            make_3d_viewer_icon(pal["accent"]),
            "3D QVF Viewer",
        )

        # Tab 3: Report, Partial-Charge Export & Manifest Verification
        rep_tab = QtWidgets.QWidget()
        rl = QtWidgets.QVBoxLayout(rep_tab)
        rl.setContentsMargins(10, 10, 10, 10)
        rl.setSpacing(10)

        # Partial-Charge Export Card (DFT -> MD / Docking, zero extra ORCA cost)
        chg_card = QtWidgets.QFrame()
        chg_card.setProperty("subcard", True)
        ccl = QtWidgets.QVBoxLayout(chg_card)
        ccl.setContentsMargins(12, 10, 12, 10)
        ccl.setSpacing(7)

        ch_row = QtWidgets.QHBoxLayout()
        ch_row.setSpacing(8)
        ch_title = QtWidgets.QLabel("MD & Docking Partial-Charge Export")
        ch_title.setProperty("role", "section-title")
        ch_row.addWidget(ch_title)

        ch_row.addWidget(QtWidgets.QLabel("Scheme:"))
        self._chg_scheme = QtWidgets.QComboBox()
        for sch in ("auto", "RESP", "CHELPG", "MBIS", "Hirshfeld", "Loewdin", "Mulliken"):
            self._chg_scheme.addItem(sch, sch)
        self._chg_scheme.setFixedWidth(120)
        ch_row.addWidget(self._chg_scheme)

        self._chg_sym_chk = QtWidgets.QCheckBox("Symmetry-average")
        self._chg_sym_chk.setChecked(True)
        self._chg_sym_chk.setToolTip("Average topologically & resonance-equivalent atoms before integer conservation.")
        ch_row.addWidget(self._chg_sym_chk)

        self._chg_fmt_checks: dict[str, QtWidgets.QCheckBox] = {}
        for fmt in ("mol2", "pqr", "sdf"):
            cb = QtWidgets.QCheckBox(f".{fmt}")
            cb.setChecked(True)
            self._chg_fmt_checks[fmt] = cb
            ch_row.addWidget(cb)

        ch_row.addStretch(1)
        self._btn_export_charges = QtWidgets.QPushButton("Export Partial Charges")
        self._btn_export_charges.setProperty("kind", "primary")
        self._btn_export_charges.setIcon(make_icon("charges", pal["accent_text"]))
        self._btn_export_charges.clicked.connect(lambda _=False: self._run_charge_export())
        ch_row.addWidget(self._btn_export_charges)
        ccl.addLayout(ch_row)

        self._charge_status = QtWidgets.QLabel(
            "Exports exact integer-conserved DFT partial charges directly from completed *_sp.out files (no ORCA rerun)."
        )
        self._charge_status.setProperty("role", "muted")
        self._charge_status.setWordWrap(True)
        ccl.addWidget(self._charge_status)
        rl.addWidget(chg_card)

        # Report, QVF & Verification action bar
        rbar = QtWidgets.QHBoxLayout()
        rbar.setSpacing(6)
        self._btn_verify = QtWidgets.QPushButton("Verify Run Manifest (SHA-256)")
        self._btn_verify.setIcon(make_icon("verify", pal["accent"]))
        self._btn_md = QtWidgets.QPushButton("Generate Markdown Report")
        self._btn_md.setProperty("kind", "primary")
        self._btn_docx = QtWidgets.QPushButton("Generate Word (.docx) Report")
        self._btn_qvf = QtWidgets.QPushButton("Export QVF Archives (.qvf)")
        self._btn_qvf.setToolTip(
            "Export finished ORCA single-point runs, vibrations, cube surfaces, and Fukui indices "
            "as .qvf archives (requires optional qvf writer)."
        )
        self._btn_verify.clicked.connect(self._run_verify)
        self._btn_md.clicked.connect(lambda: self._run_report("md"))
        self._btn_docx.clicked.connect(lambda: self._run_report("docx"))
        self._btn_qvf.clicked.connect(lambda _=False: self._run_qvf_export())
        for b in (self._btn_verify, self._btn_md, self._btn_docx, self._btn_qvf):
            rbar.addWidget(b)
        rbar.addStretch(1)
        rl.addLayout(rbar)

        self._verify_box = QtWidgets.QLabel(
            "Click 'Verify Run Manifest' to check SHA-256 file integrity against manifest.json, "
            "or generate reports, partial charges, and 3D QVF archives."
        )
        self._verify_box.setProperty("role", "guidance")
        self._verify_box.setWordWrap(True)
        rl.addWidget(self._verify_box)

        self._report_view = QtWidgets.QTextBrowser()
        self._report_view.setOpenExternalLinks(True)
        rl.addWidget(self._report_view, 1)
        self._report_tab_idx = self._tabs.addTab(rep_tab, "Report, Charges && Verify")

    # Backwards-compatible properties / helpers for existing GUI tests & callers
    @property
    def _table(self) -> QtWidgets.QTableWidget:
        return self.tables.descriptors_table

    def _filter_table(self, text: str) -> None:
        self.tables.filter_active(text)

    def wait_for_tasks(self, timeout_ms: int = 10_000) -> None:
        """Wait for any running async export/report/verify worker threads."""
        self._workers.wait_all(timeout_ms)

    def set_context(self, cfg: dict, project_dir: Path) -> None:
        self._cfg = copy.deepcopy(cfg)
        self._project_dir = project_dir
        exp_cfg = self._cfg.get("export") or {}
        idx = self._chg_scheme.findData(str(exp_cfg.get("charge_scheme") or "auto"))
        if idx >= 0:
            self._chg_scheme.setCurrentIndex(idx)
        self._chg_sym_chk.setChecked(bool(exp_cfg.get("symmetry_average", True)))
        fmts = exp_cfg.get("formats") or ["mol2", "pqr", "sdf"]
        if isinstance(fmts, str):
            fmts = [x.strip().lower() for x in fmts.split(",") if x.strip()]
        for fmt, cb in self._chg_fmt_checks.items():
            cb.setChecked(fmt in fmts)
        self.refresh()

    def _work_dir(self) -> Path:
        raw = self._cfg.get("execution", {}).get("work_dir", "runs")
        return _resolve_dir(raw, self._project_dir)

    def refresh(self) -> None:
        if not self._cfg:
            return
        work = self._work_dir()
        full_txt = f"Output directory: {work}"
        self._work_lbl.setToolTip(str(work))
        fm = self._work_lbl.fontMetrics()
        self._work_lbl.setText(fm.elidedText(full_txt, QtCore.Qt.TextElideMode.ElideMiddle, 520))
        self._load_figures(work)
        self.tables.load_directory(work, self._project_dir)
        md_file = work / "report.md"
        if md_file.is_file():
            self._report_view.setSearchPaths([str(work), str(work / "figures")])
            self._report_view.setMarkdown(md_file.read_text(encoding="utf-8", errors="replace"))
        self.qvf_viewer.load_directory(work / "qvf")

    def set_theme(self, theme_name: str) -> None:
        self._theme = "light" if theme_name == "light" else "dark"
        pal = get_palette(self._theme)
        self.tables.set_theme(self._theme)
        self.qvf_viewer.set_theme(self._theme)
        self._btn_3d_viewer.setIcon(make_3d_viewer_icon(pal["accent_text"]))
        self._btn_charges_jump.setIcon(make_icon("charges", pal["accent"]))
        self._btn_export_charges.setIcon(make_icon("charges", pal["accent_text"]))
        self._btn_verify.setIcon(make_icon("verify", pal["accent"]))
        self._tabs.setTabIcon(self._qvf_tab_idx, make_3d_viewer_icon(pal["accent"]))

    def _load_figures(self, work: Path) -> None:
        _clear_layout(self._fig_grid)
        figs_dir = work / "figures"
        self._fig_paths = sorted(figs_dir.glob("*.png")) if figs_dir.is_dir() else []
        self.figuresChanged.emit(len(self._fig_paths))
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
            cl.setContentsMargins(12, 11, 12, 11)
            cl.setSpacing(7)

            hdr = QtWidgets.QHBoxLayout()
            hdr.setSpacing(6)
            title_col = QtWidgets.QVBoxLayout()
            title_col.setSpacing(2)
            human_title = report.FIGURE_TITLES.get(img_path.stem, img_path.stem.replace("_", " ").title())
            name_lbl = QtWidgets.QLabel(human_title)
            name_lbl.setStyleSheet("font-size: 13px; font-weight: 700;")
            name_lbl.setWordWrap(True)
            stem_row = QtWidgets.QHBoxLayout()
            stem_row.setSpacing(4)
            stem_lbl = QtWidgets.QLabel(img_path.stem)
            stem_lbl.setProperty("role", "mono")
            stem_row.addWidget(stem_lbl)
            for ext in ("png", "pdf", "svg"):
                if img_path.with_suffix(f".{ext}").exists():
                    pill = QtWidgets.QLabel(ext.upper())
                    pill.setProperty("badge", "accent" if ext == "pdf" else "muted")
                    stem_row.addWidget(pill)
            stem_row.addStretch(1)
            title_col.addWidget(name_lbl)
            title_col.addLayout(stem_row)
            hdr.addLayout(title_col, 1)

            open_btn = QtWidgets.QPushButton("Zoom")
            open_btn.setProperty("kind", "primary")
            open_btn.setProperty("compact", True)
            open_btn.clicked.connect(lambda _=False, i=idx: self._open_lightbox(i))
            hdr.addWidget(open_btn, 0, QtCore.Qt.AlignmentFlag.AlignTop)
            pdf_path = img_path.with_suffix(".pdf")
            if pdf_path.exists():
                pdf_btn = QtWidgets.QPushButton("PDF")
                pdf_btn.setProperty("compact", True)
                pdf_btn.clicked.connect(
                    lambda _=False, p=pdf_path:
                    QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(str(p)))
                )
                hdr.addWidget(pdf_btn, 0, QtCore.Qt.AlignmentFlag.AlignTop)
            cl.addLayout(hdr)

            thumb = QtWidgets.QLabel()
            thumb.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
            pix = QtGui.QPixmap(str(img_path))
            if not pix.isNull():
                thumb.setPixmap(pix.scaled(460, 285, QtCore.Qt.AspectRatioMode.KeepAspectRatio,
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

    def _effective_cfg(self) -> dict:
        return _resolved_cfg_for_project(self._cfg, self._project_dir)

    def _run_verify(self) -> None:
        eff = self._effective_cfg()
        self._verify_box.setText("Verifying run manifest (SHA-256)...")
        self._btn_verify.setEnabled(False)

        def _done(ok_flag: bool, res: object, err: str) -> None:
            self._btn_verify.setEnabled(True)
            if not ok_flag or not isinstance(res, dict):
                self._verify_box.setText(f"Verification unavailable: {err}")
                return
            man = res["manifest"]
            n_bad = len(res["missing"]) + len(res["changed"])
            n_failed = len(res.get("failed_outputs") or [])
            summary = (
                f"Verified {res['ok']} file(s) against manifest.json "
                f"(ORCA {man.get('orca_version') or 'unknown'}, config_sha {man.get('config_sha')}).\n"
                f"Missing: {len(res['missing'])} | Changed: {len(res['changed'])} | "
                f"Failed outputs: {n_failed} | "
                f"Unlisted: {len(res['unlisted'])} | Config edited since run: {res.get('config_changed', False)}"
            )
            passed = (n_bad == 0 and n_failed == 0 and not res["unlisted"] and not res.get("config_changed"))
            prefix = "PASS — " if passed else "NOTICE — "
            self._verify_box.setText(prefix + summary)

        self._workers.launch(lambda: provenance.verify(eff), _done, key="results_verify")

    def _run_report(self, fmt: str) -> None:
        work = self._work_dir()
        out = work / f"report.{fmt}"
        eff = self._effective_cfg()
        self._verify_box.setText(f"Generating {fmt.upper()} report...")
        self._btn_md.setEnabled(False)
        self._btn_docx.setEnabled(False)

        def _done(ok_flag: bool, rc: object, err: str) -> None:
            self._btn_md.setEnabled(True)
            self._btn_docx.setEnabled(True)
            if not ok_flag or rc != 0:
                msg = (f"Could not generate {fmt.upper()} report"
                       + (f": {err}" if err else " (ensure descriptors.csv exists"
                          + (" and python-docx is installed)." if fmt == "docx" else ").")))
                self._verify_box.setText(msg)
                return
            if fmt == "md" and out.is_file():
                self._report_view.setSearchPaths([str(work), str(work / "figures")])
                self._report_view.setMarkdown(out.read_text(encoding="utf-8", errors="replace"))
                self._verify_box.setText(f"PASS — Wrote Markdown report to {out}")
            elif fmt == "docx":
                self._verify_box.setText(f"PASS — Wrote Word report to {out}")

        self._workers.launch(lambda: report.run(eff, output=out, fmt=fmt), _done, key=f"report_{fmt}")

    def _run_charge_export(self, outdir: Path | str | None = None) -> None:
        work = self._work_dir()
        if not work.is_dir():
            msg = f"Charge export: output directory {work} does not exist yet. Run the DFT pipeline first."
            self._charge_status.setText(msg)
            self._verify_box.setText(msg)
            return

        scheme = str(self._chg_scheme.currentData() or "auto")
        sym_avg = self._chg_sym_chk.isChecked()
        fmts = [fmt for fmt, cb in self._chg_fmt_checks.items() if cb.isChecked()]
        if not fmts:
            fmts = ["mol2", "pqr", "sdf"]
        dest = Path(outdir) if outdir is not None else (work / "charges")
        eff = self._effective_cfg()

        self._btn_export_charges.setEnabled(False)
        self._charge_status.setText(f"Exporting {scheme} partial charges ({', '.join(fmts)})...")

        def _done(ok_flag: bool, written: object, err: str) -> None:
            self._btn_export_charges.setEnabled(True)
            if not ok_flag:
                msg = f"Charge export failed: {err}"
                self._charge_status.setText(msg)
                self._verify_box.setText(msg)
                return
            files = list(written) if isinstance(written, list) else []
            if not files:
                msg = f"Charge export: no completed *_sp.out runs found in {work}."
                self._charge_status.setText(msg)
                self._verify_box.setText(msg)
                return
            names = ", ".join(Path(p).name for p in files[:6])
            extra = f" (+{len(files) - 6} more)" if len(files) > 6 else ""
            msg = f"PASS — Exported {len(files)} file(s) to {dest}: {names}{extra}"
            self._charge_status.setText(msg)
            self._verify_box.setText(msg)

        self._workers.launch(
            lambda: charge_export.export_run(
                eff, out_dir=dest, scheme=scheme, formats=fmts, symmetry_average=sym_avg
            ),
            _done,
            key="charge_export",
        )

    def has_running_tasks(self) -> bool:
        return self._workers.has_running()

    def _run_qvf_export(self, outdir: Path | str | None = None) -> int:
        if self._qvf_running:
            return 0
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

        eff = self._effective_cfg()
        self._qvf_running = True
        self._btn_qvf.setEnabled(False)
        self._btn_3d_viewer.setEnabled(False)
        self._verify_box.setText(f"Exporting QVF archives into {dest}...")

        def _done(ok_flag: bool, rc: object, err: str) -> None:
            self._qvf_running = False
            self._btn_qvf.setEnabled(True)
            self._btn_3d_viewer.setEnabled(True)
            if not ok_flag:
                self._verify_box.setText(f"QVF export failed: {err}")
                return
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

        self._workers.launch(lambda: qvf_export.run(eff, outdir=str(dest)), _done, key="qvf_export")
        return 0

    def _open_3d_viewer(self) -> None:
        if self._qvf_running:
            return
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


# ============================================================================== 6. Diagnostics & Guide
class DoctorPage(QtWidgets.QWidget):
    """System diagnostics: ORCA discovery, PyMOL, CPU/RAM, Python packages, and manifest integrity."""

    recheckRequested = QtCore.Signal()
    pathRemembered = QtCore.Signal(str, str)

    def __init__(self, theme_name: str = "dark", parent=None) -> None:
        super().__init__(parent)
        self._theme = "light" if theme_name == "light" else "dark"
        self._installer = PackageInstaller(self)
        self._workers = WorkerTracker(self)
        self._last_info: dict = {}
        self._cfg: dict = {}
        self._project_dir: Path = Path.cwd()
        self._installer.logLine.connect(self._append_install_log)
        self._installer.finishedInstall.connect(self._on_install_finished)

        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(6, 4, 12, 12)
        lay.setSpacing(10)

        top = QtWidgets.QHBoxLayout()
        tc = QtWidgets.QVBoxLayout()
        tc.setSpacing(2)
        title = QtWidgets.QLabel("System & Toolchain Diagnostics")
        title.setProperty("role", "page-title")
        sub = QtWidgets.QLabel("Inspect ORCA, PyMOL, hardware resources, Python libraries, and project manifest integrity.")
        sub.setProperty("role", "muted")
        sub.setWordWrap(True)
        tc.addWidget(title)
        tc.addWidget(sub)
        top.addLayout(tc, 1)

        self._install_desktop_btn = QtWidgets.QPushButton("Install Desktop Icon")
        self._install_desktop_btn.setToolTip(
            "Install dftfig into the Linux application menu and place a launcher shortcut on ~/Desktop."
        )
        self._install_desktop_btn.setVisible(sys.platform.startswith("linux"))
        self._install_desktop_btn.clicked.connect(self.install_desktop_icon)
        top.addWidget(self._install_desktop_btn)

        self._install_all_btn = QtWidgets.QPushButton("Install Missing")
        self._install_all_btn.setProperty("kind", "primary")
        self._install_all_btn.setEnabled(False)
        self._install_all_btn.clicked.connect(self._install_all_missing)
        top.addWidget(self._install_all_btn)

        self._recheck_btn = QtWidgets.QPushButton("Re-check Environment")
        self._recheck_btn.clicked.connect(self.recheckRequested.emit)
        top.addWidget(self._recheck_btn)
        lay.addLayout(top)

        self._desktop_status_lbl = QtWidgets.QLabel()
        self._desktop_status_lbl.setProperty("role", "guidance")
        self._desktop_status_lbl.setWordWrap(True)
        self._desktop_status_lbl.setVisible(False)
        lay.addWidget(self._desktop_status_lbl)

        # Active-project manifest integrity card
        self._manifest_card = QtWidgets.QFrame()
        self._manifest_card.setProperty("card", True)
        ml = QtWidgets.QHBoxLayout(self._manifest_card)
        ml.setContentsMargins(14, 10, 14, 10)
        ml.setSpacing(10)

        mcol = QtWidgets.QVBoxLayout()
        mcol.setSpacing(3)
        mhdr = QtWidgets.QHBoxLayout()
        mtitle = QtWidgets.QLabel("Active Project Manifest Integrity (dft verify)")
        mtitle.setProperty("role", "section-title")
        self._manifest_badge = QtWidgets.QLabel("Not checked")
        self._manifest_badge.setProperty("badge", "muted")
        mhdr.addWidget(mtitle)
        mhdr.addWidget(self._manifest_badge)
        mhdr.addStretch(1)
        mcol.addLayout(mhdr)

        self._manifest_detail = QtWidgets.QLabel(
            "Verify SHA-256 checksums, config hash, and ORCA version recorded in runs/manifest.json."
        )
        self._manifest_detail.setProperty("role", "muted")
        self._manifest_detail.setWordWrap(True)
        mcol.addWidget(self._manifest_detail)
        ml.addLayout(mcol, 1)

        pal = get_palette(self._theme)
        self._btn_manifest_verify = QtWidgets.QPushButton("Verify Manifest")
        self._btn_manifest_verify.setProperty("kind", "primary")
        self._btn_manifest_verify.setIcon(make_icon("verify", pal["accent_text"]))
        self._btn_manifest_verify.clicked.connect(self.verify_project_manifest)
        ml.addWidget(self._btn_manifest_verify)
        lay.addWidget(self._manifest_card)

        # Executable cards
        exe_card = QtWidgets.QFrame()
        exe_card.setProperty("card", True)
        el = QtWidgets.QGridLayout(exe_card)
        el.setContentsMargins(14, 11, 14, 11)
        el.setSpacing(8)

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
        il.setContentsMargins(14, 11, 14, 11)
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
        self._install_log.setMaximumHeight(165)
        il.addWidget(self._install_log)
        lay.addWidget(self._install_card)

    def set_theme(self, theme_name: str) -> None:
        self._theme = "light" if theme_name == "light" else "dark"
        pal = get_palette(self._theme)
        self._btn_manifest_verify.setIcon(make_icon("verify", pal["accent_text"]))
        if self._last_info:
            self.update_info(self._last_info)

    def set_project_context(self, cfg: dict, project_dir: Path) -> None:
        self._cfg = copy.deepcopy(cfg)
        self._project_dir = project_dir
        work = _resolve_dir(self._cfg.get("execution", {}).get("work_dir", "runs"), project_dir)
        man = work / "manifest.json"
        if man.is_file():
            self._manifest_detail.setText(f"Found {man}. Click 'Verify Manifest' to audit SHA-256 checksums.")
        else:
            self._manifest_detail.setText(f"No manifest.json found yet in {work}.")
            self._set_manifest_badge("No Run Yet", "muted")

    def _set_manifest_badge(self, text: str, tone: str) -> None:
        self._manifest_badge.setText(text)
        self._manifest_badge.setProperty("badge", tone)
        self._manifest_badge.style().unpolish(self._manifest_badge)
        self._manifest_badge.style().polish(self._manifest_badge)

    def verify_project_manifest(self) -> None:
        if not self._cfg:
            self._set_manifest_badge("No Project", "muted")
            return
        eff = _resolved_cfg_for_project(self._cfg, self._project_dir)
        self._btn_manifest_verify.setEnabled(False)
        self._set_manifest_badge("Checking...", "accent")

        def _done(ok_flag: bool, res: object, err: str) -> None:
            self._btn_manifest_verify.setEnabled(True)
            if not ok_flag or not isinstance(res, dict):
                self._set_manifest_badge("Missing / Error", "warn")
                self._manifest_detail.setText(err or "No manifest.json found.")
                return
            man = res["manifest"]
            n_bad = len(res["missing"]) + len(res["changed"])
            if n_bad == 0 and not res["unlisted"] and not res.get("config_changed"):
                self._set_manifest_badge("VERIFIED", "ok")
            elif n_bad > 0:
                self._set_manifest_badge("MISMATCH", "bad")
            else:
                self._set_manifest_badge("NOTICE", "warn")
            self._manifest_detail.setText(
                f"{res['ok']} file(s) OK  |  Missing: {len(res['missing'])}  |  Changed: {len(res['changed'])}  |  "
                f"Unlisted: {len(res['unlisted'])}  |  config_sha: {man.get('config_sha')}  |  "
                f"ORCA: {man.get('orca_version') or 'unknown'}"
            )

        self._workers.launch(lambda: provenance.verify(eff), _done, key="doctor_verify")

    def wait_for_tasks(self, timeout_ms: int = 10_000) -> None:
        self._workers.wait_all(timeout_ms)

    def install_desktop_icon(self) -> None:
        """Install Linux app-menu & ~/Desktop launcher off the UI thread."""
        from . import install_desktop_entry

        self._install_desktop_btn.setEnabled(False)
        self._desktop_status_lbl.setText("Installing dftfig desktop icon and launcher...")
        self._desktop_status_lbl.setVisible(True)

        def _done(ok_flag: bool, rc: object, err: str) -> None:
            self._install_desktop_btn.setEnabled(True)
            if ok_flag and rc == 0:
                self._install_desktop_btn.setText("Desktop Icon Installed")
                self._desktop_status_lbl.setText(
                    "PASS — Installed dftfig icon (~/.local/share/icons/hicolor/scalable/apps/dftfig.svg), "
                    "application menu entry, and ~/Desktop/dftfig.desktop shortcut."
                )
            else:
                self._desktop_status_lbl.setText(f"Could not install desktop icon: {err or rc}")

        self._workers.launch(
            lambda: install_desktop_entry(desktop_shortcut=True),
            _done,
            key="install_desktop",
        )

    def has_running_tasks(self) -> bool:
        return self._workers.has_running()

    def is_installing(self) -> bool:
        return self._installer.is_running()

    def stop_install(self) -> None:
        self._installer.stop()
        self._installer.wait_stopped(2000)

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
        pal = get_palette(self._theme)
        ok_col = QtGui.QColor(pal["ok"])
        warn_col = QtGui.QColor(pal["warn"])
        bad_col = QtGui.QColor(pal["bad"])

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
            item.setForeground(ok_col if p["ok"] else (bad_col if p["required"] else warn_col))
            self._pkg_table.setItem(r, 3, item)

            spec = str(p.get("pip_spec") or "").strip()
            if not p["ok"] and spec:
                btn = QtWidgets.QPushButton("Install")
                btn.setProperty("compact", True)
                btn.setEnabled(not busy)
                btn.clicked.connect(
                    lambda _=False, s=spec, lbl=p["label"]: self._start_install([(lbl, ["-m", "pip", "install", s])])
                )
                self._pkg_table.setCellWidget(r, 4, btn)
            else:
                self._pkg_table.removeCellWidget(r, 4)
                act = QtWidgets.QTableWidgetItem("Installed" if p["ok"] else "")
                if p["ok"]:
                    act.setForeground(ok_col)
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


class ToolsPage(QtWidgets.QWidget):
    """Unified Diagnostics & Guide workspace (Page 5) with 2 clean tabs."""

    def __init__(self, theme_name: str = "dark", parent=None) -> None:
        super().__init__(parent)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)

        self._tabs = QtWidgets.QTabWidget()
        self.doctor_page = DoctorPage(theme_name=theme_name)
        self.guide_page = GuidePage(theme_name=theme_name)
        self._tabs.addTab(self.doctor_page, "Toolchain && Manifest Diagnostics")
        self._tabs.addTab(self.guide_page, "Researcher Guide && DFT Primer")
        lay.addWidget(self._tabs, 1)

    def open_diagnostics(self) -> None:
        self._tabs.setCurrentWidget(self.doctor_page)

    def open_guide(self) -> None:
        self._tabs.setCurrentWidget(self.guide_page)

    def set_theme(self, theme_name: str) -> None:
        self.doctor_page.set_theme(theme_name)
        self.guide_page.set_theme(theme_name)


__all__ = [
    "DashboardPage",
    "DoctorPage",
    "GuidePage",
    "MoleculesPage",
    "ResultsPage",
    "RunPage",
    "SettingsPage",
    "ToolsPage",
    "WorkflowPage",
]
