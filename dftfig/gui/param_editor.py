"""Full parameter interactive editor backed directly by dftfig.params and dftfig.wizard."""
from __future__ import annotations

import copy
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets

from .. import config as C
from .. import params as P
from .. import wizard as W

_KV_HEADERS: dict[str, tuple[str, str]] = {
    "molecules.definitions": ("Molecule", "SMILES"),
    "molecules.charges": ("Molecule", "Charge (int)"),
    "molecules.multiplicities": ("Molecule", "Multiplicity (2S+1)"),
    "figures.labels": ("Molecule", "Display Label"),
}
_INT_KVLIST_KEYS: frozenset[str] = frozenset({
    "molecules.charges",
    "molecules.multiplicities",
})


def _tag_badges(tags: tuple) -> str:
    names = {P.TAG_RECOMMENDED: "recommended", P.TAG_FAST: "fast"}
    parts = [f"[{names[t]}]" for t in tags if t in names]
    return " ".join(parts)


class ParamCard(QtWidgets.QFrame):
    """Card widget for a single Param with typed input, recommendation, and guidance."""

    valueChanged = QtCore.Signal(str, object)

    def __init__(self, param: P.Param, initial_value, parent=None) -> None:
        super().__init__(parent)
        self.param = param
        self._updating = False
        self._relevant = True
        self._choice_list = (W._choices(param)
                             if (param.kind in ("choice", "multichoice") or param.choices)
                             else [])

        self.setProperty("card", True)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(14, 12, 14, 12)
        lay.setSpacing(7)

        # Header row: label + unit + key + badges + control
        head = QtWidgets.QHBoxLayout()
        head.setSpacing(8)

        title_col = QtWidgets.QVBoxLayout()
        title_col.setSpacing(3)

        row1 = QtWidgets.QHBoxLayout()
        row1.setSpacing(6)
        lbl = QtWidgets.QLabel(param.label + (f" ({param.unit})" if param.unit else ""))
        lbl.setStyleSheet("font-size: 13px; font-weight: 700;")
        row1.addWidget(lbl)

        key_lbl = QtWidgets.QLabel(param.key)
        key_lbl.setProperty("role", "mono")
        row1.addWidget(key_lbl)

        if param.advanced:
            adv = QtWidgets.QLabel("Advanced")
            adv.setProperty("badge", "violet")
            row1.addWidget(adv)

        self._inactive_pill = QtWidgets.QLabel("Inactive (gated off)")
        self._inactive_pill.setProperty("badge", "warn")
        self._inactive_pill.setVisible(False)
        row1.addWidget(self._inactive_pill)
        row1.addStretch(1)
        title_col.addLayout(row1)

        rec_row = QtWidgets.QHBoxLayout()
        rec_row.setSpacing(6)
        rec_pill = QtWidgets.QLabel(f"Recommended: {W._recommendation(param)}")
        rec_pill.setProperty("badge", "ok")
        rec_row.addWidget(rec_pill)
        rec_row.addStretch(1)
        title_col.addLayout(rec_row)

        head.addLayout(title_col, 1)

        # Control widget(s)
        self._control_host = QtWidgets.QWidget()
        self._control_host.setMinimumWidth(250)
        ctrl_lay = QtWidgets.QVBoxLayout(self._control_host)
        ctrl_lay.setContentsMargins(0, 0, 0, 0)
        ctrl_lay.setSpacing(4)
        self._build_control(ctrl_lay, initial_value)
        head.addWidget(self._control_host, 0, QtCore.Qt.AlignmentFlag.AlignTop)

        lay.addLayout(head)

        if param.help:
            help_lbl = QtWidgets.QLabel(param.help)
            help_lbl.setWordWrap(True)
            lay.addWidget(help_lbl)

        if param.guidance:
            g_lbl = QtWidgets.QLabel(f"How to choose: {param.guidance}")
            g_lbl.setProperty("role", "guidance")
            g_lbl.setWordWrap(True)
            lay.addWidget(g_lbl)

        if param.cost:
            c_lbl = QtWidgets.QLabel(f"Cost: {param.cost}")
            c_lbl.setProperty("role", "cost")
            c_lbl.setWordWrap(True)
            lay.addWidget(c_lbl)

    def _build_control(self, lay: QtWidgets.QVBoxLayout, value) -> None:
        p = self.param
        if p.kind == "choice":
            self._combo = QtWidgets.QComboBox()
            self._combo.setMinimumWidth(260)
            for c in self._choice_list:
                tag_txt = _tag_badges(c.tags)
                text = f"{c.value} — {c.label}" + (f"  {tag_txt}" if tag_txt else "")
                self._combo.addItem(text, c.value)
            self._choice_detail = QtWidgets.QLabel()
            self._choice_detail.setProperty("role", "muted")
            self._choice_detail.setStyleSheet("font-size: 11px;")
            self._choice_detail.setWordWrap(True)
            self._combo.currentIndexChanged.connect(self._on_choice_changed)
            lay.addWidget(self._combo)
            lay.addWidget(self._choice_detail)
            self.set_value(value)

        elif p.kind == "bool":
            self._chk = QtWidgets.QCheckBox("Enabled")
            self._chk.toggled.connect(self._on_bool_changed)
            lay.addWidget(self._chk)
            self.set_value(value)

        elif p.kind == "int":
            self._spin = QtWidgets.QSpinBox()
            self._spin.setRange(
                int(p.minimum) if p.minimum is not None else -1_000_000,
                int(p.maximum) if p.maximum is not None else 1_000_000,
            )
            if p.unit:
                self._spin.setSuffix(f" {p.unit}")
            self._spin.valueChanged.connect(self._on_spin_changed)
            lay.addWidget(self._spin)
            self.set_value(value)

        elif p.kind == "float":
            self._dspin = QtWidgets.QDoubleSpinBox()
            lo = float(p.minimum) if p.minimum is not None else -1e9
            hi = float(p.maximum) if p.maximum is not None else 1e9
            self._dspin.setRange(lo, hi)
            default_f = float(p.default if p.default is not None else (7.4 if p.key == "molecules.protonation_ph" else 0.0))
            if abs(default_f) > 0 and abs(default_f) < 0.01:
                self._dspin.setDecimals(5)
                self._dspin.setSingleStep(0.0005)
            elif p.key == "molecules.protonation_ph":
                self._dspin.setDecimals(2)
                self._dspin.setSingleStep(0.1)
            else:
                self._dspin.setDecimals(3)
                self._dspin.setSingleStep(0.1)
            if p.unit:
                self._dspin.setSuffix(f" {p.unit}")
            self._dspin.setValue(default_f)
            self._dspin.valueChanged.connect(self._on_dspin_changed)
            if p.nullable:
                row = QtWidgets.QHBoxLayout()
                row.setSpacing(8)
                self._null_chk = QtWidgets.QCheckBox("Enabled")
                self._null_chk.toggled.connect(self._on_nullable_float_toggled)
                row.addWidget(self._null_chk)
                row.addWidget(self._dspin, 1)
                lay.addLayout(row)
            else:
                self._null_chk = None
                lay.addWidget(self._dspin)
            self.set_value(value)

        elif p.kind == "path":
            row = QtWidgets.QHBoxLayout()
            row.setSpacing(6)
            self._edit = QtWidgets.QLineEdit()
            self._edit.setPlaceholderText("(auto / empty)")
            self._edit.editingFinished.connect(self._on_str_changed)
            browse = QtWidgets.QPushButton("Browse...")
            browse.clicked.connect(self._browse_path)
            row.addWidget(self._edit, 1)
            row.addWidget(browse)
            lay.addLayout(row)
            self.set_value(value)

        elif p.kind == "str" and self._choice_list:
            self._combo = QtWidgets.QComboBox()
            self._combo.setEditable(True)
            self._combo.setInsertPolicy(QtWidgets.QComboBox.InsertPolicy.NoInsert)
            self._combo.setMinimumWidth(260)
            for idx, c in enumerate(self._choice_list):
                tag_txt = _tag_badges(c.tags)
                disp = f"(auto) — {c.label}" if c.value == "" else f"{c.value} — {c.label}"
                text = disp + (f"  {tag_txt}" if tag_txt else "")
                self._combo.addItem(text, c.value)
                self._combo.setItemData(idx, f"{c.label}: {c.detail}", QtCore.Qt.ItemDataRole.ToolTipRole)
            self._combo.lineEdit().setPlaceholderText("Select preset or type any ORCA keyword...")
            self._choice_detail = QtWidgets.QLabel()
            self._choice_detail.setProperty("role", "muted")
            self._choice_detail.setStyleSheet("font-size: 11px;")
            self._choice_detail.setWordWrap(True)
            self._combo.currentIndexChanged.connect(self._on_str_choice_changed)
            self._combo.lineEdit().editingFinished.connect(self._on_str_choice_changed)
            lay.addWidget(self._combo)
            lay.addWidget(self._choice_detail)
            self.set_value(value)

        elif p.kind == "str":
            self._edit = QtWidgets.QLineEdit()
            self._edit.setPlaceholderText("(blank)")
            self._edit.editingFinished.connect(self._on_str_changed)
            lay.addWidget(self._edit)
            self.set_value(value)

        elif p.kind == "multichoice":
            self._multi_checks: list[tuple[str, QtWidgets.QCheckBox]] = []
            box = QtWidgets.QWidget()
            grid = QtWidgets.QGridLayout(box)
            grid.setContentsMargins(0, 0, 0, 0)
            grid.setSpacing(4)
            for idx, c in enumerate(self._choice_list):
                chk = QtWidgets.QCheckBox(c.value)
                chk.setToolTip(f"{c.label}: {c.detail}")
                chk.toggled.connect(self._on_multi_changed)
                grid.addWidget(chk, idx // 2, idx % 2)
                self._multi_checks.append((str(c.value), chk))
            self._extra_multi = QtWidgets.QLineEdit()
            self._extra_multi.setPlaceholderText("Extra comma-separated entries (optional)")
            self._extra_multi.editingFinished.connect(self._on_multi_changed)
            lay.addWidget(box)
            lay.addWidget(self._extra_multi)
            self.set_value(value)

        elif p.kind == "kvlist":
            self._kv_table = QtWidgets.QTableWidget(0, 2)
            self._kv_table.setHorizontalHeaderLabels(list(_KV_HEADERS.get(p.key, ("Key", "Value"))))
            self._kv_table.horizontalHeader().setStretchLastSection(True)
            self._kv_table.verticalHeader().setVisible(False)
            self._kv_table.setMinimumHeight(105)
            self._kv_table.setMaximumHeight(160)
            self._kv_table.itemChanged.connect(self._on_kv_changed)
            lay.addWidget(self._kv_table)

            btns = QtWidgets.QHBoxLayout()
            add_btn = QtWidgets.QPushButton("+ Row")
            rem_btn = QtWidgets.QPushButton("- Remove")
            add_btn.clicked.connect(self._add_kv_row)
            rem_btn.clicked.connect(self._remove_kv_row)
            btns.addWidget(add_btn)
            btns.addWidget(rem_btn)
            btns.addStretch(1)
            lay.addLayout(btns)
            self.set_value(value)

    # --- Syncing & signals ---
    def set_value(self, value) -> None:
        self._updating = True
        try:
            k = self.param.kind
            if k == "choice":
                idx = self._combo.findData(value)
                if idx < 0 and value is not None:
                    self._combo.addItem(str(value), value)
                    idx = self._combo.findData(value)
                if idx >= 0:
                    self._combo.setCurrentIndex(idx)
                self._refresh_choice_detail()
            elif k == "bool":
                on = bool(value)
                self._chk.setChecked(on)
                self._chk.setText("Enabled (on)" if on else "Disabled (off)")
            elif k == "int":
                self._spin.setValue(int(value or 0))
            elif k == "float":
                if self.param.nullable and self._null_chk is not None:
                    enabled = value is not None
                    self._null_chk.setChecked(enabled)
                    self._null_chk.setText("Enabled (on)" if enabled else "Disabled (off)")
                    self._dspin.setEnabled(enabled)
                    if enabled:
                        self._dspin.setValue(float(value))
                else:
                    self._dspin.setValue(float(value if value is not None else 0.0))
            elif k == "str" and self._choice_list:
                sval = "" if value is None else str(value)
                idx = self._combo.findData(sval)
                if idx >= 0:
                    self._combo.setCurrentIndex(idx)
                else:
                    self._combo.setCurrentIndex(-1)
                    self._combo.setEditText(sval)
                self._combo.lineEdit().setCursorPosition(0)
                self._refresh_choice_detail(sval)
            elif k in ("str", "path"):
                self._edit.setText("" if value is None else str(value))
                self._edit.setCursorPosition(0)
            elif k == "multichoice":
                selected = [str(v) for v in (value or [])]
                known = {v for v, _ in self._multi_checks}
                for val, chk in self._multi_checks:
                    chk.setChecked(val in selected)
                extras = [s for s in selected if s not in known]
                self._extra_multi.setText(", ".join(extras))
            elif k == "kvlist":
                d = value if isinstance(value, dict) else {}
                self._kv_table.setRowCount(0)
                for key, val in d.items():
                    r = self._kv_table.rowCount()
                    self._kv_table.insertRow(r)
                    self._kv_table.setItem(r, 0, QtWidgets.QTableWidgetItem(str(key)))
                    self._kv_table.setItem(r, 1, QtWidgets.QTableWidgetItem(str(val)))
        finally:
            self._updating = False

    def _refresh_choice_detail(self, val=None) -> None:
        if val is None:
            val = self._resolve_str_choice() if (self.param.kind == "str" and self._choice_list) else self._combo.currentData()
        detail = ""
        for c in self._choice_list:
            if c.value == val:
                detail = c.detail
                break
        if not detail and self.param.kind == "str" and self._choice_list and val:
            detail = f"Custom ORCA value: {val}"
        self._choice_detail.setText(detail)
        self._choice_detail.setVisible(bool(detail))

    def _resolve_str_choice(self) -> str:
        txt = self._combo.currentText()
        idx = self._combo.findText(txt)
        if idx >= 0:
            return str(self._combo.itemData(idx) or "")
        s = txt.strip()
        return "" if s.startswith("(auto)") else s

    def _on_choice_changed(self) -> None:
        self._refresh_choice_detail()
        if not self._updating:
            self.valueChanged.emit(self.param.key, self._combo.currentData())

    def _on_str_choice_changed(self) -> None:
        val = self._resolve_str_choice()
        self._refresh_choice_detail(val)
        if not self._updating:
            self.valueChanged.emit(self.param.key, val)

    def _on_bool_changed(self, on: bool) -> None:
        self._chk.setText("Enabled (on)" if on else "Disabled (off)")
        if not self._updating:
            self.valueChanged.emit(self.param.key, bool(on))

    def _on_spin_changed(self, val: int) -> None:
        if not self._updating:
            self.valueChanged.emit(self.param.key, int(val))

    def _on_dspin_changed(self, val: float) -> None:
        if not self._updating:
            if self.param.nullable and self._null_chk is not None and not self._null_chk.isChecked():
                return
            self.valueChanged.emit(self.param.key, float(val))

    def _on_nullable_float_toggled(self, on: bool) -> None:
        self._null_chk.setText("Enabled (on)" if on else "Disabled (off)")
        self._dspin.setEnabled(bool(on))
        if not self._updating:
            self.valueChanged.emit(self.param.key, float(self._dspin.value()) if on else None)

    def _on_str_changed(self) -> None:
        if not self._updating:
            self.valueChanged.emit(self.param.key, self._edit.text().strip())

    def _browse_path(self) -> None:
        cur = self._edit.text().strip() or str(Path.cwd())
        if self.param.key.endswith("_dir"):
            picked = QtWidgets.QFileDialog.getExistingDirectory(self, self.param.label, cur)
        else:
            picked, _ = QtWidgets.QFileDialog.getOpenFileName(self, self.param.label, cur)
        if picked:
            self._edit.setText(picked)
            if not self._updating:
                self.valueChanged.emit(self.param.key, picked)

    def _on_multi_changed(self) -> None:
        if self._updating:
            return
        vals = [v for v, chk in self._multi_checks if chk.isChecked()]
        extra_txt = self._extra_multi.text().strip()
        if extra_txt:
            for item in extra_txt.split(","):
                item = item.strip()
                if item and item not in vals:
                    vals.append(item)
        self.valueChanged.emit(self.param.key, vals)

    def _add_kv_row(self) -> None:
        self._updating = True
        r = self._kv_table.rowCount()
        self._kv_table.insertRow(r)
        self._kv_table.setItem(r, 0, QtWidgets.QTableWidgetItem(""))
        self._kv_table.setItem(r, 1, QtWidgets.QTableWidgetItem(""))
        self._updating = False
        self._kv_table.editItem(self._kv_table.item(r, 0))

    def _remove_kv_row(self) -> None:
        row = self._kv_table.currentRow()
        if row >= 0:
            self._kv_table.removeRow(row)
            self._on_kv_changed()

    def _on_kv_changed(self) -> None:
        if self._updating:
            return
        is_int = self.param.key in _INT_KVLIST_KEYS
        out: dict[str, object] = {}
        self._updating = True
        try:
            for r in range(self._kv_table.rowCount()):
                k_it = self._kv_table.item(r, 0)
                v_it = self._kv_table.item(r, 1)
                k = k_it.text().strip() if k_it else ""
                v = v_it.text().strip() if v_it else ""
                if not is_int:
                    if k:
                        out[k] = v
                    continue
                if v in ("", "-", "+"):
                    if v_it is not None:
                        if v:
                            v_it.setForeground(QtGui.QColor("#FBBF24"))
                        else:
                            v_it.setData(QtCore.Qt.ItemDataRole.ForegroundRole, None)
                        v_it.setToolTip("Enter a whole number (e.g. -1, 0, 2)")
                    continue
                try:
                    parsed = int(v)
                except ValueError:
                    if v_it is not None:
                        v_it.setForeground(QtGui.QColor("#F87171"))
                        v_it.setToolTip(f"Expected an integer, got {v!r} (entry ignored until valid)")
                    continue
                if self.param.key == "molecules.multiplicities" and parsed < 1:
                    if v_it is not None:
                        v_it.setForeground(QtGui.QColor("#F87171"))
                        v_it.setToolTip("Spin multiplicity (2S+1) must be an integer >= 1")
                    continue
                if v_it is not None:
                    v_it.setData(QtCore.Qt.ItemDataRole.ForegroundRole, None)
                    v_it.setToolTip("")
                if k:
                    out[k] = parsed
        finally:
            self._updating = False
        self.valueChanged.emit(self.param.key, out)

    def set_relevant(self, rel: bool) -> None:
        self._relevant = rel
        self._control_host.setEnabled(rel)
        self._inactive_pill.setVisible(not rel)
        self.setProperty("inactive", not rel)
        self.style().unpolish(self)
        self.style().polish(self)

    def matches(self, query: str) -> bool:
        if not query:
            return True
        q = query.lower()
        hay = " ".join([self.param.key, self.param.label, self.param.help, self.param.guidance]).lower()
        return q in hay


class ParamEditorWidget(QtWidgets.QWidget):
    """Master-detail interactive editor over all parameter groups and entries."""

    configChanged = QtCore.Signal(dict)
    saveRequested = QtCore.Signal()

    def __init__(self, cfg: dict | None = None, parent=None) -> None:
        super().__init__(parent)
        self._cfg = copy.deepcopy(cfg) if cfg is not None else P.defaults()
        self._cards: dict[str, ParamCard] = {}
        self._group_pages: list[tuple[P.Group, QtWidgets.QWidget, QtWidgets.QVBoxLayout]] = []

        root = QtWidgets.QVBoxLayout(self)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(10)

        # Toolbar
        top_card = QtWidgets.QFrame()
        top_card.setProperty("card", True)
        tb = QtWidgets.QHBoxLayout(top_card)
        tb.setContentsMargins(12, 10, 12, 10)
        tb.setSpacing(8)

        self._search = QtWidgets.QLineEdit()
        self._search.setPlaceholderText(
            f"Search all {len(P.ALL_PARAMS)} parameters (e.g. functional, solvation, fukui, dpi)..."
        )
        self._search.textChanged.connect(self._apply_filters)
        tb.addWidget(self._search, 1)

        self._show_adv = QtWidgets.QCheckBox("Show Advanced")
        self._show_adv.setChecked(True)
        self._show_adv.toggled.connect(self._apply_filters)
        tb.addWidget(self._show_adv)

        self._show_inactive = QtWidgets.QCheckBox("Show Inactive")
        self._show_inactive.setChecked(True)
        self._show_inactive.toggled.connect(self._apply_filters)
        tb.addWidget(self._show_inactive)

        rec_btn = QtWidgets.QPushButton("Recommended Preset")
        rec_btn.clicked.connect(lambda: self._apply_preset(P.TAG_RECOMMENDED))
        fast_btn = QtWidgets.QPushButton("Fast Test Preset")
        fast_btn.clicked.connect(lambda: self._apply_preset(P.TAG_FAST))
        repair_btn = QtWidgets.QPushButton("Auto-Repair")
        repair_btn.clicked.connect(self._run_repair)
        save_btn = QtWidgets.QPushButton("Save config.yaml")
        save_btn.setProperty("kind", "primary")
        save_btn.clicked.connect(self.saveRequested.emit)

        for b in (rec_btn, fast_btn, repair_btn, save_btn):
            tb.addWidget(b)
        root.addWidget(top_card)

        # Master-detail splitter
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        split.setChildrenCollapsible(False)

        self._group_list = QtWidgets.QListWidget()
        self._group_list.setMinimumWidth(265)
        self._group_list.setMaximumWidth(305)
        self._group_list.currentRowChanged.connect(self._on_group_selected)
        split.addWidget(self._group_list)

        self._right_stack = QtWidgets.QStackedWidget()
        split.addWidget(self._right_stack)
        split.setStretchFactor(1, 1)
        root.addWidget(split, 1)

        # Search results page (index 0 when search text is active, stacked separately)
        self._build_groups()
        self._sync_from_cfg()

    def _build_groups(self) -> None:
        for i, g in enumerate(P.GROUPS):
            self._group_list.addItem(f"{i + 1}. {g.title} ({len(g.params)})")

            scroll = QtWidgets.QScrollArea()
            scroll.setWidgetResizable(True)
            container = QtWidgets.QWidget()
            container.setProperty("scrollbody", True)
            v = QtWidgets.QVBoxLayout(container)
            v.setContentsMargins(6, 4, 12, 16)
            v.setSpacing(10)

            purpose = W.STEP_PURPOSE.get(g.title, g.blurb)
            banner = QtWidgets.QFrame()
            banner.setProperty("card", True)
            bl = QtWidgets.QVBoxLayout(banner)
            bl.setContentsMargins(16, 12, 16, 12)
            bl.setSpacing(4)
            t = QtWidgets.QLabel(f"{i + 1}. {g.title}")
            t.setStyleSheet("font-size: 16px; font-weight: 700;")
            p_lbl = QtWidgets.QLabel(purpose)
            p_lbl.setProperty("role", "muted")
            p_lbl.setWordWrap(True)
            bl.addWidget(t)
            bl.addWidget(p_lbl)
            v.addWidget(banner)

            for param in g.params:
                card = ParamCard(param, C.get(self._cfg, param.key))
                card.valueChanged.connect(self._on_param_edited)
                self._cards[param.key] = card
                v.addWidget(card)

            v.addStretch(1)
            scroll.setWidget(container)
            self._right_stack.addWidget(scroll)
            self._group_pages.append((g, scroll, v))

        self._group_list.setCurrentRow(0)

    def config(self) -> dict:
        return copy.deepcopy(self._cfg)

    def set_config(self, cfg: dict) -> None:
        self._cfg = copy.deepcopy(cfg)
        self._sync_from_cfg()

    def _sync_from_cfg(self) -> None:
        for key, card in self._cards.items():
            card.set_value(C.get(self._cfg, key))
        self._apply_filters()

    def _on_group_selected(self, row: int) -> None:
        if 0 <= row < self._right_stack.count():
            self._right_stack.setCurrentIndex(row)

    def select_group(self, group_name: str) -> bool:
        """Clear any active search filter and jump directly to a parameter group by name."""
        for row, (g, _scroll, _v) in enumerate(self._group_pages):
            if g.name == group_name:
                if self._search.text():
                    self._search.clear()
                self._group_list.setCurrentRow(row)
                return True
        return False

    def _on_param_edited(self, key: str, value) -> None:
        sec, name = key.split(".", 1)
        self._cfg.setdefault(sec, {})[name] = value
        self._apply_filters()
        self.configChanged.emit(copy.deepcopy(self._cfg))

    def _apply_filters(self) -> None:
        query = self._search.text().strip()
        show_adv = self._show_adv.isChecked()
        show_inact = self._show_inactive.isChecked()

        for row, (g, _scroll, _v) in enumerate(self._group_pages):
            visible_count = 0
            for param in g.params:
                card = self._cards[param.key]
                rel = W._relevant(param.key, self._cfg)
                card.set_relevant(rel)
                vis = True
                if not show_adv and param.advanced:
                    vis = False
                if not show_inact and not rel:
                    vis = False
                if query and not card.matches(query):
                    vis = False
                card.setVisible(vis)
                if vis:
                    visible_count += 1
            item = self._group_list.item(row)
            if item is not None:
                base = f"{row + 1}. {g.title}"
                item.setText(f"{base} ({visible_count}/{len(g.params)})" if query else f"{base} ({len(g.params)})")

        if query:
            cur = self._group_list.currentRow()
            cur_has_hits = False
            if 0 <= cur < len(self._group_pages):
                cur_has_hits = any(self._cards[p.key].isVisible() for p in self._group_pages[cur][0].params)
            if not cur_has_hits:
                for row, (g, _, _) in enumerate(self._group_pages):
                    if any(self._cards[p.key].isVisible() for p in g.params):
                        self._group_list.setCurrentRow(row)
                        break

    def _apply_preset(self, tag: str) -> None:
        preset = P.preset(tag)
        # Preserve current molecules directory / definitions / execution dirs if customized
        for keep_key in ("molecules.structure_source", "molecules.sdf_dir",
                         "molecules.definitions", "execution.orca_path",
                         "render.pymol_path", "execution.work_dir",
                         "execution.scratch_dir"):
            sec, name = keep_key.split(".", 1)
            preset[sec][name] = copy.deepcopy(self._cfg[sec][name])
        self._cfg = preset
        self._sync_from_cfg()
        self.configChanged.emit(copy.deepcopy(self._cfg))

    def _run_repair(self) -> None:
        fixed = C.repair(self._cfg)
        self._sync_from_cfg()
        self.configChanged.emit(copy.deepcopy(self._cfg))
        if fixed:
            QtWidgets.QMessageBox.information(
                self, "Auto-Repair",
                "Applied automatic repairs:\n\n• " + "\n• ".join(fixed),
            )
        else:
            QtWidgets.QMessageBox.information(
                self, "Auto-Repair", "No conflicting settings needed repair.",
            )
