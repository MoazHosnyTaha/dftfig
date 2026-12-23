"""Full parameter interactive editor backed directly by dftfig.params and dftfig.wizard."""
from __future__ import annotations

import copy
from pathlib import Path

from PySide6 import QtCore, QtGui, QtWidgets

from .. import config as C
from .. import params as P
from .. import wizard as W
from .themes import get_palette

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

    def __init__(self, param: P.Param, initial_value, theme_name: str = "dark", parent=None) -> None:
        super().__init__(parent)
        self.param = param
        self._theme = "light" if theme_name == "light" else "dark"
        self._updating = False
        self._relevant = True
        self._is_modified = False
        self._choice_list = (W._choices(param)
                             if (param.kind in ("choice", "multichoice") or param.choices)
                             else [])

        self.setProperty("card", True)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(14, 11, 14, 11)
        lay.setSpacing(6)

        # Header row: label + unit + key + badges + control
        head = QtWidgets.QHBoxLayout()
        head.setSpacing(8)

        title_col = QtWidgets.QVBoxLayout()
        title_col.setSpacing(3)

        row1 = QtWidgets.QHBoxLayout()
        row1.setSpacing(6)
        lbl = QtWidgets.QLabel(param.label + (f" ({param.unit})" if param.unit else ""))
        lbl.setStyleSheet("font-size: 13px; font-weight: 700;")
        lbl.setWordWrap(True)
        row1.addWidget(lbl)

        key_lbl = QtWidgets.QLabel(param.key)
        key_lbl.setProperty("role", "mono")
        row1.addWidget(key_lbl)

        if param.advanced:
            adv = QtWidgets.QLabel("Advanced")
            adv.setProperty("badge", "violet")
            row1.addWidget(adv)

        self._mod_pill = QtWidgets.QLabel("Modified")
        self._mod_pill.setProperty("badge", "warn")
        self._mod_pill.setVisible(False)
        row1.addWidget(self._mod_pill)

        self._reset_btn = QtWidgets.QPushButton("Reset")
        self._reset_btn.setProperty("kind", "ghost")
        self._reset_btn.setProperty("compact", True)
        self._reset_btn.setToolTip(f"Reset {param.key} to its default value")
        self._reset_btn.setVisible(False)
        self._reset_btn.clicked.connect(self._reset_to_default)
        row1.addWidget(self._reset_btn)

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
        rec_pill.setSizePolicy(QtWidgets.QSizePolicy.Policy.Maximum, QtWidgets.QSizePolicy.Policy.Fixed)
        rec_row.addWidget(rec_pill)
        rec_row.addStretch(1)
        title_col.addLayout(rec_row)
        title_col.addStretch(1)

        head.addLayout(title_col, 1)

        # Control widget(s)
        self._control_host = QtWidgets.QWidget()
        self._control_host.setMinimumWidth(215)
        self._control_host.setMaximumWidth(285)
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
            self._combo.setMinimumWidth(210)
            self._combo.setSizeAdjustPolicy(QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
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
            self._combo.setMinimumWidth(210)
            self._combo.setSizeAdjustPolicy(QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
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
            self.set_modified(value != self.param.default)
        finally:
            self._updating = False

    @property
    def is_modified(self) -> bool:
        return self._is_modified

    def set_modified(self, modified: bool) -> None:
        flag = bool(modified)
        if flag == self._is_modified and self.property("modified") == flag:
            return
        self._is_modified = flag
        self._mod_pill.setVisible(flag)
        self._reset_btn.setVisible(flag)
        self.setProperty("modified", flag)
        self.style().unpolish(self)
        self.style().polish(self)

    def _reset_to_default(self) -> None:
        default_val = copy.deepcopy(self.param.default)
        self.set_value(default_val)
        self.valueChanged.emit(self.param.key, default_val)

    def set_theme(self, theme_name: str) -> None:
        self._theme = "light" if theme_name == "light" else "dark"
        if self.param.kind == "kvlist" and self.param.key in _INT_KVLIST_KEYS:
            self._restyle_int_kv_cells()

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

    def _restyle_int_kv_cells(self) -> None:
        pal = get_palette(self._theme)
        warn_c = QtGui.QColor(pal["warn"])
        bad_c = QtGui.QColor(pal["bad"])
        was = self._updating
        self._updating = True
        try:
            for r in range(self._kv_table.rowCount()):
                v_it = self._kv_table.item(r, 1)
                if v_it is None:
                    continue
                v = v_it.text().strip()
                if v in ("-", "+"):
                    v_it.setForeground(warn_c)
                elif v == "":
                    v_it.setData(QtCore.Qt.ItemDataRole.ForegroundRole, None)
                else:
                    try:
                        parsed = int(v)
                        if self.param.key == "molecules.multiplicities" and parsed < 1:
                            v_it.setForeground(bad_c)
                        else:
                            v_it.setData(QtCore.Qt.ItemDataRole.ForegroundRole, None)
                    except ValueError:
                        v_it.setForeground(bad_c)
        finally:
            self._updating = was

    def _on_kv_changed(self) -> None:
        if self._updating:
            return
        pal = get_palette(self._theme)
        warn_c = QtGui.QColor(pal["warn"])
        bad_c = QtGui.QColor(pal["bad"])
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
                            v_it.setForeground(warn_c)
                        else:
                            v_it.setData(QtCore.Qt.ItemDataRole.ForegroundRole, None)
                        v_it.setToolTip("Enter a whole number (e.g. -1, 0, 2)")
                    continue
                try:
                    parsed = int(v)
                except ValueError:
                    if v_it is not None:
                        v_it.setForeground(bad_c)
                        v_it.setToolTip(f"Expected an integer, got {v!r} (entry ignored until valid)")
                    continue
                if self.param.key == "molecules.multiplicities" and parsed < 1:
                    if v_it is not None:
                        v_it.setForeground(bad_c)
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

    def __init__(self, cfg: dict | None = None, theme_name: str = "dark", parent=None) -> None:
        super().__init__(parent)
        self._cfg = copy.deepcopy(cfg) if cfg is not None else P.defaults()
        self._theme = "light" if theme_name == "light" else "dark"
        self._cards: dict[str, ParamCard] = {}
        self._group_pages: list[tuple[P.Group, QtWidgets.QWidget, QtWidgets.QVBoxLayout]] = []

        root = QtWidgets.QVBoxLayout(self)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(10)

        # Toolbar: search + Basic / All segmented toggle + Modified filter + Repair + Save
        top_card = QtWidgets.QFrame()
        top_card.setProperty("card", True)
        tb = QtWidgets.QHBoxLayout(top_card)
        tb.setContentsMargins(12, 9, 12, 9)
        tb.setSpacing(7)

        self._search = QtWidgets.QLineEdit()
        self._search.setPlaceholderText(
            f"Search all {len(P.ALL_PARAMS)} parameters (Basic & Advanced)..."
        )
        self._search.setClearButtonEnabled(True)
        self._search.textChanged.connect(self._apply_filters)
        tb.addWidget(self._search, 1)

        self._mode_group = QtWidgets.QButtonGroup(self)
        self._mode_group.setExclusive(True)
        n_basic = sum(1 for p in P.ALL_PARAMS.values() if not p.advanced)
        self._btn_basic = QtWidgets.QPushButton(f"Basic ({n_basic})")
        self._btn_basic.setProperty("seg", True)
        self._btn_basic.setCheckable(True)
        self._btn_basic.setChecked(True)
        self._btn_basic.setToolTip("Show everyday medicinal-chemistry parameters (search still searches all 147).")

        self._btn_all = QtWidgets.QPushButton(f"All ({len(P.ALL_PARAMS)})")
        self._btn_all.setProperty("seg", True)
        self._btn_all.setCheckable(True)
        self._btn_all.setToolTip("Show all Basic and Advanced parameters.")

        self._mode_group.addButton(self._btn_basic, 0)
        self._mode_group.addButton(self._btn_all, 1)
        self._btn_basic.toggled.connect(lambda _on: self._apply_filters())
        tb.addWidget(self._btn_basic)
        tb.addWidget(self._btn_all)

        self._btn_modified = QtWidgets.QPushButton("Modified (0)")
        self._btn_modified.setProperty("seg", True)
        self._btn_modified.setCheckable(True)
        self._btn_modified.setToolTip("Show only parameters whose current value differs from default.")
        self._btn_modified.toggled.connect(lambda _on: self._apply_filters())
        tb.addWidget(self._btn_modified)

        self._show_inactive = QtWidgets.QCheckBox("Show Inactive")
        self._show_inactive.setChecked(True)
        self._show_inactive.toggled.connect(self._apply_filters)
        tb.addWidget(self._show_inactive)

        repair_btn = QtWidgets.QPushButton("Auto-Repair")
        repair_btn.clicked.connect(self._run_repair)
        save_btn = QtWidgets.QPushButton("Save Config")
        save_btn.setProperty("kind", "primary")
        save_btn.clicked.connect(self.saveRequested.emit)
        tb.addWidget(repair_btn)
        tb.addWidget(save_btn)
        root.addWidget(top_card)

        # Master-detail splitter
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        split.setChildrenCollapsible(False)

        self._group_list = QtWidgets.QListWidget()
        self._group_list.setMinimumWidth(250)
        self._group_list.setMaximumWidth(295)
        self._group_list.currentRowChanged.connect(self._on_group_selected)
        split.addWidget(self._group_list)

        self._right_stack = QtWidgets.QStackedWidget()
        split.addWidget(self._right_stack)
        split.setStretchFactor(1, 1)
        root.addWidget(split, 1)

        self._build_groups()
        self._sync_from_cfg()

    def _build_groups(self) -> None:
        for i, g in enumerate(P.GROUPS):
            self._group_list.addItem(f"{i + 1}. {g.title} ({len(g.params)})")

            scroll = QtWidgets.QScrollArea()
            scroll.setWidgetResizable(True)
            scroll.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
            container = QtWidgets.QWidget()
            container.setProperty("scrollbody", True)
            v = QtWidgets.QVBoxLayout(container)
            v.setContentsMargins(6, 4, 10, 14)
            v.setSpacing(9)

            purpose = W.STEP_PURPOSE.get(g.title, g.blurb)
            banner = QtWidgets.QFrame()
            banner.setProperty("card", True)
            bl = QtWidgets.QVBoxLayout(banner)
            bl.setContentsMargins(14, 11, 14, 11)
            bl.setSpacing(3)
            t = QtWidgets.QLabel(f"{i + 1}. {g.title}")
            t.setStyleSheet("font-size: 15px; font-weight: 700;")
            p_lbl = QtWidgets.QLabel(purpose)
            p_lbl.setProperty("role", "muted")
            p_lbl.setWordWrap(True)
            bl.addWidget(t)
            bl.addWidget(p_lbl)
            v.addWidget(banner)

            for param in g.params:
                card = ParamCard(param, C.get(self._cfg, param.key), theme_name=self._theme)
                card.valueChanged.connect(self._on_param_edited)
                self._cards[param.key] = card
                v.addWidget(card)

            v.addStretch(1)
            scroll.setWidget(container)
            self._right_stack.addWidget(scroll)
            self._group_pages.append((g, scroll, v))

        self._group_list.setCurrentRow(0)

    def set_theme(self, theme_name: str) -> None:
        self._theme = "light" if theme_name == "light" else "dark"
        for card in self._cards.values():
            card.set_theme(self._theme)

    def set_advanced_visible(self, show_all: bool) -> None:
        if show_all:
            self._btn_all.setChecked(True)
        else:
            self._btn_basic.setChecked(True)

    def modified_count(self) -> int:
        return sum(1 for card in self._cards.values() if card.is_modified)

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
                if self._btn_modified.isChecked():
                    self._btn_modified.setChecked(False)
                self._group_list.setCurrentRow(row)
                return True
        return False

    def _on_param_edited(self, key: str, value) -> None:
        sec, name = key.split(".", 1)
        self._cfg.setdefault(sec, {})[name] = value
        card = self._cards.get(key)
        if card is not None:
            card.set_modified(value != card.param.default)
        self._apply_filters()
        self.configChanged.emit(copy.deepcopy(self._cfg))

    def _apply_filters(self) -> None:
        query = self._search.text().strip()
        show_adv = self._btn_all.isChecked()
        mod_only = self._btn_modified.isChecked()
        show_inact = self._show_inactive.isChecked()
        total_mod = 0

        for row, (g, _scroll, _v) in enumerate(self._group_pages):
            visible_count = 0
            mod_in_group = 0
            for param in g.params:
                card = self._cards[param.key]
                rel = W._relevant(param.key, self._cfg)
                card.set_relevant(rel)
                if card.is_modified:
                    mod_in_group += 1
                    total_mod += 1

                vis = True
                if query:
                    # Search always spans all 147 Basic + Advanced parameters (Guardrail #2).
                    if not card.matches(query):
                        vis = False
                    if mod_only and not card.is_modified:
                        vis = False
                else:
                    if mod_only:
                        if not card.is_modified:
                            vis = False
                    else:
                        if not show_adv and param.advanced:
                            vis = False
                        if not show_inact and not rel:
                            vis = False

                card.setVisible(vis)
                if vis:
                    visible_count += 1

            item = self._group_list.item(row)
            if item is not None:
                base = f"{row + 1}. {g.title}"
                suffix = f" ({visible_count}/{len(g.params)})" if (query or mod_only or not show_adv) else f" ({len(g.params)})"
                if mod_in_group > 0:
                    suffix += f"  • {mod_in_group}"
                item.setText(base + suffix)

        self._btn_modified.setText(f"Modified ({total_mod})")

        if query or mod_only:
            cur = self._group_list.currentRow()
            cur_has_hits = False
            if 0 <= cur < len(self._group_pages):
                cur_has_hits = any(not self._cards[p.key].isHidden() for p in self._group_pages[cur][0].params)
            if not cur_has_hits:
                for row, (g, _, _) in enumerate(self._group_pages):
                    if any(not self._cards[p.key].isHidden() for p in g.params):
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
