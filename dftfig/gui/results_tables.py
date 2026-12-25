"""Interactive sortable/searchable MedChem data tables for the Results Workspace."""
from __future__ import annotations

import csv
from pathlib import Path

from PySide6 import QtGui, QtWidgets

from .themes import get_palette


class _NumericTableItem(QtWidgets.QTableWidgetItem):
    """Table item that sorts numerically when both cells parse as floats."""

    def __lt__(self, other: QtWidgets.QTableWidgetItem) -> bool:
        try:
            return float(self.text()) < float(other.text())
        except (ValueError, TypeError):
            return super().__lt__(other)


class _CsvDatasetTab(QtWidgets.QWidget):
    """One searchable, sortable CSV table with theme-aware semantic highlighting."""

    def __init__(self, key: str, empty_hint: str, theme_name: str = "dark", parent=None) -> None:
        super().__init__(parent)
        self.key = key
        self._empty_hint = empty_hint
        self._theme = theme_name
        self._csv_path: Path | None = None
        self._headers: list[str] = []
        self._all_rows: list[list[str]] = []

        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(6)

        self.table = QtWidgets.QTableWidget()
        self.table.setAlternatingRowColors(True)
        self.table.setSortingEnabled(True)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.verticalHeader().setVisible(False)
        lay.addWidget(self.table, 1)

    @property
    def row_count(self) -> int:
        return len(self._all_rows)

    @property
    def csv_path(self) -> Path | None:
        return self._csv_path

    def set_theme(self, theme_name: str) -> None:
        self._theme = theme_name
        if self._headers:
            self._populate(self._current_filtered_rows())

    def load_csv(self, path: Path | None, *, fallback_paths: list[Path] | None = None) -> int:
        """Load CSV rows from ``path`` (or combine optional secondary paths)."""
        self._headers = []
        self._all_rows = []
        self._csv_path = None

        candidates = [p for p in ([path] + list(fallback_paths or [])) if p is not None and p.is_file()]
        if not candidates:
            self._show_empty()
            return 0

        self._csv_path = candidates[0]
        if len(candidates) == 1:
            with candidates[0].open(newline="", encoding="utf-8", errors="replace") as fh:
                rows = list(csv.reader(fh))
            if not rows:
                self._show_empty()
                return 0
            self._headers = rows[0]
            self._all_rows = rows[1:]
        else:
            # Combine NMR tables cleanly with a leading "Dataset" column.
            combined_headers: list[str] = ["dataset"]
            parsed: list[tuple[str, list[str], list[list[str]]]] = []
            for p in candidates:
                with p.open(newline="", encoding="utf-8", errors="replace") as fh:
                    rows = list(csv.reader(fh))
                if len(rows) < 2:
                    continue
                hdr = rows[0]
                for col in hdr:
                    if col not in combined_headers:
                        combined_headers.append(col)
                tag = {
                    "nmr_environments.csv": "Implicit NMR",
                    "nmr_environments_microsolv.csv": "Cluster-Continuum NMR",
                    "cluster_opt_microsolv.csv": "Cluster Convergence",
                }.get(p.name, p.stem)
                parsed.append((tag, hdr, rows[1:]))
            if not parsed:
                self._show_empty()
                return 0
            self._headers = combined_headers
            for tag, hdr, body in parsed:
                idx_map = {c: i for i, c in enumerate(hdr)}
                for r in body:
                    out_row = [tag]
                    for col in combined_headers[1:]:
                        j = idx_map.get(col)
                        out_row.append(r[j] if (j is not None and j < len(r)) else "")
                    self._all_rows.append(out_row)

        self._populate(self._all_rows)
        return len(self._all_rows)

    def _show_empty(self) -> None:
        self.table.setSortingEnabled(False)
        self.table.setRowCount(1)
        self.table.setColumnCount(1)
        self.table.setHorizontalHeaderLabels(["Status"])
        item = QtWidgets.QTableWidgetItem(self._empty_hint)
        item.setForeground(QtGui.QColor(get_palette(self._theme)["text_muted"]))
        self.table.setItem(0, 0, item)
        self.table.horizontalHeader().setStretchLastSection(True)

    def _current_filtered_rows(self) -> list[list[str]]:
        return getattr(self, "_filtered_rows", self._all_rows)

    def apply_filter(self, query: str) -> None:
        if not self._headers:
            return
        q = query.strip().lower()
        if not q:
            self._filtered_rows = self._all_rows
        else:
            self._filtered_rows = [r for r in self._all_rows if any(q in cell.lower() for cell in r)]
        self._populate(self._filtered_rows)

    def _populate(self, rows: list[list[str]]) -> None:
        pal = get_palette(self._theme)
        self._filtered_rows = rows
        self.table.setSortingEnabled(False)
        self.table.horizontalHeader().setStretchLastSection(False)
        self.table.setColumnCount(len(self._headers))
        self.table.setHorizontalHeaderLabels(self._headers)
        self.table.setRowCount(len(rows))

        col_idx = {h: i for i, h in enumerate(self._headers)}
        warn_col = col_idx.get("warnings", -1)
        strain_col = col_idx.get("pose_strain_class", -1)
        sigma_col = col_idx.get("sigma_hole_max_kcal", -1)
        conv_col = col_idx.get("converged", -1)
        status_col = col_idx.get("status", -1)

        ok_fg = QtGui.QColor(pal["ok"])
        ok_bg = QtGui.QColor(pal["ok_soft"])
        warn_fg = QtGui.QColor(pal["warn"])
        warn_bg = QtGui.QColor(pal["warn_soft"])
        bad_fg = QtGui.QColor(pal["bad"])
        bad_bg = QtGui.QColor(pal["bad_soft"])
        acc_fg = QtGui.QColor(pal["accent"])
        acc_bg = QtGui.QColor(pal["accent_soft"])

        for r_idx, row in enumerate(rows):
            has_warn = warn_col >= 0 and warn_col < len(row) and bool(row[warn_col].strip())
            for c_idx, val in enumerate(row):
                item = _NumericTableItem(val)
                if has_warn:
                    item.setForeground(warn_fg)

                # Color-coded pose strain triage pills
                if c_idx == strain_col and val.strip():
                    low_v = val.strip().lower()
                    if low_v.startswith("high"):
                        item.setForeground(bad_fg)
                        item.setBackground(bad_bg)
                    elif low_v.startswith("moderate"):
                        item.setForeground(warn_fg)
                        item.setBackground(warn_bg)
                    elif "below" in low_v:
                        item.setForeground(acc_fg)
                        item.setBackground(acc_bg)
                    elif low_v.startswith("low"):
                        item.setForeground(ok_fg)
                        item.setBackground(ok_bg)

                # Positive halogen/chalcogen sigma-hole highlight
                if c_idx == sigma_col and val.strip():
                    try:
                        if float(val) > 0.0:
                            item.setForeground(acc_fg)
                            item.setBackground(acc_bg)
                    except ValueError:
                        pass

                # Convergence / status highlights
                if c_idx == conv_col and val.strip():
                    is_conv = val.strip().lower() in ("true", "yes", "1")
                    item.setForeground(ok_fg if is_conv else bad_fg)
                if c_idx == status_col and val.strip() and val.strip().lower() != "ok":
                    item.setForeground(bad_fg)

                self.table.setItem(r_idx, c_idx, item)

        self.table.resizeColumnsToContents()
        for c_idx in range(self.table.columnCount()):
            if self.table.columnWidth(c_idx) > 260:
                self.table.setColumnWidth(c_idx, 260)
        self.table.setSortingEnabled(True)


class MedChemTablesWidget(QtWidgets.QWidget):
    """Unified 4-dataset interactive table browser for Results Workspace."""

    DATASETS: tuple[tuple[str, str, str], ...] = (
        ("descriptors", "Descriptors", "No descriptors.csv found yet. Run the pipeline through descriptors."),
        ("strain", "Pose Strain", "No pose_strain.csv found. Enable strain.enabled for 3D docked/crystal poses."),
        ("atoms", "Atom Descriptors", "No atom_descriptors.csv found yet. Requires Fukui, ESP cubes, or MORFEUS."),
        ("nmr", "NMR Shifts", "No NMR shift tables found. Enable nmr.enabled (1H, 13C, or microsolvation)."),
    )

    def __init__(self, theme_name: str = "dark", parent=None) -> None:
        super().__init__(parent)
        self._theme = theme_name
        self._work_dir: Path = Path("runs")
        self._project_dir: Path = Path.cwd()
        self._views: dict[str, _CsvDatasetTab] = {}
        self._pills: dict[str, QtWidgets.QPushButton] = {}

        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(10, 10, 10, 10)
        lay.setSpacing(8)

        # Dataset selector pill bar + search + export
        bar = QtWidgets.QHBoxLayout()
        bar.setSpacing(6)
        self._btn_group = QtWidgets.QButtonGroup(self)
        self._btn_group.setExclusive(True)
        for idx, (key, title, _hint) in enumerate(self.DATASETS):
            btn = QtWidgets.QPushButton(title)
            btn.setProperty("seg", True)
            btn.setCheckable(True)
            btn.clicked.connect(lambda _=False, k=key: self.select_dataset(k))
            self._btn_group.addButton(btn, idx)
            self._pills[key] = btn
            bar.addWidget(btn)

        bar.addSpacing(8)
        self.search_input = QtWidgets.QLineEdit()
        self.search_input.setPlaceholderText("Filter active table (molecule, element, triage, warning)...")
        self.search_input.textChanged.connect(self._on_filter_changed)
        bar.addWidget(self.search_input, 1)

        self._export_btn = QtWidgets.QPushButton("Export CSV...")
        self._export_btn.clicked.connect(self.export_active_csv)
        bar.addWidget(self._export_btn)
        lay.addLayout(bar)

        self._stack = QtWidgets.QStackedWidget()
        for key, _title, hint in self.DATASETS:
            view = _CsvDatasetTab(key, hint, theme_name=theme_name)
            self._views[key] = view
            self._stack.addWidget(view)
        lay.addWidget(self._stack, 1)

        self._active_key = "descriptors"
        self._pills["descriptors"].setChecked(True)

    @property
    def descriptors_table(self) -> QtWidgets.QTableWidget:
        return self._views["descriptors"].table

    @property
    def strain_table(self) -> QtWidgets.QTableWidget:
        return self._views["strain"].table

    @property
    def atoms_table(self) -> QtWidgets.QTableWidget:
        return self._views["atoms"].table

    @property
    def nmr_table(self) -> QtWidgets.QTableWidget:
        return self._views["nmr"].table

    def set_theme(self, theme_name: str) -> None:
        self._theme = theme_name
        for view in self._views.values():
            view.set_theme(theme_name)

    def select_dataset(self, key: str) -> None:
        if key not in self._views:
            return
        self._active_key = key
        self._pills[key].setChecked(True)
        self._stack.setCurrentWidget(self._views[key])
        self._views[key].apply_filter(self.search_input.text())

    def load_directory(self, work: Path, project_dir: Path | None = None) -> None:
        self._work_dir = work
        if project_dir is not None:
            self._project_dir = project_dir
        counts = {
            "descriptors": self._views["descriptors"].load_csv(work / "descriptors.csv"),
            "strain": self._views["strain"].load_csv(work / "pose_strain.csv"),
            "atoms": self._views["atoms"].load_csv(work / "atom_descriptors.csv"),
            "nmr": self._views["nmr"].load_csv(
                work / "nmr_environments.csv",
                fallback_paths=[work / "nmr_environments_microsolv.csv", work / "cluster_opt_microsolv.csv"],
            ),
        }
        for key, title, _hint in self.DATASETS:
            n = counts[key]
            btn = self._pills[key]
            btn.setText(f"{title} ({n})" if n > 0 else title)
            btn.updateGeometry()
        if self.search_input.text().strip():
            self._views[self._active_key].apply_filter(self.search_input.text())

    def filter_active(self, text: str) -> None:
        self.search_input.setText(text)

    def _on_filter_changed(self, text: str) -> None:
        self._views[self._active_key].apply_filter(text)

    def write_active_csv(self, dst: str | Path) -> int:
        """Write the active table's actual loaded/merged headers and rows to ``dst``."""
        view = self._views[self._active_key]
        if not view._headers or not view._all_rows:
            return 0
        out = Path(dst)
        out.parent.mkdir(parents=True, exist_ok=True)
        with out.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(view._headers)
            writer.writerows(view._all_rows)
        return len(view._all_rows)

    def export_active_csv(self) -> None:
        view = self._views[self._active_key]
        if not view._headers or not view._all_rows:
            QtWidgets.QMessageBox.information(self, "Export CSV", f"No CSV available for {self._active_key} yet.")
            return
        stem = view.csv_path.stem if view.csv_path is not None else self._active_key
        dst, _ = QtWidgets.QFileDialog.getSaveFileName(
            self,
            "Export CSV Table",
            str(self._project_dir / f"{stem}_export.csv"),
            "CSV Files (*.csv)",
        )
        if dst:
            self.write_active_csv(dst)
