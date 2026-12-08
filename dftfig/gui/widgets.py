"""Reusable visual widgets for the dftfig desktop GUI."""
from __future__ import annotations

from pathlib import Path

from PySide6 import QtCore, QtGui, QtSvgWidgets, QtWidgets

from .themes import get_palette


def _hex_to_rgba(hex_color: str) -> tuple[float, float, float, float]:
    h = hex_color.lstrip("#")
    if len(h) != 6:
        return (1.0, 1.0, 1.0, 1.0)
    return (int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0, 1.0)


def render_mol_svg(mol, width: int = 230, height: int = 135, dark: bool = True) -> bytes:
    """Render an RDKit molecule as clean 2D SVG bytes styled for Dark or Light cards."""
    if mol is None:
        return b""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    from .. import molecules as M

    pal = get_palette("dark" if dark else "light")
    try:
        m2d = M.heavy_atom_mol(mol)
    except Exception:
        m2d = Chem.Mol(mol)
    try:
        rdDepictor.Compute2DCoords(m2d)
    except Exception:
        pass

    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    opts = drawer.drawOptions()
    if dark:
        try:
            rdMolDraw2D.SetDarkMode(opts)
        except Exception:
            pass
    try:
        opts.setBackgroundColour(_hex_to_rgba(pal["subcard"]))
    except Exception:
        pass
    opts.padding = 0.08
    opts.bondLineWidth = 1.6
    try:
        drawer.DrawMolecule(m2d)
        drawer.FinishDrawing()
        return drawer.GetDrawingText().encode("utf-8")
    except Exception:
        return b""


class MetricCard(QtWidgets.QFrame):
    """Compact KPI tile displaying a metric label, value, and subtitle."""

    def __init__(self, title: str, value: str = "-", subtitle: str = "", parent=None) -> None:
        super().__init__(parent)
        self.setProperty("card", True)
        self.setMinimumWidth(145)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(14, 12, 14, 12)
        lay.setSpacing(4)

        self._title = QtWidgets.QLabel(title)
        self._title.setProperty("role", "muted")
        self._title.setStyleSheet("font-size: 11px; font-weight: 600;")

        self._value = QtWidgets.QLabel(value)
        self._value.setStyleSheet("font-size: 21px; font-weight: 700;")

        self._sub = QtWidgets.QLabel(subtitle)
        self._sub.setProperty("role", "muted")
        self._sub.setStyleSheet("font-size: 11px;")
        self._sub.setWordWrap(True)

        lay.addWidget(self._title)
        lay.addWidget(self._value)
        lay.addWidget(self._sub)

    def set_data(self, value: str, subtitle: str | None = None, tone: str | None = None) -> None:
        self._value.setText(value)
        if subtitle is not None:
            self._sub.setText(subtitle)
        if tone in ("ok", "warn", "bad", "accent"):
            self._value.setProperty("badge", tone)
        else:
            self._value.setProperty("badge", "")
        self._value.style().unpolish(self._value)
        self._value.style().polish(self._value)


class MoleculeCard(QtWidgets.QFrame):
    """Card showing one loaded compound's 2D structure, formula, charge, and inclusion toggle."""

    toggled = QtCore.Signal(str, bool)

    def __init__(self, spec, selected: bool = True, theme_name: str = "dark", parent=None) -> None:
        super().__init__(parent)
        self.spec = spec
        self._theme_name = theme_name
        self.setProperty("card", True)
        self.setMinimumWidth(250)

        notes_tip = "\n".join(getattr(spec, "notes", []) or [])
        if notes_tip:
            self.setToolTip(notes_tip)

        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(12, 10, 12, 12)
        lay.setSpacing(8)

        # Header: checkbox + molecule name + 3D pill
        top = QtWidgets.QHBoxLayout()
        top.setSpacing(6)
        self.checkbox = QtWidgets.QCheckBox(spec.name)
        self.checkbox.setChecked(selected)
        self.checkbox.setStyleSheet("font-weight: 700; font-size: 13px;")
        self.checkbox.toggled.connect(lambda on: self.toggled.emit(self.spec.name, bool(on)))
        top.addWidget(self.checkbox, 1)

        geom_pill = QtWidgets.QLabel("3D" if spec.has_3d else "Conformer")
        geom_pill.setProperty("badge", "ok" if spec.has_3d else "muted")
        top.addWidget(geom_pill)
        lay.addLayout(top)

        # 2D SVG container
        svg_frame = QtWidgets.QFrame()
        svg_frame.setProperty("subcard", True)
        svg_lay = QtWidgets.QVBoxLayout(svg_frame)
        svg_lay.setContentsMargins(4, 4, 4, 4)
        self._svg = QtSvgWidgets.QSvgWidget()
        self._svg.setFixedSize(230, 130)
        svg_lay.addWidget(self._svg, 0, QtCore.Qt.AlignmentFlag.AlignCenter)
        lay.addWidget(svg_frame)

        # Metadata pills
        meta = QtWidgets.QHBoxLayout()
        meta.setSpacing(6)
        formula = QtWidgets.QLabel(spec.formula)
        formula.setProperty("role", "muted")
        meta.addWidget(formula)

        q_tone = "accent" if spec.charge == 0 else ("warn" if spec.charge != 0 else "muted")
        q_pill = QtWidgets.QLabel(f"q = {spec.charge:+d}")
        q_pill.setProperty("badge", q_tone)
        meta.addWidget(q_pill)

        m_pill = QtWidgets.QLabel(f"2S+1 = {spec.multiplicity}")
        m_pill.setProperty("badge", "muted" if spec.multiplicity == 1 else "warn")
        meta.addWidget(m_pill)

        src_pill = QtWidgets.QLabel(spec.source.upper())
        src_pill.setProperty("badge", "violet")
        meta.addWidget(src_pill)
        meta.addStretch(1)
        lay.addLayout(meta)

        if spec.smiles:
            smi_lbl = QtWidgets.QLabel(spec.smiles)
            smi_lbl.setProperty("role", "mono")
            smi_lbl.setToolTip(spec.smiles)
            smi_lbl.setMaximumWidth(280)
            fm = smi_lbl.fontMetrics()
            smi_lbl.setText(fm.elidedText(spec.smiles, QtCore.Qt.TextElideMode.ElideRight, 235))
            lay.addWidget(smi_lbl)

        self.set_theme(theme_name)

    def set_theme(self, theme_name: str) -> None:
        self._theme_name = theme_name
        svg_bytes = render_mol_svg(self.spec.mol, width=230, height=130,
                                   dark=(theme_name == "dark"))
        if svg_bytes:
            self._svg.load(QtCore.QByteArray(svg_bytes))
            self._svg.renderer().setAspectRatioMode(QtCore.Qt.AspectRatioMode.KeepAspectRatio)

    def set_checked(self, checked: bool) -> None:
        self.checkbox.blockSignals(True)
        self.checkbox.setChecked(checked)
        self.checkbox.blockSignals(False)


class DropZoneFrame(QtWidgets.QFrame):
    """Drag-and-drop box accepting supported chemical structure files."""

    filesDropped = QtCore.Signal(list)
    clicked = QtCore.Signal()

    SUPPORTED_EXTS = {".sdf", ".sd", ".mol", ".mol2", ".pdb", ".xyz", ".smi", ".smiles", ".csv"}

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.setObjectName("DropZone")
        self.setAcceptDrops(True)
        self.setMinimumHeight(78)

        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(18, 12, 18, 12)
        lay.setSpacing(14)

        txt = QtWidgets.QVBoxLayout()
        txt.setSpacing(2)
        t1 = QtWidgets.QLabel("Drop ligand structure files here")
        t1.setStyleSheet("font-weight: 600; font-size: 13px;")
        t2 = QtWidgets.QLabel("Supports SDF, MOL, MOL2, PDB, XYZ, SMILES (.smi/.smiles), and CSV tables")
        t2.setProperty("role", "muted")
        txt.addWidget(t1)
        txt.addWidget(t2)
        lay.addLayout(txt, 1)

        btn = QtWidgets.QPushButton("Import Files...")
        btn.setProperty("kind", "primary")
        btn.clicked.connect(self.clicked.emit)
        lay.addWidget(btn)

    def dragEnterEvent(self, event: QtGui.QDragEnterEvent) -> None:
        if event.mimeData().hasUrls():
            for url in event.mimeData().urls():
                if Path(url.toLocalFile()).suffix.lower() in self.SUPPORTED_EXTS:
                    event.acceptProposedAction()
                    return
        event.ignore()

    def dropEvent(self, event: QtGui.QDropEvent) -> None:
        paths = [
            url.toLocalFile()
            for url in event.mimeData().urls()
            if url.isLocalFile() and Path(url.toLocalFile()).suffix.lower() in self.SUPPORTED_EXTS
        ]
        if paths:
            self.filesDropped.emit(paths)
            event.acceptProposedAction()


class FigureLightboxDialog(QtWidgets.QDialog):
    """Interactive zoomable full-resolution figure viewer with Prev/Next and PDF launch."""

    def __init__(self, image_paths: list[Path], start_index: int = 0, parent=None) -> None:
        super().__init__(parent)
        self._paths = image_paths
        self._idx = max(0, min(start_index, len(image_paths) - 1))
        self._scale = 1.0
        self._fit = True
        self._pix = QtGui.QPixmap()

        self.setWindowTitle("Figure Viewer")
        self.resize(1060, 760)

        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(14, 12, 14, 12)
        lay.setSpacing(10)

        # Toolbar
        bar = QtWidgets.QHBoxLayout()
        self._title = QtWidgets.QLabel()
        self._title.setStyleSheet("font-size: 14px; font-weight: 700;")
        bar.addWidget(self._title, 1)

        self._prev_btn = QtWidgets.QPushButton("Prev")
        self._next_btn = QtWidgets.QPushButton("Next")
        z_out = QtWidgets.QPushButton("Zoom -")
        z_in = QtWidgets.QPushButton("Zoom +")
        z_fit = QtWidgets.QPushButton("Fit")
        z_100 = QtWidgets.QPushButton("100%")
        self._pdf_btn = QtWidgets.QPushButton("Open PDF")
        open_dir = QtWidgets.QPushButton("Open Folder")

        self._prev_btn.clicked.connect(lambda: self._step(-1))
        self._next_btn.clicked.connect(lambda: self._step(1))
        z_out.clicked.connect(lambda: self._zoom(0.8))
        z_in.clicked.connect(lambda: self._zoom(1.25))
        z_fit.clicked.connect(self._set_fit)
        z_100.clicked.connect(self._set_actual)
        self._pdf_btn.clicked.connect(self._open_pdf)
        open_dir.clicked.connect(self._open_folder)

        for w in (self._prev_btn, self._next_btn, z_out, z_in, z_fit, z_100,
                  self._pdf_btn, open_dir):
            bar.addWidget(w)
        lay.addLayout(bar)

        self._scroll = QtWidgets.QScrollArea()
        self._scroll.setWidgetResizable(True)
        self._img = QtWidgets.QLabel()
        self._img.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
        self._scroll.setWidget(self._img)
        lay.addWidget(self._scroll, 1)

        self._load_current()

    def resizeEvent(self, event: QtGui.QResizeEvent) -> None:
        super().resizeEvent(event)
        if self._fit and not self._pix.isNull():
            self._render_pixmap()

    def _step(self, delta: int) -> None:
        if not self._paths:
            return
        self._idx = (self._idx + delta) % len(self._paths)
        self._fit = True
        self._load_current()

    def _zoom(self, factor: float) -> None:
        self._fit = False
        self._scale = max(0.15, min(5.0, self._scale * factor))
        self._render_pixmap()

    def _set_fit(self) -> None:
        self._fit = True
        self._render_pixmap()

    def _set_actual(self) -> None:
        self._fit = False
        self._scale = 1.0
        self._render_pixmap()

    def _load_current(self) -> None:
        if not self._paths:
            return
        p = self._paths[self._idx]
        self._pix = QtGui.QPixmap(str(p))
        self._title.setText(f"{p.name}   ({self._pix.width()} x {self._pix.height()} px)")
        self._prev_btn.setEnabled(len(self._paths) > 1)
        self._next_btn.setEnabled(len(self._paths) > 1)
        self._pdf_btn.setVisible(p.with_suffix(".pdf").exists())
        self._render_pixmap()

    def _render_pixmap(self) -> None:
        if self._pix.isNull():
            self._img.setText("Unable to load image.")
            return
        if self._fit:
            vp = self._scroll.viewport().size()
            scaled = self._pix.scaled(
                max(200, vp.width() - 24),
                max(200, vp.height() - 24),
                QtCore.Qt.AspectRatioMode.KeepAspectRatio,
                QtCore.Qt.TransformationMode.SmoothTransformation,
            )
            self._img.setPixmap(scaled)
        else:
            w = max(50, int(self._pix.width() * self._scale))
            h = max(50, int(self._pix.height() * self._scale))
            scaled = self._pix.scaled(
                w, h,
                QtCore.Qt.AspectRatioMode.KeepAspectRatio,
                QtCore.Qt.TransformationMode.SmoothTransformation,
            )
            self._img.setPixmap(scaled)

    def _open_pdf(self) -> None:
        pdf = self._paths[self._idx].with_suffix(".pdf")
        if pdf.exists():
            QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(str(pdf)))

    def _open_folder(self) -> None:
        QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(str(self._paths[self._idx].parent)))
