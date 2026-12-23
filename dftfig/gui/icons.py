"""Pure-PySide6 HiDPI vector icon factory for navigation, presets, and toolbar buttons."""
from __future__ import annotations

import math
from pathlib import Path

from PySide6 import QtCore, QtGui

APP_ICON_SVG: str = """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 256 256" width="256" height="256">
  <defs>
    <linearGradient id="bgGrad" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#1C2434"/>
      <stop offset="100%" stop-color="#0F1520"/>
    </linearGradient>
    <radialGradient id="lobePos" cx="40%" cy="35%" r="65%">
      <stop offset="0%" stop-color="#FCA5A5" stop-opacity="0.95"/>
      <stop offset="55%" stop-color="#F87171" stop-opacity="0.82"/>
      <stop offset="100%" stop-color="#DC2626" stop-opacity="0.52"/>
    </radialGradient>
    <radialGradient id="lobeNeg" cx="60%" cy="65%" r="65%">
      <stop offset="0%" stop-color="#99F6E4" stop-opacity="0.95"/>
      <stop offset="55%" stop-color="#4FD1C5" stop-opacity="0.86"/>
      <stop offset="100%" stop-color="#0F766E" stop-opacity="0.58"/>
    </radialGradient>
    <linearGradient id="rimGrad" x1="0%" y1="0%" x2="100%" y2="100%">
      <stop offset="0%" stop-color="#4FD1C5" stop-opacity="0.65"/>
      <stop offset="50%" stop-color="#334155" stop-opacity="0.90"/>
      <stop offset="100%" stop-color="#38BDF8" stop-opacity="0.55"/>
    </linearGradient>
  </defs>
  <!-- Rounded squircle app plate -->
  <rect x="10" y="10" width="236" height="236" rx="54" fill="url(#bgGrad)" stroke="url(#rimGrad)" stroke-width="6"/>
  <rect x="20" y="20" width="216" height="216" rx="45" fill="none" stroke="#4FD1C5" stroke-opacity="0.14" stroke-width="2"/>
  <!-- Frontier orbital HOMO/LUMO lobes -->
  <ellipse cx="86" cy="90" rx="37" ry="50" transform="rotate(-32 86 90)" fill="url(#lobePos)"/>
  <ellipse cx="170" cy="166" rx="37" ry="50" transform="rotate(-32 170 166)" fill="url(#lobeNeg)"/>
  <!-- Aromatic core hexagon -->
  <polygon points="128,54 192,91 192,165 128,202 64,165 64,91"
           fill="none" stroke="#F1F5F9" stroke-width="11" stroke-linejoin="round"/>
  <!-- Delocalized pi-cloud ring -->
  <circle cx="128" cy="128" r="34" fill="none" stroke="#4FD1C5" stroke-width="8" stroke-dasharray="13 10" stroke-linecap="round"/>
  <!-- Subtle exocyclic substituent bond -->
  <line x1="128" y1="54" x2="128" y2="33" stroke="#94A3B8" stroke-width="6.5" stroke-linecap="round"/>
  <!-- Highlight atom nodes (heteroatom / reactive centers) -->
  <circle cx="128" cy="54" r="11.5" fill="#4FD1C5" stroke="#0F1520" stroke-width="3.5"/>
  <circle cx="192" cy="165" r="11.5" fill="#38BDF8" stroke="#0F1520" stroke-width="3.5"/>
  <circle cx="64" cy="165" r="11.5" fill="#FBBF24" stroke="#0F1520" stroke-width="3.5"/>
  <circle cx="128" cy="128" r="6" fill="#E5E9F0" fill-opacity="0.9"/>
</svg>
"""


def export_app_icon_svg(dest: Path) -> Path:
    """Write the canonical scalable SVG emblem to ``dest``."""
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(APP_ICON_SVG, encoding="utf-8")
    return dest


def export_app_icon_png(dest: Path, size: int = 256) -> bool:
    """Render the SVG app emblem to a crisp ``size x size`` PNG via QtSvg if available."""
    try:
        from PySide6 import QtSvg
    except ImportError:
        return False
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    renderer = QtSvg.QSvgRenderer(QtCore.QByteArray(APP_ICON_SVG.encode("utf-8")))
    if not renderer.isValid():
        return False
    img = QtGui.QImage(size, size, QtGui.QImage.Format.Format_ARGB32_Premultiplied)
    img.fill(QtCore.Qt.GlobalColor.transparent)
    painter = QtGui.QPainter(img)
    painter.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing, True)
    renderer.render(painter)
    painter.end()
    return bool(img.save(str(dest), "PNG"))


def make_app_icon() -> QtGui.QIcon:
    """Build a crisp multi-resolution QIcon for the window titlebar and OS dock."""
    icon_file = Path(__file__).with_name("icon.svg")
    if icon_file.is_file():
        ic = QtGui.QIcon(str(icon_file))
        if not ic.isNull():
            return ic
    try:
        from PySide6 import QtSvg
        renderer = QtSvg.QSvgRenderer(QtCore.QByteArray(APP_ICON_SVG.encode("utf-8")))
        ic = QtGui.QIcon()
        for sz in (32, 64, 128, 256):
            pm = QtGui.QPixmap(sz, sz)
            pm.fill(QtCore.Qt.GlobalColor.transparent)
            p = QtGui.QPainter(pm)
            renderer.render(p)
            p.end()
            ic.addPixmap(pm)
        return ic
    except Exception:
        return make_icon("molecules", "#4FD1C5", size=64)


def make_icon(kind: str, color_hex: str = "#4FD1C5", size: int = 18) -> QtGui.QIcon:
    """Render a crisp 2x HiDPI vector QIcon using QPainter (no external asset files)."""
    dpr = 2
    px = size * dpr
    pm = QtGui.QPixmap(px, px)
    pm.setDevicePixelRatio(dpr)
    pm.fill(QtCore.Qt.GlobalColor.transparent)

    p = QtGui.QPainter(pm)
    p.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing, True)
    col = QtGui.QColor(color_hex)
    pen = QtGui.QPen(col, 1.65, QtCore.Qt.PenStyle.SolidLine,
                     QtCore.Qt.PenCapStyle.RoundCap, QtCore.Qt.PenJoinStyle.RoundJoin)
    p.setPen(pen)
    p.setBrush(QtCore.Qt.BrushStyle.NoBrush)

    c = size / 2.0
    r = size * 0.36

    if kind == "molecules":
        # Benzene-like hexagon + internal bonds + heteroatom dot
        pts = [
            QtCore.QPointF(c + r * math.cos(math.radians(60 * i - 30)),
                           c + r * math.sin(math.radians(60 * i - 30)))
            for i in range(6)
        ]
        p.drawPolygon(QtGui.QPolygonF(pts))
        p.drawLine(QtCore.QPointF(c - r * 0.48, c - r * 0.28),
                   QtCore.QPointF(c - r * 0.48, c + r * 0.28))
        p.drawLine(QtCore.QPointF(c + r * 0.02, c - r * 0.56),
                   QtCore.QPointF(c + r * 0.48, c - r * 0.28))
        p.drawLine(QtCore.QPointF(c + r * 0.48, c + r * 0.28),
                   QtCore.QPointF(c + r * 0.02, c + r * 0.56))
        p.setBrush(col)
        p.drawEllipse(pts[0], 1.7, 1.7)

    elif kind == "workflow":
        # Stacked workflow cards / blueprint layers
        top = QtGui.QPolygonF([
            QtCore.QPointF(c, size * 0.16),
            QtCore.QPointF(size * 0.84, size * 0.40),
            QtCore.QPointF(c, size * 0.62),
            QtCore.QPointF(size * 0.16, size * 0.40),
        ])
        p.drawPolygon(top)
        p.drawPolyline(QtGui.QPolygonF([
            QtCore.QPointF(size * 0.16, size * 0.57),
            QtCore.QPointF(c, size * 0.77),
            QtCore.QPointF(size * 0.84, size * 0.57),
        ]))
        p.drawPolyline(QtGui.QPolygonF([
            QtCore.QPointF(size * 0.16, size * 0.72),
            QtCore.QPointF(c, size * 0.90),
            QtCore.QPointF(size * 0.84, size * 0.72),
        ]))

    elif kind == "parameters":
        # Three horizontal precision sliders
        for y_frac, knob_frac in ((0.27, 0.36), (0.52, 0.68), (0.77, 0.45)):
            y = size * y_frac
            kx = size * knob_frac
            p.drawLine(QtCore.QPointF(size * 0.15, y), QtCore.QPointF(kx - 2.3, y))
            p.drawLine(QtCore.QPointF(kx + 2.3, y), QtCore.QPointF(size * 0.85, y))
            p.setBrush(col)
            p.drawEllipse(QtCore.QPointF(kx, y), 2.1, 2.1)
            p.setBrush(QtCore.Qt.BrushStyle.NoBrush)

    elif kind == "run":
        # Play triangle inside circle
        p.drawEllipse(QtCore.QPointF(c, c), size * 0.39, size * 0.39)
        tri = QtGui.QPolygonF([
            QtCore.QPointF(c - size * 0.11, c - size * 0.18),
            QtCore.QPointF(c + size * 0.20, c),
            QtCore.QPointF(c - size * 0.11, c + size * 0.18),
        ])
        p.setBrush(col)
        p.drawPolygon(tri)

    elif kind == "results":
        # Publication grid + ascending bar spectrum
        p.drawRoundedRect(QtCore.QRectF(size * 0.15, size * 0.16, size * 0.70, size * 0.68), 2.5, 2.5)
        for x_frac, h_frac in ((0.33, 0.24), (0.50, 0.42), (0.67, 0.32)):
            x = size * x_frac
            p.drawLine(QtCore.QPointF(x, size * 0.72), QtCore.QPointF(x, size * (0.72 - h_frac)))

    elif kind == "tools":
        # Diagnostic pulse + book/reference frame
        p.drawRoundedRect(QtCore.QRectF(size * 0.14, size * 0.16, size * 0.72, size * 0.68), 2.5, 2.5)
        p.drawPolyline(QtGui.QPolygonF([
            QtCore.QPointF(size * 0.22, c),
            QtCore.QPointF(size * 0.37, c),
            QtCore.QPointF(size * 0.45, size * 0.31),
            QtCore.QPointF(size * 0.56, size * 0.68),
            QtCore.QPointF(size * 0.64, c),
            QtCore.QPointF(size * 0.78, c),
        ]))

    elif kind == "charges":
        # Plus/minus dipole spheres
        p.drawEllipse(QtCore.QPointF(size * 0.33, c), size * 0.20, size * 0.20)
        p.drawEllipse(QtCore.QPointF(size * 0.69, c), size * 0.20, size * 0.20)
        # '+' on left
        p.drawLine(QtCore.QPointF(size * 0.26, c), QtCore.QPointF(size * 0.40, c))
        p.drawLine(QtCore.QPointF(size * 0.33, c - size * 0.07), QtCore.QPointF(size * 0.33, c + size * 0.07))
        # '-' on right
        p.drawLine(QtCore.QPointF(size * 0.62, c), QtCore.QPointF(size * 0.76, c))

    elif kind == "verify":
        # Shield with checkmark
        shield = QtGui.QPolygonF([
            QtCore.QPointF(c, size * 0.13),
            QtCore.QPointF(size * 0.80, size * 0.26),
            QtCore.QPointF(size * 0.76, size * 0.58),
            QtCore.QPointF(c, size * 0.87),
            QtCore.QPointF(size * 0.24, size * 0.58),
            QtCore.QPointF(size * 0.20, size * 0.26),
        ])
        p.drawPolygon(shield)
        p.drawPolyline(QtGui.QPolygonF([
            QtCore.QPointF(size * 0.36, size * 0.50),
            QtCore.QPointF(size * 0.47, size * 0.61),
            QtCore.QPointF(size * 0.66, size * 0.38),
        ]))

    elif kind == "sun":
        p.drawEllipse(QtCore.QPointF(c, c), size * 0.20, size * 0.20)
        for deg in range(0, 360, 45):
            rad = math.radians(deg)
            p.drawLine(
                QtCore.QPointF(c + size * 0.29 * math.cos(rad), c + size * 0.29 * math.sin(rad)),
                QtCore.QPointF(c + size * 0.40 * math.cos(rad), c + size * 0.40 * math.sin(rad)),
            )

    elif kind == "moon":
        path = QtGui.QPainterPath()
        path.addEllipse(QtCore.QPointF(c, c), size * 0.34, size * 0.34)
        cut = QtGui.QPainterPath()
        cut.addEllipse(QtCore.QPointF(c + size * 0.18, c - size * 0.12), size * 0.28, size * 0.28)
        crescent = path.subtracted(cut)
        p.setBrush(col)
        p.drawPath(crescent)

    else:
        p.drawEllipse(QtCore.QPointF(c, c), r, r)

    p.end()
    return QtGui.QIcon(pm)
