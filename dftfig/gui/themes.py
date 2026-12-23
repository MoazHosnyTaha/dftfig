"""Dark (calm slate-teal) and Light (scientific paper) colour palettes & Qt stylesheets.

Pure Python with no PySide6 import so themes and QSS generation are always testable.
"""
from __future__ import annotations

PALETTES: dict[str, dict[str, str]] = {
    "dark": {
        "name": "dark",
        "label": "Dark (Calm)",
        "canvas": "#12161F",
        "sidebar": "#161B26",
        "topbar": "#181E2B",
        "surface": "#1C2331",
        "card": "#21293A",
        "subcard": "#19202D",
        "hover": "#283246",
        "border": "#2D3748",
        "border_strong": "#3E4C63",
        "text": "#E5E9F0",
        "text_muted": "#94A3B8",
        "text_dim": "#64748B",
        "accent": "#4FD1C5",
        "accent_hover": "#38B2AC",
        "accent_text": "#0B1618",
        "accent_soft": "#1A353B",
        "ok": "#4ADE80",
        "ok_soft": "#153224",
        "warn": "#FBBF24",
        "warn_soft": "#362B14",
        "bad": "#F87171",
        "bad_soft": "#3A1B1E",
        "violet": "#A78BFA",
        "violet_soft": "#282144",
        "input_bg": "#151B26",
        "console_bg": "#0D1117",
        "console_text": "#CBD5E1",
        "table_alt": "#1A2130",
        "scroll": "#334155",
        "scroll_hover": "#475569",
    },
    "light": {
        "name": "light",
        "label": "Light (Clean)",
        "canvas": "#F4F6F9",
        "sidebar": "#FFFFFF",
        "topbar": "#FFFFFF",
        "surface": "#F8FAFC",
        "card": "#FFFFFF",
        "subcard": "#F1F5F9",
        "hover": "#E2E8F0",
        "border": "#CBD5E1",
        "border_strong": "#94A3B8",
        "text": "#1E293B",
        "text_muted": "#475569",
        "text_dim": "#64748B",
        "accent": "#0F766E",
        "accent_hover": "#115E59",
        "accent_text": "#FFFFFF",
        "accent_soft": "#CCFBF1",
        "ok": "#15803D",
        "ok_soft": "#DCFCE7",
        "warn": "#B45309",
        "warn_soft": "#FEF3C7",
        "bad": "#DC2626",
        "bad_soft": "#FEE2E2",
        "violet": "#6D28D9",
        "violet_soft": "#EDE9FE",
        "input_bg": "#FFFFFF",
        "console_bg": "#0F172A",
        "console_text": "#E2E8F0",
        "table_alt": "#F8FAFC",
        "scroll": "#CBD5E1",
        "scroll_hover": "#94A3B8",
    },
}


def get_palette(theme_name: str | None) -> dict[str, str]:
    """Return palette dict for ``dark`` or ``light`` (defaults to ``dark``)."""
    return PALETTES.get((theme_name or "").lower(), PALETTES["dark"])


def build_qss(theme_name: str | None) -> str:
    """Build a complete Qt StyleSheet for the chosen theme."""
    p = get_palette(theme_name)
    return f"""
QMainWindow, QDialog {{
    background-color: {p['canvas']};
    color: {p['text']};
    font-family: "Inter", "Segoe UI", "DejaVu Sans", sans-serif;
    font-size: 13px;
}}

QWidget {{
    color: {p['text']};
    selection-background-color: {p['accent_soft']};
    selection-color: {p['text']};
}}

QScrollArea, QStackedWidget, #qt_scrollarea_viewport {{
    background-color: transparent;
    border: none;
}}

QScrollArea > QWidget > QWidget[scrollbody="true"] {{
    background-color: transparent;
}}

#MainContentArea {{
    background-color: {p['canvas']};
}}

#TopBar {{
    background-color: {p['topbar']};
    border-bottom: 1px solid {p['border']};
}}

#BrandTitle {{
    font-size: 17px;
    font-weight: 700;
    color: {p['accent']};
    letter-spacing: 0.4px;
}}

#BrandSub {{
    font-size: 12px;
    color: {p['text_muted']};
}}

#Sidebar {{
    background-color: {p['sidebar']};
    border-right: 1px solid {p['border']};
}}

#SidebarFooter {{
    color: {p['text_dim']};
    font-size: 11px;
}}

QPushButton[nav="true"] {{
    background-color: transparent;
    color: {p['text_muted']};
    border: none;
    border-left: 3px solid transparent;
    border-radius: 6px;
    padding: 9px 12px;
    text-align: left;
    font-size: 13px;
    font-weight: 500;
}}

QPushButton[nav="true"]:hover {{
    background-color: {p['hover']};
    color: {p['text']};
}}

QPushButton[nav="true"]:checked {{
    background-color: {p['accent_soft']};
    color: {p['accent']};
    border-left: 3px solid {p['accent']};
    font-weight: 600;
}}

QFrame[card="true"] {{
    background-color: {p['card']};
    border: 1px solid {p['border']};
    border-radius: 10px;
}}

QFrame[card="true"][modified="true"] {{
    border: 1px solid {p['border']};
    border-left: 3px solid {p['warn']};
}}

QFrame[preset="true"] {{
    background-color: {p['card']};
    border: 1px solid {p['border']};
    border-radius: 10px;
}}

QFrame[preset="true"]:hover {{
    border-color: {p['border_strong']};
}}

QFrame[preset="true"][active="true"] {{
    background-color: {p['card']};
    border: 2px solid {p['accent']};
}}

QFrame[banner="accent"] {{
    background-color: {p['accent_soft']};
    border: 1px solid {p['accent']};
    border-radius: 8px;
}}

QFrame[subcard="true"] {{
    background-color: {p['subcard']};
    border: 1px solid {p['border']};
    border-radius: 8px;
}}

QFrame[card="true"][inactive="true"] {{
    background-color: {p['subcard']};
    border: 1px dashed {p['border']};
}}

QFrame#DropZone {{
    background-color: {p['subcard']};
    border: 2px dashed {p['border_strong']};
    border-radius: 10px;
}}

QFrame#DropZone:hover {{
    border-color: {p['accent']};
    background-color: {p['accent_soft']};
}}

QLabel[role="page-title"] {{
    font-size: 19px;
    font-weight: 700;
    color: {p['text']};
}}

QLabel[role="section-title"] {{
    font-size: 14px;
    font-weight: 600;
    color: {p['text']};
}}

QLabel[role="muted"] {{
    color: {p['text_muted']};
}}

QLabel[role="mono"] {{
    font-family: "JetBrains Mono", "Fira Code", "DejaVu Sans Mono", monospace;
    font-size: 12px;
    color: {p['accent']};
}}

QLabel[role="guidance"] {{
    color: {p['text_muted']};
    background-color: {p['subcard']};
    border-left: 3px solid {p['accent']};
    border-radius: 4px;
    padding: 6px 10px;
}}

QLabel[role="cost"] {{
    color: {p['warn']};
    font-size: 12px;
}}

QLabel[badge="accent"] {{
    background-color: {p['accent_soft']};
    color: {p['accent']};
    border-radius: 10px;
    padding: 2px 8px;
    font-size: 11px;
    font-weight: 600;
}}

QLabel[badge="ok"] {{
    background-color: {p['ok_soft']};
    color: {p['ok']};
    border-radius: 10px;
    padding: 2px 8px;
    font-size: 11px;
    font-weight: 600;
}}

QLabel[badge="warn"] {{
    background-color: {p['warn_soft']};
    color: {p['warn']};
    border-radius: 10px;
    padding: 2px 8px;
    font-size: 11px;
    font-weight: 600;
}}

QLabel[badge="bad"] {{
    background-color: {p['bad_soft']};
    color: {p['bad']};
    border-radius: 10px;
    padding: 2px 8px;
    font-size: 11px;
    font-weight: 600;
}}

QLabel[badge="violet"] {{
    background-color: {p['violet_soft']};
    color: {p['violet']};
    border-radius: 10px;
    padding: 2px 8px;
    font-size: 11px;
    font-weight: 600;
}}

QLabel[badge="muted"] {{
    background-color: {p['subcard']};
    color: {p['text_muted']};
    border: 1px solid {p['border']};
    border-radius: 10px;
    padding: 2px 8px;
    font-size: 11px;
}}

QPushButton {{
    background-color: {p['surface']};
    color: {p['text']};
    border: 1px solid {p['border']};
    border-radius: 6px;
    padding: 6px 13px;
    font-weight: 500;
}}

QPushButton:hover {{
    background-color: {p['hover']};
    border-color: {p['border_strong']};
}}

QPushButton:disabled {{
    color: {p['text_dim']};
    background-color: {p['subcard']};
    border-color: {p['border']};
}}

QPushButton[kind="primary"] {{
    background-color: {p['accent']};
    color: {p['accent_text']};
    border: 1px solid {p['accent']};
    font-weight: 600;
}}

QPushButton[kind="primary"]:hover {{
    background-color: {p['accent_hover']};
    border-color: {p['accent_hover']};
}}

QPushButton[kind="primary"]:disabled {{
    background-color: {p['subcard']};
    color: {p['text_dim']};
    border: 1px solid {p['border']};
    font-weight: 500;
}}

QPushButton[kind="danger"] {{
    background-color: {p['bad_soft']};
    color: {p['bad']};
    border: 1px solid {p['bad']};
    font-weight: 600;
}}

QPushButton[kind="danger"]:hover {{
    background-color: {p['bad']};
    color: #FFFFFF;
}}

QPushButton[kind="ghost"] {{
    background-color: transparent;
    border: 1px solid {p['border']};
    color: {p['text_muted']};
}}

QPushButton[kind="ghost"]:hover {{
    background-color: {p['hover']};
    color: {p['text']};
}}

QPushButton[seg="true"] {{
    background-color: {p['subcard']};
    color: {p['text_muted']};
    border: 1px solid {p['border']};
    border-radius: 6px;
    padding: 5px 14px;
    font-size: 12px;
    font-weight: 600;
}}

QPushButton[seg="true"]:hover {{
    background-color: {p['hover']};
    color: {p['text']};
}}

QPushButton[seg="true"]:checked {{
    background-color: {p['accent_soft']};
    color: {p['accent']};
    border: 1px solid {p['accent']};
    font-weight: 600;
}}

QPushButton[compact="true"] {{
    padding: 3px 9px;
    font-size: 11px;
}}

QLineEdit, QSpinBox, QDoubleSpinBox, QComboBox, QTextEdit {{
    background-color: {p['input_bg']};
    color: {p['text']};
    border: 1px solid {p['border']};
    border-radius: 6px;
    padding: 5px 9px;
    min-height: 22px;
}}

QLineEdit:focus, QSpinBox:focus, QDoubleSpinBox:focus, QComboBox:focus, QTextEdit:focus {{
    border: 1px solid {p['accent']};
}}

QComboBox::drop-down {{
    border: none;
    width: 22px;
}}

QComboBox QAbstractItemView {{
    background-color: {p['card']};
    color: {p['text']};
    border: 1px solid {p['border_strong']};
    selection-background-color: {p['accent_soft']};
    selection-color: {p['accent']};
}}

QListWidget {{
    background-color: {p['surface']};
    color: {p['text']};
    border: 1px solid {p['border']};
    border-radius: 8px;
    padding: 4px;
    outline: none;
}}

QListWidget::item {{
    padding: 8px 10px;
    border-radius: 6px;
    margin: 1px 0px;
}}

QListWidget::item:hover {{
    background-color: {p['hover']};
}}

QListWidget::item:selected {{
    background-color: {p['accent_soft']};
    color: {p['accent']};
    font-weight: 600;
}}

QTabWidget::pane {{
    border: 1px solid {p['border']};
    border-radius: 8px;
    background-color: {p['card']};
    top: -1px;
}}

QTabBar::tab {{
    background-color: {p['surface']};
    color: {p['text_muted']};
    border: 1px solid {p['border']};
    border-bottom: none;
    border-top-left-radius: 6px;
    border-top-right-radius: 6px;
    padding: 7px 16px;
    margin-right: 4px;
    font-weight: 500;
}}

QTabBar::tab:selected {{
    background-color: {p['card']};
    color: {p['accent']};
    font-weight: 600;
}}

QTableWidget, QTableView {{
    background-color: {p['card']};
    alternate-background-color: {p['table_alt']};
    gridline-color: {p['border']};
    border: 1px solid {p['border']};
    border-radius: 6px;
    color: {p['text']};
}}

QHeaderView, QTableCornerButton::section {{
    background-color: {p['surface']};
    border: none;
}}

QHeaderView::section {{
    background-color: {p['surface']};
    color: {p['text_muted']};
    border: none;
    border-bottom: 1px solid {p['border']};
    border-right: 1px solid {p['border']};
    padding: 6px 10px;
    font-weight: 600;
}}

QPlainTextEdit[console="true"] {{
    background-color: {p['console_bg']};
    color: {p['console_text']};
    border: 1px solid {p['border']};
    border-radius: 8px;
    font-family: "JetBrains Mono", "Fira Code", "DejaVu Sans Mono", monospace;
    font-size: 12px;
    padding: 8px;
}}

QTextBrowser {{
    background-color: {p['card']};
    color: {p['text']};
    border: 1px solid {p['border']};
    border-radius: 8px;
    padding: 10px;
}}

QProgressBar {{
    background-color: {p['subcard']};
    border: 1px solid {p['border']};
    border-radius: 5px;
    height: 10px;
    text-align: center;
    font-size: 10px;
}}

QProgressBar::chunk {{
    background-color: {p['accent']};
    border-radius: 4px;
}}

QSplitter::handle {{
    background-color: {p['border']};
}}

QScrollBar:vertical {{
    background: transparent;
    width: 10px;
    margin: 2px;
}}

QScrollBar::handle:vertical {{
    background: {p['scroll']};
    border-radius: 4px;
    min-height: 28px;
}}

QScrollBar::handle:vertical:hover {{
    background: {p['scroll_hover']};
}}

QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical,
QScrollBar::add-page:vertical, QScrollBar::sub-page:vertical {{
    height: 0px;
    background: none;
}}

QScrollBar:horizontal {{
    background: transparent;
    height: 10px;
    margin: 2px;
}}

QScrollBar::handle:horizontal {{
    background: {p['scroll']};
    border-radius: 4px;
    min-width: 28px;
}}

QScrollBar::handle:horizontal:hover {{
    background: {p['scroll_hover']};
}}

QScrollBar::add-line:horizontal, QScrollBar::sub-line:horizontal,
QScrollBar::add-page:horizontal, QScrollBar::sub-page:horizontal {{
    width: 0px;
    background: none;
}}
"""
