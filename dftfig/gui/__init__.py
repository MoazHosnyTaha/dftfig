"""PySide6 desktop GUI for dftfig (`dft gui` / `dftfig-gui`).

PySide6 is kept optional under the ``gui`` extra so headless HPC clusters and
CLI-only environments remain lightweight. Importing this package never requires
PySide6 until ``launch()`` runs.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="dft gui",
        description="Launch the dftfig PySide6 desktop GUI.",
    )
    p.add_argument("-c", "--config", default=None, help="Path to config.yaml")
    p.add_argument("--project", default=None, help="Project folder containing config.yaml or molecules/")
    p.add_argument("--theme", choices=("dark", "light"), default=None,
                   help="Initial colour theme (default: remembered preference, or dark)")
    return p


def launch(config_path: str | Path | None = None,
           project_dir: str | Path | None = None,
           theme: str | None = None) -> int:
    """Launch the PySide6 desktop application."""
    try:
        from PySide6 import QtCore, QtWidgets
    except ImportError:
        from ..theme import bad, console
        bad("PySide6 is not installed — the desktop GUI requires the optional 'gui' extra.")
        console.print('  Install it with: [value]pip install "dftfig\\[gui]"[/value]\n'
                      '  [muted](or from a source checkout: pip install -e ".\\[gui]")[/muted]\n')
        return 2

    from .main_window import DftfigMainWindow

    QtCore.QCoreApplication.setApplicationName("dftfig")
    QtCore.QCoreApplication.setOrganizationName("dftfig")
    if hasattr(QtCore.Qt.HighDpiScaleFactorRoundingPolicy, "PassThrough"):
        QtWidgets.QApplication.setHighDpiScaleFactorRoundingPolicy(
            QtCore.Qt.HighDpiScaleFactorRoundingPolicy.PassThrough
        )

    app = QtWidgets.QApplication.instance()
    owns_app = app is None
    if owns_app:
        app = QtWidgets.QApplication(sys.argv[:1])

    cfg_p = Path(config_path).expanduser().resolve() if config_path else None
    proj_p = Path(project_dir).expanduser().resolve() if project_dir else None
    if cfg_p and not proj_p:
        proj_p = cfg_p.parent
    elif proj_p and not cfg_p and (proj_p / "config.yaml").exists():
        cfg_p = proj_p / "config.yaml"

    win = DftfigMainWindow(config_path=cfg_p, project_dir=proj_p, theme_name=theme)
    win.show()
    if owns_app:
        return int(app.exec())
    return 0


def main(argv: list[str] | None = None) -> int:
    """CLI entry point for `dft gui` and `dftfig-gui`."""
    try:
        ns = _build_parser().parse_args(argv)
    except SystemExit as exc:
        return int(exc.code) if isinstance(exc.code, int) else 0
    env_theme = os.environ.get("DFTFIG_GUI_THEME")
    chosen_theme = ns.theme or (env_theme if env_theme in ("dark", "light") else None)
    return launch(config_path=ns.config, project_dir=ns.project, theme=chosen_theme)


__all__ = ["launch", "main"]
