"""PySide6 desktop GUI for dftfig (`dft gui` / `dftfig-gui`).

PySide6 is kept optional under the ``gui`` extra so headless HPC clusters and
CLI-only environments remain lightweight. Importing this package never requires
PySide6 until ``launch()`` runs.
"""
from __future__ import annotations

import argparse
import importlib.util
import os
import shutil
import subprocess
import sys
from pathlib import Path


def can_launch_gui() -> bool:
    """True when PySide6 is installed and a graphical display is available."""
    if os.environ.get("DFTFIG_NO_GUI") or os.environ.get("DFTFIG_NO_TUI"):
        return False
    if sys.platform.startswith("linux"):
        if not (os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY")):
            return False
    return importlib.util.find_spec("PySide6") is not None


def install_desktop_entry(app_dir: Path | None = None,
                          icon_dir: Path | None = None,
                          uninstall: bool = False) -> int:
    """Install (or remove) a Linux .desktop menu shortcut + icon for dftfig."""
    from ..theme import console, ok

    xdg_data = Path(os.environ.get("XDG_DATA_HOME") or "~/.local/share").expanduser()
    apps = Path(app_dir) if app_dir is not None else (xdg_data / "applications")
    icons = Path(icon_dir) if icon_dir is not None else (xdg_data / "icons" / "hicolor" / "scalable" / "apps")
    desktop_file = apps / "dftfig.desktop"
    icon_dest = icons / "dftfig.svg"

    if uninstall:
        removed = []
        for target in (desktop_file, icon_dest):
            if target.exists() or target.is_symlink():
                target.unlink()
                removed.append(str(target))
        if removed:
            ok(f"removed desktop shortcut files: {', '.join(removed)}")
        else:
            console.print("  [muted]no dftfig desktop shortcut found to remove[/muted]")
        return 0

    apps.mkdir(parents=True, exist_ok=True)
    icons.mkdir(parents=True, exist_ok=True)
    icon_src = Path(__file__).with_name("icon.svg")
    if icon_src.is_file():
        shutil.copy2(icon_src, icon_dest)
        icon_entry = str(icon_dest)
    else:
        icon_entry = "dftfig"

    entry = (
        "[Desktop Entry]\n"
        "Version=1.0\n"
        "Type=Application\n"
        "Name=dftfig\n"
        "GenericName=DFT & Publication Figure Studio\n"
        "Comment=Automated ORCA DFT calculations and publication-ready molecular figures\n"
        f'Exec="{sys.executable}" -m dftfig.gui\n'
        f"Icon={icon_entry}\n"
        "Terminal=false\n"
        "Categories=Science;Chemistry;Education;\n"
        "StartupWMClass=dftfig\n"
    )
    desktop_file.write_text(entry, encoding="utf-8")
    desktop_file.chmod(0o755)

    updater = shutil.which("update-desktop-database")
    if updater:
        try:
            subprocess.run([updater, str(apps)], capture_output=True, timeout=10)
        except Exception:
            pass

    ok(f"installed desktop launcher: {desktop_file}")
    if icon_src.is_file():
        ok(f"installed application icon: {icon_dest}")
    return 0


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


__all__ = ["can_launch_gui", "install_desktop_entry", "launch", "main"]
