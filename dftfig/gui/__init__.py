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


def _resolve_launcher_exec() -> str:
    """Return an environment-safe absolute ``Exec=`` command for the active Python/env."""
    py_abs = Path(os.path.abspath(sys.executable))
    env_bin = py_abs.parent
    dft_cli = env_bin / "dft"
    if dft_cli.is_file() and os.access(dft_cli, os.X_OK):
        return f'"{dft_cli}" gui'
    return f'"{py_abs}" -m dftfig.gui'


def _user_desktop_dir() -> Path:
    """Resolve the user's Desktop directory via ``xdg-user-dir`` or ``~/Desktop``."""
    xdg_tool = shutil.which("xdg-user-dir")
    if xdg_tool:
        try:
            res = subprocess.run([xdg_tool, "DESKTOP"], capture_output=True, text=True, timeout=5)
            out = (res.stdout or "").strip()
            if res.returncode == 0 and out:
                return Path(out).expanduser()
        except Exception:
            pass
    return Path("~/Desktop").expanduser()


def _bootstrap_gui_environment() -> None:
    """Enrich PATH with active env bin, ~/.local/bin, and discovered ORCA/PyMOL dirs.

    Desktop launchers started from Ubuntu GNOME / KDE run outside an interactive shell,
    so Conda/Micromamba bins, ``~/.local/bin`` (pKasso), and ORCA directories are not on
    ``PATH`` by default. Prepending them once on GUI startup ensures ORCA, PyMOL, xTB,
    and pKasso resolve cleanly identically to an activated terminal.
    """
    from .. import discover

    extra_dirs: list[str] = []
    env_bin = Path(os.path.abspath(sys.executable)).parent
    if env_bin.is_dir():
        extra_dirs.append(str(env_bin))
    local_bin = Path("~/.local/bin").expanduser()
    if local_bin.is_dir():
        extra_dirs.append(str(local_bin))

    for found in (discover.find_orca(), discover.find_pymol()):
        if found is not None and found.parent.is_dir():
            extra_dirs.append(str(found.parent))

    cur_parts = [p for p in os.environ.get("PATH", "").split(os.pathsep) if p]
    add = [d for d in extra_dirs if d not in cur_parts]
    if add:
        os.environ["PATH"] = os.pathsep.join(add + cur_parts)


def _export_icon_assets(icon_dest: Path, png_dest: Path | None) -> str:
    """Install scalable SVG icon (and optional 256x256 PNG) and return ``Icon=`` value."""
    icon_dest.parent.mkdir(parents=True, exist_ok=True)
    icon_src = Path(__file__).with_name("icon.svg")
    if icon_src.is_file():
        shutil.copy2(icon_src, icon_dest)
    else:
        try:
            from .icons import export_app_icon_svg
            export_app_icon_svg(icon_dest)
        except Exception:
            return "dftfig"

    if png_dest is not None:
        try:
            from .icons import export_app_icon_png
            export_app_icon_png(png_dest, size=256)
        except Exception:
            pass
    return str(icon_dest)


def safe_default_project_dir(candidate: Path | None = None) -> Path:
    """Resolve a writable default project directory, refusing filesystem root (e.g. GNOME `/`)."""
    p = (candidate if candidate is not None else Path.cwd()).expanduser().resolve()
    if p == Path(p.anchor):
        return Path.home() / "dftfig_projects"
    return p


def _remember_discovered_tools() -> None:
    """Save currently reachable ORCA/PyMOL paths to ~/.config/dftfig/paths.yaml."""
    from .. import discover

    saved = discover._remembered()
    if not saved.get("orca_path"):
        orca = discover.find_orca()
        if orca is not None:
            discover.remember("orca_path", str(orca))
    if not saved.get("pymol_path"):
        pymol = discover.find_pymol()
        if pymol is not None:
            discover.remember("pymol_path", str(pymol))


def install_desktop_entry(app_dir: Path | None = None,
                          icon_dir: Path | None = None,
                          desktop_dir: Path | None = None,
                          *,
                          desktop_shortcut: bool = False,
                          uninstall: bool = False) -> int:
    """Install (or remove) a Linux .desktop menu shortcut, icon, and optional ~/Desktop launcher."""
    from ..theme import console, ok

    xdg_data = Path(os.environ.get("XDG_DATA_HOME") or "~/.local/share").expanduser()
    apps = Path(app_dir) if app_dir is not None else (xdg_data / "applications")
    icons = Path(icon_dir) if icon_dir is not None else (xdg_data / "icons" / "hicolor" / "scalable" / "apps")
    png_dest = (xdg_data / "icons" / "hicolor" / "256x256" / "apps" / "dftfig.png") if icon_dir is None else None
    desktop_file = apps / "dftfig.desktop"
    icon_dest = icons / "dftfig.svg"

    # Only touch ~/Desktop when explicitly requested, custom desktop_dir given, or full system uninstall.
    manage_desktop = desktop_shortcut or (desktop_dir is not None) or (
        uninstall and app_dir is None and icon_dir is None
    )
    desk_file = (
        (Path(desktop_dir) if desktop_dir is not None else _user_desktop_dir()) / "dftfig.desktop"
        if manage_desktop else None
    )

    if uninstall:
        removed = []
        targets = [desktop_file, icon_dest]
        if png_dest is not None:
            targets.append(png_dest)
        if desk_file is not None:
            targets.append(desk_file)
        for target in targets:
            if target.exists() or target.is_symlink():
                target.unlink()
                removed.append(str(target))
        if removed:
            ok(f"removed desktop shortcut files: {', '.join(removed)}")
        else:
            console.print("  [muted]no dftfig desktop shortcut found to remove[/muted]")
        return 0

    if app_dir is None and icon_dir is None:
        _remember_discovered_tools()

    apps.mkdir(parents=True, exist_ok=True)
    icons.mkdir(parents=True, exist_ok=True)
    icon_entry = _export_icon_assets(icon_dest, png_dest)
    exec_cmd = _resolve_launcher_exec()

    entry = (
        "[Desktop Entry]\n"
        "Version=1.0\n"
        "Type=Application\n"
        "Name=dftfig\n"
        "GenericName=DFT & Publication Figure Studio\n"
        "Comment=Automated ORCA DFT calculations and publication-ready molecular figures\n"
        f"Exec={exec_cmd}\n"
        f"Path={Path.home()}\n"
        f"Icon={icon_entry}\n"
        "Terminal=false\n"
        "Categories=Science;Chemistry;Education;\n"
        "Keywords=DFT;ORCA;Chemistry;Quantum;Molecular;MedChem;\n"
        "StartupNotify=true\n"
        "StartupWMClass=dftfig\n"
    )
    desktop_file.write_text(entry, encoding="utf-8")
    desktop_file.chmod(0o755)

    if desk_file is not None:
        desk_file.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(desktop_file, desk_file)
        desk_file.chmod(0o755)
        gio = shutil.which("gio")
        if gio:
            try:
                subprocess.run(
                    [gio, "set", str(desk_file), "metadata::trusted", "true"],
                    capture_output=True,
                    timeout=5,
                )
            except Exception:
                pass

    updater = shutil.which("update-desktop-database")
    if updater:
        try:
            subprocess.run([updater, str(apps)], capture_output=True, timeout=10)
        except Exception:
            pass

    if icon_dir is None:
        icon_cache = shutil.which("gtk-update-icon-cache")
        hicolor = xdg_data / "icons" / "hicolor"
        if icon_cache and hicolor.is_dir():
            try:
                subprocess.run([icon_cache, "-f", "-t", str(hicolor)], capture_output=True, timeout=10)
            except Exception:
                pass

    ok(f"installed desktop launcher: {desktop_file}")
    if icon_dest.is_file():
        ok(f"installed application icon: {icon_dest}")
    if png_dest is not None and png_dest.is_file():
        ok(f"installed 256x256 icon: {png_dest}")
    if desk_file is not None and desk_file.is_file():
        ok(f"installed Desktop shortcut: {desk_file}")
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
        console.print('  Install it with: [value]pip install "PySide6>=6.6"[/value]\n'
                      '  [muted](or from a source checkout: pip install -e ".\\[gui]")[/muted]\n')
        return 2

    _bootstrap_gui_environment()

    from .icons import make_app_icon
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
        # Passing "dftfig" as argv[0] sets X11 WM_CLASS to "dftfig" matching StartupWMClass.
        app = QtWidgets.QApplication(["dftfig"])

    if hasattr(app, "setDesktopFileName"):
        app.setDesktopFileName("dftfig")
    app_icon = make_app_icon()
    if not app_icon.isNull():
        app.setWindowIcon(app_icon)

    cfg_p = Path(config_path).expanduser().resolve() if config_path else None
    proj_p = Path(project_dir).expanduser().resolve() if project_dir else None
    if cfg_p and not proj_p:
        proj_p = cfg_p.parent
    elif proj_p and not cfg_p and (proj_p / "config.yaml").exists():
        cfg_p = proj_p / "config.yaml"
    elif not cfg_p and not proj_p:
        proj_p = safe_default_project_dir()
        if (proj_p / "config.yaml").exists():
            cfg_p = proj_p / "config.yaml"

    win = DftfigMainWindow(config_path=cfg_p, project_dir=proj_p, theme_name=theme)
    if not app_icon.isNull():
        win.setWindowIcon(app_icon)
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


__all__ = ["can_launch_gui", "install_desktop_entry", "launch", "main", "safe_default_project_dir"]
