"""Background QProcess pipeline runner and machine diagnostics worker."""
from __future__ import annotations

import importlib
import os
import re
import sys
from pathlib import Path

from PySide6 import QtCore

_ANSI_RE = re.compile(r"\x1b\[[0-9;?]*[ -/]*[@-~]")


def _strip_ansi(text: str) -> str:
    return _ANSI_RE.sub("", text)


def _subproc_env() -> QtCore.QProcessEnvironment:
    env = QtCore.QProcessEnvironment.systemEnvironment()
    env.insert("PYTHONUNBUFFERED", "1")
    env.insert("DFTFIG_NO_TUI", "1")
    env.insert("NO_COLOR", "1")
    env.insert("TERM", "dumb")
    env.insert("MPLBACKEND", "Agg")
    pkg_root = str(Path(__file__).resolve().parents[2])
    existing = env.value("PYTHONPATH", "")
    if existing:
        if pkg_root not in existing.split(os.pathsep):
            env.insert("PYTHONPATH", f"{pkg_root}{os.pathsep}{existing}")
    else:
        env.insert("PYTHONPATH", pkg_root)
    return env


def gather_machine_info(check_orca_version: bool = True) -> dict:
    """Collect ORCA, PyMOL, CPU, RAM, and Python package diagnostics."""
    from .. import discover, pka_pkasso, sterics

    rep = discover.report()
    orca_ver = discover.orca_version(rep["orca"]) if (check_orca_version and rep["orca"]) else ""

    ram_gb = 0.0
    meminfo = Path("/proc/meminfo")
    if meminfo.is_file():
        try:
            for line in meminfo.read_text(encoding="utf-8", errors="replace").splitlines():
                if line.startswith("MemTotal:"):
                    kb = int(line.split()[1])
                    ram_gb = round(kb / (1024 * 1024), 1)
                    break
        except Exception:
            pass
    elif hasattr(os, "sysconf"):
        try:
            pages = os.sysconf("SC_PHYS_PAGES")
            psize = os.sysconf("SC_PAGE_SIZE")
            if pages > 0 and psize > 0:
                ram_gb = round(pages * psize / (1024 ** 3), 1)
        except Exception:
            pass

    mods = [
        ("rdkit", "RDKit", True),
        ("numpy", "NumPy", True),
        ("pandas", "Pandas", True),
        ("matplotlib", "Matplotlib", True),
        ("yaml", "PyYAML", True),
        ("PIL", "Pillow", True),
        ("rich", "Rich", True),
        ("PySide6", "PySide6 (GUI)", True),
        ("docx", "python-docx (.docx reports)", False),
        ("qvf.writer", "qvf (.qvf 3D archives)", False),
    ]
    pkg_rows: list[dict] = []
    for mod_name, label, required in mods:
        ver = ""
        ok_flag = False
        try:
            m = importlib.import_module(mod_name)
            ver_val = getattr(m, "__version__", None) or getattr(
                sys.modules.get(mod_name.split(".")[0]), "__version__", None
            )
            ver = str(ver_val) if ver_val else "installed"
            ok_flag = True
        except ImportError:
            pass
        pkg_rows.append({"module": mod_name, "label": label, "required": required,
                         "ok": ok_flag, "version": ver})

    morfeus_ok, morfeus_why = sterics.available()
    pkasso_ok, pkasso_why = pka_pkasso.status("unipka")
    return {
        "orca": rep["orca"],
        "orca_candidates": rep["orca_candidates"],
        "orca_version": orca_ver,
        "pymol": rep["pymol"],
        "user_config": rep["user_config"],
        "cpu_count": os.cpu_count() or 1,
        "ram_gb": ram_gb,
        "packages": pkg_rows,
        "morfeus_ok": morfeus_ok,
        "morfeus_why": morfeus_why if not morfeus_ok else "MORFEUS present",
        "pkasso_ok": pkasso_ok,
        "pkasso_why": pkasso_why,
        "python": sys.executable,
    }


class DoctorWorker(QtCore.QThread):
    """Non-blocking thread that runs ``gather_machine_info``."""

    finishedInfo = QtCore.Signal(dict)

    def __init__(self, check_orca_version: bool = True, parent=None) -> None:
        super().__init__(parent)
        self._check_orca_version = check_orca_version

    def run(self) -> None:
        info = gather_machine_info(check_orca_version=self._check_orca_version)
        self.finishedInfo.emit(info)


class PipelineRunner(QtCore.QObject):
    """Run one or more dftfig stages sequentially via QProcess with live logs."""

    stageStarted = QtCore.Signal(str)
    stageFinished = QtCore.Signal(str, int)
    logLine = QtCore.Signal(str)
    allFinished = QtCore.Signal(bool, str)

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._proc: QtCore.QProcess | None = None
        self._queue: list[tuple[str, list[str], str]] = []
        self._current_stage: str = ""
        self._stopping: bool = False
        self._buf: str = ""

    def is_running(self) -> bool:
        return self._proc is not None and self._proc.state() != QtCore.QProcess.ProcessState.NotRunning

    def start_stages(self, stages: list[str], cfg_path: Path, cwd: Path | None = None) -> None:
        """Queue and execute pipeline stages sequentially."""
        if self.is_running():
            return
        work = str(cwd or cfg_path.parent)
        self._queue = [
            (s, ["-m", "dftfig", s, "-c", str(cfg_path)], work)
            for s in stages
        ]
        self._stopping = False
        self._launch_next()

    def start_cli(self, label: str, args: list[str], cwd: Path) -> None:
        """Run a `dftfig.cli` subcommand such as ``demo`` or ``report``."""
        if self.is_running():
            return
        self._queue = [(label, ["-m", "dftfig.cli", *args], str(cwd))]
        self._stopping = False
        self._launch_next()

    def stop(self) -> None:
        """Terminate the active subprocess and clear remaining queued stages."""
        self._stopping = True
        self._queue.clear()
        if self._proc and self._proc.state() != QtCore.QProcess.ProcessState.NotRunning:
            self.logLine.emit("\n--- Stopping running stage... ---")
            self._proc.terminate()
            QtCore.QTimer.singleShot(4000, self._force_kill_if_alive)

    def _force_kill_if_alive(self) -> None:
        if self._proc and self._proc.state() != QtCore.QProcess.ProcessState.NotRunning:
            self.logLine.emit("--- Force-killing unresponsive subprocess ---")
            self._proc.kill()

    def _launch_next(self) -> None:
        if self._stopping:
            self.allFinished.emit(False, "Run stopped by user.")
            return
        if not self._queue:
            self.allFinished.emit(True, "All selected tasks finished.")
            return

        stage, args, cwd = self._queue.pop(0)
        self._current_stage = stage
        self._buf = ""

        proc = QtCore.QProcess(self)
        proc.setProcessChannelMode(QtCore.QProcess.ProcessChannelMode.MergedChannels)
        proc.setProcessEnvironment(_subproc_env())
        proc.setWorkingDirectory(cwd)
        proc.readyReadStandardOutput.connect(self._on_output)
        proc.finished.connect(self._on_finished)
        proc.errorOccurred.connect(self._on_error)
        self._proc = proc

        self.stageStarted.emit(stage)
        self.logLine.emit(f"=== [{stage}] started ===")
        proc.start(sys.executable, args)

    def _on_output(self) -> None:
        if not self._proc:
            return
        chunk = bytes(self._proc.readAllStandardOutput()).decode("utf-8", errors="replace")
        self._buf += _strip_ansi(chunk)
        while "\n" in self._buf:
            line, self._buf = self._buf.split("\n", 1)
            self.logLine.emit(line.rstrip("\r"))

    def _on_error(self, err) -> None:
        if err == QtCore.QProcess.ProcessError.FailedToStart:
            stage = self._current_stage
            self.logLine.emit(f"[{stage}] Failed to start subprocess ({sys.executable}).")
            self.stageFinished.emit(stage, 1)
            self._queue.clear()
            self.allFinished.emit(False, f"Stage '{stage}' failed to start.")

    def _on_finished(self, exit_code: int, exit_status) -> None:
        if self._buf.strip():
            self.logLine.emit(self._buf.rstrip("\r\n"))
            self._buf = ""
        stage = self._current_stage
        ok_flag = exit_code == 0 and exit_status == QtCore.QProcess.ExitStatus.NormalExit
        code = exit_code if ok_flag else (exit_code or 1)
        self.stageFinished.emit(stage, code)
        if not ok_flag:
            self._queue.clear()
            msg = f"Stage '{stage}' stopped." if self._stopping else f"Stage '{stage}' failed (exit code {code})."
            self.allFinished.emit(False, msg)
            return
        self._launch_next()
