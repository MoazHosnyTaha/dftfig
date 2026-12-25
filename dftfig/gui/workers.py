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


PACKAGE_SPECS: list[tuple[str, str, bool, str]] = [
    ("rdkit", "RDKit", True, "rdkit>=2022.09"),
    ("numpy", "NumPy", True, "numpy>=1.23"),
    ("pandas", "Pandas", True, "pandas>=1.5"),
    ("matplotlib", "Matplotlib", True, "matplotlib>=3.6"),
    ("yaml", "PyYAML", True, "pyyaml>=6.0"),
    ("PIL", "Pillow", True, "pillow>=9.0"),
    ("rich", "Rich", True, "rich>=13.0"),
    ("PySide6", "PySide6 (GUI)", True, "PySide6>=6.6"),
    ("morfeus", "MORFEUS (3D steric descriptors)", False, "morfeus-ml>=0.7"),
    ("docx", "python-docx (.docx reports)", False, "python-docx>=1.0"),
    ("qvf.writer", "qvf (.qvf 3D archives)", False,
     "git+https://github.com/vibe-qc/qvf#subdirectory=python"),
]


def gather_machine_info(check_orca_version: bool = True) -> dict:
    """Collect ORCA, PyMOL, CPU, RAM, and Python package diagnostics."""
    from .. import discover, pka_pkasso, sterics

    importlib.invalidate_caches()
    pka_pkasso._STARTS.clear()
    pka_pkasso._PROBED.clear()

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

    pkg_rows: list[dict] = []
    for mod_name, label, required, pip_spec in PACKAGE_SPECS:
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
        pkg_rows.append({
            "module": mod_name,
            "label": label,
            "required": required,
            "pip_spec": pip_spec,
            "ok": ok_flag,
            "version": ver,
        })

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


class FunctionWorker(QtCore.QThread):
    """Run an arbitrary Python callable off the GUI thread and emit ``(ok, result, error)``."""

    finishedResult = QtCore.Signal(bool, object, str)

    def __init__(self, fn, parent=None) -> None:
        super().__init__(parent)
        self._fn = fn

    def run(self) -> None:
        try:
            res = self._fn()
        except Exception as exc:
            self.finishedResult.emit(False, None, str(exc))
            return
        self.finishedResult.emit(True, res, "")


class WorkerTracker:
    """Safe lifecycle manager for active ``FunctionWorker`` threads on a widget/window.

    Keeps strong references until each thread emits ``finished``, supports stale-result
    dropping via monotonic generation tokens, and cleanly awaits completion in
    ``closeEvent()`` / offscreen unit tests so Qt never destroys a running ``QThread``.
    """

    def __init__(self, parent: QtCore.QObject | None = None) -> None:
        self._parent = parent
        self._active: list[FunctionWorker] = []
        self._seq: dict[str, int] = {}

    def has_running(self) -> bool:
        return any(w.isRunning() for w in self._active)

    def launch(self, fn, on_done, *, key: str | None = None) -> FunctionWorker:
        token = None
        if key is not None:
            token = self._seq.get(key, 0) + 1
            self._seq[key] = token

        worker = FunctionWorker(fn, parent=self._parent)
        self._active.append(worker)

        def _deliver(ok_flag: bool, payload: object, err: str) -> None:
            if key is not None and self._seq.get(key) != token:
                return  # stale superseded response — drop cleanly
            on_done(ok_flag, payload, err)

        def _cleanup() -> None:
            if worker in self._active:
                self._active.remove(worker)
            try:
                worker.finishedResult.disconnect(_deliver)
            except RuntimeError:
                pass
            try:
                worker.finished.disconnect(_cleanup)
            except RuntimeError:
                pass
            worker.setParent(None)
            worker.deleteLater()

        worker.finishedResult.connect(_deliver)
        worker.finished.connect(_cleanup)
        worker.start()
        return worker

    def wait_all(self, timeout_ms: int = 10_000) -> None:
        """Wait for all active threads and pump Qt events so queued signals are delivered."""
        deadline = QtCore.QDeadlineTimer(timeout_ms)
        while self._active and not deadline.hasExpired():
            for w in list(self._active):
                if w.isRunning():
                    w.wait(50)
            QtCore.QCoreApplication.processEvents()
        QtCore.QCoreApplication.processEvents()
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)
        QtCore.QCoreApplication.processEvents()


class _QueuedProcessRunner(QtCore.QObject):
    """Shared sequential QProcess runner with live ANSI-stripped log streaming."""

    logLine = QtCore.Signal(str)
    _stop_message = "\n--- Stopping running task... ---"
    _cancelled_message = "Task stopped by user."
    _completed_message = "All selected tasks finished."

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._proc: QtCore.QProcess | None = None
        self._queue: list[tuple[str, list[str], str | None]] = []
        self._current_label: str = ""
        self._stopping: bool = False
        self._buf: str = ""

    def is_running(self) -> bool:
        return self._proc is not None and self._proc.state() != QtCore.QProcess.ProcessState.NotRunning

    def stop(self) -> None:
        """Terminate the active subprocess and clear remaining queued tasks."""
        self._stopping = True
        self._queue.clear()
        if self._proc and self._proc.state() != QtCore.QProcess.ProcessState.NotRunning:
            self.logLine.emit(self._stop_message)
            self._proc.terminate()
            QtCore.QTimer.singleShot(4000, self._force_kill_if_alive)

    def _force_kill_if_alive(self) -> None:
        if self._proc and self._proc.state() != QtCore.QProcess.ProcessState.NotRunning:
            self.logLine.emit("--- Force-killing unresponsive subprocess ---")
            self._proc.kill()

    def wait_stopped(self, timeout_ms: int = 5000) -> bool:
        """Stop any running QProcess and block briefly until it exits so no ORCA child is orphaned."""
        if not self.is_running():
            return True
        if not self._stopping:
            self.stop()
        proc = self._proc
        if proc is None:
            return True
        if not proc.waitForFinished(max(100, int(timeout_ms))):
            proc.kill()
            proc.waitForFinished(1000)
        return not self.is_running()

    def _start_queue(self, items: list[tuple[str, list[str], str | None]]) -> None:
        if self.is_running() or not items:
            return
        self._queue = list(items)
        self._stopping = False
        self._launch_next()

    def _emit_started(self, label: str, args: list[str]) -> None:
        self.logLine.emit(f"=== [{label}] started ===")

    def _emit_step_finished(self, label: str, code: int) -> None:
        pass

    def _emit_all_finished(self, ok_flag: bool, msg: str) -> None:
        raise NotImplementedError

    def _launch_next(self) -> None:
        if self._stopping:
            self._emit_all_finished(False, self._cancelled_message)
            return
        if not self._queue:
            self._emit_all_finished(True, self._completed_message)
            return

        label, args, cwd = self._queue.pop(0)
        self._current_label = label
        self._buf = ""

        proc = QtCore.QProcess(self)
        proc.setProcessChannelMode(QtCore.QProcess.ProcessChannelMode.MergedChannels)
        proc.setProcessEnvironment(_subproc_env())
        if cwd:
            proc.setWorkingDirectory(cwd)
        proc.readyReadStandardOutput.connect(self._on_output)
        proc.finished.connect(self._on_finished)
        proc.errorOccurred.connect(self._on_error)
        self._proc = proc

        self._emit_started(label, args)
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
            label = self._current_label
            self.logLine.emit(f"[{label}] Failed to start subprocess ({sys.executable}).")
            self._emit_step_finished(label, 1)
            self._queue.clear()
            self._emit_all_finished(False, f"'{label}' failed to start.")

    def _on_finished(self, exit_code: int, exit_status) -> None:
        if self._buf.strip():
            self.logLine.emit(self._buf.rstrip("\r\n"))
            self._buf = ""
        label = self._current_label
        ok_flag = exit_code == 0 and exit_status == QtCore.QProcess.ExitStatus.NormalExit
        code = exit_code if ok_flag else (exit_code or 1)
        self._emit_step_finished(label, code)
        if not ok_flag:
            self._queue.clear()
            msg = (f"'{label}' stopped." if self._stopping
                   else f"'{label}' failed (exit code {code}).")
            self._emit_all_finished(False, msg)
            return
        self._launch_next()


class PipelineRunner(_QueuedProcessRunner):
    """Run one or more dftfig stages sequentially via QProcess with live logs."""

    stageStarted = QtCore.Signal(str)
    stageFinished = QtCore.Signal(str, int)
    allFinished = QtCore.Signal(bool, str)
    _stop_message = "\n--- Stopping running stage... ---"
    _cancelled_message = "Run stopped by user."
    _completed_message = "All selected tasks finished."

    def start_stages(self, stages: list[str], cfg_path: Path, cwd: Path | None = None) -> None:
        """Queue and execute pipeline stages sequentially."""
        work = str(cwd or cfg_path.parent)
        self._start_queue([(s, ["-m", "dftfig", s, "-c", str(cfg_path)], work) for s in stages])

    def start_cli(self, label: str, args: list[str], cwd: Path) -> None:
        """Run a `dftfig.cli` subcommand such as ``demo`` or ``report``."""
        self._start_queue([(label, ["-m", "dftfig.cli", *args], str(cwd))])

    def _emit_started(self, label: str, args: list[str]) -> None:
        self.stageStarted.emit(label)
        self.logLine.emit(f"=== [{label}] started ===")

    def _emit_step_finished(self, label: str, code: int) -> None:
        self.stageFinished.emit(label, code)

    def _emit_all_finished(self, ok_flag: bool, msg: str) -> None:
        self.allFinished.emit(ok_flag, msg)


class PackageInstaller(_QueuedProcessRunner):
    """Run one or more package installation commands sequentially via QProcess."""

    finishedInstall = QtCore.Signal(bool, str)
    _stop_message = "\n--- Stopping package installation... ---"
    _cancelled_message = "Installation cancelled by user."
    _completed_message = "Installation completed successfully."

    def install_tasks(self, tasks: list[tuple[str, list[str]]]) -> None:
        """Queue and execute ``(label, python_args)`` installation steps sequentially."""
        self._start_queue([(label, args, None) for label, args in tasks])

    def _emit_started(self, label: str, args: list[str]) -> None:
        self.logLine.emit(f"=== Installing {label}: {sys.executable} {' '.join(args)} ===")

    def _emit_all_finished(self, ok_flag: bool, msg: str) -> None:
        self.finishedInstall.emit(ok_flag, msg)
