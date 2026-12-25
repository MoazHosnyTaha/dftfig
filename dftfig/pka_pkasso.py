"""pKa from pKasso (optional): microstate-based macroscopic pKa with Uni-pKa or MolGpKa.

pKasso (Bind Research, MIT licence, https://github.com/bindresearch/pkasso) enumerates the
protonation microstates of a molecule, scores them with MolGpKa and/or Uni-pKa, and
converts the free-energy graph into macroscopic pKa values, each tagged with the charge
transition it belongs to. dftfig runs its command line (``pkasso scan``); nothing of
pKasso is imported or bundled, so it stays an optional install:

    pip install pkasso unipkainfer      # Uni-pKa and mixed models (downloads ~570 MB on first use)
    pip install pkasso                  # MolGpKa model only, weights ship in the wheel

Two things the user must know, both reported by ``dft doctor`` and in the run log:

* The Uni-pKa checkpoint pKasso distributes was trained on data under CC BY-NC 4.0, so the
  ``unipka`` and ``mixed`` models are for non-commercial use unless the rights holders agree
  otherwise. This is pKasso's statement, repeated here, not a dftfig licence term.
* Well-known drugs are very probably in that training data. Agreement with their measured
  pKa is a consistency check, not an independent validation of the model.

A prediction is attributed in the ``pKa_source`` column as ``pkasso:<model>`` and the
versions used are written next to the results (``pkasso_macro_pkas.csv``).
"""
from __future__ import annotations

import hashlib
import importlib.metadata as md
import json
import os
import shutil
import subprocess
import threading
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
from rdkit import Chem

from .molecules import heavy_atom_mol
from .pka import permanent_charge

MODELS = ("molgpka", "unipka", "mixed")

#: Seconds allowed for one ``pkasso scan``. The first Uni-pKa call downloads the checkpoint
#: (about 570 MB), which on a slow link is most of an hour; later calls take a few seconds.
SCAN_TIMEOUT_S = 3600

NONCOMMERCIAL_NOTE = (
    "the Uni-pKa checkpoint distributed with pKasso was trained on CC BY-NC 4.0 data: "
    "non-commercial use only, per pKasso"
)


class PkassoError(RuntimeError):
    """pKasso is missing or failed. The message says what to do about it."""


@dataclass(frozen=True)
class Versions:
    pkasso: str
    unipkainfer: str

    def label(self, model: str) -> str:
        extra = f", unipkainfer {self.unipkainfer}" if model != "molgpka" and self.unipkainfer else ""
        return f"pKasso {self.pkasso} ({model}{extra})"


def _version(dist: str) -> str:
    try:
        return md.version(dist)
    except md.PackageNotFoundError:
        return ""


_VERSION_PROBE = ("import importlib.metadata as m, json\n"
                  "def v(d):\n"
                  "    try: return m.version(d)\n"
                  "    except m.PackageNotFoundError: return ''\n"
                  "print(json.dumps([v('pkasso'), v('unipkainfer')]))\n")
_CACHE_LOCK = threading.Lock()
_PROBED: dict[str, Versions] = {}


def clear_caches() -> None:
    """Thread-safely reset probed executable/version caches (L13)."""
    with _CACHE_LOCK:
        _STARTS.clear()
        _PROBED.clear()


def versions(exe: str | None = None) -> Versions:
    """Versions of pkasso and unipkainfer *where the pkasso command lives*.

    The command is often installed in another environment than dftfig (pipx, uvx, a
    dedicated conda env), so asking this interpreter would report "not installed" for a
    working setup. The interpreter beside the command is asked instead; this one is the
    fallback.
    """
    exe = exe or executable()
    if exe is None:
        return Versions("", "")
    with _CACHE_LOCK:
        cached = _PROBED.get(exe)
    if cached is not None:
        return cached
    found = Versions(_version("pkasso"), _version("unipkainfer"))
    py = Path(exe).resolve().parent / "python"
    if not py.exists():
        py = Path(exe).parent / "python"
    if py.exists():
        try:
            out = subprocess.run([str(py), "-c", _VERSION_PROBE], capture_output=True,
                                 text=True, timeout=60)
            if out.returncode == 0:
                a, b = json.loads(out.stdout.strip().splitlines()[-1])
                found = Versions(a, b)
        except (OSError, ValueError, IndexError, subprocess.TimeoutExpired):
            pass
    with _CACHE_LOCK:
        _PROBED[exe] = found
    return found


def managed_env_dir() -> Path:
    """The private environment ``dft install-pkasso`` builds, in the per-user data folder."""
    if sys.platform == "win32":
        base = os.environ.get("LOCALAPPDATA") or str(Path.home() / "AppData" / "Local")
    elif sys.platform == "darwin":
        base = str(Path.home() / "Library" / "Application Support")
    else:
        base = os.environ.get("XDG_DATA_HOME") or str(Path.home() / ".local" / "share")
    return Path(base) / "dftfig" / "pkasso"


def _env_exe(env: Path) -> Path:
    return env / ("Scripts/pkasso.exe" if sys.platform == "win32" else "bin/pkasso")


def executable() -> str | None:
    """Path of the ``pkasso`` command.

    Looked for, in order: on PATH; beside the running interpreter; the path remembered by
    ``dft install-pkasso``; the private environment that command builds.
    """
    found = shutil.which("pkasso")
    if found:
        return found
    sibling = Path(sys.executable).parent / "pkasso"
    if sibling.exists():
        return str(sibling)
    from . import discover
    remembered = str(discover._remembered().get("pkasso_path") or "")
    if remembered and Path(remembered).exists():
        return remembered
    managed = _env_exe(managed_env_dir())
    return str(managed) if managed.exists() else None


_STARTS: dict[str, str] = {}


def _start_problem(exe: str) -> str:
    """"" if ``pkasso --help`` runs, else a short reason. Checked once per process: a command
    on PATH can still be unusable (a venv whose interpreter was moved, a broken symlink)."""
    with _CACHE_LOCK:
        if exe in _STARTS:
            return _STARTS[exe]
    try:
        out = subprocess.run([exe, "--help"], capture_output=True, text=True, timeout=180)
        msg = "" if out.returncode == 0 else (
            (out.stderr or out.stdout).strip().splitlines() or ["exit " + str(out.returncode)])[-1]
    except (OSError, subprocess.TimeoutExpired) as exc:
        msg = str(exc)
    with _CACHE_LOCK:
        _STARTS[exe] = msg
    return msg


def status(model: str = "unipka") -> tuple[bool, str]:
    """(usable, one-line explanation) - used by ``dft doctor`` and the pre-flight check."""
    exe = executable()
    if exe is None:
        return False, ("pKasso is not installed. Run `dft install-pkasso`: it builds a private "
                       "environment with CPU PyTorch, so nothing in your own environments changes")
    problem = _start_problem(exe)
    if problem:
        return False, f"found {exe} but it does not start: {problem}"
    v = versions(exe)
    if model in ("unipka", "mixed") and not v.unipkainfer:
        return False, (f"the {model!r} model needs unipkainfer: "
                       "pip install unipkainfer (the MolGpKa model needs only pkasso)")
    return True, f"{v.label(model)} at {exe}"


def default_model_dir() -> Path:
    """Where unipkainfer keeps checkpoints unless told otherwise (its per-user data folder)."""
    try:
        import platformdirs
        return Path(platformdirs.user_data_dir("unipkainfer")) / "models"
    except ImportError:
        import os
        base = os.environ.get("XDG_DATA_HOME") or str(Path.home() / ".local" / "share")
        return Path(base) / "unipkainfer" / "models"


def checkpoint_cached(model: str, model_dir: str | None = None) -> bool:
    """True when the Uni-pKa checkpoint is already on disk (always true for MolGpKa, whose
    weights ship inside the pkasso wheel). Advisory: it decides whether to warn about the
    one-time download and to show its progress, never whether a prediction is attempted."""
    if model == "molgpka":
        return True
    folder = Path(model_dir) if model_dir else default_model_dir()
    return folder.is_dir() and any(folder.glob("fold_*/checkpoint_best.pt"))


def smiles_for(mol: Chem.Mol) -> str:
    """Flat SMILES of the heavy-atom graph. Stereochemistry is dropped: it does not change a
    pKa, and a hydrogen-defined C=N geometry (PubChem's 3D metformin) only confuses the
    tautomer search."""
    return Chem.MolToSmiles(heavy_atom_mol(mol), isomericSmiles=False)


def _run_streaming(cmd: list[str], cwd: str, show_progress: bool) -> tuple[int, str]:
    """Run a command; return (exit code, stderr). With ``show_progress`` stderr is also
    echoed live, which is how the checkpoint download's progress bar reaches the terminal -
    captured silently it looks like a hang for as long as the download takes."""
    import threading
    proc = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, cwd=cwd)
    chunks: list[bytes] = []

    def pump():
        assert proc.stderr is not None
        while True:
            data = proc.stderr.read1(4096) if hasattr(proc.stderr, "read1") else proc.stderr.read(4096)
            if not data:
                return
            chunks.append(data)
            if show_progress:
                sys.stderr.buffer.write(data)
                sys.stderr.buffer.flush()

    reader = threading.Thread(target=pump, daemon=True)
    reader.start()
    try:
        proc.wait(timeout=SCAN_TIMEOUT_S)
    except subprocess.TimeoutExpired:
        proc.kill()
        raise
    finally:
        reader.join(timeout=5)
    text = b"".join(chunks).decode("utf-8", "replace").replace("\r", "\n")
    return proc.returncode, text


def run_scan(smiles: str, model: str, *, gpu: bool = False, nthreads: int = 0,
             model_dir: str | None = None, show_progress: bool = False) -> pd.DataFrame:
    """One ``pkasso scan``. Columns: idx, q0, q1, pka - q0 is the lower charge of the pair."""
    exe = executable()
    if exe is None:
        raise PkassoError(status(model)[1])
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "pkas.csv"
        cmd = [exe, "scan", "--smiles", smiles, "--model", model, "--pkas-out", str(out),
               "--nthreads", str(nthreads), "--gpu" if gpu else "--no-gpu"]
        if model_dir:
            cmd += ["--unipka-model-folder", str(model_dir)]
        try:
            # cwd=tmp: pkasso scan also drops molecule_scan.svg and molecule_mols_scan.sdf in the
            # directory it runs from, which must not be the user's working directory.
            returncode, err = _run_streaming(cmd, tmp, show_progress)
        except subprocess.TimeoutExpired as exc:
            raise PkassoError(f"pkasso scan timed out after {SCAN_TIMEOUT_S} s for {smiles}") from exc
        if returncode != 0:
            tail = err.strip().splitlines()[-3:]
            raise PkassoError(f"pkasso scan failed for {smiles}: " + " | ".join(tail))
        if not out.exists() or out.stat().st_size == 0:
            # A molecule with nothing ionizable between the model's charge limits.
            return pd.DataFrame(columns=["idx", "q0", "q1", "pka"])
        df = pd.read_csv(out)
    return df[["idx", "q0", "q1", "pka"]].dropna(subset=["pka"]).reset_index(drop=True)


def classify(macro: pd.DataFrame, charge: int) -> tuple[list[float], list[float]]:
    """Split macro-pKa values into (acidic, basic) relative to the molecule's own charge.

    A transition q0 -> q1 (q1 = q0 + 1) is a deprotonation of the species at q1. It is acidic
    for the molecule when q1 <= charge (the species at or below the one that was computed)
    and basic when q0 >= charge. For a neutral molecule: acidic = anions, basic = cations.
    """
    acidic = sorted(float(r.pka) for r in macro.itertuples() if int(r.q1) <= charge)
    basic = sorted(float(r.pka) for r in macro.itertuples() if int(r.q0) >= charge)
    return acidic, basic


def _cache_key(smiles: str, model: str, v: Versions) -> str:
    raw = f"{model}|{smiles}|{v.pkasso}|{v.unipkainfer}"
    return hashlib.sha1(raw.encode()).hexdigest()[:16]


def predict(mol: Chem.Mol, *, model: str = "unipka", gpu: bool = False,
            nthreads: int = 0, cache_path: Path | None = None,
            model_dir: str | None = None) -> dict:
    """Macro pKa for one molecule, shaped like ``pka.predict`` plus the raw transitions.

    Results are cached by (SMILES, model, pKasso and unipkainfer versions), so regenerating
    figures does not call the model again.
    """
    if model not in MODELS:
        raise PkassoError(f"unknown pKasso model {model!r}; choose one of {', '.join(MODELS)}")
    smiles = smiles_for(mol)
    v = versions()
    key = _cache_key(smiles, model, v)
    cache: dict = {}
    if cache_path is not None and Path(cache_path).exists():
        try:
            cache = json.loads(Path(cache_path).read_text())
        except (OSError, ValueError):
            cache = {}
    if key in cache:
        rows = cache[key]["rows"]
    else:
        df = run_scan(smiles, model, gpu=gpu, nthreads=nthreads, model_dir=model_dir,
                      show_progress=not checkpoint_cached(model, model_dir))
        rows = df.to_dict("records")
        if cache_path is not None:
            cache[key] = {"smiles": smiles, "model": model, "versions": v.label(model),
                          "rows": rows}
            Path(cache_path).parent.mkdir(parents=True, exist_ok=True)
            Path(cache_path).write_text(json.dumps(cache, indent=1))
    macro = pd.DataFrame(rows, columns=["idx", "q0", "q1", "pka"])
    perm = permanent_charge(mol)
    acidic, basic = classify(macro, perm)
    return {
        "pKa_acidic": acidic,
        "pKa_basic": basic,
        "permanent_charge": perm,
        "macro": macro,
        "smiles": smiles,
        "source": f"pkasso:{model}",
        "versions": v.label(model),
    }


def _parse_single_outputs(sdf_path: Path, txt_path: Path) -> dict:
    """Extract the dominant microstate from ``pkasso single`` SDF/TXT outputs."""
    best: dict | None = None
    if sdf_path.exists() and sdf_path.stat().st_size > 0:
        suppl = Chem.SDMolSupplier(str(sdf_path), removeHs=True, sanitize=True)
        for m in suppl:
            if m is None:
                continue
            smi = m.GetProp("SMILES").strip() if m.HasProp("SMILES") else Chem.MolToSmiles(m, isomericSmiles=True)
            try:
                prob = float(m.GetProp("Probability")) if m.HasProp("Probability") else 1.0
            except ValueError:
                prob = 1.0
            try:
                q = int(m.GetProp("net_charge")) if m.HasProp("net_charge") else Chem.GetFormalCharge(m)
            except ValueError:
                q = Chem.GetFormalCharge(m)
            cand = {"smiles": smi, "charge": q, "probability": prob}
            if best is None or cand["probability"] > best["probability"]:
                best = cand
    if best is None and txt_path.exists() and txt_path.stat().st_size > 0:
        import re
        txt = txt_path.read_text(encoding="utf-8", errors="replace")
        m_smi = re.search(r"SMILES\s*[:=]\s*(\S+)", txt)
        m_prob = re.search(r"Probability\s*[:=]\s*([0-9.eE+-]+)", txt)
        m_q = re.search(r"Net\s+charge\s*[:=]\s*([+-]?\d+)", txt, flags=re.IGNORECASE)
        if m_smi:
            smi = m_smi.group(1).strip()
            mol = Chem.MolFromSmiles(smi)
            q = int(m_q.group(1)) if m_q else (Chem.GetFormalCharge(mol) if mol is not None else 0)
            prob = float(m_prob.group(1)) if m_prob else 1.0
            best = {"smiles": smi, "charge": q, "probability": prob}
    if best is None:
        raise PkassoError("pkasso single produced no readable microstate")
    # Canonicalize SMILES through RDKit so downstream comparisons are consistent.
    parsed = Chem.MolFromSmiles(best["smiles"])
    if parsed is None:
        raise PkassoError(f"pkasso single returned unreadable SMILES {best['smiles']!r}")
    best["smiles"] = Chem.MolToSmiles(parsed, isomericSmiles=True)
    best["charge"] = Chem.GetFormalCharge(parsed)
    return best


def run_single(smiles: str, ph: float, model: str, *, gpu: bool = False, nthreads: int = 0,
               model_dir: str | None = None, show_progress: bool = False) -> dict:
    """One ``pkasso single`` call at ``ph``; returns {'smiles', 'charge', 'probability'}."""
    exe = executable()
    if exe is None:
        raise PkassoError(status(model)[1])
    with tempfile.TemporaryDirectory() as tmp:
        sdf_out = Path(tmp) / "microstates.sdf"
        txt_out = Path(tmp) / "microstates.txt"
        cmd = [
            exe, "single", "--smiles", smiles, "--ph", f"{float(ph):.3f}",
            "--model", model, "--sdf-out", str(sdf_out), "--txt-out", str(txt_out),
            "--nthreads", str(nthreads), "--gpu" if gpu else "--no-gpu",
        ]
        if model_dir:
            cmd += ["--unipka-model-folder", str(model_dir)]
        try:
            returncode, err = _run_streaming(cmd, tmp, show_progress)
        except subprocess.TimeoutExpired as exc:
            raise PkassoError(f"pkasso single timed out after {SCAN_TIMEOUT_S} s for {smiles}") from exc
        if returncode != 0:
            tail = err.strip().splitlines()[-3:]
            raise PkassoError(f"pkasso single failed for {smiles}: " + " | ".join(tail))
        return _parse_single_outputs(sdf_out, txt_out)


def _single_cache_key(smiles: str, ph: float, model: str, v: Versions) -> str:
    raw = f"single|{model}|{float(ph):.3f}|{smiles}|{v.pkasso}|{v.unipkainfer}"
    return hashlib.sha1(raw.encode()).hexdigest()[:16]


def protonate(mol: Chem.Mol, ph: float, *, model: str = "unipka", gpu: bool = False,
              nthreads: int = 0, cache_path: Path | None = None,
              model_dir: str | None = None) -> dict:
    """Dominant microstate of ``mol`` at ``ph`` via ``pkasso single``, cached on disk."""
    if model not in MODELS:
        raise PkassoError(f"unknown pKasso model {model!r}; choose one of {', '.join(MODELS)}")
    orig_heavy = heavy_atom_mol(mol)
    smiles = Chem.MolToSmiles(orig_heavy, isomericSmiles=True)
    orig_q = Chem.GetFormalCharge(orig_heavy)
    v = versions()
    key = _single_cache_key(smiles, ph, model, v)
    cache: dict = {}
    if cache_path is not None and Path(cache_path).exists():
        try:
            cache = json.loads(Path(cache_path).read_text(encoding="utf-8"))
        except (OSError, ValueError):
            cache = {}
    if key in cache:
        entry = cache[key]
        dom_smi = str(entry["smiles"])
        dom_q = int(entry["charge"])
        prob = float(entry.get("probability", 1.0))
    else:
        res = run_single(smiles, ph, model, gpu=gpu, nthreads=nthreads, model_dir=model_dir,
                         show_progress=not checkpoint_cached(model, model_dir))
        dom_smi, dom_q, prob = res["smiles"], int(res["charge"]), float(res["probability"])
        if cache_path is not None:
            cache[key] = {
                "input_smiles": smiles, "ph": float(ph), "model": model,
                "versions": v.label(model), "smiles": dom_smi, "charge": dom_q,
                "probability": prob,
            }
            Path(cache_path).parent.mkdir(parents=True, exist_ok=True)
            Path(cache_path).write_text(json.dumps(cache, indent=1), encoding="utf-8")

    dom_mol = Chem.MolFromSmiles(dom_smi)
    if dom_mol is None:
        raise PkassoError(f"cached microstate SMILES could not be parsed: {dom_smi!r}")
    changed = (dom_smi != smiles) or (dom_q != orig_q)
    return {
        "mol": dom_mol if changed else Chem.Mol(orig_heavy),
        "smiles": dom_smi if changed else smiles,
        "charge": dom_q if changed else orig_q,
        "probability": prob,
        "changed": changed,
        "engine": f"pkasso:{model}",
        "versions": v.label(model),
    }


# ------------------------------------------------------------------------------ installer
TORCH_CPU_INDEX = "https://download.pytorch.org/whl/cpu"


def install_commands(env: Path, *, cuda: bool = False, platform: str | None = None) -> list[list[str]]:
    """The commands ``dft install-pkasso`` runs, as data so they can be inspected and tested.

    PyTorch comes first and from the CPU index (Linux and Windows): left to pip, pkasso's
    ``torch`` requirement resolves to the CUDA build, several gigabytes of wheels for a model that
    dftfig runs on the CPU in a few seconds per molecule. macOS wheels are CPU already.
    """
    platform = platform or sys.platform
    pip = [str(env / ("Scripts/python.exe" if platform == "win32" else "bin/python")), "-m", "pip"]
    cmds = [[sys.executable, "-m", "venv", str(env)],
            pip + ["install", "--quiet", "--upgrade", "pip"]]
    if not cuda and platform in ("linux", "win32"):
        cmds.append(pip + ["install", "--default-timeout=100", "--retries", "10",
                           "torch", "--index-url", TORCH_CPU_INDEX])
    cmds.append(pip + ["install", "--default-timeout=100", "--retries", "10", "pkasso", "unipkainfer"])
    return cmds


def install(*, cuda: bool = False, checkpoint: bool = True) -> int:
    """Build a private environment holding pKasso and Uni-pKa; remember where the command is.

    Nothing is installed into the environment dftfig runs in, so nothing it shares with other
    software (RDKit, pandas and matplotlib versions pinned by other tools) is touched. Exit
    code 0 when ``dft doctor`` would report pKasso as usable.
    """
    from .theme import bad, note, ok, warn

    env = managed_env_dir()
    if _env_exe(env).exists():
        note(f"pKasso is already installed in {env}")
    else:
        note(f"building a private environment in {env}")
        note("this downloads PyTorch (CPU build, a few hundred MB), pKasso and its dependencies; "
             "on a slow link it takes a while, and re-running resumes from pip's cache")
        for cmd in install_commands(env, cuda=cuda):
            if subprocess.run(cmd).returncode != 0:
                bad(f"command failed: {' '.join(cmd[:6])} ... - fix the problem above and run "
                    "`dft install-pkasso` again")
                return 1
    exe = _env_exe(env)
    if not exe.exists():
        bad(f"expected {exe} after the install but it is not there")
        return 1
    from . import discover
    discover.remember("pkasso_path", str(exe))
    _STARTS.pop(str(exe), None)
    _PROBED.pop(str(exe), None)
    usable, why = status("molgpka")
    (ok if usable else bad)(why)
    if not usable:
        return 1
    if checkpoint:
        if checkpoint_cached("unipka"):
            ok("the Uni-pKa checkpoint is already on this machine")
        else:
            note("downloading the Uni-pKa checkpoint (about 570 MB, once); " + NONCOMMERCIAL_NOTE)
            try:
                run_scan("CC(=O)O", "unipka", show_progress=True)
            except PkassoError as exc:
                warn(f"the checkpoint download did not finish: {exc}. The MolGpKa model works "
                     "without it; run `dft install-pkasso` again to retry the download")
                return 0
            ok("the Uni-pKa model works")
    return 0
