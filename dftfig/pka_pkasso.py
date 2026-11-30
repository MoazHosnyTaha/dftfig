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
import shutil
import subprocess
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
_PROBED: dict[str, Versions] = {}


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
    if exe in _PROBED:
        return _PROBED[exe]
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
    _PROBED[exe] = found
    return found


def executable() -> str | None:
    """Path of the ``pkasso`` command: on PATH, or beside the running interpreter."""
    found = shutil.which("pkasso")
    if found:
        return found
    sibling = Path(sys.executable).parent / "pkasso"
    return str(sibling) if sibling.exists() else None


def status(model: str = "unipka") -> tuple[bool, str]:
    """(usable, one-line explanation) - used by ``dft doctor`` and the pre-flight check."""
    exe = executable()
    if exe is None:
        return False, ("pKasso is not installed. pip install pkasso unipkainfer "
                       "(on Linux install CPU PyTorch first to avoid multi-GB CUDA wheels)")
    v = versions(exe)
    if model in ("unipka", "mixed") and not v.unipkainfer:
        return False, (f"the {model!r} model needs unipkainfer: "
                       "pip install unipkainfer (the MolGpKa model needs only pkasso)")
    return True, f"{v.label(model)} at {exe}"


def smiles_for(mol: Chem.Mol) -> str:
    """Flat SMILES of the heavy-atom graph. Stereochemistry is dropped: it does not change a
    pKa, and a hydrogen-defined C=N geometry (PubChem's 3D metformin) only confuses the
    tautomer search."""
    return Chem.MolToSmiles(heavy_atom_mol(mol), isomericSmiles=False)


def run_scan(smiles: str, model: str, *, gpu: bool = False, nthreads: int = 0,
             model_dir: str | None = None) -> pd.DataFrame:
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
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=SCAN_TIMEOUT_S,
                                  cwd=tmp)
        except subprocess.TimeoutExpired as exc:
            raise PkassoError(f"pkasso scan timed out after {SCAN_TIMEOUT_S} s for {smiles}") from exc
        if proc.returncode != 0:
            tail = (proc.stderr or proc.stdout).strip().splitlines()[-3:]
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
        df = run_scan(smiles, model, gpu=gpu, nthreads=nthreads, model_dir=model_dir)
        rows = df.to_dict("records")
        if cache_path is not None:
            cache[key] = {"smiles": smiles, "model": model, "versions": v.label(model),
                          "rows": rows}
            Path(cache_path).parent.mkdir(parents=True, exist_ok=True)
            Path(cache_path).write_text(json.dumps(cache, indent=1))
    macro = pd.DataFrame(rows, columns=["idx", "q0", "q1", "pka"])
    charge = Chem.GetFormalCharge(mol)
    acidic, basic = classify(macro, charge)
    return {
        "pKa_acidic": acidic,
        "pKa_basic": basic,
        "permanent_charge": permanent_charge(mol),
        "macro": macro,
        "smiles": smiles,
        "source": f"pkasso:{model}",
        "versions": v.label(model),
    }
