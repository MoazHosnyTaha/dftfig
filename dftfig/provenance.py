"""Provenance: tying every number and every figure back to the calculation behind it.

A figure in a manuscript is a claim, and a reader has to be able to check it. Three
records carry that, each answering a different question:

  descriptors.csv columns   what produced THIS ROW - the dftfig and ORCA versions, the
                            literal keyword lines of the two jobs behind it, and a hash
                            of the settings that could have changed the numbers
  runs/manifest.json        what the run as a whole produced - every input, output, cube
                            and figure file with its size and SHA-256
  the frontier_orbitals stamp        the two identifiers (version, config hash) that let a printed
                            figure be matched back to the run directory it came from

`dft verify` re-checks the manifest against what is on disk and exits non-zero if
anything is missing, altered or unaccounted for.
"""
from __future__ import annotations

import functools
import hashlib
import importlib
import importlib.metadata as importlib_metadata
import json
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import yaml

from . import __version__
from . import parsers
from .theme import bad, ok, warn

MANIFEST_NAME = "manifest.json"

#: Sections that cannot change a number, excluded from `config_sha` wholesale.
#:
#:   render   how a cube is drawn - camera, isovalue, colours, image size. Changes the
#:            picture, never the underlying potential or orbital. Also where pymol_path
#:            lives.
#:   figures  layout, DPI, output formats, panel labels, and which figures to draw.
#:
#: `ensemble` is excluded because the conformer ensemble is a separate calculation with its
#: own folder, its own configuration file and its own manifest (`ensemble/`); switching it on
#: must not change the hash of the single-structure results next to it.
#:
#: `nmr` likewise: GIAO shieldings are extra single points beside the others.
#:
#: `uvvis` is excluded for the same reason: the TDDFT job is an extra single point whose
#: files sit beside the others, and enabling it leaves every other result unchanged.
#:
#: One honest caveat, stated here rather than buried: `figures.reference_solvent`
#: selects WHICH medium the Fukui table and the figures are built from. It does not
#: change any number in descriptors.csv - that table has a row per molecule x medium
#: regardless - but two runs with the same config_sha can have produced Fukui CSVs for
#: different media. The medium is in the file name and in the `medium` column, so it is
#: never ambiguous in practice.
HASH_EXCLUDED_SECTIONS = ("render", "figures", "export")

#: Optional calculation sections that are omitted from the hashable config when every
#: key inside them is at its default (disabled/legacy) value, preserving legacy v1.0.0/v1.1.0
#: config_sha hashes while hashing any non-default change to these sections.
_OPTIONAL_HASH_SECTIONS = ("ensemble", "uvvis", "nmr", "strain")

#: Individual keys excluded for the same reason: they decide where the work happens and
#: how fast, not what comes out.
#:
#:   work_dir, scratch_dir   where files are written
#:   orca_path               which copy of ORCA on this machine; the VERSION that ran is
#:                           recorded separately, parsed from the output itself
#:   nprocs, maxcore_mb,     parallelism and memory. This is the case the hash exists
#:   max_parallel_jobs,      for: the same chemistry run on a laptop and on a cluster
#:   cubes.esp_nprocs,       must hash identically, or nobody can use the hash to decide
#:   ensemble.goat_nprocs    whether two results are comparable.
#:   resume                  whether finished jobs are reused or redone
#:
#: Everything else is in, including theory, basis sets, solvation, population scheme,
#: grid, convergence thresholds, conformer search settings and the molecule set.
HASH_EXCLUDED_KEYS = (
    "execution.work_dir",
    "execution.scratch_dir",
    "execution.orca_path",
    "execution.nprocs",
    "execution.maxcore_mb",
    "execution.max_parallel_jobs",
    "execution.resume",
    "cubes.esp_nprocs",
    "ensemble.goat_nprocs",
)

#: File kinds the manifest tracks - everything a number or a figure rests on.
#:
#: .gbw and .hess are deliberately absent. They are binary ORCA restart files, often
#: hundreds of megabytes, and ORCA does not write them byte-identically for an identical
#: calculation, so including them would make `dft verify` report differences that mean
#: nothing. The .out file is the record of what the calculation found.
TRACKED_SUFFIXES = (".inp", ".out", ".xyz", ".cube", ".csv", ".pml", ".pdb",
                    ".png", ".pdf", ".svg", ".mol2", ".pqr", ".sdf")


#: Keys added after v1.0.0, with the value that reproduces the earlier behaviour. At that
#: value they are left out of the hash, so every configuration written before they existed
#: keeps its config_sha (and every published result stays matched to its settings). Set to
#: anything else, they change the chemistry and are hashed like any other key.
HASH_NEUTRAL_AT_DEFAULT = {
    "molecules.charges": {},
    "molecules.multiplicities": {},
    "molecules.protonation_ph": None,
    "theory.stability_check": False,
    "conformers.xtb_preopt": False,
    # Optional calculation sections (excluded in v1.0.0-v1.2.0; hashed when non-default in v1.2.1+):
    "ensemble.enabled": False,
    "ensemble.max_dft": 5,
    "ensemble.window_kcal": 3.0,
    "ensemble.xtb_implicit_solvent": True,
    "ensemble.duplicate_rmsd": 0.15,
    "ensemble.duplicate_dg": 0.1,
    "ensemble.energy_unit": "auto",
    "uvvis.enabled": False,
    "uvvis.nroots": 20,
    "uvvis.tda": True,
    "uvvis.triplets": False,
    "uvvis.solvent_eq": "noneq",
    "nmr.enabled": False,
    "nmr.nuclei": "H",
    "nmr.functional": "",
    "nmr.basis": "",
    "nmr.reference_smiles": "C[Si](C)(C)C",
    "nmr.explicit_solvent": 0,
    "nmr.solvator_random": False,
    "nmr.cluster_xtb_preopt": True,
    "nmr.cluster_opt_maxiter": 0,
    "nmr.cluster_max_restarts": 2,
    "nmr.use_ensemble": True,
    "figures.nmr_13c_fwhm_ppm": 0.5,
    "figures.nmr_13c_range_ppm": "-5,220",
    "figures.pka_source": "predict",
    "strain.enabled": False,
    "strain.relax_hydrogens": True,
    "export.charges": False,
    "export.charge_scheme": "auto",
    "export.symmetry_average": True,
    "export.formats": ["mol2", "pqr", "sdf"],
    "cubes.esp_analysis_isovalue": 0.001,
}


# --------------------------------------------------------------------- configuration
def hashable_config(
    cfg: dict,
    *,
    excluded_sections: tuple[str, ...] | None = None,
    excluded_keys: tuple[str, ...] | None = None,
) -> dict:
    """The part of the configuration that can change a number."""
    excl_sec = HASH_EXCLUDED_SECTIONS if excluded_sections is None else excluded_sections
    excl_keys = HASH_EXCLUDED_KEYS if excluded_keys is None else excluded_keys
    out: dict = {}
    for section, params in cfg.items():
        if section in excl_sec:
            continue
        if not isinstance(params, dict):
            out[section] = params
            continue
        kept = {}
        for k, v in params.items():
            key = f"{section}.{k}"
            if key in excl_keys:
                continue
            if key in HASH_NEUTRAL_AT_DEFAULT and (v == HASH_NEUTRAL_AT_DEFAULT[key]
                                                   or v in (None, "")):
                continue
            kept[k] = v
        if not kept and section in _OPTIONAL_HASH_SECTIONS:
            continue
        out[section] = kept
    return out


def config_sha(
    cfg: dict,
    length: int = 12,
    *,
    excluded_sections: tuple[str, ...] | None = None,
    excluded_keys: tuple[str, ...] | None = None,
) -> str:
    """Short hash of the number-affecting configuration.

    Serialized through YAML with sorted keys so the hash depends on the values and not
    on the order a wizard or a hand-edited file happened to write them in.
    """
    text = yaml.safe_dump(
        hashable_config(cfg, excluded_sections=excluded_sections, excluded_keys=excluded_keys),
        sort_keys=True,
        default_flow_style=False,
    )
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:length]


# ------------------------------------------------------------------------ ORCA version
def orca_version_of(path) -> str:
    """ORCA's version from one output file, read from its banner.

    Only the head of the file is read: the banner is in the first page and an ORCA
    output can be tens of megabytes.
    """
    p = Path(path)
    try:
        with p.open(errors="replace") as fh:
            head = fh.read(16384)
    except OSError:
        return ""
    return parsers.program_version(head)


def orca_version(cfg: dict) -> str:
    """The ORCA version(s) that produced the outputs in this run directory.

    Joined with '+' when a resumed run contains more than one - that is a fact about the
    data worth seeing, not something to silently pick a winner from.
    """
    work = Path(cfg["execution"]["work_dir"])
    seen: list[str] = []
    for out in sorted(work.rglob("*.out")):
        v = orca_version_of(out)
        if v and v not in seen:
            seen.append(v)
    return "+".join(seen)


def keyword_lines(cfg: dict, name: str, solvent: str) -> dict[str, str]:
    """The literal '!' lines of the opt and property jobs for one molecule and medium.

    Preference is the output file, because that is the input ORCA actually consumed; the
    .inp is the fallback for a dry run, where no output exists yet.
    """
    d = Path(cfg["execution"]["work_dir"]) / name / solvent
    out: dict[str, str] = {}
    for stage, column in (("opt", "orca_keywords_opt"), ("sp", "orca_keywords_sp")):
        line = ""
        o = d / f"{name}_{solvent}_{stage}.out"
        if o.exists():
            line = parsers.input_keyword_line(o)
        if not line:
            i = d / f"{name}_{solvent}_{stage}.inp"
            if i.exists():
                for raw in i.read_text(errors="replace").splitlines():
                    if raw.strip().startswith("!"):
                        line = raw.strip()
                        break
        out[column] = line
    return out


@functools.lru_cache(maxsize=1)
def source_commit() -> tuple[str, bool]:
    """(full git commit of the dftfig source tree, has uncommitted changes) - ("", False) when
    dftfig was not installed from a git checkout (a wheel has no commit to report).

    A version number does not identify the code that drew a figure while development
    continues between releases; the commit does.
    """
    root = Path(__file__).resolve().parent.parent
    if not (root / ".git").exists():
        return "", False

    def git(*args) -> str | None:
        try:
            out = subprocess.run(["git", "-c", f"safe.directory={root}", "-C", str(root), *args],
                                 capture_output=True, text=True, timeout=20)
        except (OSError, subprocess.TimeoutExpired):
            return None
        return out.stdout.strip() if out.returncode == 0 else None

    sha = git("rev-parse", "HEAD")
    if not sha:
        return "", False
    return sha, bool(git("status", "--porcelain", "--untracked-files=no"))


def commit_label() -> str:
    """Short commit for a figure footer or a table column: ``97caf1d``, ``97caf1d+dirty`` or ``""``."""
    sha, dirty = source_commit()
    return (sha[:7] + ("+dirty" if dirty else "")) if sha else ""


def stamp(cfg: dict) -> dict:
    """The run-level identifiers that go on every row of descriptors.csv and on the frontier_orbitals figure."""
    return {"dftfig_version": __version__, "dftfig_commit": commit_label(),
            "config_sha": config_sha(cfg)}


def _module_version(module: str, dist: str) -> str:
    try:
        return str(importlib.import_module(module).__version__)
    except (ImportError, AttributeError):
        pass
    try:
        return importlib_metadata.version(dist)
    except importlib_metadata.PackageNotFoundError:
        return ""


@functools.lru_cache(maxsize=8)
def pymol_version(path: str) -> str:
    """Version of the PyMOL that renders the figures, asked of the executable itself (it is a
    separate program, often in another environment). "" when it cannot be asked."""
    if not path:
        return ""
    try:
        out = subprocess.run([path, "-cq", "-d", "print('PYMOL_VERSION', cmd.get_version()[0])"],
                             capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired):
        return ""
    for line in out.stdout.splitlines():
        if line.startswith("PYMOL_VERSION"):
            return line.split(None, 1)[1].strip()
    return ""


def library_versions(cfg: dict) -> dict:
    """Versions of what computed or drew the results, for the manifest.

    The libraries that decide numbers or pictures: RDKit (structure handling, Crippen logP,
    TPSA, depictions), MORFEUS (steric descriptors), PyMOL (renders), numpy/scipy/pandas/
    matplotlib; pKasso and unipkainfer only when the run used them. A missing one is "" and
    a missing key means it was not relevant to this run.
    """
    libs = {name: _module_version(name, dist) for name, dist in (
        ("rdkit", "rdkit"), ("numpy", "numpy"), ("scipy", "scipy"), ("pandas", "pandas"),
        ("matplotlib", "matplotlib"), ("morfeus", "morfeus-ml"))}
    libs["pymol"] = pymol_version(str(cfg.get("render", {}).get("pymol_path") or ""))
    pka_src = str(cfg.get("figures", {}).get("pka_source", "predict"))
    ph_set = cfg.get("molecules", {}).get("protonation_ph") is not None
    if pka_src == "pkasso":
        from . import pka_pkasso
        v = pka_pkasso.versions()
        libs["pkasso"] = v.pkasso
        libs["unipkainfer"] = v.unipkainfer
        libs["pkasso_model"] = str(cfg.get("figures", {}).get("pka_model", "unipka"))
    elif ph_set and pka_src not in ("builtin", "built-in", "smarts"):
        from . import pka_pkasso
        if pka_pkasso.executable() is not None:
            v = pka_pkasso.versions()
            if v.pkasso:
                libs["pkasso"] = v.pkasso
                libs["unipkainfer"] = v.unipkainfer
                libs["pkasso_model"] = str(cfg.get("figures", {}).get("pka_model", "unipka"))
    return libs


# ---------------------------------------------------------------------- run manifest
def _tracked_files(cfg: dict) -> list[Path]:
    work = Path(cfg["execution"]["work_dir"])
    work_res = work.resolve()
    raw_scratch = str(cfg["execution"].get("scratch_dir") or "").strip()
    scratch = Path(raw_scratch).resolve() if raw_scratch else None
    # Only exclude scratch_dir when it is strictly INSIDE work_dir; if scratch_dir is "" or "."
    # or an ancestor of work_dir, excluding its descendants would drop every tracked file.
    exclude_scratch = (scratch is not None and scratch != work_res
                       and work_res in scratch.parents)
    root_manifest = work_res / MANIFEST_NAME
    files = []
    for p in sorted(work.rglob("*")):
        if not p.is_file() or p.is_symlink():
            continue
        p_res = p.resolve()
        if exclude_scratch and (p_res == scratch or scratch in p_res.parents):
            continue
        if p_res == root_manifest or p.suffix.lower() not in TRACKED_SUFFIXES:
            continue
        files.append(p)
    return files


def sha256_file(path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def build(cfg: dict) -> dict:
    """Assemble the manifest for the run in cfg['execution']['work_dir']."""
    work = Path(cfg["execution"]["work_dir"])
    files = []
    for p in _tracked_files(cfg):
        files.append({
            "path": p.relative_to(work).as_posix(),
            "bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        })
    return {
        "dftfig_version": __version__,
        "dftfig_commit": source_commit()[0],
        "dftfig_commit_dirty": source_commit()[1],
        "orca_version": orca_version(cfg),
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds").replace(
            "+00:00", "Z"),
        "platform": {
            "system": platform.platform(),
            "machine": platform.machine(),
            "python": platform.python_version(),
        },
        "libraries": library_versions(cfg),
        "config_sha": config_sha(cfg),
        "config_sha_excludes": {
            "sections": list(HASH_EXCLUDED_SECTIONS),
            "keys": list(HASH_EXCLUDED_KEYS),
        },
        "config": cfg,
        "tracked_suffixes": list(TRACKED_SUFFIXES),
        "files": files,
    }


def write(cfg: dict) -> Path:
    """Write runs/manifest.json and return its path."""
    work = Path(cfg["execution"]["work_dir"])
    work.mkdir(parents=True, exist_ok=True)
    path = work / MANIFEST_NAME
    man = build(cfg)
    path.write_text(json.dumps(man, indent=2, default=str))
    ok(f"provenance manifest: {len(man['files'])} file(s) -> {path}")
    return path


def load(cfg: dict) -> dict | None:
    path = Path(cfg["execution"]["work_dir"]) / MANIFEST_NAME
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def _is_archived_output(rel: str) -> bool:
    """True for archived intermediate/stale ORCA outputs excluded from failed-output checks."""
    import re
    name = Path(rel).name
    if (name.endswith(".stale.out")
            or name.endswith(".unconverged.out")
            or name.endswith("_saddle.out")
            or name.endswith("_xtbopt.out")):
        return True
    if re.search(r"_attempt\d+\.out$", name) or re.search(r"_opt_r\d+\.out$", name):
        return True
    return False


def verify(cfg: dict) -> dict:
    """Compare the manifest with the files on disk.

    Returns {'missing', 'changed', 'unlisted', 'failed_outputs', 'ok', 'config_changed'} -
    lists of relative paths plus the count that matched. `unlisted` is restricted to the
    file kinds the manifest tracks, so a user's own notes.txt in the run directory is not
    reported as a discrepancy. `failed_outputs` flags active `.out` files that did not
    terminate normally or failed SCF/geometry convergence.
    """
    man = load(cfg)
    if man is None:
        raise FileNotFoundError(
            f"no {MANIFEST_NAME} in {cfg['execution']['work_dir']} - run a stage first, "
            f"or the run predates provenance tracking")

    work = Path(cfg["execution"]["work_dir"])
    work_res = work.resolve()
    listed = {e["path"]: e for e in man.get("files", [])}
    # Verify against the suffixes the manifest itself declares: a manifest written by an
    # older version that tracked fewer kinds must not have every new kind reported as
    # unlisted.
    suffixes = tuple(man.get("tracked_suffixes") or TRACKED_SUFFIXES)
    on_disk = {p.relative_to(work).as_posix() for p in _tracked_files(cfg)
               if p.suffix.lower() in suffixes}

    missing, changed, failed_outputs, matched = [], [], [], 0
    for rel, entry in sorted(listed.items()):
        p = work / rel
        try:
            p_res = p.resolve()
            inside = p_res.is_relative_to(work_res)
        except OSError:
            inside = False
        if not inside or p.is_symlink() or not p.is_file():
            missing.append(rel)
            continue
        if p.stat().st_size != entry.get("bytes") or sha256_file(p) != entry.get("sha256"):
            changed.append(rel)
            continue
        matched += 1
        if rel.lower().endswith(".out") and not _is_archived_output(rel):
            if not parsers.terminated_normally(p) or parsers.convergence_failed(p):
                failed_outputs.append(rel)
    unlisted = sorted(on_disk - set(listed))
    man_sha = man.get("config_sha")
    man_excl = man.get("config_sha_excludes") or {}
    excl_sec = tuple(man_excl["sections"]) if "sections" in man_excl else None
    excl_keys = tuple(man_excl["keys"]) if "keys" in man_excl else None
    current_sha = config_sha(cfg, excluded_sections=excl_sec, excluded_keys=excl_keys)
    config_changed = bool(man_sha and current_sha != man_sha)
    return {"missing": missing, "changed": changed, "unlisted": unlisted,
            "failed_outputs": failed_outputs,
            "ok": matched, "config_changed": config_changed,
            "current_config_sha": current_sha, "manifest": man}


def verify_report(cfg: dict) -> int:
    """Print the result of `verify` and return a shell exit code (0 = everything agrees)."""
    from .theme import console

    try:
        r = verify(cfg)
    except (FileNotFoundError, json.JSONDecodeError, ValueError) as e:
        bad(str(e))
        return 2

    man = r["manifest"]
    console.print(f"  [muted]manifest written[/muted] [value]{man.get('generated_utc')}[/value] "
                  f"[muted]by dftfig[/muted] [value]{man.get('dftfig_version')}[/value] "
                  f"[muted]with ORCA[/muted] [value]{man.get('orca_version') or 'unknown'}[/value]")
    console.print(f"  [muted]config_sha[/muted] [value]{man.get('config_sha')}[/value]")

    for rel in r["missing"]:
        bad(f"missing: {rel}")
    for rel in r["changed"]:
        bad(f"changed since the run: {rel}")
    for rel in r["failed_outputs"]:
        bad(f"failed or unconverged ORCA output: {rel}")
    for rel in r["unlisted"]:
        warn(f"present but not in the manifest: {rel}")
    if r.get("config_changed"):
        cur = r.get("current_config_sha") or config_sha(cfg)
        warn(f"config_sha differs from the manifest ({cur} vs {man.get('config_sha')}) "
             "- config.yaml was edited after this run")

    n_bad = len(r["missing"]) + len(r["changed"])
    n_failed = len(r["failed_outputs"])
    if not n_bad and not n_failed and not r["unlisted"] and not r.get("config_changed"):
        ok(f"{r['ok']} file(s) verified - every one matches the manifest")
        return 0
    if n_bad:
        bad(f"{n_bad} file(s) missing or altered since the manifest was written - the results "
            f"in this directory are NOT the ones it describes")
        return 1
    if n_failed:
        bad(f"{n_failed} ORCA output(s) did not terminate normally or failed to converge - "
            f"this run is incomplete")
        return 1
    # Extra files or a later config edit are not file corruption, but still mean the
    # directory no longer matches the exact manifest.
    warn(f"{r['ok']} file(s) match, but the manifest is out of date - re-run the stage "
         f"that wrote them")
    return 1


def main(argv=None) -> int:  # pragma: no cover - thin wrapper
    """`python -m dftfig.provenance [config.yaml]`, for scripting without the CLI."""
    from . import config as C
    path = (argv or sys.argv[1:] or ["config.yaml"])[0]
    return verify_report(C.load(path))


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
