"""One folder, any ligand file: SDF, MOL, MOL2, PDB, XYZ, SMILES lists and CSV tables.

``molecules.structure_source: auto`` reads every supported file in ``molecules.sdf_dir`` and
turns each structure into the same MoleculeSpec the SDF route produces, so everything
downstream (charge detection, conformer search, ORCA input, figures) is unchanged.

What each format can and cannot tell us:

* SDF / MOL / MOL2 carry bond orders and formal charges. MOL2 partial charges are ignored; the
  formal charge is what RDKit derives from the atom types (N.4 is an ammonium, for one).
* PDB carries coordinates and element names but **no bond orders**. A PDB ligand is accepted only
  with a SMILES template (``molecules.definitions: {file_stem: SMILES}``), which is used to
  assign bond orders; guessing them from distances would silently give wrong electron counts.
* XYZ carries coordinates only. With a SMILES in ``definitions`` the geometry is kept verbatim.
  Without one, bonds and bond orders are perceived from the geometry for the charge named in
  ``molecules.charge`` (0 unless you set it), and the molecule's notes say so.
* ``.smi`` / ``.smiles`` (``SMILES [name]`` per line) and ``.csv`` (name, SMILES) have no 3D
  coordinates, so a conformer is generated.
"""
from __future__ import annotations

import csv
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

from .theme import warn

#: Extensions read in auto mode, lower case.
SUPPORTED = (".sdf", ".sd", ".mol", ".mol2", ".pdb", ".xyz", ".smi", ".smiles", ".csv")


def find_files(folder) -> list[Path]:
    """Supported structure files in `folder`, sorted, hidden files ignored."""
    d = Path(folder).expanduser()
    if not d.is_dir():
        return []
    return sorted(p for p in d.iterdir()
                  if p.is_file() and p.suffix.lower() in SUPPORTED and not p.name.startswith("."))


def count_records(path: Path) -> int:
    """Count structure records in one file without full RDKit sanitization."""
    ext = path.suffix.lower()
    try:
        if ext in (".smi", ".smiles"):
            lines = [ln.strip() for ln in path.read_text(encoding="utf-8", errors="replace").splitlines()]
            return sum(1 for ln in lines if ln and not ln.startswith("#"))
        if ext == ".csv":
            with path.open(newline="", encoding="utf-8", errors="replace") as fh:
                rows = [r for r in csv.reader(fh) if r and any(c.strip() for c in r)]
            if not rows:
                return 0
            head = [c.strip().lower() for c in rows[0]]
            smi_col = next((i for i, c in enumerate(head)
                            if c in ("smiles", "smi", "canonical_smiles")), None)
            if smi_col is not None:
                body = rows[1:]
            else:
                body = rows
                smi_col = 1 if len(rows[0]) > 1 else 0
            return sum(1 for r in body if smi_col < len(r) and r[smi_col].strip())
        if ext in (".sdf", ".sd"):
            n = sum(1 for ln in path.read_text(encoding="utf-8", errors="replace").splitlines()
                    if ln.strip() == "$$$$")
            return n if n > 0 else 1
    except OSError:
        return 1
    return 1


def _spec_from_mol(name, mol, path, cfg, source, note=""):
    from . import molecules as M

    had3d = M._is_3d(mol)
    mol = Chem.AddHs(mol, addCoords=had3d)
    q, qorig = M._charge_for(mol, cfg, name)
    m, morig = M._multiplicity_for(mol, q, cfg, name)
    try:
        smi = Chem.MolToSmiles(Chem.RemoveHs(Chem.Mol(mol)))
    except Exception:
        smi = ""
    spec = M.MoleculeSpec(name=name, mol=mol, charge=q, multiplicity=m, source=source,
                          source_path=str(path), smiles=smi, charge_origin=qorig,
                          multiplicity_origin=morig, has_3d=had3d)
    if note:
        spec.notes.append(note)
    if not had3d:
        spec.notes.append(f"no 3D coordinates in {Path(path).name} - a conformer will be generated")
    return spec


def _read_mol(path, cfg):
    mol = Chem.MolFromMolFile(str(path), removeHs=False, sanitize=True)
    if mol is None:
        raise ValueError("RDKit cannot read this MOL file")
    return [_spec_from_mol(path.stem, mol, path, cfg, "mol")]


def _read_mol2(path, cfg):
    mol = Chem.MolFromMol2File(str(path), removeHs=False, sanitize=True)
    if mol is None:
        raise ValueError("RDKit cannot read this MOL2 file (atom types it cannot sanitize); "
                         "re-save it as SDF from Avogadro or Open Babel")
    return [_spec_from_mol(path.stem, mol, path, cfg, "mol2",
                           "MOL2 partial charges are ignored; charge comes from the formal "
                           "charges RDKit derives from the atom types")]


def _read_pdb(path, cfg):
    defs = cfg["molecules"].get("definitions") or {}
    tpl = defs.get(path.stem)
    if not tpl:
        raise ValueError(
            "a PDB file has no bond orders, so it needs a SMILES template: add "
            f"'{path.stem}: <SMILES>' under molecules.definitions, or give the ligand as SDF")
    mol = Chem.MolFromPDBFile(str(path), removeHs=True, sanitize=False, proximityBonding=True)
    if mol is None:
        raise ValueError("RDKit cannot read this PDB file")
    template = Chem.MolFromSmiles(tpl)
    if template is None:
        raise ValueError(f"RDKit cannot parse the template SMILES {tpl!r}")
    try:
        mol = AllChem.AssignBondOrdersFromTemplate(template, mol)
    except Exception as exc:
        raise ValueError(f"the template SMILES does not match the PDB atoms ({exc})") from exc
    Chem.SanitizeMol(mol)
    return [_spec_from_mol(path.stem, mol, path, cfg, "pdb",
                           "bond orders assigned from the SMILES template")]


def _read_xyz(path, cfg):
    from . import molecules as M

    defs = cfg["molecules"].get("definitions") or {}
    if defs.get(path.stem):
        spec = M._from_smiles(path.stem, defs[path.stem], cfg)
        spec.source, spec.source_path = "xyz", str(path)
        spec.notes.append("geometry from the XYZ file; bond orders from the SMILES in definitions")
        return [spec]
    from rdkit.Chem import rdDetermineBonds

    raw = Chem.MolFromXYZFile(str(path))
    if raw is None:
        raise ValueError("RDKit cannot read this XYZ file")
    own = M._override(cfg, "charges", path.stem)
    if own is not None:
        q = own
    elif cfg["molecules"]["charge_mode"] == "fixed":
        q = int(cfg["molecules"]["charge"])
    else:
        q = 0
    assumed = own is None and cfg["molecules"]["charge_mode"] != "fixed"
    try:
        rdDetermineBonds.DetermineBonds(raw, charge=q)
    except Exception as exc:
        raise ValueError(
            f"bonds could not be perceived from the geometry for charge {q:+d} ({exc}). Give "
            f"the SMILES under molecules.definitions, set a per-molecule charge under "
            f"molecules.charges, or set molecules.charge_mode: fixed and molecules.charge") from exc
    spec = _spec_from_mol(path.stem, raw, path, cfg, "xyz",
                          f"bond orders perceived from the geometry for charge {q:+d} - check "
                          f"the charge, it cannot be read from an XYZ file")
    if assumed:
        spec.charge_origin = f"assumed {q:+d} for an XYZ file"
    return [spec]


def _smiles_specs(pairs, path, cfg):
    from . import molecules as M

    out = []
    for name, smi in pairs:
        spec = M._from_smiles(name, smi, cfg)
        spec.source, spec.source_path = path.suffix.lstrip(".").lower() or "smiles", str(path)
        out.append(spec)
    return out


def _read_smi(path, cfg):
    pairs = []
    lines = [ln.strip() for ln in path.read_text().splitlines()]
    lines = [ln for ln in lines if ln and not ln.startswith("#")]
    for i, ln in enumerate(lines, 1):
        parts = ln.split(None, 1)
        smi = parts[0]
        name = parts[1].strip() if len(parts) > 1 else (path.stem if len(lines) == 1 else f"{path.stem}_{i}")
        pairs.append((name, smi))
    if not pairs:
        raise ValueError("no SMILES found")
    return _smiles_specs(pairs, path, cfg)


def _read_csv(path, cfg):
    with path.open(newline="") as fh:
        rows = [r for r in csv.reader(fh) if r and any(c.strip() for c in r)]
    if not rows:
        raise ValueError("the table is empty")
    head = [c.strip().lower() for c in rows[0]]
    smi_col = next((i for i, c in enumerate(head) if c in ("smiles", "smi", "canonical_smiles")), None)
    if smi_col is not None:
        name_col = next((i for i, c in enumerate(head)
                         if c in ("name", "id", "title", "compound", "molecule")), None)
        body = rows[1:]
    else:
        body = rows
        smi_col = 1 if len(rows[0]) > 1 else 0
        name_col = 0 if len(rows[0]) > 1 else None
    pairs = []
    for i, r in enumerate(body, 1):
        if smi_col >= len(r) or not r[smi_col].strip():
            continue
        name = r[name_col].strip() if name_col is not None and name_col < len(r) and r[name_col].strip() \
            else f"{path.stem}_{i}"
        pairs.append((name, r[smi_col].strip()))
    if not pairs:
        raise ValueError("no SMILES column found (expected a header with 'smiles', or two columns: name, SMILES)")
    return _smiles_specs(pairs, path, cfg)


def read_file(path, cfg) -> list:
    """MoleculeSpec list for one file; raises ValueError with the reason when it cannot be read."""
    from . import molecules as M

    path = Path(path)
    ext = path.suffix.lower()
    if ext in (".sdf", ".sd"):
        specs = M._from_sdf(path, cfg)
        if not specs:
            raise ValueError("no readable record in this SDF file")
        return specs
    reader = {".mol": _read_mol, ".mol2": _read_mol2, ".pdb": _read_pdb, ".xyz": _read_xyz,
              ".smi": _read_smi, ".smiles": _read_smi, ".csv": _read_csv}.get(ext)
    if reader is None:
        raise ValueError(f"unsupported file type {ext!r}; supported: {', '.join(SUPPORTED)}")
    return reader(path, cfg)


def load_folder(cfg) -> list:
    """Every structure in molecules.sdf_dir, whatever the file type; unreadable files are skipped loudly."""
    d = Path(cfg["molecules"]["sdf_dir"]).expanduser()
    if not d.exists():
        raise FileNotFoundError(
            f"molecules.sdf_dir = {d} does not exist. Create it and put your structure files "
            f"inside ({', '.join(SUPPORTED)}), or run `dft init` to scaffold it.")
    files = find_files(d)
    if not files:
        raise FileNotFoundError(
            f"no structure files in {d}. Supported: {', '.join(SUPPORTED)}.")
    specs, failed = [], []
    for f in files:
        try:
            specs.extend(read_file(f, cfg))
        except Exception as exc:
            failed.append(f.name)
            warn(f"{f.name}: skipped - {exc}")
    if not specs:
        raise ValueError(f"none of the {len(files)} file(s) in {d} could be read as a structure "
                         f"({', '.join(failed)}); see the messages above")
    return specs
