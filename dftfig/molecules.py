"""Molecule input: SMILES, SDF, XYZ or (structure_source: auto) any ligand file, with per-molecule
charge and multiplicity.

Charge is a property of each compound, not of the run. A set containing a neutral
nucleoside and a quaternary ammonium cation has two different electron counts, and
handing ORCA a single global charge would silently compute the wrong species for one of
them. Every molecule therefore carries its own charge and multiplicity, detected from the
structure unless you override it.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from .theme import warn


def heavy_atom_mol(mol: Chem.Mol) -> Chem.Mol:
    """The molecule with every hydrogen removed, heavy atoms in their original order.

    ``Chem.RemoveHs`` with its defaults keeps a hydrogen that defines the stereochemistry
    of a C=N double bond (PubChem's 3D record of metformin, for one). The "heavy" graph
    then has one atom too many, and anything that pairs per-heavy-atom values with it
    (the metabolism maps) fails or mislabels atoms. Removing the stereo-defining
    hydrogens too keeps the count equal to the number of non-hydrogen atoms.
    """
    ps = Chem.RemoveHsParameters()
    ps.removeDefiningBondStereo = True
    ps.removeIsotopes = True
    ps.removeHigherDegrees = True
    return Chem.RemoveHs(Chem.Mol(mol), ps)


@dataclass
class MoleculeSpec:
    name: str
    mol: Chem.Mol                 # hydrogens explicit
    charge: int
    multiplicity: int
    source: str                   # smiles | sdf | xyz | mol | mol2 | pdb | smi | csv
    source_path: str | None = None
    smiles: str = ""
    charge_origin: str = ""
    multiplicity_origin: str = ""
    has_3d: bool = False
    notes: list = field(default_factory=list)
    parent_mol: Chem.Mol | None = None
    input_smiles: str = ""
    input_charge: int | None = None
    protonation_ph: float | None = None
    protonation_engine: str = ""
    protonation_changed: bool = False

    @property
    def n_electrons(self) -> int:
        return sum(a.GetAtomicNum() for a in self.mol.GetAtoms()) - self.charge

    @property
    def formula(self) -> str:
        return rdMolDescriptors.CalcMolFormula(self.mol)

    @property
    def n_atoms(self) -> int:
        return self.mol.GetNumAtoms()

    def homo_index(self, ecp_core: int = 0) -> int:
        """0-based index of the highest occupied MO (closed shell only).

        `ecp_core` is the number of core electrons replaced by effective core potentials
        (elements beyond Kr with def2-type basis sets). ORCA numbers only the electrons it
        treats explicitly, so they must be left out of the count.
        """
        ne = self.n_electrons - int(ecp_core)
        if self.multiplicity != 1 or ne % 2:
            raise ValueError(f"{self.name}: frontier-orbital index is defined here for "
                             f"closed-shell species only (multiplicity {self.multiplicity}, "
                             f"{ne} electrons)")
        return ne // 2 - 1

    @property
    def open_shell(self) -> bool:
        return self.multiplicity != 1

    def ion(self, delta: int, alt: bool = False) -> tuple[int, int]:
        """(charge, multiplicity) for the species with `delta` electrons added.

        A closed-shell neutral gives a doublet ion, as always. For an open-shell neutral the
        ion is not the lowest spin state by default but M-1 (the electron comes out of, or
        pairs into, the singly occupied orbital); `alt=True` gives the other candidate, M+1
        (an electron removed from a paired orbital, or added with parallel spin - the NO
        anion is a triplet). dftfig runs both and keeps the lower energy.
        """
        charge = self.charge - delta
        if self.multiplicity == 1:
            ne = sum(a.GetAtomicNum() for a in self.mol.GetAtoms()) - charge
            return charge, lowest_multiplicity(ne)
        return charge, self.multiplicity + 1 if alt else self.multiplicity - 1


def lowest_multiplicity(n_electrons: int) -> int:
    """Lowest spin state consistent with the electron count: singlet or doublet."""
    return 1 if n_electrons % 2 == 0 else 2


def _is_3d(mol: Chem.Mol) -> bool:
    if mol.GetNumConformers() == 0:
        return False
    conf = mol.GetConformer()
    if conf.Is3D():
        # A "3D" flag with every z at zero is a flattened depiction, not a geometry.
        zs = [abs(conf.GetAtomPosition(i).z) for i in range(mol.GetNumAtoms())]
        return max(zs) > 1e-3
    return False


def _override(cfg: dict, key: str, name: str):
    """Per-molecule override from molecules.charges / molecules.multiplicities, or None."""
    table = cfg["molecules"].get(key) or {}
    if name in table and str(table[name]).strip() != "":
        return int(str(table[name]).strip())
    return None


def _charge_for(mol: Chem.Mol, cfg: dict, name: str) -> tuple[int, str]:
    own = _override(cfg, "charges", name)
    if own is not None:
        return own, "set for this molecule (molecules.charges)"
    mode = cfg["molecules"]["charge_mode"]
    if mode == "fixed":
        return int(cfg["molecules"]["charge"]), "fixed in config"
    q = Chem.GetFormalCharge(mol)
    return q, "detected from formal charges"


def _check_parity(name: str, m: int, ne: int, auto: int) -> None:
    if m < 1 or (ne % 2 == 0) != (m % 2 == 1):
        raise ValueError(
            f"{name}: multiplicity {m} is impossible for {ne} electrons. "
            f"An even electron count needs an odd multiplicity (1, 3, 5...) and an odd "
            f"count needs an even one (2, 4...). The structure implies {auto}."
        )


def _multiplicity_for(mol: Chem.Mol, charge: int, cfg: dict, name: str) -> tuple[int, str]:
    ne = sum(a.GetAtomicNum() for a in mol.GetAtoms()) - charge
    auto = lowest_multiplicity(ne)
    own = _override(cfg, "multiplicities", name)
    if own is not None:
        _check_parity(name, own, ne, auto)
        return own, "set for this molecule (molecules.multiplicities)"
    if cfg["molecules"]["multiplicity_mode"] == "fixed":
        m = int(cfg["molecules"]["multiplicity"])
        _check_parity(name, m, ne, auto)
        return m, "fixed in config"
    # Unpaired electrons drawn explicitly in the structure ([O][O], a carbene, a nitrene,
    # a nitroxide) say how many electrons are unpaired; the high-spin coupling of two or
    # more is the usual ground state for such organic diradicals and for O2. Structures
    # without radical electrons keep the lowest spin state, as before.
    nrad = sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms())
    if nrad > 0 and (nrad + 1) % 2 == auto % 2:
        if nrad + 1 != auto:
            return nrad + 1, f"{nrad} unpaired electrons drawn in the structure (high spin)"
        return auto, f"{nrad} unpaired electron drawn in the structure"
    return auto, f"lowest spin state for {ne} electrons"


def _from_smiles(name: str, smiles: str, cfg: dict) -> MoleculeSpec:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"{name}: RDKit cannot parse the SMILES {smiles!r}")
    mol = Chem.AddHs(mol)
    q, qorig = _charge_for(mol, cfg, name)
    m, morig = _multiplicity_for(mol, q, cfg, name)
    return MoleculeSpec(name=name, mol=mol, charge=q, multiplicity=m, source="smiles",
                        smiles=Chem.MolToSmiles(Chem.RemoveHs(mol)),
                        charge_origin=qorig, multiplicity_origin=morig, has_3d=False)


def _sdf_records(path: Path, cfg: dict):
    """Yield (name, mol) for every record in one SDF file."""
    supplier = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True)
    stem = path.stem
    records = []
    for i, mol in enumerate(supplier):
        if mol is None:
            warn(f"{path.name}: record {i + 1} could not be parsed - skipped")
            continue
        title = (mol.GetProp("_Name").strip() if mol.HasProp("_Name") else "")
        if cfg["molecules"]["name_from"] == "sdf_title" and title:
            name = title
        else:
            name = stem
        records.append((name, mol))
    if len(records) > 1:
        # Disambiguate several records sharing one name.
        seen: dict[str, int] = {}
        out = []
        for name, mol in records:
            seen[name] = seen.get(name, 0) + 1
            out.append((name if seen[name] == 1 else f"{name}_{seen[name]}", mol))
        return out
    return records


def _from_sdf(path: Path, cfg: dict) -> list[MoleculeSpec]:
    specs = []
    for name, raw in _sdf_records(path, cfg):
        mol = raw
        had3d = _is_3d(mol)
        mol = Chem.AddHs(mol, addCoords=had3d)
        q, qorig = _charge_for(mol, cfg, name)
        m, morig = _multiplicity_for(mol, q, cfg, name)
        try:
            smi = Chem.MolToSmiles(Chem.RemoveHs(Chem.Mol(mol)))
        except Exception:
            smi = ""
        spec = MoleculeSpec(name=name, mol=mol, charge=q, multiplicity=m, source="sdf",
                            source_path=str(path), smiles=smi,
                            charge_origin=qorig, multiplicity_origin=morig, has_3d=had3d)
        if not had3d:
            spec.notes.append("no 3D coordinates in the SDF - a conformer will be generated")
        specs.append(spec)
    return specs


def _sanitize_name(name: str) -> str:
    keep = "".join(ch if (ch.isalnum() or ch in "-_") else "_" for ch in name.strip())
    return keep.strip("_") or "mol"


def load_molecules(cfg: dict) -> dict[str, MoleculeSpec]:
    """Build the molecule set from whichever source the config names."""
    source = cfg["molecules"]["structure_source"]
    specs: list[MoleculeSpec] = []

    if source == "sdf":
        d = Path(cfg["molecules"]["sdf_dir"]).expanduser()
        pattern = cfg["molecules"]["sdf_pattern"]
        if not d.exists():
            raise FileNotFoundError(
                f"molecules.sdf_dir = {d} does not exist. Create it and drop one .sdf per "
                f"compound inside, or run `dft init` to scaffold it."
            )
        files = sorted(d.glob(pattern))
        if not files:
            raise FileNotFoundError(
                f"no files matching {pattern!r} in {d}. Put one .sdf per compound there."
            )
        for f in files:
            specs.extend(_from_sdf(f, cfg))

    elif source == "auto":
        from . import inputs
        specs.extend(inputs.load_folder(cfg))

    elif source == "smiles":
        defs = cfg["molecules"]["definitions"]
        if not defs:
            raise ValueError(
                "molecules.structure_source = 'smiles' but molecules.definitions is empty. "
                "Add NAME: SMILES entries, or switch to 'sdf' and point molecules.sdf_dir "
                "at a folder of .sdf files."
            )
        for name, smi in defs.items():
            specs.append(_from_smiles(name, smi, cfg))

    elif source == "xyz":
        d = Path(cfg["molecules"]["xyz_dir"]).expanduser()
        defs = cfg["molecules"]["definitions"]
        if not defs:
            raise ValueError(
                "structure_source = 'xyz' still needs molecules.definitions: the SMILES "
                "supplies bond orders, hydrogen-bond perception and the Crippen "
                "lipophilicity increments that the XYZ cannot."
            )
        for name, smi in defs.items():
            spec = _from_smiles(name, smi, cfg)
            spec.source = "xyz"
            spec.source_path = str(d / f"{name}.xyz")
            if not Path(spec.source_path).exists():
                raise FileNotFoundError(f"{name}: {spec.source_path} is missing")
            specs.append(spec)
    else:
        raise ValueError(f"unknown molecules.structure_source: {source!r}")

    # --- de-duplicate names, then apply the run limit --------------------------------
    seen: dict[str, int] = {}
    for s in specs:
        base = _sanitize_name(s.name)
        seen[base] = seen.get(base, 0) + 1
        s.name = base if seen[base] == 1 else f"{base}_{seen[base]}"

    # --- an explicit subset, if one was named ----------------------------------------
    only = cfg["molecules"].get("only") or ""
    wanted = selected_names(cfg)
    if wanted:
        have = {s.name for s in specs}
        missing = [w for w in wanted if w not in have]
        if missing:
            warn(f"molecules.only names {', '.join(missing)}, which "
                 f"{'is' if len(missing) == 1 else 'are'} not among the structures found "
                 f"({', '.join(sorted(have))})")
        specs = [s for s in specs if s.name in set(wanted)]
        if not specs:
            raise ValueError(
                f"molecules.only = {only!r} selected nothing. Clear it to run every "
                f"structure, or use one of: {', '.join(sorted(have))}")

    limit = int(cfg["molecules"]["limit"])
    if limit and limit < len(specs):
        warn(f"{len(specs)} molecule(s) found; molecules.limit = {limit}, so only the first "
             f"{limit} will run: {', '.join(s.name for s in specs[:limit])}")
        specs = specs[:limit]
    elif limit > len(specs):
        warn(f"molecules.limit = {limit} but only {len(specs)} molecule(s) were found")

    _assign_neutral_parents(specs)
    _apply_protonation_ph(cfg, specs)
    _check_elements(cfg, specs)
    return {s.name: s for s in specs}


def _connectivity_graph(mol: Chem.Mol) -> Chem.Mol:
    """Heavy-atom connectivity copy (atomic numbers + single bonds, zero formal charges)."""
    rw = Chem.RWMol()
    for a in mol.GetAtoms():
        na = Chem.Atom(a.GetAtomicNum())
        rw.AddAtom(na)
    for b in mol.GetBonds():
        rw.AddBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), Chem.BondType.SINGLE)
    return rw.GetMol()


def _update_3d_protonated(old_mol: Chem.Mol, prot_heavy: Chem.Mol) -> tuple[Chem.Mol, bool]:
    """Transfer heavy-atom 3D coordinates onto ``prot_heavy`` and relax hydrogens only.

    Returns ``(mol_with_hs, preserved_3d)``. Falls back cleanly to ``(AddHs(prot_heavy), False)``
    when the heavy-atom connectivity changed (e.g. tautomer shift) or no 3D conformer existed.
    """
    from rdkit.Chem import AllChem
    from rdkit.Geometry import Point3D

    old_heavy = heavy_atom_mol(old_mol)
    if (old_heavy.GetNumConformers() == 0
            or not _is_3d(old_heavy)
            or old_heavy.GetNumAtoms() != prot_heavy.GetNumAtoms()):
        return Chem.AddHs(Chem.Mol(prot_heavy)), False

    old_conn = _connectivity_graph(old_heavy)
    prot_conn = _connectivity_graph(prot_heavy)
    # Match prot_conn onto old_conn: match[prot_idx] == old_idx
    match = old_conn.GetSubstructMatch(prot_conn)
    if len(match) != prot_heavy.GetNumAtoms():
        return Chem.AddHs(Chem.Mol(prot_heavy)), False

    mapped = Chem.Mol(prot_heavy)
    mapped.RemoveAllConformers()
    old_conf = old_heavy.GetConformer()
    new_conf = Chem.Conformer(mapped.GetNumAtoms())
    for prot_idx, old_idx in enumerate(match):
        p = old_conf.GetAtomPosition(int(old_idx))
        new_conf.SetAtomPosition(prot_idx, Point3D(p.x, p.y, p.z))
    new_conf.Set3D(True)
    mapped.AddConformer(new_conf, assignId=True)

    prot_h = Chem.AddHs(mapped, addCoords=True)
    n_heavy = mapped.GetNumAtoms()
    try:
        ff = None
        if AllChem.MMFFHasAllMoleculeParams(prot_h):
            mp = AllChem.MMFFGetMoleculeProperties(prot_h, mmffVariant="MMFF94s")
            if mp is not None:
                ff = AllChem.MMFFGetMoleculeForceField(prot_h, mp)
        if ff is None:
            ff = AllChem.UFFGetMoleculeForceField(prot_h)
        if ff is not None:
            for i in range(n_heavy):
                ff.AddFixedPoint(i)
            ff.Minimize(maxIts=500)
    except Exception:
        pass
    return prot_h, _is_3d(prot_h)


_PROTONATION_NOTES_SHOWN: set = set()


def _select_protonation_engine(cfg: dict) -> tuple[str, str]:
    """Return ``(engine_kind, pkasso_model)`` where engine_kind is 'pkasso' or 'smarts'.

    Prefers pKasso when installed (falling back from unipka/mixed to molgpka if unipkainfer
    is absent), EXCEPT when ``figures.pka_source`` is explicitly set to ``'builtin'`` (or
    ``'built-in'`` / ``'smarts'``), which strictly uses built-in SMARTS without invoking pKasso.
    """
    pka_src = str(cfg.get("figures", {}).get("pka_source", "predict")).strip().lower()
    if pka_src in ("builtin", "built-in", "smarts"):
        return "smarts", ""
    from . import pka_pkasso
    if pka_pkasso.executable() is None:
        return "smarts", ""
    preferred = str(cfg.get("figures", {}).get("pka_model", "unipka"))
    if pka_pkasso.status(preferred)[0]:
        return "pkasso", preferred
    if preferred != "molgpka" and pka_pkasso.status("molgpka")[0]:
        return "pkasso", "molgpka"
    return "smarts", ""


def _assign_neutral_parents(specs: list[MoleculeSpec]) -> None:
    """Record a neutralized parent molecule for organic drug-domain inputs.

    Ensures downstream RDKit clogP, HBD, logD7.4, and CNS MPO descriptors are always
    evaluated on the canonical neutral parent (while leaving permanently charged
    quaternary ammoniums, radicals, and transition-metal complexes untouched), even
    when an already-ionized SDF is supplied or ``protonation_ph`` makes no change.
    """
    from . import pka, properties
    for spec in specs:
        if spec.parent_mol is not None:
            continue
        if properties.outside_drug_domain(spec.mol, multiplicity=spec.multiplicity):
            continue
        try:
            neutral_parent = pka._neutral(spec.mol)
            spec.parent_mol = Chem.AddHs(Chem.Mol(neutral_parent))
        except Exception:
            spec.parent_mol = Chem.Mol(spec.mol)


def _apply_protonation_ph(cfg: dict, specs: list[MoleculeSpec]) -> None:
    """Optionally generate the dominant protonation microspecies at ``molecules.protonation_ph``."""
    raw_ph = cfg.get("molecules", {}).get("protonation_ph")
    if raw_ph is None or raw_ph == "":
        return
    ph = float(raw_ph)
    from . import pka, pka_pkasso, properties

    engine_kind, pkasso_model = _select_protonation_engine(cfg)
    work = Path(cfg["execution"]["work_dir"])
    cache_path = work / "pkasso_protonation_cache.json"
    model_dir = str(cfg.get("figures", {}).get("pka_model_dir") or "").strip() or None

    if engine_kind == "smarts":
        pka_src = str(cfg.get("figures", {}).get("pka_source", "predict")).strip().lower()
        key = ("smarts", pka_src)
        if key not in _PROTONATION_NOTES_SHOWN:
            _PROTONATION_NOTES_SHOWN.add(key)
            if pka_src not in ("builtin", "built-in", "smarts"):
                warn("molecules.protonation_ph: pKasso is not installed; using built-in SMARTS "
                     "protonation rules (run `dft install-pkasso` for trained microstate prediction)")

    for spec in specs:
        orig_heavy = heavy_atom_mol(spec.mol)
        try:
            orig_smi = Chem.MolToSmiles(orig_heavy, isomericSmiles=True)
        except Exception:
            orig_smi = spec.smiles
        spec.input_smiles = orig_smi
        spec.input_charge = spec.charge
        spec.protonation_ph = ph

        # Rule A: explicit charge overrides always take precedence.
        if _override(cfg, "charges", spec.name) is not None or cfg["molecules"]["charge_mode"] == "fixed":
            spec.protonation_engine = "skipped (explicit charge override)"
            spec.notes.append(
                f"protonation_ph={ph:g} skipped: explicit charge override active ({spec.charge_origin})"
            )
            continue

        # Rule B: never alter species outside the organic drug domain (TMs, radicals, open-shell).
        why = properties.outside_drug_domain(spec.mol, multiplicity=spec.multiplicity)
        if why:
            spec.protonation_engine = f"skipped ({why})"
            spec.notes.append(f"protonation_ph={ph:g} skipped ({why})")
            continue

        if spec.parent_mol is None:
            neutral_parent = pka._neutral(spec.mol)
            spec.parent_mol = Chem.AddHs(Chem.Mol(neutral_parent))

        # Run selected engine (with clean SMARTS fallback if pKasso fails on a specific compound).
        res = None
        if engine_kind == "pkasso":
            try:
                res = pka_pkasso.protonate(
                    spec.mol, ph, model=pkasso_model,
                    cache_path=cache_path, model_dir=model_dir,
                )
            except pka_pkasso.PkassoError as exc:
                warn(f"{spec.name}: pKasso protonation failed ({exc}) - falling back to built-in SMARTS")
                res = pka.protonate_at_ph(spec.mol, ph)
        else:
            res = pka.protonate_at_ph(spec.mol, ph)

        spec.protonation_engine = str(res["engine"])
        if not res["changed"]:
            spec.protonation_changed = False
            continue

        prot_heavy = res["mol"]
        had_3d = bool(spec.has_3d)
        if had_3d:
            new_mol, kept_3d = _update_3d_protonated(spec.mol, prot_heavy)
            spec.mol = new_mol
            spec.has_3d = kept_3d
            if kept_3d:
                spec.notes.append(
                    f"protonated at pH {ph:g} ({spec.input_charge:+d} -> {int(res['charge']):+d}, "
                    f"{spec.protonation_engine}); 3D heavy-atom coordinates preserved and hydrogens relaxed"
                )
            else:
                spec.notes.append(
                    f"protonated at pH {ph:g} ({spec.input_charge:+d} -> {int(res['charge']):+d}, "
                    f"{spec.protonation_engine}); connectivity/tautomer changed - generating fresh 3D conformer"
                )
        else:
            spec.mol = Chem.AddHs(Chem.Mol(prot_heavy))
            spec.has_3d = False
            spec.notes.append(
                f"protonated at pH {ph:g} ({spec.input_charge:+d} -> {int(res['charge']):+d}, "
                f"{spec.protonation_engine})"
            )

        spec.smiles = str(res["smiles"])
        spec.charge = int(res["charge"])
        spec.charge_origin = f"protonated at pH {ph:g} ({spec.protonation_engine})"
        spec.multiplicity, spec.multiplicity_origin = _multiplicity_for(spec.mol, spec.charge, cfg, spec.name)
        spec.protonation_changed = True


_ELEMENT_NOTES_SHOWN: set = set()


def _check_elements(cfg: dict, specs: list) -> None:
    """Refuse unsupported elements; say once which basis gets a def2 substitute for what."""
    from . import elements as E
    from . import orca_io
    stages = ["opt", "sp"] + (["nmr"] if cfg.get("nmr", {}).get("enabled") else [])
    for spec in specs:
        zs = [a.GetAtomicNum() for a in spec.mol.GetAtoms()]
        E.check_supported(zs)
        for st in stages:
            msg = E.describe_substitution(orca_io.stage_basis(cfg, st), zs)
            key = (spec.name, st, msg)
            if msg and key not in _ELEMENT_NOTES_SHOWN:
                _ELEMENT_NOTES_SHOWN.add(key)
                warn(f"{spec.name} ({st}): {msg}")
        if E.has_transition_metal(zs) and (spec.name, "tm") not in _ELEMENT_NOTES_SHOWN:
            _ELEMENT_NOTES_SHOWN.add((spec.name, "tm"))
            warn(f"{spec.name}: transition-metal complex - experimental support. Check charge and "
                 "spin (molecules.charges / molecules.multiplicities), prefer a 3D input "
                 "structure, and expect no pKa/logD/CNS MPO for it")


_REPORTED: set = set()


def report(specs: dict[str, MoleculeSpec], force: bool = False) -> None:
    """Print what was detected, so a wrong charge is visible before hours of compute.

    Each stage re-reads the structures, so without this guard the same table is printed
    three or four times in one run and the thing it exists to make visible - an
    unexpected charge - is lost in the repetition.
    """
    from rich.table import Table
    from .theme import console

    key = tuple(sorted((n, s.charge, s.multiplicity) for n, s in specs.items()))
    if not force and key in _REPORTED:
        return
    _REPORTED.add(key)

    t = Table(header_style="brand", box=None, padding=(0, 2))
    for h in ["molecule", "formula", "atoms", "charge", "mult", "electrons", "geometry", "source"]:
        t.add_column(h, justify="right" if h in ("atoms", "charge", "mult", "electrons") else "left")
    charges = set()
    for s in specs.values():
        charges.add(s.charge)
        qstyle = "value" if s.charge == 0 else "warn"
        t.add_row(s.name, s.formula, str(s.n_atoms),
                  f"[{qstyle}]{s.charge:+d}[/{qstyle}]" if s.charge else "0",
                  str(s.multiplicity), str(s.n_electrons),
                  "from file" if s.has_3d else "generated",
                  Path(s.source_path).name if s.source_path else s.source)
    console.print(t)

    origins = {s.charge_origin for s in specs.values()}
    console.print(f"  [muted]charge: {', '.join(sorted(origins))}[/muted]")
    if len(charges) > 1:
        shown = ", ".join(f"{c:+d}" if c else "0" for c in sorted(charges))
        console.print(f"  [ok]mixed charges in this run:[/ok] [value]{shown}[/value]"
                      f"  [muted]- each molecule keeps its own[/muted]")
    for s in specs.values():
        for n in s.notes:
            console.print(f"  [muted]{s.name}: {n}[/muted]")


def write_manifest(cfg: dict, specs: dict[str, MoleculeSpec]) -> Path:
    import pandas as pd
    work = Path(cfg["execution"]["work_dir"])
    work.mkdir(parents=True, exist_ok=True)
    has_ph = any(s.protonation_ph is not None for s in specs.values())
    rows = []
    for s in specs.values():
        row = {
            "molecule": s.name, "formula": s.formula, "n_atoms": s.n_atoms,
            "charge": s.charge, "charge_origin": s.charge_origin,
            "multiplicity": s.multiplicity, "multiplicity_origin": s.multiplicity_origin,
            "n_electrons": s.n_electrons, "geometry_from_file": s.has_3d,
            "source": s.source, "source_path": s.source_path or "", "smiles": s.smiles,
        }
        if has_ph:
            row.update({
                "input_smiles": s.input_smiles or s.smiles,
                "input_charge": s.charge if s.input_charge is None else s.input_charge,
                "protonation_ph": s.protonation_ph,
                "protonation_engine": s.protonation_engine,
                "protonation_changed": bool(s.protonation_changed),
            })
        rows.append(row)
    path = work / "molecules.csv"
    pd.DataFrame(rows).to_csv(path, index=False)
    return path


def names(cfg: dict) -> list:
    """Molecule names for this run, in order.

    Prefers the manifest written by the current run, so downstream stages see exactly the
    set that was calculated (including any molecules.limit), and falls back to resolving
    the sources again.
    """
    manifest = Path(cfg["execution"]["work_dir"]) / "molecules.csv"
    if manifest.exists():
        import pandas as pd
        try:
            return [str(n) for n in pd.read_csv(manifest)["molecule"].tolist()]
        except Exception:
            pass
    try:
        return list(load_molecules(cfg))
    except Exception:
        return list(cfg["molecules"]["definitions"])


def selected_names(cfg: dict) -> list:
    """molecules.only as a list of names, empty when every structure runs."""
    only = cfg["molecules"].get("only") or ""
    if isinstance(only, str):
        return [x.strip() for x in only.split(",") if x.strip()]
    return [str(x).strip() for x in only]


def count(cfg: dict) -> int:
    """How many compounds this configuration will actually run."""
    source = cfg["molecules"]["structure_source"]
    limit = int(cfg["molecules"]["limit"])
    wanted = selected_names(cfg)
    if wanted:
        # An explicit subset decides the count on its own; the cost estimate has to match
        # what the run will do, not how many files are in the folder.
        n = len(wanted)
    elif source == "auto":
        from . import inputs
        d = Path(cfg["molecules"]["sdf_dir"]).expanduser()
        n = sum(inputs.count_records(p) for p in inputs.find_files(d)) if d.exists() else 0
    elif source == "sdf":
        from . import inputs
        d = Path(cfg["molecules"]["sdf_dir"]).expanduser()
        n = (sum(inputs.count_records(p) for p in sorted(d.glob(cfg["molecules"]["sdf_pattern"])))
             if d.exists() else 0)
    else:
        n = len(cfg["molecules"]["definitions"])
    return min(n, limit) if limit else n
