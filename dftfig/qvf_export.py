"""Export finished runs as QVF archives (Quantum Visualization Format, Apache-2.0).

One ``.qvf`` per molecule and solvent carries the optimized structure, the harmonic modes
with IR intensities, the frontier-orbital, density and electrostatic-potential grids, the
Hirshfeld charges and Fukui indices, and the provenance of the run, so it can be opened in
vibe-view (or any other QVF reader) next to dftfig's own figures.

The QVF writer is *not* a dftfig dependency.  It is imported only here, and only when this
command is used: ``pip install "git+https://github.com/vibe-qc/qvf#subdirectory=python"``.
"""
from __future__ import annotations

from pathlib import Path


from . import __version__, cubes, hessfile, orca_io, parsers
from .theme import bad, ok, warn

INSTALL_HINT = ('QVF export needs the reference writer, which dftfig does not install for you:\n'
                '  pip install "git+https://github.com/vibe-qc/qvf#subdirectory=python"')


class QvfUnavailable(RuntimeError):
    pass


def _writer():
    try:
        from qvf.writer import Writer
    except ImportError as exc:                       # pragma: no cover - message path tested
        raise QvfUnavailable(INSTALL_HINT) from exc
    return Writer


def _atomic_numbers(symbols):
    from rdkit import Chem
    pt = Chem.GetPeriodicTable()
    return [pt.GetAtomicNumber(s.capitalize()) for s in symbols]


def _bonds(work: Path, name: str, n_atoms: int):
    """Bond list from the molecule's input file when its atom count matches the output."""
    mol = work / name / f"{name}.mol"
    if not mol.exists():
        return None
    from rdkit import Chem
    m = Chem.MolFromMolFile(str(mol), removeHs=False)
    if m is None or m.GetNumAtoms() != n_atoms:
        return None
    return [{"i": b.GetBeginAtomIdx(), "j": b.GetEndAtomIdx(),
             "order": float(b.GetBondTypeAsDouble())} for b in m.GetBonds()]


def _atom_table(work: Path, name: str, solvent: str):
    import pandas as pd
    p = work / "atom_descriptors.csv"
    if not p.exists():
        return None
    d = pd.read_csv(p)
    d = d[(d["molecule"] == name) & (d["medium"] == solvent)].sort_values("atom_index_0based")
    return d if len(d) else None


def export_one(cfg: dict, name: str, solvent: str, out: Path) -> dict:
    """Write one archive; returns what went into it."""
    Writer = _writer()
    work = Path(cfg["execution"]["work_dir"])
    d = work / name / solvent
    sp = d / f"{name}_{solvent}_sp.out"
    d / f"{name}_{solvent}_opt.out"
    if not sp.exists() or not parsers.terminated_normally(sp):
        raise FileNotFoundError(f"{name}/{solvent}: no finished single point to export")
    syms, xyz = parsers.geometry(sp)
    cfg["theory"]
    cfg["property"]
    out.parent.mkdir(parents=True, exist_ok=True)
    w = Writer(str(out), program="dftfig", version=__version__, calculation=f"{name}_{solvent}")
    atoms = [{"symbol": s, "position": list(p), "atomic_number": z}
             for s, p, z in zip(syms, xyz, _atomic_numbers(syms))]
    try:
        return _fill(w, cfg, name, solvent, out, work, d, sp, syms, xyz, atoms)
    except BaseException:
        w.abort()
        raise


def _geometry_level(cfg: dict) -> str:
    """Clean optimization level string without redundant '-none' or composite basis."""
    th = cfg["theory"]
    fn = str(th["functional"])
    disp = str(th.get("dispersion") or "none")
    if disp.lower() not in ("none", "") and not orca_io.carries_dispersion(fn):
        fn = f"{fn}-{disp}"
    return fn if "3c" in fn.lower() else f"{fn}/{th['basis_opt']}"


def _fill(w, cfg, name, solvent, out, work, d, sp, syms, xyz, atoms) -> dict:
    w.add_structure(atoms)
    included = ["structure"]
    bonds = _bonds(work, name, len(atoms))
    if bonds:
        w.add_bonds(bonds)
        included.append("bonds")

    hess = d / f"{name}_{solvent}_opt.hess"
    if hess.exists():
        v = hessfile.read(hess)
        if len(v.symbols) == len(atoms):
            keep = v.vibrational
            meta = {"frequencies": [float(x) for x in v.frequencies[keep]],
                    "ir_intensities": [float(x) for x in v.intensities[keep]],
                    "symbols": list(v.symbols),
                    "atom_masses_amu": [float(x) for x in v.masses],
                    "n_modes": int(len(keep))}
            w.add_vibrations(meta, v.modes[keep])
            included.append("vibrations")

    tab = _atom_table(work, name, solvent)
    if tab is not None and len(tab) == len(atoms):
        kw = {}
        for col, role in (("q_neutral_Hirshfeld", "hirshfeld_charge"), ("f_plus", "fukui_plus"),
                          ("f_minus", "fukui_minus"), ("f_zero", "fukui_zero"),
                          ("dual_descriptor", "dual_descriptor")):
            if col in tab and tab[col].notna().all():
                kw[role] = [float(x) for x in tab[col]]
        if kw:
            w.add_atom_properties(**kw)
            included.append("atom_properties")

    charge = None
    mult = parsers.multiplicity(sp)
    try:
        import pandas as pd
        mol = pd.read_csv(work / "molecules.csv")
        row = mol[mol["molecule"] == name]
        if len(row):
            if "charge" in row and pd.notna(row["charge"].iloc[0]):
                charge = int(row["charge"].iloc[0])
            if mult is None and "multiplicity" in row and pd.notna(row["multiplicity"].iloc[0]):
                mult = int(row["multiplicity"].iloc[0])
    except Exception:                                # pragma: no cover - descriptive only
        pass
    if charge is None:
        charge = parsers.total_charge(sp)

    open_shell = parsers.is_unrestricted(sp) or (mult is not None and mult != 1)
    homo_label = "α-SOMO" if open_shell else "HOMO"
    lumo_label = "α-LUMO" if open_shell else "LUMO"

    for fname, adder, label in (("eldens.cube", w.add_density, "Electron density"),
                                ("homo.cube", w.add_orbital, homo_label),
                                ("lumo.cube", w.add_orbital, lumo_label)):
        p = d / fname
        if p.exists():
            c = cubes.read_cube(p)
            adder(c.data, list(c.origin), [list(a) for a in c.axes], label=label)
            included.append(label)
    p = d / "spindens.cube"
    if p.exists():
        c = cubes.read_cube(p)
        w.add_volume("volume.spin", c.data, list(c.origin), [list(a) for a in c.axes],
                     label="Spin density")
        included.append("Spin density")
    p = d / "esp.cube"
    if p.exists():
        c = cubes.read_cube(p)
        w.add_volume("volume.potential", c.data, list(c.origin), [list(a) for a in c.axes],
                     label="Electrostatic potential")
        included.append("Electrostatic potential")

    prov = {"method": "dft", "functional": orca_io.stage_functional(cfg, "sp"),
            "basis": orca_io.stage_basis(cfg, "sp"),
            "software": [{"name": "dftfig", "version": __version__},
                         {"name": "ORCA", "version": parsers.program_version(sp)}],
            "solvent": solvent,
            "geometry_level": _geometry_level(cfg)}
    solv_model = str(cfg["solvation"].get("model") or "none")
    if solvent != "gas" and solv_model.lower() != "none":
        prov["solvation_model"] = solv_model
    if charge is not None:
        prov["charge"] = charge
    if mult is not None:
        prov["multiplicity"] = mult
    from . import provenance
    man = provenance.load(cfg)
    if man and man.get("config_sha"):
        prov["dftfig_config_sha"] = man["config_sha"]
    e = parsers.final_energy(sp)
    if e is not None:
        prov["scf_energy_eh"] = e
    w.set_provenance(**prov)
    dip = parsers.dipole(sp)
    if dip is not None:
        w.set_dipole_moment(total_debye=dip)
    w.finish()
    return {"path": out, "sections": included}


def run(cfg: dict, molecule: str | None = None, outdir: str | None = None) -> int:
    work = Path(cfg["execution"]["work_dir"])
    try:
        _writer()
    except QvfUnavailable as exc:
        bad(str(exc))
        return 2
    targets = []
    for mdir in sorted(p for p in work.iterdir() if p.is_dir() and p.name != "figures"):
        if molecule and mdir.name != molecule:
            continue
        for sdir in sorted(p for p in mdir.iterdir() if p.is_dir()):
            if (sdir / f"{mdir.name}_{sdir.name}_sp.out").exists():
                targets.append((mdir.name, sdir.name))
    if not targets:
        bad("no finished runs to export" + (f" for {molecule}" if molecule else ""))
        return 1
    dest = Path(outdir) if outdir else work / "qvf"
    failed = 0
    for name, solv in targets:
        try:
            r = export_one(cfg, name, solv, dest / f"{name}_{solv}.qvf")
            ok(f"{name}/{solv}: {r['path']}  ({', '.join(r['sections'])})")
        except Exception as exc:
            warn(f"{name}/{solv}: not exported - {exc}")
            failed += 1
    return 1 if failed == len(targets) else 0
