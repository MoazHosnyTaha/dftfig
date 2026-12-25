"""Conformer ensembles: GOAT search, DFT re-optimization, free-energy ranking, Boltzmann weights.

The pipeline otherwise describes ONE optimized structure per molecule.  For a flexible drug that
structure is one of several conformers within a few kcal/mol, and descriptors such as the
dipole moment or the HOMO energy can differ between them.  This stage

  1. runs ORCA's GOAT (GFN2-xTB, built into ORCA, no separate xtb or CREST needed) on the
     starting structure of every molecule,
  2. keeps the conformers within ``ensemble.window_kcal`` of the lowest, at most
     ``ensemble.max_dft`` of them,
  3. runs the ordinary pipeline (opt + freq, property single point, descriptors) on those
     conformers as a separate sub-run in ``<work_dir>/ensemble/`` with its own configuration
     file and manifest, so every number is produced by the same code path as the main run,
  4. ranks them by  G = E(property single point) + [G(opt level) - E(opt level)]  (the thermal
     correction of the frequency job added to the property-level electronic energy),
  5. merges duplicates, Boltzmann-weights at ``theory.temperature`` and writes
     ``ensemble_conformers.csv`` and ``ensemble_summary.csv``.

The weights describe the conformers that were actually calculated; the summary says how many
there were and how many GOAT found inside the window, so a truncated ensemble is visible.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

HARTREE_KCAL = 627.509474
R_KCAL = 0.0019872041          # kcal mol-1 K-1


# ---------------------------------------------------------------------------- GOAT output
@dataclass
class Frame:
    symbols: list
    xyz: np.ndarray
    raw_energy: float | None


def parse_ensemble(path: str | Path) -> list:
    """Frames of a multi-structure xyz file; the energy is the first number on the comment line."""
    lines = Path(path).read_text().splitlines()
    frames, i = [], 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        n = int(lines[i].split()[0])
        comment = lines[i + 1]
        sym, xyz = [], []
        for ln in lines[i + 2:i + 2 + n]:
            p = ln.split()
            sym.append(p[0])
            xyz.append([float(x) for x in p[1:4]])
        e = None
        for tok in comment.replace("=", " ").split():
            try:
                e = float(tok)
                break
            except ValueError:
                continue
        frames.append(Frame(sym, np.array(xyz), e))
        i += 2 + n
    return frames


def relative_kcal(raw: list, unit: str = "auto") -> tuple:
    """Energies relative to the lowest, in kcal/mol, and the unit that was assumed."""
    e = np.asarray(raw, float)
    if unit == "auto":
        unit = "Eh" if (e.size and np.all(e < -1.0) and np.ptp(e) < 5.0) else "kcal/mol"
    if unit == "Eh":
        return (e - e.min()) * HARTREE_KCAL, unit
    return e - e.min(), unit


def select(rel: np.ndarray, window: float, n_max: int) -> list:
    """Indices of the lowest conformers inside the window, at most ``n_max``."""
    order = [int(i) for i in np.argsort(rel, kind="stable") if rel[i] <= window + 1e-9]
    return order[:n_max]


# ------------------------------------------------------------------------- statistics
def boltzmann(g_kcal, temperature: float) -> np.ndarray:
    """Normalized Boltzmann weights from free energies in kcal/mol."""
    g = np.asarray(g_kcal, float)
    w = np.exp(-(g - g.min()) / (R_KCAL * temperature))
    return w / w.sum()


def effective_number(weights) -> float:
    """exp(entropy of the weights): how many conformers carry the population."""
    w = np.asarray(weights, float)
    w = w[w > 0]
    return float(math.exp(-(w * np.log(w)).sum()))


def kabsch_rmsd(a: np.ndarray, b: np.ndarray) -> float:
    """RMSD after optimal rotation and translation, atoms matched by index."""
    a = a - a.mean(axis=0)
    b = b - b.mean(axis=0)
    u, s, vt = np.linalg.svd(b.T @ a)
    d = np.sign(np.linalg.det(u @ vt))
    rot = u @ np.diag([1, 1, d]) @ vt
    return float(np.sqrt(((b @ rot - a) ** 2).sum() / len(a)))


def merge_duplicates(g_kcal, coords: list, heavy: np.ndarray, rmsd_max: float, dg_max: float) -> list:
    """Indices to keep: a structure is dropped when a lower one matches it in shape and energy."""
    order = np.argsort(g_kcal, kind="stable")
    kept: list = []
    for i in order:
        dup = any(abs(g_kcal[i] - g_kcal[j]) <= dg_max
                  and kabsch_rmsd(coords[j][heavy], coords[i][heavy]) <= rmsd_max for j in kept)
        if not dup:
            kept.append(int(i))
    return kept


# ----------------------------------------------------------------------------- inputs
def goat_input(cfg: dict, name: str, xyz_name: str, charge: int, mult: int, solvent: str) -> str:
    """The text of the GOAT input file."""
    en = cfg["ensemble"]
    kw = "! GOAT XTB"
    if en["xtb_implicit_solvent"] and solvent and solvent.lower() not in ("gas", "none", "vacuum"):
        kw += f" ALPB({solvent})"
    n = int(en["goat_nprocs"]) or int(cfg["execution"]["nprocs"])
    lines = [kw]
    if n > 1:
        lines.append(f"%pal nprocs {n} end")
    lines.append(f"* xyzfile {charge} {mult} {xyz_name}")
    return "\n".join(lines) + "\n"


def conformer_sdf(parent_mol, symbols: list, xyz: np.ndarray, name: str) -> str:
    """SDF text of the parent molecule (bonds, charges) with the conformer's coordinates."""
    from rdkit import Chem
    from rdkit.Geometry import Point3D
    m = Chem.Mol(parent_mol)
    if [a.GetSymbol() for a in m.GetAtoms()] != list(symbols):
        raise ValueError("atom order differs from the input structure")
    m.RemoveAllConformers()
    conf = Chem.Conformer(m.GetNumAtoms())
    for i, p in enumerate(xyz):
        conf.SetAtomPosition(i, Point3D(*[float(x) for x in p]))
    conf.Set3D(True)
    m.AddConformer(conf)
    m.SetProp("_Name", name)
    return Chem.MolToMolBlock(m) + "$$$$\n"


def sub_config(cfg: dict, root: Path) -> dict:
    """Configuration of the sub-run: same chemistry, conformers as molecules, no extras."""
    import copy
    c = copy.deepcopy(cfg)
    c["molecules"].update({"structure_source": "sdf", "sdf_dir": str(root / "structures"),
                           "sdf_pattern": "*.sdf", "limit": 0, "only": "",
                           "protonation_ph": None})
    c["execution"]["work_dir"] = str(root / "runs")
    c["execution"]["resume"] = True
    c["fukui"]["enabled"] = False
    c["cubes"]["enabled"] = False
    c["ensemble"]["enabled"] = False
    c["strain"]["enabled"] = False
    c["export"]["charges"] = False
    c["figures"]["which"] = ["speciation"]     # never drawn: the sub-run stops before `figures`
    c["property"]["sterics"] = False
    return c


# --------------------------------------------------------------------------- aggregate
#: Columns of descriptors.csv that are not properties of a conformer to be averaged.
_NOT_AVERAGED = {"dielectric", "n_atoms", "charge", "multiplicity", "n_imaginary", "lowest_freq_cm-1",
                 "saddle_restarts", "E_sp_Eh", "zpe_Eh", "enthalpy_Eh", "gibbs_Eh",
                 "entropy_term_Eh", "temperature_K"}


def _ensemble_solvent(cfg: dict) -> str:
    solvents = cfg["solvation"]["solvents"]
    ref = cfg.get("figures", {}).get("reference_solvent")
    return ref if ref in solvents else solvents[0]


def conformer_table(cfg: dict, sub: dict, parent: str, names: list, rel_xtb: dict) -> pd.DataFrame:
    """One row per DFT conformer: energies, free energy relative to the lowest, descriptors."""
    from . import parsers
    from .theme import warn
    work = Path(sub["execution"]["work_dir"])
    desc = pd.read_csv(work / "descriptors.csv") if (work / "descriptors.csv").exists() else None
    if desc is None:
        return pd.DataFrame()
    solvent = _ensemble_solvent(sub)
    rows = []
    for n in names:
        sel = desc[(desc["molecule"] == n) & (desc["medium"] == solvent)]
        if sel.empty:
            continue
        r = sel.iloc[0].to_dict()
        opt = work / n / solvent / f"{n}_{solvent}_opt.out"
        e_opt = parsers.final_energy(opt) if opt.exists() else None
        g_opt = r.get("gibbs_Eh")
        e_sp = r.get("E_sp_Eh")
        corr = None
        if g_opt is not None and not pd.isna(g_opt) and e_opt is not None:
            corr = float(g_opt) - e_opt
        if e_sp is not None and not pd.isna(e_sp) and corr is not None:
            g, basis = float(e_sp) + corr, "E(property) + thermal correction"
        elif corr is not None:
            g, basis = float(g_opt), "G(optimization level)"
        elif e_sp is not None and not pd.isna(e_sp):
            g, basis = float(e_sp), "electronic energy only"
        else:
            continue
        r.update({"parent": parent, "conformer": n, "G_Eh": g, "G_basis": basis,
                  "xtb_rel_kcal": rel_xtb.get(n, float("nan"))})
        rows.append(r)
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    bases = set(df["G_basis"])
    if len(bases) > 1:
        # Never subtract free energies evaluated at incompatible levels of theory.
        priority = ("E(property) + thermal correction", "G(optimization level)",
                    "electronic energy only")
        chosen = next(b for b in priority if b in bases)
        dropped = int((df["G_basis"] != chosen).sum())
        warn(f"{parent}: dropped {dropped} conformer(s) whose energy level did not match '{chosen}'")
        df = df[df["G_basis"] == chosen].reset_index(drop=True)
    return df


def weight_table(tab: pd.DataFrame, cfg: dict, coords: dict, heavy: np.ndarray) -> pd.DataFrame:
    """Add relative free energy, duplicate flag and Boltzmann weight to ``tab``."""
    en = cfg["ensemble"]
    t = float(cfg["theory"]["temperature"])
    tab = tab.reset_index(drop=True).copy()
    g = ((tab["G_Eh"] - tab["G_Eh"].min()) * HARTREE_KCAL).to_numpy()
    xyz = [coords[c] for c in tab["conformer"]]
    # Exclude saddle points before deduplicating so a lower-G saddle never eliminates a true minimum.
    if "n_imaginary" in tab:
        has_freq = tab["n_imaginary"].notna().to_numpy()
        stable = has_freq & (tab["n_imaginary"].fillna(-1).to_numpy() == 0)
        pool = np.where(stable)[0] if stable.any() else np.arange(len(tab))
    else:
        stable = np.ones(len(tab), dtype=bool)
        pool = np.arange(len(tab))
    sub_keep = merge_duplicates(g[pool], [xyz[i] for i in pool], heavy,
                                float(en["duplicate_rmsd"]), float(en["duplicate_dg"]))
    keep = {int(pool[j]) for j in sub_keep}
    # For unstable conformers excluded from the pool, mark duplicate=False and used=False.
    tab["dG_kcal"] = g
    tab["duplicate"] = [(i in set(pool) and i not in keep) for i in range(len(tab))]
    ok = np.array([(i in keep) for i in range(len(tab))], dtype=bool)
    tab["used"] = ok
    w = np.zeros(len(tab))
    if ok.any():
        w[ok] = boltzmann(g[ok], t)
    tab["weight"] = w
    return tab


def summarize(tab: pd.DataFrame, parent: str, n_goat_window: int, main_row=None) -> dict:
    """The ensemble-averaged descriptors of one molecule."""
    used = tab[tab["used"]]
    w = used["weight"].to_numpy()
    out = {"molecule": parent, "n_goat_in_window": n_goat_window, "n_dft": len(tab),
           "n_distinct": int(len(used)), "effective_n": round(effective_number(w), 3),
           "lowest_conformer": used.sort_values("dG_kcal")["conformer"].iloc[0]}
    for col in used.columns:
        if col in _NOT_AVERAGED or not pd.api.types.is_float_dtype(used[col]):
            continue
        if col in ("G_Eh", "dG_kcal", "weight", "xtb_rel_kcal"):
            continue
        v = used[col].to_numpy(float)
        if np.isnan(v).any():
            continue
        mean = float((w * v).sum())
        out[col] = mean
        out[col + "_sd"] = float(math.sqrt((w * (v - mean) ** 2).sum()))
        out[col + "_range"] = float(v.max() - v.min())
        if main_row is not None and col in main_row and not pd.isna(main_row[col]):
            out[col + "_input_structure"] = float(main_row[col])
    return out


# ---------------------------------------------------------------------------- the stage
def stage(cfg: dict, specs: dict, *, failures: list[str] | None = None) -> pd.DataFrame | None:
    """Run the ensemble stage for every molecule; returns the summary table."""
    import yaml

    from . import runner
    from .theme import banner, bad, ok, step, warn

    if not cfg["ensemble"]["enabled"]:
        warn("ensemble.enabled is false - skipping the conformer ensemble")
        return None
    banner("ensemble", "GOAT search, DFT re-optimization, free-energy ranking, Boltzmann weights")
    work = Path(cfg["execution"]["work_dir"])
    root = work / "ensemble"
    (root / "structures").mkdir(parents=True, exist_ok=True)
    solvent = _ensemble_solvent(cfg)
    en = cfg["ensemble"]

    # 1. GOAT -------------------------------------------------------------------------------
    jobs, goat = [], {}
    for name, spec in specs.items():
        gdir = root / "goat" / name
        gdir.mkdir(parents=True, exist_ok=True)
        start = work / name / f"{name}_start.xyz"
        xyz_name = f"{name}_start.xyz"
        if start.exists():
            (gdir / xyz_name).write_text(start.read_text())
        elif spec.has_3d:
            from rdkit import Chem
            (gdir / xyz_name).write_text(Chem.MolToXYZBlock(spec.mol))
        else:
            warn(f"{name}: no starting geometry yet - run the build stage first")
            continue
        inp = gdir / f"{name}_goat.inp"
        inp.write_text(goat_input(cfg, name, xyz_name, spec.charge, spec.multiplicity, solvent))
        jobs.append((inp, f"{name} / GOAT conformer search"))
        goat[name] = gdir
    res = runner.run_many(cfg, jobs)
    if cfg["execution"]["dry_run"]:
        return None
    for r in res:
        if not r.get("ok"):
            warn(f"{r.get('label') or r.get('input')}: GOAT failed - {r.get('error', 'see its output file')}")
            if failures is not None:
                failures.append(f"{r.get('label') or r.get('input')}: GOAT failed")

    # 2. select, write the conformers as molecules of the sub-run -----------------------------
    sub = sub_config(cfg, root)
    picked, rel_xtb, coords, n_window = {}, {}, {}, {}
    for name, gdir in goat.items():
        ens = gdir / f"{name}_goat.finalensemble.xyz"
        if not ens.exists():
            warn(f"{name}: GOAT wrote no {ens.name} (see {gdir / (name + '_goat.out')})")
            continue
        frames = parse_ensemble(ens)
        if not frames or any(f.raw_energy is None for f in frames):
            warn(f"{name}: could not read energies from {ens.name}")
            continue
        rel, unit = relative_kcal([f.raw_energy for f in frames], en["energy_unit"])
        idx = select(rel, float(en["window_kcal"]), int(en["max_dft"]))
        in_window = int((rel <= float(en["window_kcal"]) + 1e-9).sum())
        n_window[name] = in_window
        step(f"{name}: GOAT found {len(frames)} conformers ({unit}); {in_window} within "
             f"{en['window_kcal']:g} kcal/mol; {len(idx)} go to DFT")
        picked[name] = []
        for k, i in enumerate(idx, 1):
            cname = f"{name}_c{k:02d}"
            try:
                text = conformer_sdf(specs[name].mol, frames[i].symbols, frames[i].xyz, cname)
            except ValueError as exc:
                warn(f"{name}: {exc}; skipped")
                break
            (root / "structures" / f"{cname}.sdf").write_text(text)
            picked[name].append(cname)
            rel_xtb[cname] = float(rel[i])
            coords[cname] = frames[i].xyz
    if not any(picked.values()):
        bad("no conformers to run")
        return None
    for old in (root / "structures").glob("*.sdf"):          # drop conformers of an earlier run
        if old.stem not in rel_xtb:
            old.unlink()
    # Per-molecule charge/spin overrides are keyed by name; the conformers carry new names,
    # so hand each one its parent's values (otherwise a triplet parent's conformers would
    # silently run as singlets).
    for key in ("charges", "multiplicities"):
        table = dict(cfg["molecules"].get(key) or {})
        if table:
            sub["molecules"][key] = {c: table[p] for p, cs in picked.items() if p in table for c in cs}
    cfg_path = root / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(sub, sort_keys=False))

    # 3. the ordinary pipeline on the conformers ---------------------------------------------
    from .__main__ import main as pipeline_main
    for s in ("build", "opt", "sp", "descriptors"):
        rc = pipeline_main([s, "-c", str(cfg_path)])
        if rc:
            bad(f"ensemble sub-run stopped at stage {s}")
            if failures is not None:
                failures.append(f"ensemble sub-run failed at stage {s}")
            return None

    # 4. rank, merge, weight, average -----------------------------------------------------------
    from . import refine
    sub_work = Path(sub["execution"]["work_dir"])
    main_desc = work / "descriptors.csv"
    main = pd.read_csv(main_desc) if main_desc.exists() else None
    tabs, sums = [], []
    for name, cnames in picked.items():
        tab = conformer_table(cfg, sub, name, cnames, rel_xtb)
        if tab.empty:
            warn(f"{name}: no conformer finished")
            continue
        # Compare DFT-optimized geometries, not pre-DFT GOAT coordinates: two xTB conformers
        # often collapse into the same DFT minimum and must be merged after optimization.
        opt_coords = {}
        for cname in tab["conformer"]:
            opt_xyz = sub_work / cname / solvent / f"{cname}_{solvent}_opt.xyz"
            if opt_xyz.exists():
                _, xyz_arr = refine.read_xyz(opt_xyz)
                opt_coords[cname] = xyz_arr
            else:
                opt_coords[cname] = coords[cname]
        heavy = np.array([a.GetAtomicNum() > 1 for a in specs[name].mol.GetAtoms()])
        tab = weight_table(tab, cfg, opt_coords, heavy)
        row = None
        if main is not None:
            hit = main[(main["molecule"] == name) & (main["medium"] == solvent)]
            row = hit.iloc[0] if len(hit) else None
        tabs.append(tab)
        sums.append(summarize(tab, name, n_window.get(name, 0), row))
        used = tab[tab["used"]]
        ok(f"{name}: {len(used)} distinct conformer(s), effective number "
           f"{sums[-1]['effective_n']:.2f}; lowest is {sums[-1]['lowest_conformer']}")
        if n_window.get(name, 0) > len(tab):
            warn(f"{name}: {n_window[name]} conformers lie in the window but only {len(tab)} went "
                 f"to DFT (ensemble.max_dft); the weights cover those {len(tab)} only")
    if not tabs:
        return None
    full = pd.concat(tabs, ignore_index=True)
    keep = ["parent", "medium", "conformer", "xtb_rel_kcal", "G_Eh", "dG_kcal", "weight", "used",
            "duplicate", "n_imaginary", "lowest_freq_cm-1", "G_basis"]
    full[[c for c in keep if c in full]].to_csv(work / "ensemble_conformers.csv", index=False,
                                              float_format="%.6f")
    summary = pd.DataFrame(sums)
    summary.to_csv(work / "ensemble_summary.csv", index=False, float_format="%.6f")
    ok(f"wrote {work / 'ensemble_conformers.csv'} and {work / 'ensemble_summary.csv'}")
    return summary
