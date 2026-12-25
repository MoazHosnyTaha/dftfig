"""Build 3D starting geometries from SMILES."""
from __future__ import annotations

from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

from .theme import ok, step, warn

PERIODIC = Chem.GetPeriodicTable()


def build_conformer(name: str, smiles: str, cfg: dict,
                    mol: Chem.Mol | None = None) -> Chem.Mol:
    """Embed conformers, force-field optimize, and return the mol with the best one first.

    When ``mol`` is supplied (with explicit hydrogens), conformers are embedded directly on
    a copy of it so the input atom order is preserved across stages.
    """
    if mol is not None:
        mol = Chem.Mol(mol)
        mol.RemoveAllConformers()
    else:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"{name}: RDKit cannot parse the SMILES {smiles!r}")
        mol = Chem.AddHs(mol)

    ps = AllChem.ETKDGv3()
    ps.randomSeed = int(cfg["conformers"]["random_seed"])
    ps.pruneRmsThresh = float(cfg["conformers"]["prune_rms"])
    ps.useSmallRingTorsions = True
    n_confs = int(cfg["conformers"]["n_confs"])
    cids = AllChem.EmbedMultipleConfs(mol, numConfs=n_confs, params=ps)
    if not cids:
        ps.useRandomCoords = True
        cids = AllChem.EmbedMultipleConfs(mol, numConfs=n_confs, params=ps)
    if not cids:
        raise RuntimeError(f"{name}: conformer embedding produced nothing")

    ff = cfg["conformers"]["forcefield"]
    maxit = int(cfg["conformers"]["ff_max_iters"])
    if ff.startswith("MMFF"):
        variant = "MMFF94s" if ff == "MMFF94s" else "MMFF94"
        if not AllChem.MMFFHasAllMoleculeParams(mol):
            warn(f"{name}: MMFF cannot parameterize this molecule; falling back to UFF")
            res = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=maxit)
        else:
            res = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=maxit, mmffVariant=variant)
    else:
        res = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=maxit)

    # Filter out force-field setup failures (conv == -1, which report energy 0.0 and would
    # otherwise outrank valid strained conformers), and prefer converged (conv == 0).
    valid = [(conv, e, cid) for cid, (conv, e) in zip(cids, res) if conv != -1]
    n_unconv = sum(1 for conv, _ in res if conv != 0)
    if n_unconv:
        warn(f"{name}: {n_unconv}/{len(res)} conformers did not converge at the force-field level")
    if valid:
        converged = [x for x in valid if x[0] == 0]
        pool = converged if converged else valid
        pool.sort(key=lambda x: x[1])
        _, best_e, best_cid = pool[0]
    else:
        best_e, best_cid = float("nan"), cids[0]
    step(f"{name}: {len(cids)} conformers, best force-field energy {best_e:.3f} kcal/mol")

    out = Chem.Mol(mol)
    out.RemoveAllConformers()
    out.AddConformer(mol.GetConformer(best_cid), assignId=True)
    out.SetProp("_Name", name)
    out.SetProp("ff_energy", f"{best_e:.6f}")
    out.SetProp("n_conformers", str(len(cids)))
    return out


def write_xyz(mol: Chem.Mol, path: Path, comment: str = "") -> Path:
    conf = mol.GetConformer()
    lines = [str(mol.GetNumAtoms()), comment]
    for i, atom in enumerate(mol.GetAtoms()):
        p = conf.GetAtomPosition(i)
        lines.append(f"{atom.GetSymbol():<3s} {p.x:>14.8f} {p.y:>14.8f} {p.z:>14.8f}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")
    return path


def read_xyz(path: Path) -> tuple[list[str], list[tuple[float, float, float]]]:
    lines = Path(path).read_text().splitlines()
    n = int(lines[0].split()[0])
    syms, xyz = [], []
    for ln in lines[2:2 + n]:
        f = ln.split()
        syms.append(f[0])
        xyz.append((float(f[1]), float(f[2]), float(f[3])))
    if len(syms) != n:
        raise ValueError(f"{Path(path).name}: declared {n} atoms but found {len(syms)}")
    return syms, xyz


def n_electrons(mol: Chem.Mol, charge: int = 0) -> int:
    return sum(a.GetAtomicNum() for a in mol.GetAtoms()) - charge


def homo_index(mol: Chem.Mol, charge: int = 0, multiplicity: int = 1) -> int:
    """0-based index of the highest occupied MO for a closed-shell system."""
    ne = n_electrons(mol, charge)
    if multiplicity != 1 or ne % 2:
        raise ValueError("homo_index is defined here for closed-shell systems only")
    return ne // 2 - 1


def build_all(cfg: dict, specs: dict) -> dict:
    """Write one starting geometry per molecule to <work>/<name>/<name>_start.xyz.

    Three routes, in order of preference:
      * an .xyz the user supplied            - copied verbatim
      * 3D coordinates already in the SDF    - used as-is
      * anything else                        - ETKDG conformer search
    """
    work = Path(cfg["execution"]["work_dir"])
    use_sdf_geom = bool(cfg["molecules"]["use_sdf_geometry"])

    for name, spec in specs.items():
        outdir = work / name
        outdir.mkdir(parents=True, exist_ok=True)

        if spec.source == "xyz" and not getattr(spec, "protonation_changed", False):
            src = Path(spec.source_path)
            syms, _ = read_xyz(src)
            (outdir / f"{name}_start.xyz").write_text(src.read_text())
            step(f"{name}: using supplied geometry {src.name} ({len(syms)} atoms)")
            if spec.mol.GetNumAtoms() != len(syms):
                warn(f"{name}: the SMILES has {spec.mol.GetNumAtoms()} atoms but the xyz has "
                     f"{len(syms)}; atom-indexed outputs (Fukui, metabolism maps) would be "
                     "misaligned")
            continue

        if spec.has_3d and (use_sdf_geom or (spec.source == "xyz" and getattr(spec, "protonation_changed", False))):
            src_label = Path(spec.source_path).name if spec.source_path else spec.source
            write_xyz(spec.mol, outdir / f"{name}_start.xyz",
                      comment=f"{name} charge {spec.charge:+d} mult {spec.multiplicity} "
                              f"(3D geometry from {src_label})")
            Chem.MolToMolFile(spec.mol, str(outdir / f"{name}.mol"))
            step(f"{name}: 3D geometry taken from the input file ({spec.n_atoms} atoms)")
            continue

        mol = build_conformer(name, spec.smiles or Chem.MolToSmiles(Chem.RemoveHs(spec.mol)),
                              cfg, mol=spec.mol)
        if mol.GetNumAtoms() != spec.mol.GetNumAtoms():
            warn(f"{name}: conformer has {mol.GetNumAtoms()} atoms vs {spec.mol.GetNumAtoms()} "
                 "in the source - using the conformer, atom indices follow it")
        spec.mol = mol
        # An ETKDG-generated conformer is not a user-supplied 3D pose (B7).
        spec.has_3d = False
        write_xyz(mol, outdir / f"{name}_start.xyz",
                  comment=f"{name} charge {spec.charge:+d} mult {spec.multiplicity} "
                          f"ETKDGv3/{cfg['conformers']['forcefield']}")
        Chem.MolToMolFile(mol, str(outdir / f"{name}.mol"))

    for name, spec in specs.items():
        why = needs_xtb_preopt(cfg, spec)
        if why:
            xtb_preoptimize(cfg, spec, work / name, why)

    ok(f"built {len(specs)} starting geometries in {work}")
    return specs


def needs_xtb_preopt(cfg: dict, spec) -> str:
    """Why this molecule's starting geometry should be relaxed with GFN2-xTB ('' if not)."""
    from rdkit.Chem import AllChem
    from . import elements as E
    if spec.source == "xyz" and not cfg["conformers"].get("xtb_preopt"):
        return ""                      # a supplied geometry is used as given unless asked
    if cfg["conformers"].get("xtb_preopt"):
        return "conformers.xtb_preopt is on"
    zs = [a.GetAtomicNum() for a in spec.mol.GetAtoms()]
    if E.has_transition_metal(zs):
        return "contains a transition metal, which the force fields do not describe"
    try:
        if not AllChem.UFFHasAllMoleculeParams(spec.mol):
            return "UFF cannot type every atom, so the force-field geometry is not optimized"
    except Exception:
        return "the force fields cannot type this molecule"
    return ""


def xtb_preoptimize(cfg: dict, spec, outdir: Path, why: str) -> bool:
    """Relax <name>_start.xyz with GFN2-xTB through ORCA; keep the force-field one beside it."""
    from . import runner
    name = spec.name
    start = outdir / f"{name}_start.xyz"
    if not start.exists():
        return False
    d = outdir / "xtb_preopt"
    d.mkdir(exist_ok=True)
    final = d / f"{name}_xtb.xyz"
    if not (cfg["execution"].get("resume") and final.exists()):
        (d / f"{name}_ff.xyz").write_text(start.read_text())
        solvents = [x for x in cfg["solvation"]["solvents"] if x != "gas"]
        kw = "! XTB Opt"
        from .microsolv import ALPB_NAME
        if solvents and solvents[0] in ALPB_NAME:
            kw += f" ALPB({ALPB_NAME[solvents[0]]})"
        inp = d / f"{name}_xtb.inp"
        inp.write_text(f"{kw}\n%pal nprocs {int(cfg['execution']['nprocs'])} end\n"
                       f"* xyzfile {spec.charge} {spec.multiplicity} {name}_ff.xyz\n")
        step(f"{name}: GFN2-xTB pre-optimization ({why})")
        if cfg["execution"].get("dry_run"):
            ok(f"input written (dry run): {inp.name}")
            return False
        res = runner.run_job(cfg, inp, f"{name} / GFN2-xTB pre-optimization")
        if not (res.get("ok") and final.exists()):
            warn(f"{name}: xTB pre-optimization failed - the DFT optimization starts from the "
                 "force-field/embedded geometry")
            return False
    syms, xyz = read_xyz(final)
    lines = [str(len(syms)), f"{name} charge {spec.charge:+d} mult {spec.multiplicity} GFN2-xTB"]
    lines += [f"{e} {x:.6f} {y:.6f} {z:.6f}" for e, (x, y, z) in zip(syms, xyz)]
    start.write_text("\n".join(lines) + "\n")
    ok(f"{name}: starting geometry from GFN2-xTB ({final.name})")
    return True
