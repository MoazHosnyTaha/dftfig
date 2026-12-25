"""Bioactive / docked pose conformational strain (Docking -> DFT).

Quantifies the conformational energy penalty (Delta E_strain, kcal/mol) and
symmetry-corrected heavy-atom RMSD (Angstrom) of a user-supplied 3D pose relative
to the unconstrained solution DFT minimum (and, when ``ensemble.enabled`` ran,
relative to the lowest-energy GOAT conformer minimum).

Protocol:
  1. Extract the exact supplied 3D pose from ``spec`` (never from ``*_start.xyz``,
     which ``conformers.xtb_preopt`` or ``use_sdf_geometry: false`` may overwrite).
  2. Optionally relax only hydrogen atoms while holding all heavy atoms frozen at
     the optimization level of theory (ORCA ``%geom OptimizeHydrogens true end``,
     no frequency calculation).
  3. Evaluate a property single point on the H-relaxed (or unrelaxed) pose at the
     exact same level of theory and implicit solvent as the unconstrained minimum.
  4. Compare electronic energy against electronic energy (``E_pose_sp - E_opt_sp``),
     because a constrained heavy-atom geometry is not a stationary point and has
     no valid harmonic free-energy correction.
"""
from __future__ import annotations

import copy
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from rdkit.Geometry import Point3D

from . import geom, orca_io, parsers, runner
from .molecules import heavy_atom_mol
from .parsers import HARTREE_TO_KCAL
from .theme import bad, banner, ok, step, warn


def triage_label(strain_kcal: float) -> str:
    """Medicinal-chemistry pose strain triage (Perola & Charifson 2004).

    < 3.0 kcal/mol  : low       (typical drug-like bioactive strain)
    3.0 - 5.0       : moderate  (borderline; verify binding interactions)
    > 5.0 kcal/mol  : high      (likely docking artifact or missing tautomer/ion state)
    < 0.0 kcal/mol  : low (below opt min) — docked pose lies below unconstrained opt
    """
    if pd.isna(strain_kcal):
        return ""
    val = float(strain_kcal)
    if val < 0.0:
        return "low (below opt min)"
    if val < 3.0:
        return "low"
    if val <= 5.0:
        return "moderate"
    return "high"


def heavy_atom_rmsd(
    mol_pose: Chem.Mol | None,
    syms_opt: list[str],
    xyz_opt: list[tuple[float, float, float]],
) -> float:
    """Symmetry-corrected heavy-atom RMSD (Angstrom) between supplied pose and optimized minimum.

    Returns ``nan`` cleanly if coordinates are missing or atom counts/elements disagree.
    """
    if mol_pose is None or mol_pose.GetNumConformers() == 0:
        return float("nan")
    n = mol_pose.GetNumAtoms()
    if not syms_opt or len(syms_opt) != n or len(xyz_opt) != n:
        return float("nan")
    pose_syms = [a.GetSymbol().strip().upper() for a in mol_pose.GetAtoms()]
    opt_syms = [str(s).strip().upper() for s in syms_opt]
    if pose_syms != opt_syms:
        return float("nan")

    mol_opt = Chem.Mol(mol_pose)
    mol_opt.RemoveAllConformers()
    conf = Chem.Conformer(n)
    for i, (x, y, z) in enumerate(xyz_opt):
        conf.SetAtomPosition(i, Point3D(float(x), float(y), float(z)))
    conf.Set3D(True)
    mol_opt.AddConformer(conf, assignId=True)

    heavy_pose = heavy_atom_mol(mol_pose)
    heavy_opt = heavy_atom_mol(mol_opt)
    n_heavy = heavy_pose.GetNumAtoms()
    if n_heavy == 0 or heavy_opt.GetNumAtoms() != n_heavy:
        return float("nan")
    if n_heavy == 1:
        return 0.0

    try:
        return float(rdMolAlign.GetBestRMS(heavy_pose, heavy_opt))
    except Exception:
        pass
    try:
        return float(rdMolAlign.GetBestRMS(heavy_pose, heavy_opt, symmetrizeConjugatedTerminalGroups=False))
    except Exception:
        # Final fallback: Kabsch RMSD in index order on heavy atoms.
        from .ensemble import kabsch_rmsd
        cp = heavy_pose.GetConformer()
        co = heavy_opt.GetConformer()
        a = np.array([[cp.GetAtomPosition(i).x, cp.GetAtomPosition(i).y, cp.GetAtomPosition(i).z]
                      for i in range(n_heavy)], dtype=float)
        b = np.array([[co.GetAtomPosition(i).x, co.GetAtomPosition(i).y, co.GetAtomPosition(i).z]
                      for i in range(n_heavy)], dtype=float)
        return float(kabsch_rmsd(a, b))


def _mol_to_xyz_text(mol: Chem.Mol, comment: str = "") -> str:
    conf = mol.GetConformer()
    lines = [str(mol.GetNumAtoms()), comment]
    for i, atom in enumerate(mol.GetAtoms()):
        p = conf.GetAtomPosition(i)
        lines.append(f"{atom.GetSymbol():<3s} {p.x:>14.8f} {p.y:>14.8f} {p.z:>14.8f}")
    return "\n".join(lines) + "\n"


def _supplied_pose_xyz(spec) -> tuple[str | None, Chem.Mol | None]:
    """Extract the user-supplied 3D pose directly from ``spec``.

    Never reads ``<work>/<name>/<name>_start.xyz``, which ``conformers.xtb_preopt``
    or ``molecules.use_sdf_geometry: false`` may have modified.
    """
    if spec.source == "xyz" and not getattr(spec, "protonation_changed", False):
        if not spec.source_path or not Path(spec.source_path).exists():
            return None, None
        src = Path(spec.source_path)
        text = src.read_text(errors="replace")
        try:
            syms, xyz = geom.read_xyz(src)
        except Exception:
            return text, None
        pose_mol = None
        if spec.mol is not None and spec.mol.GetNumAtoms() == len(syms):
            if [a.GetSymbol().upper() for a in spec.mol.GetAtoms()] == [s.upper() for s in syms]:
                pose_mol = Chem.Mol(spec.mol)
                pose_mol.RemoveAllConformers()
                conf = Chem.Conformer(len(syms))
                for i, (x, y, z) in enumerate(xyz):
                    conf.SetAtomPosition(i, Point3D(float(x), float(y), float(z)))
                conf.Set3D(True)
                pose_mol.AddConformer(conf, assignId=True)
        return text, pose_mol

    if getattr(spec, "has_3d", False) and spec.mol is not None and spec.mol.GetNumConformers() > 0:
        src_label = Path(spec.source_path).name if spec.source_path else spec.source
        comment = (f"{spec.name} supplied 3D pose ({src_label}, "
                   f"q={spec.charge:+d} m={spec.multiplicity})")
        return _mol_to_xyz_text(spec.mol, comment), Chem.Mol(spec.mol)

    return None, None


def _ensemble_min_energy(
    work: Path,
    name: str,
    solvent: str,
    *,
    use_opt_energy: bool = False,
) -> float | None:
    """Lowest electronic energy (Eh) among converged GOAT ensemble conformers, or None."""
    ens_conf_path = work / "ensemble_conformers.csv"
    ens_desc_path = work / "ensemble" / "runs" / "descriptors.csv"
    if not ens_conf_path.exists():
        return None
    try:
        ec = pd.read_csv(ens_conf_path)
    except Exception:
        return None
    if ec.empty or "parent" not in ec.columns or "conformer" not in ec.columns:
        return None

    sub = ec[ec["parent"] == name]
    if "medium" in sub.columns:
        sub = sub[sub["medium"] == solvent]
    if sub.empty:
        return None
    if "n_imaginary" in sub.columns:
        # L6: require explicit non-null n_imaginary == 0 for confirmed minima (never fillna(0)).
        confirmed = sub[sub["n_imaginary"].notna() & (sub["n_imaginary"] == 0)]
        if not confirmed.empty:
            sub = confirmed
        elif not sub["n_imaginary"].notna().any():
            warn(f"{name}/{solvent}: ensemble conformers lack frequency data (n_imaginary is NaN); "
                 "using unconfirmed conformer energies for ensemble strain comparison")
        else:
            warn(f"{name}/{solvent}: no confirmed frequency minimum (n_imaginary == 0) in ensemble; "
                 "falling back to lowest-energy conformer")
    cnames = [str(c) for c in sub["conformer"].dropna().tolist()]
    if not cnames:
        return None

    if use_opt_energy:
        vals = []
        sub_work = work / "ensemble" / "runs"
        for cname in cnames:
            opt_out = sub_work / cname / solvent / f"{cname}_{solvent}_opt.out"
            if opt_out.exists() and parsers.terminated_normally(opt_out):
                e = parsers.final_energy(opt_out)
                if e is not None:
                    vals.append(float(e))
        return min(vals) if vals else None

    if not ens_desc_path.exists():
        return None
    try:
        ed = pd.read_csv(ens_desc_path)
    except Exception:
        return None
    if ed.empty or "molecule" not in ed.columns or "E_sp_Eh" not in ed.columns:
        return None
    hit = ed[ed["molecule"].isin(cnames)]
    if "medium" in hit.columns:
        hit = hit[hit["medium"] == solvent]
    vals = hit["E_sp_Eh"].dropna()
    return float(vals.min()) if not vals.empty else None


def merge_into_descriptors(work: Path, strain_df: pd.DataFrame) -> None:
    """Merge key pose-strain columns into ``<work>/descriptors.csv`` if present."""
    desc_path = work / "descriptors.csv"
    if strain_df is None or strain_df.empty or not desc_path.exists():
        return
    try:
        dd = pd.read_csv(desc_path)
    except Exception:
        return
    if dd.empty or "molecule" not in dd.columns or "medium" not in dd.columns:
        return

    cols = ["pose_strain_kcal", "pose_strain_vs_ensemble_kcal",
            "pose_heavy_rmsd_A", "pose_strain_class"]
    keep_cols = [c for c in cols if c in strain_df.columns
                 and (c != "pose_strain_vs_ensemble_kcal" or strain_df[c].notna().any())]
    if not keep_cols:
        return
    drop_existing = [c for c in cols if c in dd.columns]
    if drop_existing:
        dd = dd.drop(columns=drop_existing)
    merged = dd.merge(
        strain_df[["molecule", "medium", *keep_cols]].drop_duplicates(["molecule", "medium"]),
        on=["molecule", "medium"],
        how="left",
    )
    merged.to_csv(desc_path, index=False, float_format="%.6f")


def stage(cfg: dict, specs: dict, *, failures: list[str] | None = None) -> pd.DataFrame:
    """Run bioactive / docked pose conformational strain analysis for all 3D inputs."""
    if not cfg.get("strain", {}).get("enabled", False):
        warn("strain.enabled is false - skipping bioactive pose conformational strain")
        return pd.DataFrame()

    banner("strain", "bioactive / docked pose conformational strain")
    work = Path(cfg["execution"]["work_dir"])
    solvents = list(cfg["solvation"]["solvents"])
    relax_h = bool(cfg["strain"].get("relax_hydrogens", True))
    prop_enabled = bool(cfg["property"].get("enabled", True))
    dry_run = bool(cfg["execution"].get("dry_run", False))

    h_cfg = copy.deepcopy(cfg)
    h_cfg["theory"]["run_freq"] = False

    sp_cfg = copy.deepcopy(cfg)
    sp_cfg["cubes"]["enabled"] = False
    if not prop_enabled:
        sp_cfg["property"]["functional_sp"] = ""
        sp_cfg["property"]["basis_sp"] = cfg["theory"]["basis_opt"]

    # Track eligible (name, spec, pose_mol, solvent) entries.
    entries: list[tuple[str, object, Chem.Mol | None, str]] = []
    hopt_jobs: list[tuple[Path, str]] = []
    sp_jobs_direct: list[tuple[Path, str]] = []

    use_sdf_geom = bool(cfg.get("molecules", {}).get("use_sdf_geometry", True))
    for name, spec in specs.items():
        if not use_sdf_geom and spec.source != "xyz":
            warn(f"{name}: molecules.use_sdf_geometry is false - skipping pose conformational "
                 "strain (set molecules.use_sdf_geometry: true to evaluate bioactive pose strain)")
            continue
        xyz_text, pose_mol = _supplied_pose_xyz(spec)
        if xyz_text is None:
            warn(f"{name}: no supplied 3D pose (SMILES-only or connectivity changed) - "
                 "skipping pose conformational strain")
            continue
        for solvent in solvents:
            d = work / name / solvent
            d.mkdir(parents=True, exist_ok=True)
            pose_xyz = d / f"{name}_pose_start.xyz"
            pose_xyz.write_text(xyz_text)
            entries.append((name, spec, pose_mol, solvent))

            if relax_h:
                inp = orca_io.write_input(
                    h_cfg, spec, solvent, "opt",
                    geom_xyz=pose_xyz.name,
                    basename=f"{name}_{solvent}_pose_hopt",
                    extra_blocks=["%geom\n  OptimizeHydrogens true\nend"],
                )
                hopt_jobs.append((inp, f"{name} / {solvent} / pose H-only relaxation"))
            else:
                inp = orca_io.write_input(
                    sp_cfg, spec, solvent, "sp",
                    geom_xyz=pose_xyz.name,
                    basename=f"{name}_{solvent}_pose_sp",
                )
                sp_jobs_direct.append((inp, f"{name} / {solvent} / pose single point"))

    if not entries:
        warn("strain: no molecules with supplied 3D poses to evaluate")
        return pd.DataFrame()

    all_res = []
    if relax_h and hopt_jobs:
        step(f"Stage A: relaxing hydrogens only (heavy atoms frozen) for {len(hopt_jobs)} pose(s)")
        all_res += runner.run_many(h_cfg, hopt_jobs)

    if dry_run:
        if not relax_h and sp_jobs_direct:
            all_res += runner.run_many(sp_cfg, sp_jobs_direct)
        runner.write_manifest(cfg, all_res, "strain")
        ok("strain dry run complete - pose inputs written")
        return pd.DataFrame()

    # Stage B: single point at the property level (when property.enabled, or when relax_h=False).
    need_sp = prop_enabled or (not relax_h)
    hopt_status: dict[tuple[str, str], str] = {}
    sp_jobs: list[tuple[Path, str]] = []
    if relax_h:
        for name, spec, _pose_mol, solvent in entries:
            d = work / name / solvent
            hout = d / f"{name}_{solvent}_pose_hopt.out"
            hxyz = d / f"{name}_{solvent}_pose_hopt.xyz"
            if not (hout.exists() and parsers.terminated_normally(hout)):
                hopt_status[(name, solvent)] = "pose H-opt failed"
                warn(f"{name}/{solvent}: pose H-only relaxation did not terminate normally - skipping pose SP")
                continue
            if parsers.convergence_failed(hout):
                hopt_status[(name, solvent)] = "pose H-opt did not converge"
                warn(f"{name}/{solvent}: pose H-only relaxation did not converge - skipping pose SP")
                continue
            if not hxyz.exists():
                hopt_status[(name, solvent)] = "pose H-opt geometry missing"
                warn(f"{name}/{solvent}: {hxyz.name} missing after H-only relaxation - skipping pose SP")
                continue
            hopt_status[(name, solvent)] = "ok"
            if need_sp:
                inp = orca_io.write_input(
                    sp_cfg, spec, solvent, "sp",
                    geom_xyz=hxyz.name,
                    basename=f"{name}_{solvent}_pose_sp",
                )
                sp_jobs.append((inp, f"{name} / {solvent} / pose property single point"))
    else:
        sp_jobs = sp_jobs_direct

    if need_sp and sp_jobs:
        step(f"Stage B: evaluating pose single-point energy for {len(sp_jobs)} pose(s)")
        all_res += runner.run_many(sp_cfg, sp_jobs)

    runner.write_manifest(cfg, all_res, "strain")

    # Assemble pose_strain.csv
    nan = float("nan")
    rows = []
    for name, _spec, pose_mol, solvent in entries:
        d = work / name / solvent
        ref_out = d / f"{name}_{solvent}_{'sp' if prop_enabled else 'opt'}.out"
        opt_out = d / f"{name}_{solvent}_opt.out"

        status = "ok"
        e_pose: float | None = None
        if relax_h and hopt_status.get((name, solvent)) != "ok":
            status = hopt_status.get((name, solvent), "pose H-opt failed")
        elif need_sp:
            pose_sp_out = d / f"{name}_{solvent}_pose_sp.out"
            if not (pose_sp_out.exists() and parsers.terminated_normally(pose_sp_out)):
                status = "pose SP failed"
                warn(f"{name}/{solvent}: pose single point did not terminate normally")
            else:
                e_pose = parsers.final_energy(pose_sp_out)
                if e_pose is None:
                    status = "pose SP energy missing"
        else:
            # relax_h=True and property.enabled=False: compare E_pose_hopt directly at opt level.
            hout = d / f"{name}_{solvent}_pose_hopt.out"
            e_pose = parsers.final_energy(hout) if hout.exists() else None
            if e_pose is None:
                status = "pose H-opt energy missing"

        e_ref: float | None = None
        if ref_out.exists() and parsers.terminated_normally(ref_out):
            e_ref = parsers.final_energy(ref_out)
        if e_ref is None and status == "ok":
            status = "reference energy missing"
            warn(f"{name}/{solvent}: reference output {ref_out.name} missing or incomplete")

        # Heavy-atom RMSD between supplied pose and unconstrained optimized geometry.
        geom_src = ref_out if (ref_out.exists() and parsers.terminated_normally(ref_out)) else opt_out
        syms_opt, xyz_opt = parsers.geometry(geom_src) if geom_src.exists() else ([], [])
        rmsd = heavy_atom_rmsd(pose_mol, syms_opt, xyz_opt)
        if pd.isna(rmsd) and pose_mol is None and _spec.source == "xyz":
            warn(f"{name}/{solvent}: heavy-atom RMSD unavailable (supplied .xyz atom count or "
                 "element order does not match the companion SMILES)")

        strain_kcal = nan
        strain_class = ""
        if status == "ok" and e_pose is not None and e_ref is not None:
            strain_kcal = (e_pose - e_ref) * HARTREE_TO_KCAL
            strain_class = triage_label(strain_kcal)
            if strain_kcal < 0.0:
                warn(f"{name}/{solvent}: negative pose strain ({strain_kcal:+.2f} kcal/mol) - "
                     "the supplied pose sits lower in energy than the unconstrained opt minimum; "
                     "enable ensemble.enabled: true to search lower-energy solution conformers")

        # L7: compute pose_strain_vs_ensemble_kcal whenever both e_pose and e_ens are valid,
        # independent of whether the monomer reference succeeded.
        e_ens = _ensemble_min_energy(work, name, solvent, use_opt_energy=not prop_enabled)
        strain_ens = ((e_pose - e_ens) * HARTREE_TO_KCAL
                      if (e_pose is not None and e_ens is not None)
                      else nan)

        row = {
            "molecule": name,
            "medium": solvent,
            "relax_hydrogens": relax_h,
            "energy_level": "sp" if prop_enabled else "opt",
            "E_pose_Eh": nan if e_pose is None else e_pose,
            "E_ref_Eh": nan if e_ref is None else e_ref,
            "pose_strain_kcal": strain_kcal,
            "E_ens_min_Eh": nan if e_ens is None else e_ens,
            "pose_strain_vs_ensemble_kcal": strain_ens,
            "pose_heavy_rmsd_A": rmsd,
            "pose_strain_class": strain_class,
            "status": status,
        }
        rows.append(row)
        if status == "ok":
            extra = f", vs ensemble {strain_ens:+.2f} kcal/mol" if not pd.isna(strain_ens) else ""
            rmsd_s = f"{rmsd:.3f} A" if not pd.isna(rmsd) else "n/a"
            ok(f"{name}/{solvent}: pose strain {strain_kcal:+.2f} kcal/mol ({strain_class}), "
               f"heavy-atom RMSD {rmsd_s}{extra}")
        else:
            bad(f"{name}/{solvent}: pose strain unavailable ({status})")
            if failures is not None:
                failures.append(f"{name}/{solvent}: pose strain failed ({status})")

    df = pd.DataFrame(rows)
    out = work / "pose_strain.csv"
    df.to_csv(out, index=False, float_format="%.6f")
    merge_into_descriptors(work, df)
    ok(f"pose conformational strain ({len(df)} rows) -> {out}")
    return df
