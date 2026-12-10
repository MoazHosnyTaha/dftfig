"""Explicit microsolvation for NMR: the cluster-continuum model.

An implicit solvent has no hydrogen bonds, so the shift of an OH, NH or COOH proton -
set mostly by the hydrogen bond it donates - is not described by it. The cluster-continuum
model adds a few explicit solvent molecules around the solute and keeps the continuum
outside them:

  1. ORCA's SOLVATOR places nmr.explicit_solvent explicit molecules of the run's solvent
     around the optimized solute (GFN2-xTB with ALPB, stochastic placement).
  2. The cluster is re-optimized at the main optimization level in the continuum (no
     frequencies: a loose cluster has soft modes that say nothing about the solute).
  3. GIAO shieldings are computed for the cluster at the NMR level; only the solute's atoms
     are kept, referenced to the same TMS as the implicit-only shifts.

Results go to nmr_shieldings_microsolv.csv and nmr_environments_microsolv.csv beside the
implicit-only tables, so the two can be compared row by row; nothing in the main tables
changes. The placement is stochastic and a single cluster is one sample of the solvent
shell - report it as such, or average several (a different conformers.random_seed).
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

SUFFIX = "microsolv"
#: ALPB solvent names for the continuum solvents dftfig offers (SOLVATOR needs ALPB).
ALPB_NAME = {
    "water": "water", "methanol": "methanol", "chloroform": "chloroform", "dmso": "dmso",
    "acetonitrile": "acetonitrile", "toluene": "toluene", "thf": "tetrahydrofuran", "ethanol": "ethanol",
    "acetone": "acetone", "dcm": "dichloromethane", "diethyl_ether": "diethylether",
    "hexane": "n-hexane", "benzene": "benzene", "dioxane": "dioxane",
}


def solvator_input(name: str, xyz_name: str, charge: int, mult: int, solvent: str,
                   n_solvent: int, nprocs: int) -> str:
    """Text of the SOLVATOR input (ORCA 6: GFN2-xTB + ALPB, stochastic placement)."""
    alpb = ALPB_NAME[solvent]
    lines = [f"! XTB ALPB({alpb})"]
    if nprocs > 1:
        lines.append(f"%pal nprocs {nprocs} end")
    lines += ["%SOLVATOR", f"  NSOLV {int(n_solvent)}", "  CLUSTERMODE STOCHASTIC", "END",
              f"* xyzfile {charge} {mult} {xyz_name}", ""]
    return "\n".join(lines)


def cluster_spec(spec, symbols: list[str], name: str):
    """A MoleculeSpec for the cluster: atoms only (no bonds), same charge and spin."""
    from rdkit import Chem

    from .molecules import MoleculeSpec
    rw = Chem.RWMol()
    for s in symbols:
        rw.AddAtom(Chem.Atom(s))
    mol = rw.GetMol()
    return MoleculeSpec(name=name, mol=mol, charge=spec.charge, multiplicity=spec.multiplicity,
                        source="xyz", has_3d=True)


def solute_matches(solute_symbols: list[str], cluster_symbols: list[str]) -> bool:
    """SOLVATOR keeps the solute's atoms first and in order; check before trusting indices."""
    return cluster_symbols[:len(solute_symbols)] == solute_symbols


def run(cfg: dict, specs: dict, refs: dict, element_refs) -> tuple | None:
    """Cluster-continuum shieldings for every closed-shell molecule in every non-gas solvent.

    `element_refs(solvent)` returns {element: reference shielding} for that solvent.
    Returns (atoms table, environments table) or None when nothing finished.
    """
    import copy

    from . import nmr as N
    from . import orca_io, runner
    from .geom import read_xyz
    from .theme import banner, ok, warn

    n_solv = int(cfg["nmr"].get("explicit_solvent") or 0)
    if n_solv <= 0:
        return None
    banner("nmr microsolvation", f"{n_solv} explicit solvent molecules (SOLVATOR) + continuum")
    work = Path(cfg["execution"]["work_dir"])
    nprocs = int(cfg["execution"]["nprocs"])

    # 1. SOLVATOR ---------------------------------------------------------------------
    placed = {}
    jobs = []
    for name, spec in specs.items():
        if spec.multiplicity != 1:
            continue
        for solvent in cfg["solvation"]["solvents"]:
            if solvent == "gas" or solvent not in ALPB_NAME:
                if solvent != "gas":
                    warn(f"{name}/{solvent}: no ALPB solvent for SOLVATOR - microsolvation skipped")
                continue
            opt_xyz = work / name / solvent / f"{name}_{solvent}_opt.xyz"
            if not opt_xyz.exists():
                warn(f"{name}/{solvent}: optimized geometry missing - microsolvation skipped")
                continue
            d = work / name / solvent / SUFFIX
            d.mkdir(parents=True, exist_ok=True)
            (d / opt_xyz.name).write_text(opt_xyz.read_text())
            inp = d / f"{name}_{solvent}_solvator.inp"
            inp.write_text(solvator_input(name, opt_xyz.name, spec.charge, spec.multiplicity,
                                          solvent, n_solv, nprocs))
            jobs.append((inp, f"{name} / {solvent} / SOLVATOR ({n_solv} solvent)"))
            placed[(name, solvent)] = d / f"{name}_{solvent}_solvator.solvator.xyz"
    runner.run_many(cfg, jobs)
    if cfg["execution"].get("dry_run"):
        return None

    # 2. cluster optimization in the continuum, no frequencies ----------------------------
    c_opt = copy.deepcopy(cfg)
    c_opt["theory"]["run_freq"] = False
    clusters, opt_jobs = {}, []
    for (name, solvent), xyz in placed.items():
        if not xyz.exists():
            warn(f"{name}/{solvent}: SOLVATOR wrote no {xyz.name} - see its output")
            continue
        syms, _ = read_xyz(xyz)
        solute_syms = [a.GetSymbol() for a in specs[name].mol.GetAtoms()]
        if not solute_matches(solute_syms, syms):
            warn(f"{name}/{solvent}: cluster does not start with the solute's atoms - skipped")
            continue
        cname = f"{name}_{SUFFIX}"
        cspec = cluster_spec(specs[name], syms, cname)
        cdir = work / cname / solvent
        cdir.mkdir(parents=True, exist_ok=True)
        (cdir / f"{cname}_start.xyz").write_text(xyz.read_text())
        (work / cname / f"{cname}_start.xyz").write_text(xyz.read_text())
        opt_jobs.append((orca_io.write_input(c_opt, cspec, solvent, "opt"),
                         f"{name} / {solvent} / cluster optimization"))
        clusters[(name, solvent)] = (cspec, len(solute_syms), len(syms))
    runner.run_many(c_opt, opt_jobs)

    # 3. GIAO on the clusters --------------------------------------------------------------
    got = N._run_nmr_jobs(cfg, {cs.name: cs for cs, _, _ in clusters.values()},
                          "GIAO shieldings (cluster)", manifest_tag="nmr_microsolv")
    atoms, envs = [], []
    for (name, solvent), (cspec, n_solute, n_total) in clusters.items():
        rows = got.get((cspec.name, solvent))
        if not rows:
            continue
        ref = element_refs(solvent)
        if not ref:
            continue
        sigma = {r["index"]: r["sigma"] for r in rows if r["index"] < n_solute}
        n_added = (n_total - n_solute)
        source = f"cluster-continuum ({n_solv} explicit {solvent} requested, {n_added} atoms added)"
        a, e = N.shift_tables(specs[name].mol, sigma, ref, name, solvent, source)
        atoms.append(a)
        envs.append(e)
    if not atoms:
        warn("microsolvation: no cluster NMR finished")
        return None
    atoms_df, envs_df = pd.concat(atoms, ignore_index=True), pd.concat(envs, ignore_index=True)
    atoms_df.to_csv(work / f"nmr_shieldings_{SUFFIX}.csv", index=False, float_format="%.4f")
    envs_df.to_csv(work / f"nmr_environments_{SUFFIX}.csv", index=False, float_format="%.4f")
    ok(f"{len(envs_df)} environments -> nmr_environments_{SUFFIX}.csv (cluster-continuum)")
    return atoms_df, envs_df
