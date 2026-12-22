"""Explicit microsolvation for NMR: the cluster-continuum model.

An implicit solvent has no hydrogen bonds, so the shift of an OH, NH or COOH proton -
set mostly by the hydrogen bond it donates - is not described by it. The cluster-continuum
model adds a few explicit solvent molecules around the solute and keeps the continuum
outside them:

  1. ORCA's SOLVATOR places nmr.explicit_solvent explicit molecules of the run's solvent
     around the optimized solute (GFN2-xTB with ALPB, stochastic placement).
  2. The cluster is pre-relaxed with GFN2-xTB/ALPB (nmr.cluster_xtb_preopt), and its xTB
     Hessian seeds a re-optimization at the main optimization level in the continuum (no
     frequencies: a loose cluster has soft modes that say nothing about the solute). A
     rerun continues an unfinished optimization (step limit or interrupted) from its last
     geometry and updated Hessian. Only a cluster whose optimization converged goes on to
     NMR; cluster_opt_microsolv.csv says which did.
  3. GIAO shieldings are computed for the cluster at the NMR level; only the solute's atoms
     are kept, referenced to the same TMS as the implicit-only shifts.

Results go to nmr_shieldings_microsolv.csv and nmr_environments_microsolv.csv beside the
implicit-only tables, so the two can be compared row by row; nothing in the main tables
changes. The placement is stochastic and a single cluster is one sample of the solvent
shell - report it as such, or average several (a different conformers.random_seed).
"""
from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd

SUFFIX = "microsolv"
SOLUTE_SHA_MARK = "# dftfig: solute_sha256 "
#: ALPB solvent names for the continuum solvents dftfig offers (SOLVATOR needs ALPB).
ALPB_NAME = {
    "water": "water", "methanol": "methanol", "chloroform": "chloroform", "dmso": "dmso",
    "acetonitrile": "acetonitrile", "toluene": "toluene", "thf": "tetrahydrofuran", "ethanol": "ethanol",
    "acetone": "acetone", "dcm": "dichloromethane", "diethyl_ether": "diethylether",
    "hexane": "n-hexane", "benzene": "benzene", "dioxane": "dioxane",
}


def solute_digest(xyz_text: str) -> str:
    """Short SHA-256 of normalized XYZ content so line endings do not thrash cache."""
    norm = "\n".join(line.strip() for line in xyz_text.splitlines() if line.strip())
    return hashlib.sha256(norm.encode("utf-8")).hexdigest()[:16]


def solvator_input(name: str, xyz_name: str, charge: int, mult: int, solvent: str,
                   n_solvent: int, nprocs: int, random: bool = False,
                   solute_sha256: str | None = None) -> str:
    """Text of the SOLVATOR input (ORCA 6: GFN2-xTB + ALPB, stochastic placement)."""
    alpb = ALPB_NAME[solvent]
    lines = [f"! XTB ALPB({alpb})"]
    if solute_sha256:
        lines.append(f"{SOLUTE_SHA_MARK}{solute_sha256}")
    if nprocs > 1:
        lines.append(f"%pal nprocs {nprocs} end")
    lines += ["%SOLVATOR", f"  NSOLV {int(n_solvent)}", "  CLUSTERMODE STOCHASTIC"]
    if random:                  # ORCA's default is a fixed seed: the same cluster every time
        lines.append("  RANDOMSOLV TRUE")
    lines += ["END", f"* xyzfile {charge} {mult} {xyz_name}", ""]
    return "\n".join(lines)


def xtb_preopt_input(xyz_name: str, charge: int, mult: int, solvent: str, nprocs: int) -> str:
    """GFN2-xTB/ALPB optimization of a cluster plus its numerical xTB Hessian.

    The DFT cluster optimization starts from the relaxed geometry and reads the Hessian
    (%geom InHess Read), which is what lets a floppy hydrogen-bonded cluster converge.
    """
    alpb = ALPB_NAME[solvent]
    lines = [f"! XTB ALPB({alpb}) Opt NumFreq"]
    if nprocs > 1:
        lines.append(f"%pal nprocs {nprocs} end")
    lines += ["%geom", "  MaxIter 500", "end", f"* xyzfile {charge} {mult} {xyz_name}", ""]
    return "\n".join(lines)


def cluster_opt_status(out) -> dict:
    """{'cycles', 'converged', 'state'} of one cluster optimization output."""
    import re

    from . import parsers
    out = Path(out)
    if not out.exists():
        return {"cycles": 0, "converged": False, "state": "missing"}
    txt = out.read_text(errors="replace")
    cycles = len(re.findall(r"GEOMETRY OPTIMIZATION CYCLE", txt))
    if not parsers.terminated_normally(out):
        return {"cycles": cycles, "converged": False, "state": "failed"}
    if parsers.convergence_failed(out):
        return {"cycles": cycles, "converged": False, "state": "not converged (step limit)"}
    if "HURRAY" not in txt:
        return {"cycles": cycles, "converged": False, "state": "no convergence message"}
    return {"cycles": cycles, "converged": True, "state": "converged"}


def restart_files(cdir: Path, stem: str, symbols: list[str]) -> tuple[str, str | None] | None:
    """Save an unfinished optimization's progress under names the rerun does not overwrite.

    Copies the last geometry (*_opt.xyz) and, if ORCA wrote one, the updated Hessian
    (*_opt.carthess). Returns the names of the copies, or None when there is no complete last
    geometry of this cluster. The original Hessian stays in place: ORCA may open
    <jobname>.carthess itself, so it has to agree with the copy named in the input.
    """
    from .geom import read_xyz
    last = cdir / f"{stem}_opt.xyz"
    try:
        if read_xyz(last)[0] != symbols:
            return None
    except (OSError, IndexError, ValueError):
        return None
    geom = cdir / f"{stem}_restart.xyz"
    geom.write_bytes(last.read_bytes())
    hess = cdir / f"{stem}_opt.carthess"
    if not hess.exists():
        return geom.name, None
    saved = cdir / f"{stem}_restart.carthess"
    saved.write_bytes(hess.read_bytes())
    return geom.name, saved.name


def set_aside_old_solute(d: Path, name: str, solvent: str, opt_xyz_name: str,
                         new_xyz: str, dry_run: bool = False) -> bool:
    """Invalidate a cached SOLVATOR run when the solute geometry has changed.

    Compares against the solute geometry previously staged in ``d`` before overwriting it,
    so existing v1.1.0 benchmark directories are reused untouched when the solute is
    unchanged and recomputed cleanly when the solute geometry changes.
    """
    prev = d / opt_xyz_name
    if not prev.exists() or solute_digest(prev.read_text(errors="replace")) == solute_digest(new_xyz):
        return False
    if dry_run:
        return True
    stem = f"{name}_{solvent}_solvator"
    out = d / f"{stem}.out"
    if out.exists():
        out.replace(d / f"{stem}.stale.out")
    placed_xyz = d / f"{stem}.solvator.xyz"
    if placed_xyz.exists():
        placed_xyz.replace(d / f"{stem}.solvator.stale.xyz")
    return True


def set_aside_old_cluster(cdir: Path, cname: str, solvent: str, new_xyz: str) -> None:
    """Keep results computed for an earlier cluster from being reused or continued.

    SOLVATOR places a different cluster when its settings or the solute geometry change. The
    jobs that follow read it from a file, so their inputs look unchanged: rename their
    outputs to *.stale.out, which makes each of them run again.
    """
    start = cdir / f"{cname}_start.xyz"
    if not start.exists() or start.read_text() == new_xyz:
        return
    stem = f"{cname}_{solvent}"
    for job in ("xtbopt", "opt", "opt.unconverged", "nmr"):
        out = cdir / f"{stem}_{job}.out"
        if out.exists():
            out.replace(cdir / f"{stem}_{job}.stale.out")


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
    from . import orca_io, parsers, runner
    from .geom import read_xyz
    from .theme import banner, ok, warn

    n_solv = int(cfg["nmr"].get("explicit_solvent") or 0)
    if n_solv <= 0:
        return None
    banner("nmr microsolvation", f"{n_solv} explicit solvent molecules (SOLVATOR) + continuum")
    work = Path(cfg["execution"]["work_dir"])
    nprocs = int(cfg["execution"]["nprocs"])

    # 1. SOLVATOR ---------------------------------------------------------------------
    dry_run = bool(cfg["execution"].get("dry_run"))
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
            new_solute = opt_xyz.read_text(encoding="utf-8", errors="replace")
            if not dry_run:
                set_aside_old_solute(d, name, solvent, opt_xyz.name, new_solute, dry_run=False)
                (d / opt_xyz.name).write_text(new_solute)
            inp = d / f"{name}_{solvent}_solvator.inp"
            inp.write_text(solvator_input(name, opt_xyz.name, spec.charge, spec.multiplicity,
                                          solvent, n_solv, nprocs,
                                          random=bool(cfg["nmr"].get("solvator_random")),
                                          solute_sha256=solute_digest(new_solute)))
            jobs.append((inp, f"{name} / {solvent} / SOLVATOR ({n_solv} solvent)"))
            placed[(name, solvent)] = d / f"{name}_{solvent}_solvator.solvator.xyz"
    runner.run_many(cfg, jobs)
    if dry_run:
        return None

    # 2. cluster optimization in the continuum, no frequencies ----------------------------
    #    2a. GFN2-xTB/ALPB pre-relaxation + xTB Hessian (nmr.cluster_xtb_preopt)
    #    2b. DFT optimization from the xTB geometry, reading the xTB Hessian; an unfinished
    #        one continues from its own last geometry and Hessian instead
    #    2c. convergence gate: an unconverged cluster is reported and gets no NMR
    c_opt = copy.deepcopy(cfg)
    c_opt["theory"]["run_freq"] = False
    preopt = bool(cfg["nmr"].get("cluster_xtb_preopt", True))
    maxiter = int(cfg["nmr"].get("cluster_opt_maxiter") or 0)
    clusters, xtb_jobs = {}, []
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
        set_aside_old_cluster(cdir, cname, solvent, xyz.read_text())
        (cdir / f"{cname}_start.xyz").write_text(xyz.read_text())
        (work / cname / f"{cname}_start.xyz").write_text(xyz.read_text())
        if preopt:
            inp = cdir / f"{cname}_{solvent}_xtbopt.inp"
            inp.write_text(xtb_preopt_input(f"{cname}_start.xyz", cspec.charge, cspec.multiplicity,
                                            solvent, nprocs))
            xtb_jobs.append((inp, f"{name} / {solvent} / cluster xTB pre-relaxation"))
        clusters[(name, solvent)] = (cspec, len(solute_syms), len(syms))
    if xtb_jobs:
        runner.run_many(cfg, xtb_jobs)

    opt_jobs, opt_of = [], {}
    for (name, solvent), (cspec, _, _) in clusters.items():
        cdir = work / cspec.name / solvent
        stem = f"{cspec.name}_{solvent}"
        out = cdir / f"{stem}_opt.out"
        # An unfinished optimization is continued, not repeated. One that stopped at the step
        # limit "terminated normally", so resume would reuse it: set its output aside. An
        # interrupted one has no end message, and the runner reruns it anyway.
        unconverged = cdir / f"{stem}_opt.unconverged.out"
        if not out.exists():
            # Set aside by an earlier run that stopped before this job started.
            unfinished = unconverged.exists()
        elif parsers.convergence_failed(out):
            out.replace(unconverged)
            warn(f"{name}/{solvent}: earlier cluster optimization did not converge - rerunning")
            unfinished = True
        else:
            unfinished = not parsers.terminated_normally(out)
        symbols = [a.GetSymbol() for a in cspec.mol.GetAtoms()]
        restart = restart_files(cdir, stem, symbols) if unfinished else None
        if restart:
            ok(f"{name}/{solvent}: cluster optimization continues from its last geometry")
        else:
            # A Hessian left by another run must not be read in place of the one named below.
            left = cdir / f"{stem}_opt.carthess"
            reused = (cfg["execution"]["resume"] and out.exists()
                      and parsers.terminated_normally(out))
            if left.exists() and not reused:
                left.replace(cdir / f"{stem}_opt.stale.carthess")
        geom, hess_name = restart or (None, None)
        blocks, geom_lines = [], []
        if preopt and not restart:
            xout, xxyz, xhess = (cdir / f"{stem}_xtbopt.{e}" for e in ("out", "xyz", "hess"))
            if xxyz.exists() and xout.exists() and parsers.terminated_normally(xout):
                if parsers.convergence_failed(xout):
                    warn(f"{name}/{solvent}: xTB pre-relaxation did not converge - "
                         "starting DFT from its last geometry")
                geom = xxyz.name
                if xhess.exists():
                    hess_name = xhess.name
            else:
                warn(f"{name}/{solvent}: xTB pre-relaxation failed - DFT starts from the SOLVATOR cluster")
        if hess_name:
            geom_lines += ["  InHess Read", f'  InHessName "{hess_name}"']
        if maxiter > 0:
            geom_lines.append(f"  MaxIter {maxiter}")
        if geom_lines:
            blocks.append("\n".join(["%geom", *geom_lines, "end"]))
        inp = orca_io.write_input(c_opt, cspec, solvent, "opt", geom_xyz=geom, extra_blocks=blocks)
        opt_jobs.append((inp, f"{name} / {solvent} / cluster optimization"))
        opt_of[str(inp)] = (name, solvent)
    res = runner.run_many(c_opt, opt_jobs)
    for r in res:
        # A cluster whose geometry was (re)computed must not keep a GIAO result from the old one.
        if not r.get("reused") and str(r.get("input")) in opt_of:
            name, solvent = opt_of[str(r.get("input"))]
            cname = f"{name}_{SUFFIX}"
            stale = work / cname / solvent / f"{cname}_{solvent}_nmr.out"
            if stale.exists() and not cfg["execution"].get("dry_run"):
                stale.rename(stale.with_name(stale.stem + ".stale.out"))

    status = []
    for (name, solvent), (cspec, _n_solute, n_total) in list(clusters.items()):
        out = work / cspec.name / solvent / f"{cspec.name}_{solvent}_opt.out"
        row = cluster_opt_status(out)
        row.update({"molecule": name, "solvent": solvent, "n_atoms": n_total,
                    "xtb_preopt": preopt})
        status.append(row)
        if not row["converged"]:
            warn(f"{name}/{solvent}: cluster optimization {row['state']} - left out of the cluster NMR")
            del clusters[(name, solvent)]
    if status:
        cols = ["molecule", "solvent", "n_atoms", "xtb_preopt", "cycles", "converged", "state"]
        pd.DataFrame(status)[cols].to_csv(work / f"cluster_opt_{SUFFIX}.csv", index=False)
        n_ok = sum(r["converged"] for r in status)
        (ok if n_ok == len(status) else warn)(
            f"{n_ok}/{len(status)} cluster optimizations converged -> cluster_opt_{SUFFIX}.csv")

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
