"""NMR chemical shifts from GIAO shieldings, referenced to a computed standard.

For every molecule (and, when the conformer ensemble exists, every weighted conformer) one GIAO
single point gives the isotropic shielding sigma of each requested nucleus.  The same calculation on
the reference compound (tetramethylsilane by default) defines zero:  delta = sigma_ref - sigma.

Protons that are equivalent by connectivity are one environment (fast exchange assumed), so the three
protons of a methyl group, or the two of a symmetric CH2, give a single line.  There is no spin-spin
coupling in this model: an environment is one line.  OH, NH and SH protons are flagged, because an
implicit solvent cannot describe the hydrogen bonding that sets their shifts.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

REFERENCE_NAME = "TMS_ref"


# ------------------------------------------------------------------------------- environments
def environments(mol, element: str = "H") -> list:
    """Groups of atoms of ``element`` that are equivalent by connectivity, in order of first atom."""
    from rdkit import Chem
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    groups: dict = {}
    for a in mol.GetAtoms():
        if a.GetSymbol() == element:
            groups.setdefault(ranks[a.GetIdx()], []).append(a.GetIdx())
    out = []
    for atoms in sorted(groups.values(), key=lambda g: g[0]):
        exch = element == "H" and any(
            nb.GetSymbol() in ("N", "O", "S") for i in atoms for nb in mol.GetAtomWithIdx(i).GetNeighbors())
        out.append({"atoms": atoms, "n": len(atoms), "exchangeable": bool(exch)})
    return out


def average_shieldings(per_conformer: list, weights) -> dict:
    """Weighted mean sigma per atom index over conformers; ``per_conformer`` is a list of
    {index: sigma} dicts and ``weights`` the matching Boltzmann weights (renormalized here)."""
    w = np.asarray(weights, float)
    w = w / w.sum()
    keys = set(per_conformer[0])
    for d in per_conformer[1:]:
        keys &= set(d)
    return {k: float(sum(wi * d[k] for wi, d in zip(w, per_conformer))) for k in sorted(keys)}


def reference_shielding(rows: list, element: str) -> float:
    """Mean isotropic shielding of ``element`` in the reference compound."""
    v = [r["sigma"] for r in rows if r["element"] == element]
    if not v:
        raise ValueError(f"the reference calculation has no {element} shieldings")
    return float(np.mean(v))


def shift_tables(mol, sigma: dict, ref: dict, name: str, medium: str, source: str):
    """(per-atom table, per-environment table) with shifts delta = sigma_ref - sigma."""
    atoms, envs = [], []
    for el in sorted(ref):
        for k, env in enumerate(environments(mol, el), 1):
            have = [i for i in env["atoms"] if i in sigma]
            if not have:
                continue
            eid = f"{el}{k}"
            for i in have:
                atoms.append({"molecule": name, "medium": medium, "atom_index_0based": i,
                              "element": el, "environment": eid, "exchangeable": env["exchangeable"],
                              "sigma_ppm": sigma[i], "shift_ppm": ref[el] - sigma[i], "source": source})
            envs.append({"molecule": name, "medium": medium, "environment": eid, "element": el,
                         "n_atoms": len(have), "exchangeable": env["exchangeable"],
                         "shift_ppm": float(np.mean([ref[el] - sigma[i] for i in have])),
                         "atoms_0based": " ".join(str(i) for i in have), "source": source})
    return pd.DataFrame(atoms), pd.DataFrame(envs)


# ---------------------------------------------------------------------------------- the jobs
def _run_nmr_jobs(cfg: dict, specs: dict, label: str) -> dict:
    """GIAO single points at the optimized geometry of each spec; {(name, solvent): rows}."""
    from . import orca_io, parsers, runner
    from .theme import warn
    work = Path(cfg["execution"]["work_dir"])
    jobs = []
    for name, spec in specs.items():
        for solvent in cfg["solvation"]["solvents"]:
            optxyz = work / name / solvent / f"{name}_{solvent}_opt.xyz"
            if not optxyz.exists():
                warn(f"{name}/{solvent}: optimized geometry missing - skipped for NMR")
                continue
            inp = orca_io.write_input(cfg, spec, solvent, "nmr", geom_xyz=optxyz.name)
            jobs.append((inp, f"{name} / {solvent} / {label}"))
    res = runner.run_many(cfg, jobs)
    for r in res:
        if not r.get("ok"):
            warn(f"{r.get('label') or r.get('input')}: NMR job failed - {r.get('error', 'see its output')}")
    runner.write_manifest(cfg, res, "nmr")
    out = {}
    for name in specs:
        for solvent in cfg["solvation"]["solvents"]:
            f = work / name / solvent / f"{name}_{solvent}_nmr.out"
            if f.exists() and parsers.terminated_normally(f):
                rows = parsers.shieldings(f)
                if rows:
                    out[(name, solvent)] = rows
    return out


def reference_rows(cfg: dict) -> dict:
    """{solvent: shielding rows of the reference compound}, optimizing it first at the main level."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from . import molecules as M
    from . import orca_io, parsers, runner
    from .theme import warn
    work = Path(cfg["execution"]["work_dir"])
    smi = str(cfg["nmr"]["reference_smiles"])
    mol = Chem.AddHs(Chem.MolFromSmiles(smi))
    AllChem.EmbedMolecule(mol, randomSeed=int(cfg["conformers"]["random_seed"]))
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    spec = M.MoleculeSpec(REFERENCE_NAME, mol, Chem.GetFormalCharge(mol), 1, "smiles", smiles=smi,
                          has_3d=True)
    start = work / REFERENCE_NAME / f"{REFERENCE_NAME}_start.xyz"
    start.parent.mkdir(parents=True, exist_ok=True)
    start.write_text(Chem.MolToXYZBlock(mol))
    jobs = [(orca_io.write_input(cfg, spec, s, "opt"), f"reference {smi} / {s} / optimization")
            for s in cfg["solvation"]["solvents"]]
    runner.run_many(cfg, jobs)
    for s in cfg["solvation"]["solvents"]:
        out = work / REFERENCE_NAME / s / f"{REFERENCE_NAME}_{s}_opt.out"
        if out.exists() and parsers.imaginary_modes(out, float(cfg["theory"]["imaginary_cutoff"])):
            warn(f"the reference compound has an imaginary mode in {s}; its shielding is that of a saddle point")
    found = _run_nmr_jobs(cfg, {REFERENCE_NAME: spec}, "reference shielding")
    return {s: found[(REFERENCE_NAME, s)] for s in cfg["solvation"]["solvents"]
            if (REFERENCE_NAME, s) in found}


def stage(cfg: dict, specs: dict):
    """Run the NMR stage; returns (atoms table, environments table) or None."""
    from . import config as C
    from . import molecules as M
    from .theme import banner, bad, ok, step, warn

    if not cfg["nmr"]["enabled"]:
        warn("nmr.enabled is false - skipping the NMR shieldings")
        return None
    elements = [e.strip() for e in str(cfg["nmr"]["nuclei"]).split(",")]
    banner("nmr", f"GIAO shieldings of {', '.join(elements)} referenced to {cfg['nmr']['reference_smiles']}")
    work = Path(cfg["execution"]["work_dir"])

    refs = reference_rows(cfg)
    if cfg["execution"]["dry_run"]:
        return None
    if not refs:
        bad("the reference calculation did not finish - no shifts can be computed")
        return None
    own = _run_nmr_jobs(cfg, specs, "GIAO shieldings")

    # conformer ensemble: shieldings for every weighted conformer
    ens = {}
    ens_csv = work / "ensemble_conformers.csv"
    if cfg["nmr"]["use_ensemble"] and ens_csv.exists() and (work / "ensemble" / "config.yaml").exists():
        sub = C.load(str(work / "ensemble" / "config.yaml"))
        sub_specs = M.load_molecules(sub)
        conf = pd.read_csv(ens_csv)
        conf = conf[(conf["used"].astype(bool)) & (conf["weight"] > 0)]
        want = {c: s for c, s in sub_specs.items() if c in set(conf["conformer"])}
        if want:
            step(f"NMR for {len(want)} weighted conformers from the ensemble")
            got = _run_nmr_jobs(sub, want, "GIAO shieldings (conformer)")
            for parent, g in conf.groupby("parent"):
                for solvent in cfg["solvation"]["solvents"]:
                    rows, w = [], []
                    for r in g.itertuples():
                        if (r.conformer, solvent) in got:
                            rows.append({x["index"]: x["sigma"] for x in got[(r.conformer, solvent)]})
                            w.append(r.weight)
                    if rows and len(rows) < len(g):
                        warn(f"{parent}/{solvent}: {len(rows)} of {len(g)} conformers finished; "
                             "weights renormalized over those")
                    if rows:
                        ens[(parent, solvent)] = (rows, w)

    atoms, envs = [], []
    for name, spec in specs.items():
        for solvent in cfg["solvation"]["solvents"]:
            if solvent not in refs:
                continue
            ref = {el: reference_shielding(refs[solvent], el) for el in elements}
            if (name, solvent) in ens:
                rows, w = ens[(name, solvent)]
                sigma, source = average_shieldings(rows, w), f"Boltzmann average over {len(rows)} conformers"
            elif (name, solvent) in own:
                sigma, source = {r["index"]: r["sigma"] for r in own[(name, solvent)]}, "single optimized structure"
            else:
                continue
            a, e = shift_tables(spec.mol, sigma, ref, name, solvent, source)
            atoms.append(a)
            envs.append(e)
    if not atoms:
        bad("no NMR results")
        return None
    atoms_df, envs_df = pd.concat(atoms, ignore_index=True), pd.concat(envs, ignore_index=True)
    atoms_df.to_csv(work / "nmr_shieldings.csv", index=False, float_format="%.4f")
    envs_df.to_csv(work / "nmr_environments.csv", index=False, float_format="%.4f")
    ok(f"{len(envs_df)} environments -> nmr_shieldings.csv, nmr_environments.csv")
    return atoms_df, envs_df
