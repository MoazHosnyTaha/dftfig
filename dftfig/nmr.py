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

_NUCLEI_TOKEN_MAP = {
    "H": ("H",),
    "1H": ("H",),
    "C": ("C",),
    "13C": ("C",),
    "BOTH": ("H", "C"),
    "ALL": ("H", "C"),
}


def parse_nuclei(raw) -> list[str]:
    """Normalize ``nmr.nuclei`` (e.g. 'H', 'C', 'H,C', '1H', '13C', 'both', '1H+13C') to elements."""
    if raw is None:
        return ["H"]
    s = str(raw).strip()
    if not s:
        return ["H"]
    found: list[str] = []
    for tok in s.replace("+", ",").replace(";", ",").replace(" ", ",").split(","):
        tok = tok.strip().upper()
        if not tok:
            continue
        mapped = _NUCLEI_TOKEN_MAP.get(tok)
        if mapped is not None:
            for el in mapped:
                if el not in found:
                    found.append(el)
        else:
            el = tok.capitalize()
            if el not in found:
                found.append(el)
    # Keep canonical order H before C when both are requested.
    order = {"H": 0, "C": 1}
    return sorted(found, key=lambda e: (order.get(e, 99), e)) if found else ["H"]


def canonical_nuclei(raw) -> str:
    """Canonical comma-separated string for ``nmr.nuclei`` ('H', 'C', or 'H,C')."""
    return ",".join(parse_nuclei(raw))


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
def _run_nmr_jobs(
    cfg: dict,
    specs: dict,
    label: str,
    manifest_tag: str = "nmr",
    *,
    targets: list[tuple[str, str]] | None = None,
    failures: list[str] | None = None,
) -> dict:
    """GIAO single points at the optimized geometry of each spec; {(name, solvent): rows}."""
    from . import orca_io, parsers, runner
    from .theme import warn
    work = Path(cfg["execution"]["work_dir"])
    dry_run = bool(cfg.get("execution", {}).get("dry_run", False))
    target_set = set(targets) if targets is not None else None
    jobs = []
    for name, spec in list(specs.items()):
        if spec.multiplicity != 1:
            # A paramagnetic shift has contact and pseudocontact terms that a GIAO shielding
            # of the open-shell wavefunction does not give; reporting it as a 1H spectrum would
            # be wrong rather than approximate.
            warn(f"{name}: open-shell species (multiplicity {spec.multiplicity}) - NMR skipped; "
                 "paramagnetic shifts need hyperfine terms this stage does not compute")
            specs = {k: v for k, v in specs.items() if k != name}
            continue
        for solvent in cfg["solvation"]["solvents"]:
            if target_set is not None and (name, solvent) not in target_set:
                continue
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
            if failures is not None and not dry_run:
                failures.append(f"{r.get('label') or r.get('input')}: {r.get('error') or 'NMR failed'}")
    runner.write_manifest(cfg, res, manifest_tag)
    out = {}
    for name in specs:
        for solvent in cfg["solvation"]["solvents"]:
            if target_set is not None and (name, solvent) not in target_set:
                continue
            f = work / name / solvent / f"{name}_{solvent}_nmr.out"
            if f.exists() and parsers.terminated_normally(f) and not parsers.convergence_failed(f):
                rows = parsers.shieldings(f)
                if rows:
                    out[(name, solvent)] = rows
    return out


def reference_rows(cfg: dict, *, failures: list[str] | None = None) -> dict:
    """{solvent: shielding rows of the reference compound}, optimizing it first at the main level."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from . import molecules as M
    from . import orca_io, parsers, runner
    from .theme import warn
    work = Path(cfg["execution"]["work_dir"])
    smi = str(cfg["nmr"]["reference_smiles"])
    raw = Chem.MolFromSmiles(smi)
    if raw is None:
        raise ValueError(f"RDKit cannot parse nmr.reference_smiles {smi!r}")
    mol = Chem.AddHs(raw)
    seed = int(cfg["conformers"]["random_seed"])
    if AllChem.EmbedMolecule(mol, randomSeed=seed) < 0:
        if AllChem.EmbedMolecule(mol, randomSeed=seed, useRandomCoords=True) < 0:
            raise RuntimeError(f"could not generate 3D coordinates for reference {smi!r}")
    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    else:
        AllChem.UFFOptimizeMolecule(mol, maxIters=2000)
    spec = M.MoleculeSpec(REFERENCE_NAME, mol, Chem.GetFormalCharge(mol), 1, "smiles", smiles=smi,
                          has_3d=True)
    start = work / REFERENCE_NAME / f"{REFERENCE_NAME}_start.xyz"
    start.parent.mkdir(parents=True, exist_ok=True)
    start.write_text(Chem.MolToXYZBlock(mol), encoding="utf-8")
    jobs = [(orca_io.write_input(cfg, spec, s, "opt"), f"reference {smi} / {s} / optimization")
            for s in cfg["solvation"]["solvents"]]
    ref_opt_res = runner.run_many(cfg, jobs)
    if failures is not None and not cfg.get("execution", {}).get("dry_run", False):
        for r in ref_opt_res:
            if not r.get("ok"):
                failures.append(f"{r.get('label') or r.get('input')}: {r.get('error') or 'failed'}")
    for s in cfg["solvation"]["solvents"]:
        out = work / REFERENCE_NAME / s / f"{REFERENCE_NAME}_{s}_opt.out"
        if out.exists() and parsers.imaginary_modes(out, float(cfg["theory"]["imaginary_cutoff"])):
            warn(f"the reference compound has an imaginary mode in {s}; its shielding is that of a saddle point")
    found = _run_nmr_jobs(cfg, {REFERENCE_NAME: spec}, "reference shielding",
                          manifest_tag="nmr_ref", failures=failures)
    return {s: found[(REFERENCE_NAME, s)] for s in cfg["solvation"]["solvents"]
            if (REFERENCE_NAME, s) in found}


def stage(cfg: dict, specs: dict, *, failures: list[str] | None = None):
    """Run the NMR stage; returns (atoms table, environments table) or None."""
    import copy

    from . import config as C
    from . import ensemble as E
    from . import molecules as M
    from .theme import banner, bad, ok, step, warn

    if not cfg["nmr"]["enabled"]:
        warn("nmr.enabled is false - skipping the NMR shieldings")
        return None
    elements = parse_nuclei(cfg["nmr"]["nuclei"])
    banner("nmr", f"GIAO shieldings of {', '.join(elements)} referenced to {cfg['nmr']['reference_smiles']}")
    work = Path(cfg["execution"]["work_dir"])

    refs = reference_rows(cfg, failures=failures)
    if cfg["execution"]["dry_run"]:
        return None
    if not refs:
        bad("the reference calculation did not finish - no shifts can be computed")
        if failures is not None:
            failures.append("NMR reference shielding failed")
        return None
    own = _run_nmr_jobs(cfg, specs, "GIAO shieldings", manifest_tag="nmr", failures=failures)

    # conformer ensemble: shieldings for every weighted conformer
    ens = {}
    ens_csv = work / "ensemble_conformers.csv"
    if cfg["nmr"]["use_ensemble"] and ens_csv.exists() and (work / "ensemble" / "config.yaml").exists():
        sub = C.load(str(work / "ensemble" / "config.yaml"))
        # Sync NMR settings from the parent config so conformers and TMS use the exact same level.
        sub["nmr"] = copy.deepcopy(cfg["nmr"])
        sub_specs = M.load_molecules(sub)
        conf = pd.read_csv(ens_csv)
        conf = conf[(conf["used"].astype(bool)) & (conf["weight"] > 0)]
        ens_solv = E._ensemble_solvent(sub)
        want = {c: s for c, s in sub_specs.items() if c in set(conf["conformer"])}
        if want:
            step(f"NMR for {len(want)} weighted conformers from the ensemble")
            got = _run_nmr_jobs(sub, want, "GIAO shieldings (conformer)",
                                manifest_tag="nmr_ensemble", failures=failures)
            for parent, g in conf.groupby("parent"):
                for solvent in cfg["solvation"]["solvents"]:
                    g_solv = g[g["medium"] == solvent] if "medium" in g.columns else (
                        g if solvent == ens_solv else g.iloc[0:0])
                    if g_solv.empty:
                        continue
                    rows, w = [], []
                    for r in g_solv.itertuples():
                        if (r.conformer, solvent) in got:
                            rows.append({x["index"]: x["sigma"] for x in got[(r.conformer, solvent)]})
                            w.append(r.weight)
                    if rows and len(rows) < len(g_solv):
                        warn(f"{parent}/{solvent}: {len(rows)} of {len(g_solv)} conformers finished; "
                             "weights renormalized over those")
                    if rows:
                        ens[(parent, solvent)] = (rows, w)

    atoms, envs = [], []
    for name, spec in specs.items():
        for solvent in cfg["solvation"]["solvents"]:
            if solvent not in refs:
                continue
            ref = {}
            for el in elements:
                try:
                    ref[el] = reference_shielding(refs[solvent], el)
                except ValueError as exc:
                    warn(f"{name}/{solvent}: {exc} - skipping {el}")
            if not ref:
                continue
            if (name, solvent) in ens:
                rows, w = ens[(name, solvent)]
                sigma, source = average_shieldings(rows, w), f"Boltzmann average over {len(rows)} conformers"
            elif (name, solvent) in own:
                sigma, source = {r["index"]: r["sigma"] for r in own[(name, solvent)]}, "single optimized structure"
            else:
                continue
            a, e = shift_tables(spec.mol, sigma, ref, name, solvent, source)
            if not a.empty:
                atoms.append(a)
            if not e.empty:
                envs.append(e)
    if not atoms:
        bad("no NMR results")
        return None
    atoms_df = pd.concat(atoms, ignore_index=True)
    envs_df = pd.concat(envs, ignore_index=True) if envs else pd.DataFrame()
    atoms_df.to_csv(work / "nmr_shieldings.csv", index=False, float_format="%.4f")
    envs_df.to_csv(work / "nmr_environments.csv", index=False, float_format="%.4f")
    ok(f"{len(envs_df)} environments -> nmr_shieldings.csv, nmr_environments.csv")

    # Optional cluster-continuum shifts (explicit solvent shell), in separate tables.
    if int(cfg["nmr"].get("explicit_solvent") or 0) > 0:
        from . import microsolv

        def _refs(solvent):
            out = {}
            for el in elements:
                try:
                    out[el] = reference_shielding(refs[solvent], el)
                except (KeyError, ValueError):
                    pass
            return out
        microsolv.run(cfg, specs, refs, _refs, failures=failures)
    return atoms_df, envs_df
