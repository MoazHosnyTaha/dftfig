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
def _prepare_3d_for_stereotests(mol):
    """Return a copy of ``mol`` with 3D coordinates suitable for stereochemical equivalence checks."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    base = Chem.Mol(mol)
    if base.GetNumConformers() > 0 and base.GetConformer().Is3D():
        return base
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    if AllChem.EmbedMolecule(base, params) < 0:
        if AllChem.EmbedMolecule(base, randomSeed=42, useRandomCoords=True) < 0:
            return None
    return base


def _is_diastereotopic_group(base_3d, atoms: list[int]) -> bool:
    """True when topologically equivalent nuclei are diastereotopic (Mislow-Raban isotope test).

    Replacing each nucleus in turn with a heavier isotope and comparing each tagged structure's
    enantiomeric class ``{SMILES, mirror_SMILES}`` distinguishes homotopic and enantiotopic
    nuclei (identical class, identical NMR shift in achiral media) from diastereotopic nuclei
    (distinct diastereomers, genuinely inequivalent NMR shifts).
    """
    if base_3d is None or len(atoms) < 2:
        return False
    from rdkit import Chem

    classes: set[frozenset[str]] = set()
    for idx in atoms:
        z = base_3d.GetAtomWithIdx(idx).GetAtomicNum()
        iso = 2 if z == 1 else (13 if z == 6 else z * 2 + 1)

        m_orig = Chem.Mol(base_3d)
        m_orig.GetAtomWithIdx(idx).SetIsotope(iso)
        Chem.AssignStereochemistryFrom3D(m_orig)
        Chem.AssignStereochemistry(m_orig, cleanIt=True, force=True)
        s_orig = Chem.MolToSmiles(m_orig, isomericSmiles=True)

        m_mir = Chem.Mol(base_3d)
        conf = m_mir.GetConformer()
        for k in range(m_mir.GetNumAtoms()):
            p = conf.GetAtomPosition(k)
            conf.SetAtomPosition(k, (p.x, p.y, -p.z))
        m_mir.GetAtomWithIdx(idx).SetIsotope(iso)
        Chem.AssignStereochemistryFrom3D(m_mir)
        Chem.AssignStereochemistry(m_mir, cleanIt=True, force=True)
        s_mir = Chem.MolToSmiles(m_mir, isomericSmiles=True)

        classes.add(frozenset((s_orig, s_mir)))
        if len(classes) > 1:
            return True
    return False


def environments(mol, element: str = "H") -> list:
    """Groups of atoms of ``element`` that are equivalent by connectivity, in order of first atom."""
    from rdkit import Chem
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    groups: dict = {}
    for a in mol.GetAtoms():
        if a.GetSymbol() == element:
            groups.setdefault(ranks[a.GetIdx()], []).append(a.GetIdx())
    ordered = sorted(groups.values(), key=lambda g: g[0])
    needs_stereo = any(len(g) >= 2 for g in ordered)
    base_3d = _prepare_3d_for_stereotests(mol) if needs_stereo else None
    out = []
    for atoms in ordered:
        exch = element == "H" and any(
            nb.GetSymbol() in ("N", "O", "S") for i in atoms for nb in mol.GetAtomWithIdx(i).GetNeighbors())
        diast = _is_diastereotopic_group(base_3d, atoms) if len(atoms) >= 2 else False
        out.append({"atoms": atoms, "n": len(atoms), "exchangeable": bool(exch),
                    "diastereotopic": bool(diast)})
    return out


def average_shieldings(per_conformer: list, weights) -> dict:
    """Weighted mean sigma per atom index over conformers; ``per_conformer`` is a list of
    {index: sigma} dicts and ``weights`` the matching Boltzmann weights (renormalized here).

    Validates that all conformers report the same nucleus index set (L4): truncated or
    mismatched conformers are warned and excluded instead of silently shrinking integrals.
    """
    from .theme import warn

    if not per_conformer:
        return {}
    raw_w = [float(x) for x in weights]
    key_sets = [frozenset(d.keys()) for d in per_conformer]
    # Prefer the largest complete nucleus set (with highest total weight on ties).
    max_len = max(len(ks) for ks in key_sets)
    candidates = [ks for ks in set(key_sets) if len(ks) == max_len]
    target_keys = max(
        candidates,
        key=lambda ks: sum(wi for wi, k in zip(raw_w, key_sets) if k == ks),
    )

    valid_d, valid_w = [], []
    n_skipped = 0
    for d, wi, ks in zip(per_conformer, raw_w, key_sets):
        if ks != target_keys:
            n_skipped += 1
            continue
        valid_d.append(d)
        valid_w.append(wi)
    if n_skipped:
        warn(f"NMR ensemble averaging: skipped {n_skipped} conformer(s) with truncated or "
             f"mismatched nucleus index sets (expected {len(target_keys)} nuclei) instead of "
             "silently intersecting atoms")
    w = np.asarray(valid_w, float)
    w = w / w.sum()
    return {k: float(sum(wi * d[k] for wi, d in zip(w, valid_d))) for k in sorted(target_keys)}


def reference_shielding(rows: list, element: str, *, mol=None) -> float:
    """Mean isotropic shielding of ``element`` in the reference compound.

    Warns (L5) when the reference molecule contains more than one topologically inequivalent
    environment for ``element`` (or when reference shieldings span >2 ppm).
    """
    from .theme import warn

    v = [r["sigma"] for r in rows if r["element"] == element]
    if not v:
        raise ValueError(f"the reference calculation has no {element} shieldings")
    if mol is not None:
        envs = environments(mol, element)
        if len(envs) > 1:
            warn(f"NMR reference compound has {len(envs)} topologically inequivalent {element} "
                 f"environments - averaging all {len(v)} {element} nuclei may distort shifts; "
                 "prefer a single-environment reference such as TMS (C[Si](C)(C)C)")
    elif len(v) > 1 and (max(v) - min(v)) > 2.0:
        warn(f"NMR reference {element} shieldings span {max(v) - min(v):.2f} ppm across "
             f"{len(v)} nuclei - verify that nmr.reference_smiles has a single equivalent "
             f"{element} environment")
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
            diast = bool(env.get("diastereotopic", False))
            for i in have:
                atoms.append({"molecule": name, "medium": medium, "atom_index_0based": i,
                              "element": el, "environment": eid, "exchangeable": env["exchangeable"],
                              "diastereotopic": diast,
                              "sigma_ppm": sigma[i], "shift_ppm": ref[el] - sigma[i], "source": source})
            envs.append({"molecule": name, "medium": medium, "environment": eid, "element": el,
                         "n_atoms": len(have), "exchangeable": env["exchangeable"],
                         "diastereotopic": diast,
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
                    ref_el_map: dict[int, str] | None = None
                    for r in g_solv.itertuples():
                        if (r.conformer, solvent) in got:
                            c_rows = got[(r.conformer, solvent)]
                            el_map = {x["index"]: x["element"] for x in c_rows}
                            if ref_el_map is None:
                                ref_el_map = el_map
                            elif el_map != ref_el_map:
                                warn(f"{parent}/{solvent}: conformer {r.conformer} nucleus/element "
                                     "map differs from other conformers - skipped in NMR average")
                                continue
                            rows.append({x["index"]: x["sigma"] for x in c_rows})
                            w.append(r.weight)
                    if rows and len(rows) < len(g_solv):
                        warn(f"{parent}/{solvent}: {len(rows)} of {len(g_solv)} conformers finished; "
                             "weights renormalized over those")
                    if rows:
                        ens[(parent, solvent)] = (rows, w)

    from rdkit import Chem
    ref_raw = Chem.MolFromSmiles(str(cfg["nmr"]["reference_smiles"]))
    ref_mol = Chem.AddHs(ref_raw) if ref_raw is not None else None

    # Validate element maps in conformer shieldings before averaging (L4).
    atoms, envs = [], []
    for name, spec in specs.items():
        for solvent in cfg["solvation"]["solvents"]:
            if solvent not in refs:
                continue
            ref = {}
            for el in elements:
                try:
                    ref[el] = reference_shielding(refs[solvent], el, mol=ref_mol)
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
