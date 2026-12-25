"""Export exact, integer-conserved DFT partial charges for MD and docking.

Reads atomic partial charges already computed by ORCA's property single point
(RESP, CHELPG, MBIS, Hirshfeld, Loewdin, or Mulliken) together with the
optimized 3D geometry, optionally averages topologically equivalent atoms
(``Chem.CanonicalRankAtoms(mol, breakTies=False)``), enforces exact integer
net-charge conservation to 6 decimal places, and writes:

  * Tripos ``.mol2`` (pure-Python + RDKit SYBYL atom & bond typing)
  * ``.pqr`` (whitespace-delimited coordinates, conserved charges, Bondi/Cordero VdW radii)
  * Charge-tagged ``.sdf`` (``atom.dprop.PartialCharge`` + provenance SDF tags)

Zero extra ORCA jobs are required; usable both opt-in during ``dft run``
(``export.charges: true``) and retroactively via ``dft export-charges``.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit.Geometry import Point3D

from . import molecules as _M
from . import orca_io, parsers, provenance
from .radii import vdw_radius
from .theme import bad, ok, warn

VALID_FORMATS = ("mol2", "pqr", "sdf")
SUPPORTED_SCHEMES = ("RESP", "CHELPG", "MBIS", "Hirshfeld", "Loewdin", "Mulliken")
_SCHEME_CANON = {s.lower(): s for s in SUPPORTED_SCHEMES}
_FALLBACK_ORDER = ("Hirshfeld", "Loewdin", "Mulliken")

_TRANSITION_METALS = frozenset(
    set(range(21, 31)) | set(range(39, 49)) | {57} | set(range(72, 81))
)


# ------------------------------------------------------------------ charge conservation
def equivalence_groups(mol: Chem.Mol) -> list[list[int]]:
    """Topologically and resonance-equivalent atom index groups via RDKit canonical ranks.

    On a temporary copy, resonance-equivalent terminal oxygens (carboxylates, nitro groups,
    sulfonates, phosphates) and symmetric guanidinium/amidinium -NH2 groups are given
    identical bond order and formal charge so Kekule representation never breaks MD charge
    symmetry (e.g., both carboxylate oxygens in ``-COO-`` share the same charge).
    """
    tmp = Chem.RWMol(mol)
    for atom in tmp.GetAtoms():
        z = atom.GetAtomicNum()
        if z in (6, 7, 15, 16):
            term_o = [
                nb for nb in atom.GetNeighbors()
                if nb.GetAtomicNum() == 8 and nb.GetDegree() == 1
            ]
            if len(term_o) >= 2:
                for o in term_o:
                    o.SetFormalCharge(0)
                    b = tmp.GetBondBetweenAtoms(atom.GetIdx(), o.GetIdx())
                    if b is not None:
                        b.SetBondType(Chem.BondType.ONEANDAHALF)
        if z == 6:
            term_nh2 = [
                nb for nb in atom.GetNeighbors()
                if nb.GetAtomicNum() == 7
                and nb.GetDegree() == 3
                and sum(1 for x in nb.GetNeighbors() if x.GetAtomicNum() == 1) == 2
            ]
            if len(term_nh2) >= 2:
                for n_atom in term_nh2:
                    n_atom.SetFormalCharge(0)
                    b = tmp.GetBondBetweenAtoms(atom.GetIdx(), n_atom.GetIdx())
                    if b is not None:
                        b.SetBondType(Chem.BondType.ONEANDAHALF)

    ranks = list(Chem.CanonicalRankAtoms(tmp.GetMol(), breakTies=False))
    by_rank: dict[int, list[int]] = {}
    for idx, r in enumerate(ranks):
        by_rank.setdefault(int(r), []).append(idx)
    return [sorted(g) for _, g in sorted(by_rank.items(), key=lambda kv: kv[1][0])]


def _clean_zero(value: float, tol: float = 1e-12) -> float:
    """Eliminate IEEE-754 signed negative zero (``-0.0``) near zero."""
    v = float(value)
    return 0.0 if abs(v) < tol else v


def conserve_charges(
    raw: list[float],
    target_int: int,
    equiv_groups: list[list[int]] | None = None,
    decimals: int = 6,
) -> list[float]:
    """Symmetry-average (optional) and quantize charges to sum to ``target_int`` exactly.

    Guarantees ``sum(round(q * 10**decimals) for q in out) == target_int * 10**decimals``.
    When ``equiv_groups`` is provided, preserves exact bit-for-bit equality across
    equivalent atoms whenever mathematically possible (absorbing sub-micro-electron
    rounding residuals onto singleton or smallest-fitting groups first).
    """
    n = len(raw)
    if n == 0:
        return []
    vals = [float(x) for x in raw]
    if equiv_groups:
        for grp in equiv_groups:
            if len(grp) > 1:
                mean = sum(vals[i] for i in grp) / len(grp)
                for i in grp:
                    vals[i] = mean

    shift = (float(target_int) - sum(vals)) / n
    vals = [v + shift for v in vals]

    scale = 10 ** int(decimals)
    exact_ticks = [v * scale for v in vals]
    ticks = [int(round(x)) for x in exact_ticks]
    residual = int(target_int) * scale - sum(ticks)

    if residual != 0:
        step = 1 if residual > 0 else -1
        rem = abs(residual)

        if equiv_groups:
            # Prefer adjusting whole equivalence groups (smallest first, e.g. singletons)
            # so symmetric atoms (methyl Hs, phenyl rings, carboxylates) stay identical.
            while rem > 0:
                fitting = [g for g in equiv_groups if len(g) <= rem]
                if not fitting:
                    break
                best = min(
                    fitting,
                    key=lambda g: (
                        len(g),
                        -sum((exact_ticks[i] - ticks[i]) * step for i in g) / len(g),
                        g[0],
                    ),
                )
                for i in best:
                    ticks[i] += step
                rem -= len(best)

        # Fallback when rem < min group size (e.g., 3 identical atoms summing to +1):
        # absorb remaining +-10^-d ticks on the atoms with largest rounding error.
        while rem > 0:
            order = sorted(
                range(n),
                key=lambda i: (-((exact_ticks[i] - ticks[i]) * step), i),
            )
            take = min(rem, n)
            for i in order[:take]:
                ticks[i] += step
            rem -= take

    return [0.0 if t == 0 else t / scale for t in ticks]


# ------------------------------------------------------------------ SYBYL .mol2 typing
def _is_oxoanion_center(atom: Chem.Atom) -> bool:
    """Resonance-equivalent oxoanion center whose terminal oxygens take Tripos ``O.co2``.

    Covers carboxylates (R-CO2-), bicarbonates (HO-CO2-), phosphates/phosphonates
    (P(=O)([O-])...), and sulfonates/mesylates/tosylates (R-S(=O)2[O-]).
    Excludes 3-terminal-O carbonate (RDKit's MOL2 parser rejects >2 O.co2 on C.2)
    and nitro groups (Tripos types nitro oxygens as O.2 on N.pl3).
    """
    z = atom.GetAtomicNum()
    term_o = [
        nb for nb in atom.GetNeighbors()
        if nb.GetAtomicNum() == 8 and nb.GetDegree() == 1
    ]
    if not any(o.GetFormalCharge() == -1 for o in term_o):
        return False
    if z == 6:
        # Carboxylate (R-COO-) and bicarbonate (HO-COO-): exactly 2 terminal oxygens on sp2 C.
        return atom.GetDegree() == 3 and len(term_o) == 2
    if z == 15:
        # Phosphate / phosphonate mono- or di-anion: >=2 terminal oxygens with at least one O-.
        return len(term_o) >= 2
    if z == 16:
        # Sulfonate / mesylate / tosylate / sulfate: >=3 terminal oxygens with at least one O-.
        return len(term_o) >= 3
    return False


# Backwards-compatible alias
_is_carboxylate_carbon = _is_oxoanion_center


def _is_guanidinium_carbon(atom: Chem.Atom) -> bool:
    if atom.GetAtomicNum() != 6 or atom.GetDegree() != 3:
        return False
    nbs = atom.GetNeighbors()
    if not all(nb.GetAtomicNum() == 7 for nb in nbs):
        return False
    # Charged guanidinium / biguanide carbon: at least one N carries +1 or double bond to N+.
    has_pos = any(nb.GetFormalCharge() > 0 for nb in nbs)
    has_dbl_n = any(
        b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(atom).GetAtomicNum() == 7
        for b in atom.GetBonds()
    )
    return has_pos and has_dbl_n


def _kekule_copy(mol: Chem.Mol) -> Chem.Mol:
    kmol = Chem.Mol(mol)
    try:
        Chem.Kekulize(kmol, clearAromaticFlags=False)
    except Exception:
        pass
    return kmol


def _is_exocyclic_carbonyl_carbon(atom: Chem.Atom) -> bool:
    """Ring carbon bearing an exocyclic =O or =S (e.g. caffeine, uracil, pyridone)."""
    if atom.GetAtomicNum() != 6:
        return False
    return any(
        b.GetBondType() == Chem.BondType.DOUBLE
        and not b.IsInRing()
        and b.GetOtherAtom(atom).GetAtomicNum() in (8, 16)
        and b.GetOtherAtom(atom).GetDegree() == 1
        for b in atom.GetBonds()
    )


def _true_ar_bonds(mol: Chem.Mol) -> set[int]:
    """Bond indices that belong to 6-membered purely C/2-coord-N aromatic rings.

    In Tripos SYBYL / RDKit MOL2 parsing, 5-membered heterocycles (pyrrole,
    imidazole, furan, thiophene) and carbonyl-bearing pseudo-aromatic rings
    (caffeine, uracil, pyridones) require Kekulized 1/2/am bonds with N.pl3/N.am/C.2
    rather than `ar` bonds so every parser (RDKit, OpenBabel, Antechamber)
    sanitizes and kekulizes them cleanly.
    """
    ar_bonds: set[int] = set()
    ri = mol.GetRingInfo()
    for atom_ring, bond_ring in zip(ri.AtomRings(), ri.BondRings()):
        if len(atom_ring) != 6:
            continue
        ok_ring = True
        for idx in atom_ring:
            a = mol.GetAtomWithIdx(idx)
            z = a.GetAtomicNum()
            if not a.GetIsAromatic():
                ok_ring = False
                break
            if z == 6 and _is_exocyclic_carbonyl_carbon(a):
                ok_ring = False
                break
            if z == 7 and a.GetTotalDegree() != 2:
                ok_ring = False
                break
            if z not in (6, 7):
                ok_ring = False
                break
        if ok_ring:
            ar_bonds.update(bond_ring)
    return ar_bonds


def _is_amide_nitrogen(atom: Chem.Atom) -> bool:
    """Nitrogen bonded to C=O, C=S, or S(=O)2 (amide, urea, lactam, xanthine, sulfonamide)."""
    if atom.GetAtomicNum() != 7 or atom.GetFormalCharge() > 0:
        return False
    if atom.GetIsAromatic() and atom.GetTotalDegree() < 3:
        return False
    for nb in atom.GetNeighbors():
        z = nb.GetAtomicNum()
        if z == 6:
            for b in nb.GetBonds():
                other = b.GetOtherAtom(nb)
                if (b.GetBondType() == Chem.BondType.DOUBLE
                        and other.GetAtomicNum() in (8, 16)
                        and other.GetDegree() == 1):
                    return True
        elif z == 16:
            ox = [
                b for b in nb.GetBonds()
                if b.GetBondType() == Chem.BondType.DOUBLE
                and b.GetOtherAtom(nb).GetAtomicNum() == 8
                and b.GetOtherAtom(nb).GetDegree() == 1
            ]
            if len(ox) >= 2:
                return True
    return False


def _is_planar_nitrogen(atom: Chem.Atom) -> bool:
    """Trigonal-planar conjugated nitrogen (aniline, enamine, nitro, guanidinium, pyrrole-like)."""
    if atom.GetAtomicNum() != 7:
        return False
    if atom.GetHybridization() == Chem.HybridizationType.SP2 and atom.GetTotalDegree() == 3:
        return True
    if atom.GetFormalCharge() > 0 and atom.GetTotalDegree() == 3:
        return True
    for nb in atom.GetNeighbors():
        if nb.GetIsAromatic():
            return True
        for b in nb.GetBonds():
            if b.GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.AROMATIC):
                return True
    return False


def sybyl_atom_type(atom: Chem.Atom, mol: Chem.Mol, *, _ar_atoms: set[int] | None = None) -> str:
    """Assign a standard Tripos SYBYL atom type string for one RDKit atom."""
    z = atom.GetAtomicNum()
    sym = atom.GetSymbol()
    hyb = atom.GetHybridization()
    arom = atom.GetIsAromatic()
    deg = atom.GetTotalDegree()
    q = atom.GetFormalCharge()
    in_true_ar = (atom.GetIdx() in _ar_atoms) if _ar_atoms is not None else (
        arom and not _is_exocyclic_carbonyl_carbon(atom) and not (z == 7 and deg != 2)
    )

    if z == 1:
        return "H"
    if z == 6:
        if in_true_ar:
            return "C.ar"
        if _is_guanidinium_carbon(atom):
            return "C.cat"
        if hyb == Chem.HybridizationType.SP:
            return "C.1"
        if hyb == Chem.HybridizationType.SP2 or arom:
            return "C.2"
        return "C.3"

    if z == 7:
        if in_true_ar and deg == 2:
            return "N.ar"
        if hyb == Chem.HybridizationType.SP:
            return "N.1"
        # Tetrahedral protonated / quaternary ammonium (4 neighbors including explicit Hs).
        if deg >= 4 and q > 0:
            return "N.4"
        if _is_amide_nitrogen(atom):
            return "N.am"
        # Imine / azo / oxime / 2-coord aromatic N in 5-membered rings (imidazole, caffeine).
        if (hyb == Chem.HybridizationType.SP2 or arom) and deg == 2 and q == 0:
            return "N.2"
        if _is_planar_nitrogen(atom):
            return "N.pl3"
        if any(b.GetBondType() == Chem.BondType.DOUBLE for b in atom.GetBonds()):
            return "N.2"
        return "N.3"

    if z == 8:
        if deg == 1:
            nb = atom.GetNeighbors()[0]
            if _is_oxoanion_center(nb):
                return "O.co2"
            if any(b.GetBondType() == Chem.BondType.DOUBLE for b in atom.GetBonds()):
                return "O.2"
            if nb.GetAtomicNum() == 7 and nb.GetFormalCharge() == 1 and q == -1:
                return "O.3"
        if arom:
            return "O.3"
        if hyb == Chem.HybridizationType.SP2 and any(
            b.GetBondType() == Chem.BondType.DOUBLE for b in atom.GetBonds()
        ):
            return "O.2"
        return "O.3"

    if z == 16:
        dbl_o = sum(
            1 for b in atom.GetBonds()
            if b.GetBondType() == Chem.BondType.DOUBLE
            and b.GetOtherAtom(atom).GetAtomicNum() == 8
        )
        if dbl_o >= 2:
            return "S.o2"
        if dbl_o == 1:
            return "S.o"
        if arom:
            return "S.3"
        if hyb == Chem.HybridizationType.SP2 and any(
            b.GetBondType() == Chem.BondType.DOUBLE for b in atom.GetBonds()
        ):
            return "S.2"
        return "S.3"

    if z == 15:
        return "P.3"

    if z in (9, 17, 35, 53, 5, 14, 34, 52):
        return sym
    if z in _TRANSITION_METALS:
        return sym
    return sym


def sybyl_bond_type(
    bond: Chem.Bond,
    mol: Chem.Mol,
    atom_types: list[str],
    *,
    _ar_bonds: set[int] | None = None,
    _kekule_mol: Chem.Mol | None = None,
) -> str:
    """Assign a Tripos SYBYL bond type (1, 2, 3, ar, am)."""
    bidx = bond.GetIdx()
    i = bond.GetBeginAtomIdx()
    j = bond.GetEndAtomIdx()
    ai = mol.GetAtomWithIdx(i)
    aj = mol.GetAtomWithIdx(j)
    ti, tj = atom_types[i], atom_types[j]

    if _ar_bonds is not None:
        if bidx in _ar_bonds:
            return "ar"
    elif bond.GetIsAromatic() and ti in ("C.ar", "N.ar") and tj in ("C.ar", "N.ar"):
        return "ar"

    # Resonance-equivalent oxoanion bonds (carboxylate, bicarbonate, phosphate, sulfonate)
    # -> ar (pairs with O.co2 for exact RDKit round-trip and formal-charge recovery).
    if ("O.co2" in (ti, tj)
            and ((ti == "O.co2" and _is_oxoanion_center(aj))
                 or (tj == "O.co2" and _is_oxoanion_center(ai)))):
        return "ar"
    # Amide C(=O)-N bond -> am.
    if {ti, tj} == {"C.2", "N.am"}:
        c_atom = ai if ti == "C.2" else aj
        if any(
            b.GetBondType() == Chem.BondType.DOUBLE
            and b.GetOtherAtom(c_atom).GetAtomicNum() in (8, 16)
            for b in c_atom.GetBonds()
        ):
            return "am"

    k_bond = _kekule_mol.GetBondWithIdx(bidx) if _kekule_mol is not None else bond
    bt = k_bond.GetBondType()
    if bt == Chem.BondType.DOUBLE:
        return "2"
    if bt == Chem.BondType.TRIPLE:
        return "3"
    return "1"


# ------------------------------------------------------------------ file writers
def _atom_labels(mol: Chem.Mol) -> list[str]:
    counts: dict[str, int] = {}
    labels = []
    for a in mol.GetAtoms():
        sym = a.GetSymbol()
        counts[sym] = counts.get(sym, 0) + 1
        labels.append(f"{sym}{counts[sym]}")
    return labels


def _mol_with_coords(mol: Chem.Mol, coords: list[tuple[float, float, float]]) -> Chem.Mol:
    m = Chem.Mol(mol)
    m.RemoveAllConformers()
    conf = Chem.Conformer(m.GetNumAtoms())
    for i, (x, y, z) in enumerate(coords):
        conf.SetAtomPosition(i, Point3D(float(x), float(y), float(z)))
    conf.Set3D(True)
    m.AddConformer(conf, assignId=True)
    return m


def write_mol2(
    mol: Chem.Mol,
    coords: list[tuple[float, float, float]],
    charges: list[float],
    name: str,
    path: Path,
    *,
    scheme: str = "RESP",
    comment: str = "",
) -> Path:
    """Write a Tripos ``.mol2`` file with exact 6-decimal partial charges."""
    n_atoms = mol.GetNumAtoms()
    n_bonds = mol.GetNumBonds()
    ar_bonds = _true_ar_bonds(mol)
    ar_atoms: set[int] = set()
    for bidx in ar_bonds:
        b = mol.GetBondWithIdx(bidx)
        ar_atoms.add(b.GetBeginAtomIdx())
        ar_atoms.add(b.GetEndAtomIdx())
    kmol = _kekule_copy(mol)
    atom_types = [sybyl_atom_type(a, mol, _ar_atoms=ar_atoms) for a in mol.GetAtoms()]
    labels = _atom_labels(mol)

    lines = [
        f"# {comment}" if comment else f"# dftfig partial-charge export ({scheme})",
        "@<TRIPOS>MOLECULE",
        name,
        f"{n_atoms:5d} {n_bonds:5d}     1     0     0",
        "SMALL",
        "USER_CHARGES",
        "",
        "@<TRIPOS>ATOM",
    ]
    for i in range(n_atoms):
        x, y, z = coords[i]
        lines.append(
            f"{i + 1:7d} {labels[i]:<8s} {x:10.4f} {y:10.4f} {z:10.4f} "
            f"{atom_types[i]:<7s} 1 LIG      {charges[i]:10.6f}"
        )
    lines.append("@<TRIPOS>BOND")
    for bidx, bond in enumerate(mol.GetBonds(), 1):
        bt = sybyl_bond_type(bond, mol, atom_types, _ar_bonds=ar_bonds, _kekule_mol=kmol)
        lines.append(
            f"{bidx:6d} {bond.GetBeginAtomIdx() + 1:5d} {bond.GetEndAtomIdx() + 1:5d} {bt:<4s}"
        )
    lines.extend([
        "@<TRIPOS>SUBSTRUCTURE",
        "     1 LIG         1 TEMP              0 ****  ****    0 ROOT",
        "",
    ])
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def write_pqr(
    mol: Chem.Mol,
    coords: list[tuple[float, float, float]],
    charges: list[float],
    name: str,
    path: Path,
    *,
    scheme: str = "RESP",
    comment: str = "",
) -> Path:
    """Write a ``.pqr`` file with 6-decimal conserved charges and Bondi/Cordero VdW radii."""
    labels = _atom_labels(mol)
    lines = [
        f"REMARK   1 {comment or f'dftfig {scheme} charges for {name}'}",
    ]
    for i, atom in enumerate(mol.GetAtoms()):
        x, y, z = coords[i]
        rad = vdw_radius(atom.GetSymbol())
        aname = labels[i][:4]
        lines.append(
            f"HETATM {i + 1:5d} {aname:<4s} LIG A {1:4d}    "
            f"{x:8.3f} {y:8.3f} {z:8.3f} {charges[i]:9.6f} {rad:6.4f}"
        )
    lines.append("END")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def write_charge_sdf(
    mol: Chem.Mol,
    coords: list[tuple[float, float, float]],
    charges: list[float],
    name: str,
    path: Path,
    *,
    props: dict[str, str] | None = None,
) -> Path:
    """Write a 3D ``.sdf`` carrying ``atom.dprop.PartialCharge`` and provenance tags."""
    m = _mol_with_coords(mol, coords)
    m.SetProp("_Name", name)
    for i, q in enumerate(charges):
        m.GetAtomWithIdx(i).SetDoubleProp("PartialCharge", float(q))
    m.SetProp("atom.dprop.PartialCharge", " ".join(f"{q:.6f}" for q in charges))
    for k, v in (props or {}).items():
        m.SetProp(str(k), str(v))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(path))
    writer.write(m)
    writer.close()
    return path


# ------------------------------------------------------------------ resolution & batch export
def _canonical_scheme(scheme: str) -> str:
    low = str(scheme).strip().lower()
    if low == "auto":
        return "auto"
    if low in _SCHEME_CANON:
        return _SCHEME_CANON[low]
    raise ValueError(
        f"unsupported charge scheme {scheme!r}; expected 'auto' or one of "
        f"{', '.join(SUPPORTED_SCHEMES)}"
    )


def resolve_charges(
    cfg: dict,
    sp_out: Path,
    mol: Chem.Mol,
    requested_scheme: str = "auto",
) -> tuple[str, list[float], int]:
    """Parse raw atomic charges from ``sp_out`` matching ``mol`` atom order.

    Returns ``(used_scheme, raw_charges, target_int_charge)``.
    """
    req = _canonical_scheme(requested_scheme)
    is_auto = (req == "auto")
    if is_auto:
        pop = str(cfg.get("property", {}).get("population") or "Hirshfeld").strip()
        primary = _SCHEME_CANON.get(pop.lower(), "")
        candidates = ([primary] if primary else []) + [s for s in _FALLBACK_ORDER if s != primary]
    else:
        candidates = [req]

    used = ""
    qmap: dict[int, float] = {}
    for cand in candidates:
        found = parsers.populations(sp_out, cand)
        if found:
            used = cand
            qmap = found
            break

    if not qmap:
        present = [s for s in SUPPORTED_SCHEMES if parsers.populations(sp_out, s)]
        avail_txt = ", ".join(present) if present else "none"
        raise ValueError(
            f"{sp_out.name}: requested charge scheme {requested_scheme!r} was not found "
            f"(available in this output: {avail_txt})"
        )
    if is_auto and used != _SCHEME_CANON.get(str(cfg.get("property", {}).get("population") or "").lower(), used):
        warn(f"{sp_out.name}: property.population={cfg.get('property', {}).get('population')!r} "
             f"has no atomic charge table; falling back to {used}")

    n = mol.GetNumAtoms()
    if len(qmap) != n or any(i not in qmap for i in range(n)):
        raise ValueError(
            f"{sp_out.name}: charge table has {len(qmap)} atoms vs {n} in molecule"
        )
    syms = parsers.atom_symbols(sp_out)
    if syms and len(syms) == n:
        mol_syms = [a.GetSymbol().upper() for a in mol.GetAtoms()]
        if [s.upper() for s in syms] != mol_syms:
            raise ValueError(
                f"{sp_out.name}: atom element order disagrees with RDKit molecule"
            )

    raw = [float(qmap[i]) for i in range(n)]
    q_orca = parsers.total_charge(sp_out)
    target_int = int(q_orca) if q_orca is not None else int(Chem.GetFormalCharge(mol))
    return used, raw, target_int


def _level_label(cfg: dict, solvent: str) -> str:
    func = orca_io.stage_functional(cfg, "sp")
    basis = orca_io.stage_basis(cfg, "sp")
    disp = str(cfg["theory"].get("dispersion") or "none")
    d = "" if disp.lower() in ("none", "") or orca_io.carries_dispersion(func) else f"-{disp}"
    lvl = f"{func}{d}" if "3c" in func else f"{func}{d}/{basis}"
    solv = cfg["solvation"]["model"]
    med = "gas phase" if (solv == "none" or solvent == "gas") else f"{solv} {solvent}"
    return f"{lvl} ({med})"


def export_run(
    cfg: dict,
    specs: dict | None = None,
    *,
    mol_filter: str | None = None,
    out_dir: str | Path | None = None,
    scheme: str | None = None,
    formats: list[str] | tuple[str, ...] | str | None = None,
    symmetry_average: bool | None = None,
    solvent: str | None = None,
) -> list[Path]:
    """Export conserved DFT partial charges for a completed run directory.

    Writes ``<out_dir>/<name>_<solvent>.{mol2,pqr,sdf}`` and ``charges_summary.csv``.
    """
    if specs is None:
        specs = _M.load_molecules(cfg)
    work = Path(cfg["execution"]["work_dir"])
    exp_cfg = cfg.get("export") or {}

    req_scheme = scheme if scheme is not None else str(exp_cfg.get("charge_scheme") or "auto")
    sym_avg = (bool(symmetry_average) if symmetry_average is not None
               else bool(exp_cfg.get("symmetry_average", True)))
    raw_fmts = formats if formats is not None else exp_cfg.get("formats", list(VALID_FORMATS))
    if isinstance(raw_fmts, str):
        fmts = [x.strip().lower() for x in raw_fmts.split(",") if x.strip()]
    else:
        fmts = [str(x).strip().lower() for x in raw_fmts if str(x).strip()]
    bad_fmts = [f for f in fmts if f not in VALID_FORMATS]
    if bad_fmts:
        raise ValueError(f"unsupported charge export format(s): {', '.join(bad_fmts)} "
                         f"(expected subset of {', '.join(VALID_FORMATS)})")
    if not fmts:
        fmts = list(VALID_FORMATS)

    target_dir = Path(out_dir) if out_dir is not None else (work / "charges")
    solvents = [solvent] if solvent else list(cfg["solvation"]["solvents"])
    stamp = provenance.stamp(cfg)

    written: list[Path] = []
    summary_rows: list[dict] = []
    n_sp_found = 0
    n_scheme_missing = 0

    for name, spec in specs.items():
        if mol_filter and name != mol_filter:
            continue
        for solv in solvents:
            sp = work / name / solv / f"{name}_{solv}_sp.out"
            if not (sp.exists() and parsers.terminated_normally(sp)):
                warn(f"{name}/{solv}: completed property single point missing - charge export skipped")
                continue
            n_sp_found += 1
            syms, coords = parsers.geometry(sp)
            if len(coords) != spec.mol.GetNumAtoms():
                warn(f"{name}/{solv}: geometry atom count ({len(coords)}) disagrees with "
                     f"molecule ({spec.mol.GetNumAtoms()}) - charge export skipped")
                continue
            try:
                used_scheme, raw, target_q = resolve_charges(cfg, sp, spec.mol, req_scheme)
            except ValueError as exc:
                n_scheme_missing += 1
                warn(f"{name}/{solv}: {exc}")
                continue

            groups = equivalence_groups(spec.mol) if sym_avg else None
            conserved = conserve_charges(raw, target_q, equiv_groups=groups, decimals=6)
            raw_sum = _clean_zero(sum(raw))
            final_sum = _clean_zero(sum(conserved))
            max_adj = _clean_zero(max(abs(a - b) for a, b in zip(conserved, raw)) if raw else 0.0)

            lvl = _level_label(cfg, solv)
            comment = (f"{name} {used_scheme} charges | {lvl} | net_q={target_q:+d} | "
                       f"sym_avg={'yes' if sym_avg else 'no'} | dftfig {stamp['dftfig_version']} "
                       f"config={stamp['config_sha']}")
            stem = f"{name}_{solv}"
            mol_files = []
            if "mol2" in fmts:
                p = write_mol2(spec.mol, coords, conserved, name, target_dir / f"{stem}.mol2",
                               scheme=used_scheme, comment=comment)
                written.append(p); mol_files.append(p.name)
            if "pqr" in fmts:
                p = write_pqr(spec.mol, coords, conserved, name, target_dir / f"{stem}.pqr",
                              scheme=used_scheme, comment=comment)
                written.append(p); mol_files.append(p.name)
            if "sdf" in fmts:
                sdf_props = {
                    "DFTFIG_CHARGE_SCHEME": used_scheme,
                    "DFTFIG_SYMMETRY_AVERAGED": "true" if sym_avg else "false",
                    "DFTFIG_NET_CHARGE": str(target_q),
                    "DFTFIG_LEVEL": lvl,
                    "DFTFIG_CONFIG_SHA": stamp["config_sha"],
                }
                p = write_charge_sdf(spec.mol, coords, conserved, name, target_dir / f"{stem}.sdf",
                                     props=sdf_props)
                written.append(p); mol_files.append(p.name)

            summary_rows.append({
                "molecule": name,
                "medium": solv,
                "scheme": used_scheme,
                "symmetry_averaged": sym_avg,
                "n_atoms": spec.mol.GetNumAtoms(),
                "net_charge": target_q,
                "raw_sum": raw_sum,
                "conserved_sum": final_sum,
                "max_abs_adjustment_e": max_adj,
                "formats": ",".join(fmts),
                "files": ";".join(mol_files),
            })

    if summary_rows:
        target_dir.mkdir(parents=True, exist_ok=True)
        summ_path = target_dir / "charges_summary.csv"
        pd.DataFrame(summary_rows).to_csv(summ_path, index=False, float_format="%.6f")
        written.append(summ_path)
        ok(f"exported partial charges for {len(summary_rows)} molecule/medium pair(s) "
           f"({', '.join(fmts)}) -> {target_dir}")
    else:
        if n_sp_found > 0 and n_scheme_missing > 0:
            warn(f"charge export: requested {req_scheme!r} charges were not computed in the "
                 f"completed property single point(s) (set property.population: {req_scheme} and "
                 f"re-run sp, or use --scheme auto)")
        else:
            warn("charge export: no completed property single points found to export")
    return written


def run(
    cfg: dict,
    mol: str | None = None,
    out_dir: str | Path | None = None,
    *,
    scheme: str | None = None,
    formats: list[str] | str | None = None,
    symmetry_average: bool | None = None,
    solvent: str | None = None,
) -> int:
    """CLI handler for ``dft export-charges``; returns shell exit code."""
    try:
        written = export_run(
            cfg,
            mol_filter=mol,
            out_dir=out_dir,
            scheme=scheme,
            formats=formats,
            symmetry_average=symmetry_average,
            solvent=solvent,
        )
    except (ValueError, FileNotFoundError) as exc:
        bad(str(exc))
        return 2
    return 0 if written else 1
