"""Structure-derived ionization: which groups ionize, at what pKa, and the logD that follows.

The values are class averages from standard medicinal-chemistry pKa compilations (Perrin,
"Dissociation Constants of Organic Bases in Aqueous Solution"; Serjeant & Dempsey,
"Ionisation Constants of Organic Acids in Aqueous Solution"; and the ranges tabulated in
Manallack, Perspect. Medicin. Chem. 2007, 1, 25-38). They are NOT measurements and they are
NOT a trained predictor: expect +-1 to 1.5 log units, more for a heavily substituted ring.

That accuracy is enough for the question the figures ask - is this compound charged at pH 7.4,
and by how much does that cut its lipophilicity - and not enough to quote in a paper. Anything
in the properties CSV overrides what is predicted here.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

#: Floor on the neutral fraction when converting logP to logD. A permanently charged
#: compound has no neutral microspecies at all; without a floor logD is -infinity.
_MIN_NEUTRAL_FRACTION = 1e-4


@dataclass(frozen=True)
class Site:
    name: str
    smarts: str
    kind: str          # "acid" (loses H+, goes negative) or "base" (gains H+, goes positive)
    pka: float
    anchor: int        # index into the SMARTS match of the atom that ionizes
    note: str = ""
    #: Which atoms this rule takes off the table for later rules. "anchor" claims only the
    #: ionizing atom; "heteroatoms" claims every N/O/S/P in the match, which is what stops a
    #: biguanide matching the guanidine pattern twice and a tetrazole's three remaining
    #: nitrogens being counted as basic azole nitrogens.
    claim: str = "anchor"
    #: True for the arylamine rules: an amino group on a ring that already has a basic
    #: nitrogen does not protonate on the exocyclic N, so the rule must stand down.
    veto_if_azine: bool = False


# Ordered most specific first: the first rule to claim an atom wins, so a sulfonamide
# nitrogen is never also counted as a plain amine.
SITES: tuple[Site, ...] = (
    # ---------------------------------------------------------------- acids
    Site("sulfonic acid", "[SX4](=O)(=O)[OX2H1]", "acid", -1.5, 3,
         "Fully ionized at every physiological pH."),
    Site("phosphonic/phosphate OH", "[PX4](=O)[OX2H1]", "acid", 2.0, 2,
         "Polyprotic phosphate/phosphonate OH: sequential ionizations on the same phosphorus "
         "are assigned class averages (~2.0, ~6.5, ~12.3).",
         claim="anchor"),
    Site("acyl sulfonamide", "[CX3](=O)[NX3H1][SX4](=O)(=O)", "acid", 4.5, 2,
         "A carboxylic-acid bioisostere and about as acidic."),
    Site("alpha-amino acid carboxyl", "[NX3][CX4][CX3](=O)[OX2H1]", "acid", 2.2, 4,
         "The neighbouring ammonium pulls this down from 4.5; glycine is 2.35."),
    Site("benzoic acid", "c[CX3](=O)[OX2H1]", "acid", 4.2, 3, ""),
    Site("carboxylic acid", "[CX3](=O)[OX2H1]", "acid", 4.5, 2, ""),
    Site("tetrazole (1H)", "[nX3H1]1[nX2][nX2][nX2][cX3]1", "acid", 4.9, 0,
         "Carboxylic-acid bioisostere.", claim="heteroatoms"),
    Site("tetrazole (2H)", "[nX2]1[nX3H1][nX2][nX2][cX3]1", "acid", 4.9, 1, "",
         claim="heteroatoms"),
    Site("thiophenol", "c[SX2H1]", "acid", 6.6, 1, ""),
    Site("hydroxamic acid", "[CX3](=O)[NX3H1][OX2H1]", "acid", 9.0, 3, ""),
    Site("imide", "[#7X3H1]([#6X3]=O)[#6X3]=O", "acid", 9.5, 0,
         "Two flanking carbonyls make the N-H genuinely acidic; a single amide N-H is not. "
         "Written with atomic numbers so that the aromatic imide of uracil and 5-fluorouracil "
         "(measured 8.0) matches, which the earlier aliphatic-only pattern never did."),
    Site("xanthine imidazole N-H", "[nX3H1]1:c:n:c2:c:1:c(=O):n:c(=O):n:2", "acid", 8.8, 0,
         "The N7-H of a xanthine (theophylline 8.8). The imidazole ring is fused to a "
         "pyrimidinedione, which makes its N-H far more acidic than an isolated imidazole."),
    Site("phenol", "c[OX2H1]", "acid", 10.0, 1,
         "Class average. Electron-withdrawing substituents lower this a long way - "
         "4-nitrophenol is 7.2, pentafluorophenol 5.5."),
    Site("aryl sulfonamide", "c[SX4](=O)(=O)[NX3;H1,H2]", "acid", 10.1, 4,
         "Primary (SO2NH2) and secondary sulfonamides alike; sulfanilamide is 10.6."),
    Site("sulfonamide", "[SX4](=O)(=O)[NX3;H1,H2]", "acid", 10.5, 3, ""),
    Site("thiol", "[CX4][SX2H1]", "acid", 10.5, 1, ""),

    # ---------------------------------------------------------------- bases
    Site("biguanide", "[#7;!R][#6X3](~[#7;!R])~[#7;!R]~[#6X3](~[#7;!R])~[#7;!R]", "base", 12.4, 2,
         "Metformin and relatives: one strongly basic centre, not two. Written without bond "
         "orders so that it matches every tautomer, because a file may draw the C=N on either "
         "side of the bridging nitrogen and the strict pattern then fell back to a guanidine "
         "(13.6) plus an amidine (11.5).",
         claim="heteroatoms"),
    Site("guanidine", "[NX3][CX3](=[NX2])[NX3]", "base", 13.6, 2,
         "Protonated at every physiological pH.", claim="heteroatoms"),
    Site("amidine", "[NX3][CX3]=[NX2]", "base", 11.5, 2, "", claim="heteroatoms"),
    Site("morpholine N", "[NX3;H0,H1;!$(Nc);!$(N*=[O,N,S])]1[CX4][CX4][OX2][CX4][CX4]1", "base", 8.4, 0,
         "The ring oxygen pulls this down about 1.5 units from an ordinary tertiary amine.",
         claim="heteroatoms"),
    Site("piperazine (distal N)",
         "[NX3;H0,H1;!$(Nc);!$(N*=[O,N,S])]1[CX4][CX4][NX3;!$(Nc);!$(N*=[O,N,S])][CX4][CX4]1",
         "base", 5.6, 3,
         "The second nitrogen of a piperazine; the first stays near 9."),
    Site("amine alpha to a carbonyl",
         "[NX3;H0,H1;!$(Nc);!$(N*=[O,N,S])][CX4][CX3](=[OX1])[!#8]", "base", 7.8, 0,
         "The glycinamide motif of lidocaine and the local anaesthetics; the carbonyl costs "
         "about two units. Excluded when the carbonyl is a carboxylic acid, where the "
         "neighbouring carboxylate raises the amine instead.", claim="anchor"),
    Site("beta-amino alcohol", "[NX3;H1,H2;!$(Nc)][CX4][CX4][OX2H1]", "base", 9.5, 0,
         "The beta-blocker motif; the hydroxyl costs roughly one unit of basicity."),
    Site("primary aliphatic amine",
         "[NX3;H2;!$(N[!#6]);!$(N*=[O,N,S]);!$(Nc)][CX4]", "base", 10.6, 0, ""),
    Site("secondary aliphatic amine",
         "[NX3;H1;!$(N[!#6]);!$(N*=[O,N,S]);!$(Nc)]([CX4])[CX4]", "base", 10.8, 0, ""),
    Site("tertiary aliphatic amine",
         "[NX3;H0;!$(N[!#6]);!$(N*=[O,N,S]);!$(Nc)]([CX4])([CX4])[CX4]", "base", 9.8, 0, ""),
    Site("imidazole (isolated ring)", "[nX2;!R2]1[cX3;!R2][nX3H1;!R2][cX3;!R2][cX3;!R2]1",
         "base", 7.0, 0,
         "The histidine side chain; half protonated near physiological pH. Restricted to an "
         "isolated ring - fusing it to a benzene drops the pKa to 5.5 (benzimidazole) and to "
         "a pyrimidine to 2.4 (purine).", claim="heteroatoms"),
    Site("benzimidazole N", "[nX2]1[cX3][nX3H1][cX3]2[cX3][cX3][cX3][cX3][cX3]12",
         "base", 5.5, 0, "Fusion to benzene costs the isolated imidazole about 1.5 units.",
         claim="heteroatoms"),
    Site("amino-substituted azine", "[nX2;$(n:c[NX3;H1,H2])]", "base", 5.0, 0,
         "An amino group feeding into a pyridine or pyrimidine ring raises the ring "
         "nitrogen's basicity: adenine 4.2, 2-aminopyridine 6.7."),
    Site("N,N-dialkylaniline", "[NX3;H0]([CX4])([CX4])c", "base", 5.1, 0, "",
         veto_if_azine=True),
    Site("N-alkylaniline", "[NX3;H1]([CX4])c", "base", 5.0, 0, "", veto_if_azine=True),
    Site("aniline", "[NX3;H2]c", "base", 4.6, 0, "", veto_if_azine=True),
    Site("pyridine", "[nX2]1[cX3][cX3][cX3][cX3][cX3]1", "base", 5.2, 0,
         "Quinoline 4.9, isoquinoline 5.4, pyridine 5.2 - all within the spread of this value."),
    Site("pyrimidine/pyrazine N", "[nX2]1[cX3][nX2][cX3][cX3][cX3]1", "base", 1.3, 0,
         "A second ring nitrogen removes roughly four units of basicity."),
    Site("azole ring N", "[nX2;r5]", "base", 2.5, 0,
         "Pyrazole 2.5, 1,2,4-triazole 2.2, thiazole 2.5. Not basic at physiological pH."),

)

#: Groups deliberately NOT treated as ionizable in water between pH 0 and 14, with the
#: reason. Printed by `dft params properties.pka_source` so the omissions are visible.
NOT_IONIZABLE = {
    "aliphatic alcohol": "pKa about 16",
    "amide N-H": "pKa about 17",
    "pyrrole / indole / carbazole N-H": "pKa 17 to 20 as an acid, about -6 as a base",
    "diarylamine": "conjugate acid well below pH 0",
    "aromatic C-H, ether, ester, nitrile, halide": "no ionizable proton",
}

#: Classes the model is known to get wrong, so they can be overridden deliberately.
KNOWN_WEAKNESSES = (
    "Vinylogous acids - 4-hydroxycoumarin (warfarin), tetronic and tetramic acids - are "
    "reported as ordinary phenols or alcohols and come out several units too high.",
    "Ring substituent effects are not modelled: a nitro or polyfluoro substituent can move "
    "a phenol or an aniline by 3 units and the class average will not follow it.",
    "Sequential ionizations of polyprotic acids and diamines use class-average offsets "
    "(e.g. phosphate pKa1/pKa2/pKa3 ~ 2.0/6.5/12.3; 1,2-diamine second N shifted by -3.6).",
    "Tautomers are taken as drawn; the model does not search for the most acidic tautomer. "
    "The guanidine and amidine rules are still written for one tautomer.",
    "The class values were set against compounds that are also in the test reference table "
    "(aspirin, ibuprofen, paracetamol, propranolol, metformin, lidocaine), so agreement on "
    "those is not an independent test.",
)

_COMPILED = tuple((s, Chem.MolFromSmarts(s.smarts)) for s in SITES)
_UNCHARGER = rdMolStandardize.Uncharger()


def _prepare(mol: Chem.Mol) -> Chem.Mol:
    """Heavy-atom view of the molecule.

    Explicit hydrogens have to go first. With them in the graph a protonated amine has
    degree 4 and zero implicit hydrogens, which makes it indistinguishable from a
    quaternary ammonium - the molecule is then read as permanently charged and its real
    basic pKa is never found.
    """
    try:
        from .molecules import heavy_atom_mol
        m = heavy_atom_mol(mol)
        Chem.SanitizeMol(m)
        return m
    except Exception:
        return mol


def _neutral(mol: Chem.Mol) -> Chem.Mol:
    """Strip formal charges so an already-protonated amine still matches the amine rules."""
    try:
        m = _UNCHARGER.uncharge(_prepare(mol))
        Chem.SanitizeMol(m)
        return m
    except Exception:
        return _prepare(mol)


def permanent_charge(mol: Chem.Mol) -> int:
    """Charge that no pH can remove: quaternary/pyridinium nitrogen, sulfonium, phosphonium, borate.

    A pyrrolidinium N-H is NOT permanent - it is a protonated amine and comes back as a
    basic site. A quaternary ammonium, N-alkylpyridinium/imidazolium, trialkylsulfonium,
    or tetraalkylphosphonium has no removable proton and is permanently charged.
    """
    q = 0
    for a in _prepare(mol).GetAtoms():
        sym, fc, nh, deg = a.GetSymbol(), a.GetFormalCharge(), a.GetTotalNumHs(), a.GetDegree()
        if sym == "N" and fc == 1 and nh == 0 and (deg == 4 or (a.GetIsAromatic() and deg == 3)):
            q += 1
        elif sym == "S" and fc == 1 and nh == 0 and deg == 3:
            q += 1
        elif sym == "P" and fc == 1 and nh == 0 and deg == 4:
            q += 1
        elif sym == "B" and fc == -1 and deg == 4:
            q -= 1
    return q


def _ring_systems(mol: Chem.Mol) -> list[set[int]]:
    """Fused aromatic ring systems, as sets of atom indices."""
    systems: list[set[int]] = []
    for ring in mol.GetRingInfo().AtomRings():
        s = set(ring)
        merged = [t for t in systems if t & s]
        for t in merged:
            s |= t
            systems.remove(t)
        systems.append(s)
    return systems


def _attached_ring_is_azine(mol: Chem.Mol, n_idx: int, systems) -> bool:
    """True if the arylamine's ring system carries its own aromatic nitrogen.

    An amino group on a pyridine or pyrimidine does not protonate on the exocyclic
    nitrogen - the ring nitrogen takes the proton, and does so more readily because the
    amino group feeds electron density into the ring. Counting both would give the
    molecule two basic centres where it has one.
    """
    atom = mol.GetAtomWithIdx(n_idx)
    for nb in atom.GetNeighbors():
        if not nb.GetIsAromatic():
            continue
        for sysset in systems:
            if nb.GetIdx() in sysset and any(
                    mol.GetAtomWithIdx(i).GetSymbol() == "N"
                    and mol.GetAtomWithIdx(i).GetIsAromatic() for i in sysset):
                return True
    return False


def predict_sites(mol: Chem.Mol) -> list[dict]:
    """Every ionizable centre found, as dicts with atom index, kind, pKa and the rule name."""
    if mol is None:
        return []
    neutral = _neutral(mol)
    systems = _ring_systems(neutral)
    claimed: set[int] = set()
    found: list[dict] = []
    for site, patt in _COMPILED:
        if patt is None:
            continue
        for match in neutral.GetSubstructMatches(patt, uniquify=True):
            if site.anchor >= len(match):
                continue
            idx = match[site.anchor]
            if idx in claimed:
                continue
            if site.veto_if_azine and _attached_ring_is_azine(neutral, idx, systems):
                continue
            if site.claim == "heteroatoms":
                hetero = {i for i in match
                          if neutral.GetAtomWithIdx(i).GetSymbol() in ("N", "O", "S", "P")}
                if hetero & claimed:      # overlaps a group already assigned - e.g. the
                    continue              # second guanidine of a biguanide
            if site.claim == "heteroatoms":
                claimed.update(i for i in match
                               if neutral.GetAtomWithIdx(i).GetSymbol() in ("N", "O", "S", "P"))
            else:
                claimed.add(idx)
            found.append({"atom": idx, "kind": site.kind, "pKa": site.pka,
                          "rule": site.name, "note": site.note})

    # One basic centre per fused aromatic ring system. A purine has three aromatic
    # nitrogens that each match a rule, but protonating one deactivates the rest; keeping
    # them all would put the molecule at charge +3 in acid.
    best: dict[int, dict] = {}
    keep: list[dict] = []
    for s in found:
        atom = neutral.GetAtomWithIdx(s["atom"])
        if s["kind"] != "base" or not atom.GetIsAromatic():
            keep.append(s)
            continue
        sys_id = next((k for k, sysset in enumerate(systems) if s["atom"] in sysset), None)
        if sys_id is None:
            keep.append(s)
        elif sys_id not in best or s["pKa"] > best[sys_id]["pKa"]:
            best[sys_id] = s
    keep.extend(best.values())

    # M7: Polyprotic phosphate/phosphonate OH sequential ionization (same P atom):
    # 1st OH stays at 2.0, 2nd OH -> 6.5 (dianion at pH 7.4), 3rd OH (H3PO4) -> 12.3.
    _PHOS_PKAS = (2.0, 6.5, 12.3)
    phos_groups: dict[int, list[dict]] = {}
    for s in keep:
        if s["rule"] == "phosphonic/phosphate OH":
            o_atom = neutral.GetAtomWithIdx(s["atom"])
            p_nb = next((nb.GetIdx() for nb in o_atom.GetNeighbors() if nb.GetAtomicNum() == 15), None)
            if p_nb is not None:
                phos_groups.setdefault(p_nb, []).append(s)
    for grp in phos_groups.values():
        grp.sort(key=lambda d: d["atom"])
        for rank, site_dict in enumerate(grp):
            site_dict["pKa"] = _PHOS_PKAS[min(rank, len(_PHOS_PKAS) - 1)]
            if rank >= 1:
                site_dict["rule"] = f"phosphonic/phosphate OH (pKa{rank + 1})"

    # M7: Electrostatic depression on vicinal acyclic 1,2-diamines (N-CH2-CH2-N, e.g. EDTA):
    # protonating the first aliphatic amine lowers a 2-carbon-bridged partner by ~3.6 units
    # (matching piperazine distal N at 5.6 and experimental EDTA pKa3 = 6.16).
    _ALIPH_AMINE_RULES = {
        "primary aliphatic amine",
        "secondary aliphatic amine",
        "tertiary aliphatic amine",
        "beta-amino alcohol",
        "amine alpha to a carbonyl",
    }
    aliph_bases = {s["atom"]: s for s in keep if s["kind"] == "base" and s["rule"] in _ALIPH_AMINE_RULES}
    depressed: set[int] = set()
    for n1 in sorted(aliph_bases):
        if n1 in depressed:
            continue
        a1 = neutral.GetAtomWithIdx(n1)
        for c1 in a1.GetNeighbors():
            if c1.GetAtomicNum() != 6:
                continue
            for c2 in c1.GetNeighbors():
                if c2.GetIdx() == n1 or c2.GetAtomicNum() != 6:
                    continue
                for a2 in c2.GetNeighbors():
                    n2 = a2.GetIdx()
                    if n2 > n1 and n2 in aliph_bases and n2 not in depressed:
                        aliph_bases[n2]["pKa"] = round(float(aliph_bases[n2]["pKa"]) - 3.6, 1)
                        aliph_bases[n2]["rule"] = f"{aliph_bases[n2]['rule']} (vicinal diamine distal N)"
                        depressed.add(n2)

    keep.sort(key=lambda d: (d["kind"], -d["pKa"]))
    return keep


def predict(mol: Chem.Mol) -> dict:
    """Acidic and basic pKa lists plus the permanent charge, for one molecule."""
    sites = predict_sites(mol)
    return {
        "pKa_acidic": [s["pKa"] for s in sites if s["kind"] == "acid"],
        "pKa_basic": [s["pKa"] for s in sites if s["kind"] == "base"],
        "sites": sites,
        "permanent_charge": permanent_charge(mol) if mol is not None else 0,
    }


def neutral_fraction(ph: float, acidic, basic) -> float:
    """Fraction of the molecule in its fully neutral microspecies (independent sites)."""
    f = 1.0
    for pka in acidic:
        f /= 1.0 + 10.0 ** (ph - pka)
    for pka in basic:
        f /= 1.0 + 10.0 ** (pka - ph)
    return float(f)


def logd_from_logp(logp: float, ph: float, acidic, basic, permanent_charge: int = 0):
    """logD at a given pH from logP and the ionization model.

    Only the neutral microspecies is taken to partition into octanol, which is the standard
    approximation. Ion pairing makes the real logD of a strong base roughly 1 unit higher
    than this, so treat the value as a lower bound for amines.
    """
    if logp is None or (isinstance(logp, float) and np.isnan(logp)):
        return np.nan, False
    f = neutral_fraction(ph, acidic, basic)
    if permanent_charge:
        f = 0.0
    floored = f < _MIN_NEUTRAL_FRACTION
    f = max(f, _MIN_NEUTRAL_FRACTION)
    return float(logp + np.log10(f)), floored


def _preferred_basic_atom(mol: Chem.Mol, idx: int, rule: str) -> int:
    """For delocalized guanidine/biguanide/amidine bases, prefer protonating an imine (=N) atom."""
    if rule not in ("biguanide", "guanidine", "amidine"):
        return idx
    atom = mol.GetAtomWithIdx(idx)
    if atom.GetSymbol() == "N" and any(b.GetBondType() == Chem.BondType.DOUBLE for b in atom.GetBonds()):
        return idx
    # Search adjacent carbon(s) for a double-bonded nitrogen (=NH / =NR) in the same motif.
    for nb in atom.GetNeighbors():
        if nb.GetSymbol() != "C":
            continue
        for b in nb.GetBonds():
            if b.GetBondType() == Chem.BondType.DOUBLE:
                other = b.GetOtherAtom(nb)
                if other.GetSymbol() == "N" and not other.IsInRing() and other.GetFormalCharge() == 0:
                    return other.GetIdx()
    return idx


def protonate_at_ph(mol: Chem.Mol, ph: float) -> dict:
    """Generate the dominant protonation microspecies at ``ph`` using the built-in SMARTS rules.

    Starts from the neutralized heavy-atom graph (preserving permanent charges such as
    quaternary ammonium and preserving stereochemistry), then deprotonates acidic sites
    with ``pKa < ph`` and protonates basic sites with ``pKa > ph``.
    """
    orig_heavy = _prepare(mol)
    orig_smi = Chem.MolToSmiles(orig_heavy, isomericSmiles=True)
    orig_q = Chem.GetFormalCharge(orig_heavy)

    base = _neutral(mol)
    sites = predict_sites(base)
    if not sites:
        return {
            "mol": Chem.Mol(orig_heavy),
            "smiles": orig_smi,
            "charge": orig_q,
            "changed": False,
            "engine": "smarts",
            "sites_applied": [],
        }

    rw = Chem.RWMol(base)
    applied: list[str] = []
    touched: set[int] = set()
    for s in sites:
        idx = int(s["atom"])
        kind = s["kind"]
        pka_val = float(s["pKa"])
        rule = str(s["rule"])
        if kind == "acid" and ph > pka_val:
            if idx in touched:
                continue
            atom = rw.GetAtomWithIdx(idx)
            nh = atom.GetTotalNumHs()
            if nh >= 1:
                atom.SetFormalCharge(atom.GetFormalCharge() - 1)
                atom.SetNumExplicitHs(nh - 1)
                atom.SetNoImplicit(True)
                touched.add(idx)
                applied.append(f"-H+ ({rule}, pKa {pka_val:.1f})")
        elif kind == "base" and ph < pka_val:
            idx = _preferred_basic_atom(base, idx, rule)
            if idx in touched:
                continue
            atom = rw.GetAtomWithIdx(idx)
            nh = atom.GetTotalNumHs()
            atom.SetFormalCharge(atom.GetFormalCharge() + 1)
            atom.SetNumExplicitHs(nh + 1)
            atom.SetNoImplicit(True)
            touched.add(idx)
            applied.append(f"+H+ ({rule}, pKa {pka_val:.1f})")

    try:
        prot = rw.GetMol()
        Chem.SanitizeMol(prot)
        new_smi = Chem.MolToSmiles(prot, isomericSmiles=True)
        clean = Chem.MolFromSmiles(new_smi)
        if clean is None:
            raise ValueError("canonical SMILES failed to round-trip")
        new_q = Chem.GetFormalCharge(clean)
    except Exception:
        return {
            "mol": Chem.Mol(orig_heavy),
            "smiles": orig_smi,
            "charge": orig_q,
            "changed": False,
            "engine": "smarts",
            "sites_applied": [],
        }

    changed = (new_smi != orig_smi) or (new_q != orig_q)
    return {
        "mol": clean if changed else Chem.Mol(orig_heavy),
        "smiles": new_smi if changed else orig_smi,
        "charge": new_q if changed else orig_q,
        "changed": changed,
        "engine": "smarts",
        "sites_applied": applied if changed else [],
    }
