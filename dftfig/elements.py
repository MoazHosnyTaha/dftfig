"""Element coverage of basis sets, effective core potentials and the electron count ORCA uses.

Two things go wrong silently when a molecule contains an element beyond krypton:

* ORCA assigns the def2 effective core potential (def2-ECP) to every element from Rb on
  whenever a def2-type basis is used. The core electrons it replaces are not in the
  calculation, so ORCA's orbital numbering counts valence electrons only. An orbital index
  computed from the sum of atomic numbers then points 14, 23 or 30 orbitals too high, and
  the "HOMO" cube is some virtual orbital.
* Many basis sets offered for the property or NMR step (pcSseg-n, Pople, Dunning) stop at
  krypton or earlier. ORCA then aborts, or the user switches the whole molecule to def2.

This module answers both from tables: which elements a basis family covers, and how many
core electrons the def2-ECP removes. Elements a chosen basis does not cover get a per-element
def2 basis (with its ECP where one exists) through ORCA's %basis NewGTO/NewECP, and the
substitution is reported. The tables are deliberately conservative: an element listed as
not covered only gets the def2 substitute, which is a reasonable basis for it anyway.
"""
from __future__ import annotations

from dataclasses import dataclass

LANTHANIDES = range(58, 72)        # Ce-Lu: no def2 basis without 4f-in-core ECPs - unsupported
TRANSITION_METALS = set(range(21, 31)) | set(range(39, 49)) | set(range(72, 81)) | {57}

SYMBOL = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
          "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr "
          "Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn").split()


def def2_ecp_core(z: int) -> int:
    """Core electrons replaced by the def2-ECP (Andrae et al. 1990; Weigend & Ahlrichs 2005)."""
    if z <= 36:
        return 0
    if z <= 54:
        return 28
    if z <= 57:
        return 46
    if z in LANTHANIDES:
        raise ValueError(f"{SYMBOL[z]}: lanthanides are not supported (no def2 basis in ORCA "
                         "without a 4f-in-core ECP)")
    if z <= 86:
        return 60
    raise ValueError(f"element Z={z} is beyond radon - not supported")


@dataclass(frozen=True)
class Family:
    name: str
    max_z: int                     # highest covered atomic number
    gaps: frozenset = frozenset()  # covered range exceptions
    ecp: bool = False              # uses the def2-ECP above Kr
    zeta: str = "TZ"


_DEF2 = Family("def2", 86, frozenset(LANTHANIDES), ecp=True)
_POPLE631 = Family("6-31G", 30)
_POPLE6311 = Family("6-311G", 36, frozenset(range(21, 31)))
_PCSEG = Family("pcseg", 36)
_DUNNING = Family("cc-pVnZ", 36, frozenset({19, 20}))


def family(basis: str) -> Family:
    """The coverage family of a basis-set name (or of a '-3c' composite's own basis)."""
    b = str(basis).strip().lower()
    zeta = "DZ" if any(t in b for t in ("svp", "dz", "6-31g", "pcseg-1", "pcsseg-1", "msvp")) \
        else "QZ" if any(t in b for t in ("qz", "pcseg-3", "pcsseg-3")) else "TZ"
    if "3c" in b or b.startswith(("def2", "ma-def2")):
        return Family("def2", _DEF2.max_z, _DEF2.gaps, True, zeta)
    if b.startswith("6-311"):
        return Family(_POPLE6311.name, _POPLE6311.max_z, _POPLE6311.gaps, False, "TZ")
    if b.startswith("6-31"):
        return Family(_POPLE631.name, _POPLE631.max_z, _POPLE631.gaps, False, "DZ")
    if "pcseg" in b or "pcsseg" in b:
        return Family(_PCSEG.name, _PCSEG.max_z, _PCSEG.gaps, False, zeta)
    if "cc-p" in b:
        return Family(_DUNNING.name, _DUNNING.max_z, _DUNNING.gaps, False, zeta)
    # Unknown name: assume it covers H-Kr all-electron, which is true of nearly every
    # general-purpose basis ORCA ships, and let ORCA itself complain otherwise.
    return Family("other", 36, frozenset(), False, zeta)


def covers(basis: str, z: int) -> bool:
    f = family(basis)
    return z <= f.max_z and z not in f.gaps


def substitute_basis(basis: str) -> str:
    """The def2 basis of matching zeta used for elements `basis` does not cover."""
    zeta = family(basis).zeta
    return {"DZ": "def2-SVP", "TZ": "def2-TZVP", "QZ": "def2-QZVP"}[zeta]


def uncovered(basis: str, atomic_numbers) -> list[int]:
    """Sorted atomic numbers present that `basis` does not cover."""
    return sorted({z for z in atomic_numbers if not covers(basis, z)})


def check_supported(atomic_numbers) -> None:
    """Raise for elements no supported basis handles (lanthanides, Z > 86)."""
    for z in set(atomic_numbers):
        def2_ecp_core(z)          # raises for unsupported elements


def ecp_core_electrons(basis: str, atomic_numbers) -> int:
    """Electrons removed by ECPs for this basis (main or def2 substitute - both use def2-ECP)."""
    total = 0
    for z in atomic_numbers:
        if z > 36:
            # Either the def2 family itself, or a def2 substitute for an uncovered element:
            # both carry the def2-ECP from Rb on.
            total += def2_ecp_core(z)
    return total


def basis_block(basis: str, atomic_numbers) -> str:
    """%basis block assigning a def2 substitute (and its ECP) to each uncovered element."""
    missing = uncovered(basis, atomic_numbers)
    if not missing:
        return ""
    sub = substitute_basis(basis)
    lines = ["%basis"]
    for z in missing:
        lines.append(f'  NewGTO {SYMBOL[z]} "{sub}" end')
        if z > 36:
            lines.append(f'  NewECP {SYMBOL[z]} "def2-ECP" end')
    lines.append("end")
    return "\n".join(lines)


def describe_substitution(basis: str, atomic_numbers) -> str:
    """One sentence for warnings, the manifest and the methods text ('' if none)."""
    missing = uncovered(basis, atomic_numbers)
    if not missing:
        return ""
    sub = substitute_basis(basis)
    els = ", ".join(SYMBOL[z] for z in missing)
    ecp = " with the def2-ECP" if any(z > 36 for z in missing) else ""
    return f"{basis} does not cover {els}; {sub}{ecp} was used for {'it' if len(missing) == 1 else 'them'}"


def has_transition_metal(atomic_numbers) -> bool:
    return any(z in TRANSITION_METALS for z in atomic_numbers)
