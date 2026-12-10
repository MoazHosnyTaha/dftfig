"""Parse ORCA output files.

Every function takes the text of a .out file (or a path) and is tolerant of missing
sections - a job that crashed half way still yields whatever it managed to print.
"""
from __future__ import annotations

import re
from pathlib import Path

HARTREE_TO_EV = 27.211386245988
HARTREE_TO_KCAL = 627.509474


def _text(src) -> str:
    """Accept either a path to an output file or the text of one.

    `Path(src).exists()` is not a safe test on arbitrary text: a filename component may
    not exceed NAME_MAX (255 bytes on Linux), so asking whether a 170 kB ORCA output
    "exists" raises OSError 36 rather than returning False. That is what used to take a
    whole run down when a job failed - error_message() resolved the path to text and then
    handed that text back to terminated_normally(), which tried to open it as a file.
    A real path is short and has no newline, so check those before touching the
    filesystem, and treat any OSError as "this was text, not a path".
    """
    if isinstance(src, Path):
        try:
            return src.read_text(errors="replace") if src.is_file() else str(src)
        except OSError:
            return str(src)
    if isinstance(src, str) and len(src) <= 4096 and "\n" not in src and "\x00" not in src:
        try:
            q = Path(src)
            if q.is_file():
                return q.read_text(errors="replace")
        except OSError:
            pass
    return str(src)


def terminated_normally(src) -> bool:
    return "****ORCA TERMINATED NORMALLY****" in _text(src)


def program_version(src) -> str:
    """The ORCA version that produced this output, e.g. '6.1.0'. Empty if absent.

    Read from the banner the job itself printed, never by running ORCA again:
    discover.orca_version() starts a throwaway H2 calculation, which is both slow and -
    worse for provenance - reports the ORCA that is installed TODAY rather than the one
    that computed the numbers being labelled. A resumed run can legitimately contain
    outputs from two versions, and only the files can say so.
    """
    m = re.search(r"Program Version\s+(\S+)", _text(src))
    return m.group(1) if m else ""


def input_keyword_line(src) -> str:
    """The literal '!' keyword line of the job, from the input echo in its own output.

    ORCA reproduces the input file verbatim under 'INPUT FILE', each line prefixed with
    '|  7> '. Taking the line from there rather than re-deriving it from the config is
    the point: the runner rewrites inputs in place when MPI refuses the requested slot
    count, and a saddle-point restart appends keywords, so the config and the line that
    actually ran can differ. Keywords may be split over several '!' lines; they are
    joined back into one.
    """
    txt = _text(src)
    if "INPUT FILE" not in txt:
        return ""
    block = txt.split("INPUT FILE", 1)[1].split("****END OF INPUT****", 1)[0]
    parts = []
    for line in block.splitlines():
        body = re.sub(r"^\s*\|\s*\d+>\s?", "", line).strip()
        if body.startswith("!"):
            parts.append(body.lstrip("!").strip())
    return ("! " + " ".join(p for p in parts if p)) if parts else ""


def final_energy(src) -> float | None:
    hits = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", _text(src))
    return float(hits[-1]) if hits else None


def orbital_energies(src, spin: str | None = None) -> list[dict]:
    """Return the LAST 'ORBITAL ENERGIES' table as [{no, occ, eh, ev}, ...].

    Restricted (RKS) output has one table. Unrestricted (UKS) output has a SPIN UP and a
    SPIN DOWN table; `spin` = "alpha" or "beta" selects one, and None returns the alpha
    table (which is what a restricted-style reader got before open shells were handled).
    """
    txt = _text(src)
    blocks = txt.split("ORBITAL ENERGIES")
    if len(blocks) < 2:
        return []
    block = blocks[-1]
    if "SPIN UP ORBITALS" in block[:400]:
        up, _, down = block.partition("SPIN DOWN ORBITALS")
        block = down if spin == "beta" else up
    elif spin == "beta":
        return []
    rows: list[dict] = []
    for line in block.splitlines():
        m = re.match(r"\s*(\d+)\s+(\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$", line)
        if m:
            rows.append({"no": int(m.group(1)), "occ": float(m.group(2)),
                         "eh": float(m.group(3)), "ev": float(m.group(4))})
        elif rows and line.strip() and not line.strip()[0].isdigit():
            break
    return rows


def is_unrestricted(src) -> bool:
    """Was this an open-shell (UKS/UHF) calculation?"""
    txt = _text(src)
    blocks = txt.split("ORBITAL ENERGIES")
    return len(blocks) > 1 and "SPIN UP ORBITALS" in blocks[-1][:400]


def n_electrons(src) -> int | None:
    """Electrons ORCA treated explicitly (NEL): ECP core electrons are not included."""
    m = re.findall(r"Number of Electrons\s+NEL\s+\.+\s+(\d+)", _text(src))
    return int(m[-1]) if m else None


def multiplicity(src) -> int | None:
    """Spin multiplicity ORCA ran with ('Multiplicity  Mult  ....  3')."""
    m = re.findall(r"Multiplicity\s+Mult\s+\.+\s+(\d+)", _text(src))
    return int(m[-1]) if m else None


def total_charge(src) -> int | None:
    """Total charge from ORCA's input summary ('Total Charge   Charge  ....  0')."""
    m = re.findall(r"Total Charge\s+Charge\s+\.+\s+(-?\d+)", _text(src))
    return int(m[-1]) if m else None


def s_squared(src) -> dict:
    """<S^2> and its ideal value S(S+1) from an unrestricted calculation ({} if absent)."""
    txt = _text(src)
    e = re.findall(r"Expectation value of <S\*\*2>\s*:\s*(-?\d+\.\d+)", txt)
    i = re.findall(r"Ideal value S\*\(S\+1\) for S=(\d+(?:\.\d+)?)\s*:\s*(-?\d+\.\d+)", txt)
    if not e or not i:
        return {}
    s2, ideal = float(e[-1]), float(i[-1][1])
    return {"S2": s2, "S2_ideal": ideal, "S2_excess": s2 - ideal}


def spin_populations(src, scheme: str = "Mulliken") -> dict[int, float]:
    """Atomic spin populations {0-based atom index: alpha - beta} from Mulliken or Loewdin."""
    header = {"Mulliken": "MULLIKEN ATOMIC CHARGES AND SPIN POPULATIONS",
              "Loewdin": "LOEWDIN ATOMIC CHARGES AND SPIN POPULATIONS"}.get(scheme)
    txt = _text(src)
    if header is None or header not in txt:
        return {}
    out: dict[int, float] = {}
    for line in txt.split(header)[-1].splitlines():
        m = re.match(r"\s*(\d+)\s+([A-Za-z]{1,2})\s*:\s*(-?\d+\.\d+)\s+(-?\d+\.\d+)", line)
        if m:
            out[int(m.group(1))] = float(m.group(4))
        elif out and ("Sum of atomic" in line or line.strip().startswith("--")):
            break
    return out


def homo_lumo(src) -> dict:
    """Frontier-orbital energies in eV, identified from the occupation column.

    For an unrestricted (UKS) output this is the alpha (spin-up) set - see
    open_shell_orbitals() for the beta set and the open-shell summary.
    """
    rows = orbital_energies(src)
    if not rows:
        return {}
    occ = [r for r in rows if r["occ"] > 0.5]
    vir = [r for r in rows if r["occ"] <= 0.5]
    if not occ or not vir:
        return {}
    homo, lumo = occ[-1], vir[0]
    out = {
        "homo_index": homo["no"], "lumo_index": lumo["no"],
        "e_homo_eV": homo["ev"], "e_lumo_eV": lumo["ev"],
        "e_homo_Eh": homo["eh"], "e_lumo_Eh": lumo["eh"],
        "gap_eV": lumo["ev"] - homo["ev"],
    }
    if len(occ) >= 2:
        out["e_homo_minus1_eV"] = occ[-2]["ev"]
        out["homo_degeneracy_eV"] = abs(occ[-1]["ev"] - occ[-2]["ev"])
    if len(vir) >= 2:
        out["e_lumo_plus1_eV"] = vir[1]["ev"]
        out["lumo_degeneracy_eV"] = abs(vir[1]["ev"] - vir[0]["ev"])
    return out


def open_shell_orbitals(src) -> dict:
    """Open-shell summary of a UKS output ({} for a restricted one).

    homo_lumo() reports the alpha set, whose highest occupied orbital is the SOMO. Here
    the beta frontier pair is added, and the highest occupied / lowest empty spin orbital
    of either spin, which is what a spin-unresolved HOMO/LUMO would mean.
    """
    if not is_unrestricted(src):
        return {}
    a, b = orbital_energies(src), orbital_energies(src, "beta")
    occ_a = [r for r in a if r["occ"] > 0.5]
    vir_a = [r for r in a if r["occ"] <= 0.5]
    occ_b = [r for r in b if r["occ"] > 0.5]
    vir_b = [r for r in b if r["occ"] <= 0.5]
    nan = float("nan")
    out = {"open_shell": True,
           "n_alpha": len(occ_a), "n_beta": len(occ_b),
           "e_homo_beta_eV": occ_b[-1]["ev"] if occ_b else nan,
           "e_lumo_beta_eV": vir_b[0]["ev"] if vir_b else nan}
    if occ_a or occ_b:
        out["e_homo_anyspin_eV"] = max(r["ev"] for r in occ_a + occ_b)
    if vir_a or vir_b:
        out["e_lumo_anyspin_eV"] = min(r["ev"] for r in vir_a + vir_b)
    return out


def frequencies(src) -> list[float]:
    """All vibrational frequencies in cm^-1 from the last FREQ block (zeros included)."""
    txt = _text(src)
    if "VIBRATIONAL FREQUENCIES" not in txt:
        return []
    block = txt.split("VIBRATIONAL FREQUENCIES")[-1]
    block = block.split("NORMAL MODES")[0]
    return [float(m) for m in re.findall(r"^\s*\d+:\s+(-?\d+\.\d+)\s*cm\*\*-1", block, re.M)]


def imaginary_modes(src, cutoff: float = -10.0) -> list[float]:
    """Frequencies more negative than `cutoff` - i.e. genuine imaginary modes."""
    return [f for f in frequencies(src) if f < cutoff]


_POP_HEADERS = {
    "Hirshfeld": "HIRSHFELD ANALYSIS",
    "Mulliken": "MULLIKEN ATOMIC CHARGES",
    "Loewdin": "LOEWDIN ATOMIC CHARGES",
    "MBIS": "MBIS ANALYSIS",
    "CHELPG": "CHELPG Charges",
    "RESP": "RESP Charges",
}


def populations(src, scheme: str = "Hirshfeld") -> dict[int, float]:
    """Atomic charges as {0-based atom index: charge}."""
    txt = _text(src)
    header = _POP_HEADERS.get(scheme)
    if header is None or header not in txt:
        return {}
    block = txt.split(header)[-1]
    charges: dict[int, float] = {}
    if scheme == "Hirshfeld":
        # "   0 O   -0.319030    0.000000"
        for line in block.splitlines():
            m = re.match(r"\s*(\d+)\s+([A-Za-z]{1,2})\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$", line)
            if m:
                charges[int(m.group(1))] = float(m.group(3))
            elif charges and line.strip().startswith("-"):
                break
    elif scheme == "MBIS":
        # "   0 O   -0.870118    8.870118    0.000000"
        for line in block.splitlines():
            m = re.match(
                r"\s*(\d+)\s+([A-Za-z]{1,2})\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$",
                line,
            )
            if m:
                charges[int(m.group(1))] = float(m.group(3))
            elif charges and (not line.strip() or line.strip().startswith(("-", "TOTAL"))):
                break
    else:
        # "   0 O :   -0.319030" (Mulliken, Loewdin, CHELPG, RESP)
        for line in block.splitlines():
            m = re.match(r"\s*(\d+)\s+([A-Za-z]{1,2})\s*:\s*(-?\d+\.\d+)", line)
            if m:
                charges[int(m.group(1))] = float(m.group(3))
            elif charges and ("Sum of atomic charges" in line or "Total charge" in line
                              or line.strip().startswith("--")):
                break
    return charges


def atom_symbols(src) -> list[str]:
    """Element symbols in input order, from the last Cartesian coordinate block."""
    txt = _text(src)
    key = "CARTESIAN COORDINATES (ANGSTROEM)"
    if key not in txt:
        return []
    block = txt.split(key)[-1]
    syms = []
    for line in block.splitlines()[2:]:
        m = re.match(r"\s*([A-Za-z]{1,2})\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", line)
        if m:
            syms.append(m.group(1))
        elif syms:
            break
    return syms


def geometry(src) -> tuple[list[str], list[tuple[float, float, float]]]:
    """Last Cartesian geometry in Angstrom."""
    txt = _text(src)
    key = "CARTESIAN COORDINATES (ANGSTROEM)"
    if key not in txt:
        return [], []
    block = txt.split(key)[-1]
    syms, xyz = [], []
    for line in block.splitlines()[2:]:
        m = re.match(r"\s*([A-Za-z]{1,2})\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", line)
        if m:
            syms.append(m.group(1))
            xyz.append((float(m.group(2)), float(m.group(3)), float(m.group(4))))
        elif syms:
            break
    return syms, xyz


def shieldings(src) -> list:
    """Isotropic NMR shieldings (ppm) from the last CHEMICAL SHIELDING SUMMARY: [{index, element, sigma}].

    ``index`` is ORCA's 0-based atom number, which is the order of the input geometry.
    """
    txt = _text(src)
    key = "CHEMICAL SHIELDING SUMMARY (ppm)"
    if key not in txt:
        return []
    rows = []
    for line in txt.split(key)[-1].splitlines():
        m = re.match(r"\s*(\d+)\s+([A-Z][a-z]?)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$", line)
        if m:
            rows.append({"index": int(m.group(1)), "element": m.group(2),
                         "sigma": float(m.group(3))})
        elif rows and line.strip():
            break
    return rows


def tddft_transitions(src) -> list:
    """Electric-dipole absorption table of a TDDFT job: one dict per excited state.

    Keys: state, energy_eV, energy_cm, wavelength_nm, fosc, d2_au.  Only the first table
    (the electric-dipole one) is read, not the velocity-gauge table that follows it.
    """
    txt = _text(src)
    key = "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS"
    if key not in txt:
        return []
    block = txt.split(key, 1)[1].split("ABSORPTION SPECTRUM VIA TRANSITION VELOCITY", 1)[0]
    rows = []
    rx = re.compile(r"->\s+(\d+)-\S+\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+"
                    r"(-?\d+\.\d+)\s+(-?\d+\.\d+)")
    for line in block.splitlines():
        m = rx.search(line)
        if m:
            rows.append({"state": int(m.group(1)), "energy_eV": float(m.group(2)),
                         "energy_cm": float(m.group(3)), "wavelength_nm": float(m.group(4)),
                         "fosc": float(m.group(5)), "d2_au": float(m.group(6))})
    return rows


def dipole(src) -> float | None:
    hits = re.findall(r"Magnitude \(Debye\)\s*:\s*(-?\d+\.\d+)", _text(src))
    return float(hits[-1]) if hits else None


def thermochemistry(src) -> dict:
    txt = _text(src)
    out: dict[str, float] = {}
    pat = {
        "zpe_Eh": r"Zero point energy\s*\.\.\.\s*(-?\d+\.\d+)",
        "enthalpy_Eh": r"Total enthalpy\s*\.\.\.\s*(-?\d+\.\d+)",
        "gibbs_Eh": r"Final Gibbs free energy\s*\.\.\.\s*(-?\d+\.\d+)",
        "entropy_term_Eh": r"Total entropy correction\s*\.\.\.\s*(-?\d+\.\d+)",
        "temperature_K": r"Temperature\s*\.\.\.\s*(-?\d+\.\d+)\s*K",
    }
    for k, rx in pat.items():
        m = re.findall(rx, txt)
        if m:
            out[k] = float(m[-1])
    return out


def wall_time_s(src) -> float | None:
    m = re.findall(r"TOTAL RUN TIME:\s*(\d+) days (\d+) hours (\d+) minutes (\d+) seconds (\d+) msec",
                   _text(src))
    if not m:
        return None
    d, h, mi, s, ms = (int(x) for x in m[-1])
    return d * 86400 + h * 3600 + mi * 60 + s + ms / 1000.0


def convergence_failed(src) -> bool:
    txt = _text(src)
    return ("The optimization did not converge" in txt
            or "SCF NOT CONVERGED" in txt
            or "SERIOUS PROBLEM IN SOSCF" in txt)


def error_message(src) -> str:
    """A short diagnosis for a failed job."""
    txt = _text(src)
    if terminated_normally(txt):
        return ""
    for pat, msg in [
        (r"topology discovery failed", "Open MPI could not read the CPU topology - run serially "
                                      "(execution.nprocs = 1) or fix the MPI installation"),
        (r"not enough slots available",
         "execution.nprocs asks for more MPI slots than Open MPI will allocate. A slot is a "
         "PHYSICAL core, not a hardware thread, so a 6-core/12-thread laptop offers 6. "
         "Lower execution.nprocs to the physical core count"),
        (r"There are not enough slots",
         "execution.nprocs exceeds the physical core count - lower it"),
        (r"Error \(ORCA_SCF\): SERIOUS PROBLEM", "SCF failed to converge"),
        (r"The optimization did not converge", "geometry optimization did not converge"),
        (r"Unknown identifier", "an unrecognized keyword in the input file"),
        (r"not enough memory|insufficient memory|bad_alloc",
         "ran out of memory - lower execution.maxcore_mb"),
        (r"ORCA finished by error termination in (\w+)", "error termination"),
    ]:
        m = re.search(pat, txt)
        if m:
            return msg
    tail = [l for l in txt.splitlines() if l.strip()][-3:]
    return " / ".join(t.strip() for t in tail) if tail else "no output produced"
