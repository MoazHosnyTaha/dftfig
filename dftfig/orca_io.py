"""ORCA input generation.

Three kinds of job are produced per molecule per medium:

  opt     OPT (+FREQ)  at theory.basis_opt         -> optimized geometry, minimum check
  sp      SP           at property.basis_sp        -> orbital energies, populations, cubes
  cat/ani SP on the sp geometry at N-1 / N+1       -> condensed Fukui functions, delta-SCF IE/EA
"""
from __future__ import annotations

from pathlib import Path


#: ORCA's internal names for the continuum solvents we expose.
SOLVENT_NAME = {
    "water": "Water", "methanol": "Methanol", "chloroform": "Chloroform",
    "dmso": "DMSO", "acetonitrile": "Acetonitrile", "toluene": "Toluene", "thf": "THF",
    "ethanol": "Ethanol", "octanol": "Octanol", "acetone": "Acetone",
    "dcm": "CH2Cl2", "diethyl_ether": "DiethylEther", "hexane": "Hexane",
    "cyclohexane": "Cyclohexane", "benzene": "Benzene", "pyridine": "Pyridine",
    "dioxane": "Dioxane",
}
#: ORCA SMD solvent names where they differ from the CPCM keyword name.
SMD_SOLVENT_NAME = {
    "octanol": "1-Octanol",
    "dcm": "Dichloromethane",
    "hexane": "n-Hexane",
    "dioxane": "1,4-Dioxane",
}
#: Dielectric constants, quoted in figure captions and used to order the solvent axis.
DIELECTRIC = {
    "gas": 1.0, "water": 78.36, "methanol": 32.61, "ethanol": 24.85,
    "acetone": 20.49, "acetonitrile": 36.60, "dmso": 46.70, "pyridine": 12.98,
    "octanol": 9.86, "dcm": 8.93, "thf": 7.43, "chloroform": 4.71,
    "diethyl_ether": 4.24, "toluene": 2.37, "benzene": 2.27,
    "dioxane": 2.21, "cyclohexane": 2.02, "hexane": 1.88,
}

POPULATION_KEY = {
    "Hirshfeld": "P_Hirshfeld", "Mulliken": "P_Mulliken", "Loewdin": "P_Loewdin",
    "Mayer": "P_Mayer",
}
#: Population schemes invoked via main-input keywords rather than %output Print[...].
KEYWORD_POPULATIONS = {"MBIS", "CHELPG", "RESP"}


#: Stages that describe the property single point rather than the optimization.
PROPERTY_STAGES = ("sp", "cat", "ani", "uv", "nmr")


def stage_functional(cfg: dict, stage: str) -> str:
    """The functional one stage runs at.

    The property single point may use a different functional from the optimization:
    the geometry and the orbital energies are separate questions, and it is common to
    optimize cheaply and report the single point from something better. An empty
    property.functional_sp means "reuse the optimization functional".
    """
    if stage == "nmr" and str(cfg.get("nmr", {}).get("functional") or ""):
        return str(cfg["nmr"]["functional"])
    if stage in PROPERTY_STAGES:
        own = str(cfg.get("property", {}).get("functional_sp") or "")
        if own:
            return own
    return str(cfg["theory"]["functional"])


def carries_dispersion(functional: str) -> bool:
    """Does this functional already include a dispersion correction?

    A composite ('-3c') has one baked in, and the D3BJ/D3/D4/VV10 (-V) variants name
    theirs. Adding theory.dispersion on top of any of these double-counts it.
    """
    f = str(functional)
    return any(tok in f for tok in ("3c", "D3BJ", "D4", "-D3", "-V"))


def is_double_hybrid(functional: str) -> bool:
    """Does this functional require an MP2/correlation fitting basis (AutoAux / /C)?"""
    u = str(functional).upper()
    return any(tok in u for tok in ("B2PLYP", "DSD-", "WB97X-2", "PWPB95"))


def stage_basis(cfg: dict, stage: str) -> str:
    """The orbital basis one stage runs with (a '-3c' composite's name stands for its own)."""
    func = stage_functional(cfg, stage)
    if "3c" in func:
        return func
    if stage == "nmr" and str(cfg.get("nmr", {}).get("basis") or ""):
        return str(cfg["nmr"]["basis"])
    return str(cfg["property"]["basis_sp"] if stage in PROPERTY_STAGES else cfg["theory"]["basis_opt"])


def atomic_numbers(spec) -> list[int]:
    mol = getattr(spec, "mol", None)
    return [a.GetAtomicNum() for a in mol.GetAtoms()] if mol is not None else []


def keyword_line(cfg: dict, stage: str, solvent: str, multiplicity: int = 1) -> str:
    """Assemble the ORCA '!' keyword line for one stage."""
    t = cfg["theory"]
    func = stage_functional(cfg, stage)
    parts = [func]

    if t["dispersion"] != "none" and not carries_dispersion(func):
        parts.append(str(t["dispersion"]))

    # A composite method such as r2SCAN-3c carries its own basis set; naming a second
    # one is an error. Decided per stage, because the two stages may differ in kind.
    if "3c" not in func:
        parts.append(stage_basis(cfg, stage))

    # GIAO shieldings are evaluated with exact integrals; asking for RIJCOSX as well only
    # makes the keyword line say something the calculation does not do.
    if stage == "nmr":
        pass
    elif t["ri_approx"] == "RIJCOSX":
        parts += ["RIJCOSX", str(t["aux_basis"])]
    elif t["ri_approx"] == "RIJK":
        parts += ["RIJK", str(t["aux_basis"])]

    if stage != "nmr" and is_double_hybrid(func):
        if "AutoAux" not in parts and not any(w.endswith("/C") for w in parts):
            parts.append("AutoAux")

    if stage in ("sp", "cat", "ani"):
        pop = str(cfg["property"]["population"])
        if pop in KEYWORD_POPULATIONS:
            parts.append(pop)

    if stage == "opt":
        parts.append(str(t["opt_level"]))
        if t["run_freq"]:
            parts.append("FREQ")
    else:
        parts.append("SP")

    parts.append(str(t["scf_conv"]))
    parts.append(str(t["grid"]))

    if cfg["solvation"]["model"] == "CPCM" and solvent != "gas":
        parts.append(f"CPCM({SOLVENT_NAME[solvent]})")

    # Open-shell species need unrestricted Kohn-Sham: the N+-1 ions always, and the
    # neutral too whenever its own multiplicity is not a singlet.
    if stage in ("cat", "ani") or multiplicity != 1:
        parts.append("UKS")

    return "! " + " ".join(parts)


def _blocks(cfg: dict, stage: str, solvent: str, spec=None) -> list[str]:
    out: list[str] = []
    ex = cfg["execution"]
    out.append(f"%pal nprocs {int(ex['nprocs'])} end")
    out.append(f"%maxcore {int(ex['maxcore_mb'])}")

    if cfg["solvation"]["model"] == "SMD" and solvent != "gas":
        smd_name = SMD_SOLVENT_NAME.get(solvent, SOLVENT_NAME[solvent])
        out.append(f'%cpcm\n  smd true\n  SMDsolvent "{smd_name}"\nend')

    if stage == "opt" and cfg["theory"]["run_freq"]:
        temp = float(cfg["theory"]["temperature"])
        if cfg["theory"].get("quasi_rrho", True) is False:
            out.append(f"%freq\n  Temp {temp}\n  QuasiRRHO false\nend")
        else:
            out.append(f"%freq  Temp {temp}  end")

    if stage == "sp" and cfg["theory"].get("stability_check"):
        # Ask ORCA to test the converged SCF for a lower-energy (usually broken-symmetry or
        # unrestricted) solution and to re-converge to it if one exists.
        out.append("%scf\n  StabPerform true\nend")

    if stage in ("sp", "cat", "ani"):
        pop_name = str(cfg["property"]["population"])
        lines = ["%output"]
        if pop_name in POPULATION_KEY:
            lines.append(f"  Print[{POPULATION_KEY[pop_name]}] 1")
        lines += ["  Print[P_Mulliken] 1", "  Print[P_Loewdin] 1", "end"]
        out.append("\n".join(lines))

    if stage == "uv":
        u = cfg["uvvis"]
        tddft_lines = [
            "%tddft",
            f"  nroots {int(u['nroots'])}",
            f"  tda {'true' if u['tda'] else 'false'}",
        ]
        if u.get("triplets"):
            tddft_lines.append("  triplets true")
        if u.get("solvent_eq") == "eq" and cfg["solvation"]["model"] != "none" and solvent != "gas":
            tddft_lines.append("  cpcmeq true")
        tddft_lines.append("end")
        out.append("\n".join(tddft_lines))

    if spec is not None:
        # Elements the stage's basis does not cover get a def2 basis of matching zeta (and
        # the def2-ECP beyond Kr) instead of an ORCA abort; see elements.py.
        from . import elements as E
        block = E.basis_block(stage_basis(cfg, stage), atomic_numbers(spec))
        if block:
            out.append(block)

    if stage == "sp" and cfg["cubes"]["enabled"] and spec is not None:
        block = _plots_block(cfg, spec)
        if block:
            out.append(block)

    return out


def _post_blocks(cfg: dict, stage: str) -> list[str]:
    """Blocks ORCA wants AFTER the coordinates (the nuclear-property block names atoms)."""
    if stage != "nmr":
        return []
    from . import nmr as _nmr
    lines = ["%eprnmr"]
    for el in _nmr.parse_nuclei(cfg["nmr"]["nuclei"]):
        lines.append(f"  Nuclei = all {el} {{ shift }}")
    lines.append("end")
    return ["\n".join(lines), ""]


def _plots_block(cfg: dict, spec) -> str:
    """%plots block requesting frontier-orbital and electron-density cubes.

    ORCA 6 has no ElPot entry in %plots - the electrostatic potential is evaluated
    separately by orca_vpot on the grid of the density cube (see cubes.py).
    """
    from . import elements as E
    basis = stage_basis(cfg, "sp")
    core = E.ecp_core_electrons(basis, atomic_numbers(spec))
    n = int(cfg["cubes"]["grid_points"])
    if core is None:
        from .theme import warn
        warn(f"{spec.name}: {basis} uses non-def2 ECPs whose core electron count is not known "
             "before ORCA runs - frontier-orbital cubes skipped; density and MEP are still generated")
        lines = ["%plots", f"  dim1 {n}", f"  dim2 {n}", f"  dim3 {n}",
                 "  Format Gaussian_Cube", '  ElDens("eldens.cube");']
        if spec.open_shell:
            lines.append('  SpinDens("spindens.cube");')
        lines.append("end")
        return "\n".join(lines)
    try:
        h = spec.homo_index(ecp_core=core)
    except ValueError:
        # Open shell: alpha and beta orbitals differ. The pictures are the alpha SOMO (the
        # highest singly occupied orbital) and the alpha LUMO - op 0 in ORCA's MO() - plus
        # the spin density, which is what an open-shell structure is usually read from.
        ne = spec.n_electrons - core
        n_alpha = (ne + spec.multiplicity - 1) // 2
        return ("%plots\n"
                f"  dim1 {n}\n  dim2 {n}\n  dim3 {n}\n  Format Gaussian_Cube\n"
                f'  MO("homo.cube", {n_alpha - 1}, 0);\n'
                f'  MO("lumo.cube", {n_alpha}, 0);\n'
                '  ElDens("eldens.cube");\n'
                '  SpinDens("spindens.cube");\nend')
    span = {"homo_lumo": 0, "homo_lumo_pm1": 1, "homo_lumo_pm2": 2}[cfg["cubes"]["orbitals"]]
    lines = ["%plots", f"  dim1 {n}", f"  dim2 {n}", f"  dim3 {n}", "  Format Gaussian_Cube"]
    for d in range(span, -1, -1):
        idx = h - d
        tag = "homo" if d == 0 else f"homo-{d}"
        lines.append(f'  MO("{tag}.cube", {idx}, 0);')
    for d in range(0, span + 1):
        idx = h + 1 + d
        tag = "lumo" if d == 0 else f"lumo+{d}"
        lines.append(f'  MO("{tag}.cube", {idx}, 0);')
    lines.append('  ElDens("eldens.cube");')
    lines.append("end")
    return "\n".join(lines)


def _geom_sha256(xyz_path: Path) -> str | None:
    """Short SHA-256 of normalized XYZ lines so geometry/pH/conformer changes invalidate resume."""
    import hashlib
    if not xyz_path.exists():
        return None
    try:
        lines = [line.strip() for line in xyz_path.read_text(encoding="utf-8", errors="replace").splitlines()
                 if line.strip()]
    except OSError:
        return None
    if not lines:
        return None
    return hashlib.sha256("\n".join(lines).encode("utf-8")).hexdigest()[:16]


def write_input(cfg: dict, spec, solvent: str, stage: str,
                geom_xyz: str | None = None, extra_keywords=(),
                basename: str | None = None, spin_alt: bool = False,
                extra_blocks=()) -> Path:
    """Write one ORCA input file for one molecule and return its path.

    Charge and multiplicity come from the molecule, not from the run, so a neutral and a
    cation in the same batch each get their own correct electron count.

    `extra_keywords` are appended to the '!' line and `basename` overrides the output file
    stem; both exist so a saddle-point restart can run a tighter optimization alongside the
    original without overwriting it.
    """
    name = spec.name
    work = Path(cfg["execution"]["work_dir"]) / name / solvent
    work.mkdir(parents=True, exist_ok=True)
    base = basename or f"{name}_{solvent}_{stage}" + ("_alt" if spin_alt else "")

    if stage == "cat":
        charge, mult = spec.ion(-1, alt=spin_alt)      # one electron removed
    elif stage == "ani":
        charge, mult = spec.ion(+1, alt=spin_alt)      # one electron added
    else:
        charge, mult = spec.charge, spec.multiplicity

    kw = keyword_line(cfg, stage, solvent, mult)
    for extra in extra_keywords:
        # Replace rather than duplicate: "! ... Opt ... TightOpt" is ambiguous, and so is
        # giving two grid keywords.
        family = {"Opt": ("Opt", "TightOpt", "LooseOpt", "VeryTightOpt"),
                  "SCF": ("NormalSCF", "TightSCF", "VeryTightSCF", "SloppySCF"),
                  "Grid": ("DefGrid1", "DefGrid2", "DefGrid3")}
        for members in family.values():
            if extra in members:
                kw = " ".join(w for w in kw.split()
                              if w not in members or w == extra)
                break
        if extra not in kw.split():
            kw += f" {extra}"
    body = [kw, ""]
    body += _blocks(cfg, stage, solvent, spec)
    body += [str(b) for b in extra_blocks]
    body.append("")

    if geom_xyz is None:
        geom_xyz = f"{name}_start.xyz"
        src = Path(cfg["execution"]["work_dir"]) / name / f"{name}_start.xyz"
        if src.exists():
            (work / geom_xyz).write_text(src.read_text())
    gsha = _geom_sha256(work / geom_xyz)
    if gsha:
        body.append(f"# dftfig_geom_sha256: {gsha}")
    body.append(f"* xyzfile {charge} {mult} {geom_xyz}")
    body.append("")
    body += _post_blocks(cfg, stage)

    path = work / f"{base}.inp"
    path.write_text("\n".join(body))
    return path


def stage_label(stage: str) -> str:
    return {"opt": "geometry optimization + frequencies",
            "sp": "property single point",
            "cat": "cation single point (N-1)",
            "ani": "anion single point (N+1)",
            "uv": "TDDFT excited states (UV-Vis)",
            "nmr": "GIAO NMR shieldings"}[stage]
