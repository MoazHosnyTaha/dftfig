"""`dft report`: a Word (or Markdown) report with a Methods paragraph written from the run itself.

Every number and every setting in the text is read from the run's own record - the resolved
configuration in manifest.json, the keyword lines ORCA echoed into descriptors.csv, the pKa
source in properties_resolved.csv - never typed here. The point is that the Methods section a
researcher pastes into a manuscript cannot disagree with what was calculated.

Where the run used something this module has no citation for (an unusual functional, a basis
set that is not def2), the text says so and leaves a visible TODO instead of inventing one.
"""
from __future__ import annotations

from pathlib import Path
import re

import pandas as pd

from . import elements as _E
from .citations import CITATIONS
from .orca_io import (stage_basis as orca_io_stage_basis,
                      stage_functional as orca_io_stage_functional)

FIGURE_TITLES = {
    "frontier_orbitals": "Optimized geometry, frontier orbitals and electrostatic potential",
    "speciation": "Acid-base behaviour and net charge versus pH",
    "lipophilicity": "Molecular lipophilicity potential on the molecular surface",
    "mpo_metabolism": "CNS multiparameter score and labile sites",
    "ir_spectrum": "Harmonic infrared spectra",
    "uv_spectrum": "UV-Vis absorption spectra (TDDFT vertical excitations)",
    "nmr_spectrum": "1H NMR spectra (GIAO chemical shifts)",
    "nmr_13c_spectrum": "13C NMR spectra (GIAO chemical shifts)",
    "spin_density": "Atomic spin populations of open-shell molecules",
    "covalent_reactivity": "Covalent reactivity: local electrophilicity and dual descriptor",
}

_SYMBOL_TO_Z = {sym: z for z, sym in enumerate(_E.SYMBOL) if z > 0}
_ECP_TM_4D5D = frozenset(set(range(39, 49)) | {57} | set(range(72, 81)))
_ECP_G13_15 = frozenset({49, 50, 51, 81, 82, 83})
_ECP_G16_18 = frozenset({52, 53, 54, 84, 85, 86})
_ECP_SBLOCK = frozenset({37, 38, 55, 56})
_PP_G13_15 = frozenset({31, 32, 33, 49, 50, 51, 81, 82, 83})
_PP_G16_18 = frozenset({34, 35, 36, 52, 53, 54, 84, 85, 86})

_FUNCTIONAL_REFS = {
    # Range-separated hybrids
    "wb97x-d4": ("chai2008", "najibi2020", "caldeweyher2019"),
    "wb97m-d4": ("mardirossian2016", "najibi2020", "caldeweyher2019"),
    "wb97m-v": ("mardirossian2016", "najibi2018"),
    "wb97x-d3": ("chai2008", "grimme2010"),
    "wb97x-v": ("chai2008", "najibi2018"),
    "cam-b3lyp d3bj": ("yanai2004", "grimme2010", "grimme2011"),
    "cam-b3lyp": ("yanai2004",),
    "lc-blyp": ("becke1988", "lyp1988"),
    # Global hybrids & meta-hybrids
    "b3lyp d3bj": ("becke1993", "lyp1988", "stephens1994", "grimme2010", "grimme2011"),
    "b3lyp": ("becke1993", "lyp1988", "stephens1994"),
    "pbe0 d3bj": ("adamo1999", "grimme2010", "grimme2011"),
    "pbe0": ("adamo1999",),
    "m062x": ("zhao2008",),
    "tpssh d3bj": ("tao2003", "grimme2010", "grimme2011"),
    "tpssh": ("tao2003",),
    # Fast -3c composites
    "r2scan-3c": ("r2scan3c",),
    "pbeh-3c": ("pbeh3c",),
    "b97-3c": ("b973c",),
    "hf-3c": ("hf3c",),
    # Pure meta-GGAs & GGAs
    "r2scan d4": ("furness2020", "caldeweyher2019"),
    "r2scan": ("furness2020",),
    "tpss d3bj": ("tao2003", "grimme2010", "grimme2011"),
    "revtpss": ("tao2003",),
    "bp86 d3bj": ("becke1988", "grimme2010", "grimme2011"),
    "pbe d3bj": ("perdew1996", "grimme2010", "grimme2011"),
    "pbe": ("perdew1996",),
    # Double hybrids
    "b2plyp d3bj": ("grimme2006", "grimme2010", "grimme2011"),
    "revdsd-pbep86-d4/2021": ("santra2019", "caldeweyher2019"),
    "wb97x-2": ("chai2008",),
}
_DISPERSION_REFS = {"d3bj": ("grimme2010", "grimme2011"), "d3zero": ("grimme2010",),
                    "d3": ("grimme2010",), "d4": ("caldeweyher2019",)}
_POPULATION_REFS = {
    "hirshfeld": ("hirshfeld1977",),
    "mbis": ("verstraelen2016",),
    "chelpg": ("breneman1990",),
    "resp": ("bayly1993",),
}


def _basis_refs(basis: str) -> tuple[str, ...]:
    b = str(basis).lower().strip()
    if b.startswith("ma-def2"):
        return ("weigend2005", "zheng2011")
    if b.startswith("def2"):
        return ("weigend2005",)
    if "pcsseg" in b:
        return ("jensen2015",)
    if "pcseg" in b:
        return ("jensen2014",)
    if "cc-pv" in b:
        return ("dunning1989",)
    if b.startswith("6-311"):
        return ("krishnan1980",)
    if b.startswith("6-31"):
        return ("hariharan1973",)
    return ()


class Cites:
    """Numbers citations in order of first use and keeps the reference list."""

    def __init__(self):
        self.order: list[str] = []
        self.todo: list[str] = []

    def __call__(self, *keys) -> str:
        nums = []
        for k in keys:
            if k not in self.order:
                self.order.append(k)
            nums.append(self.order.index(k) + 1)
        nums = sorted(set(nums))
        out, i = [], 0
        while i < len(nums):
            j = i
            while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
                j += 1
            out.append(str(nums[i]) if i == j else
                       (f"{nums[i]}, {nums[j]}" if j == i + 1 else f"{nums[i]}-{nums[j]}"))
            i = j + 1
        return "[" + ", ".join(out) + "]"

    def references(self) -> list[str]:
        return [CITATIONS[k] for k in self.order]


# ----------------------------------------------------------------------------- the data
_FIGURE_COMPANIONS: dict[str, tuple[str, ...]] = {
    "nmr_spectrum": ("nmr_13c_spectrum", "nmr_microsolv_spectrum", "nmr_13c_microsolv_spectrum"),
}


def _read_csv(path: Path):
    """Read a CSV safely, returning None with a warning on empty or corrupt files (L9)."""
    from .theme import warn
    if not path.exists():
        return None
    try:
        if path.stat().st_size == 0:
            warn(f"report: ignoring empty CSV {path.name}")
            return None
        return pd.read_csv(path)
    except (OSError, pd.errors.EmptyDataError, pd.errors.ParserError, UnicodeDecodeError) as exc:
        warn(f"report: could not read {path.name} ({exc}) - skipped")
        return None


def _allowed_figure_stems(cfg: dict) -> list[str]:
    """Ordered list of figure PNG stems enabled by ``figures.which`` plus companion plots (L9)."""
    which = list((cfg.get("figures") or {}).get("which") or [])
    stems: list[str] = []
    for name in which:
        s = str(name).strip()
        if s and s not in stems:
            stems.append(s)
        for comp in _FIGURE_COMPANIONS.get(s, ()):
            if comp not in stems:
                stems.append(comp)
    return stems


def gather(cfg: dict) -> dict:
    """Everything the report reads, from the run folder."""
    from . import provenance

    work = Path(cfg["execution"]["work_dir"])
    manifest = provenance.load(cfg)
    verify = None
    if manifest is not None:
        try:
            verify = provenance.verify(cfg)
        except Exception:                                  # pragma: no cover - defensive
            verify = None
    fig_dir = work / "figures"
    figures = []
    if fig_dir.exists():
        allowed = _allowed_figure_stems(cfg)
        if allowed:
            for stem in allowed:
                p = fig_dir / f"{stem}.png"
                if p.is_file() and not p.name.startswith("_"):
                    figures.append(p)
        else:
            for p in sorted(fig_dir.glob("*.png")):
                if not p.name.startswith("_"):
                    figures.append(p)
    return {
        "work": work, "manifest": manifest, "verify": verify,
        "descriptors": _read_csv(work / "descriptors.csv"),
        "molecules": _read_csv(work / "molecules.csv"),
        "properties": _read_csv(fig_dir / "properties_resolved.csv"),
        "saddles": _read_csv(work / "saddle_history.csv"),
        "ens_summary": _read_csv(work / "ensemble_summary.csv"),
        "uv_summary": _read_csv(work / "uvvis_summary.csv"),
        "nmr_env": _read_csv(work / "nmr_environments.csv"),
        "nmr_env_microsolv": _read_csv(work / "nmr_environments_microsolv.csv"),
        "cluster_opt": _read_csv(work / "cluster_opt_microsolv.csv"),
        "ens_conformers": _read_csv(work / "ensemble_conformers.csv"),
        "pose_strain": _read_csv(work / "pose_strain.csv"),
        "charges_summary": _read_csv(work / "charges" / "charges_summary.csv"),
        "figures": figures,
    }


def _theory_name(functional: str, dispersion: str) -> str:
    d = (dispersion or "none")
    return functional if d.lower() in ("none", "") else f"{functional}-{d}"


def _join(items) -> str:
    items = [str(x) for x in items if str(x)]
    if not items:
        return ""
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def _is_true(val) -> bool:
    return not pd.isna(val) and bool(val)


def _as_bool(val) -> bool:
    if pd.isna(val):
        return False
    if isinstance(val, str):
        return val.strip().lower() == "true"
    return bool(val)


def _in_medium(med: str) -> str:
    return "in the gas phase" if str(med) == "gas" else f"in {med}"


def _in_media(solvents) -> str:
    solvs = [str(x) for x in solvents if str(x)]
    liquids = [x for x in solvs if x != "gas"]
    has_gas = any(x == "gas" for x in solvs)
    if not liquids:
        return "in the gas phase"
    if has_gas:
        return f"in the gas phase and in {_join(liquids)}"
    return f"in {_join(liquids)}"


def _ecp_atomic_numbers(data: dict, heavy_mols: list[str]) -> set[int]:
    """Atomic numbers present across `heavy_mols` from molecules.csv or SP outputs."""
    zs: set[int] = set()
    mol_df = data.get("molecules")
    wanted = set(heavy_mols)
    if mol_df is not None and len(mol_df) and "molecule" in mol_df and "formula" in mol_df:
        sub = mol_df[mol_df["molecule"].isin(wanted)]
        for formula in sub["formula"].dropna():
            for sym in re.findall(r"[A-Z][a-z]?", str(formula)):
                if sym in _SYMBOL_TO_Z:
                    zs.add(_SYMBOL_TO_Z[sym])
    if zs:
        return zs
    work = data.get("work")
    if work is not None:
        from . import parsers
        for name in heavy_mols:
            mdir = Path(work) / name
            if not mdir.is_dir():
                continue
            for sp in sorted(mdir.glob(f"*/{name}_*_sp.out")):
                for sym in parsers.atom_symbols(sp):
                    z = _SYMBOL_TO_Z.get(sym.capitalize())
                    if z:
                        zs.add(z)
    return zs


def _method_basis(functional: str, basis: str) -> str:
    """Composite methods ('-3c') carry their own basis set; don't print a second one."""
    return str(functional) if "3c" in str(functional) else f"{functional}/{basis}"


# ------------------------------------------------------------------------ Methods text
def methods(cfg: dict, data: dict, cite: Cites) -> list[str]:
    """Methods paragraphs written from the run's record."""
    man = data["manifest"] or {}
    c = man.get("config") or cfg
    th, pr, so = c["theory"], c["property"], c["solvation"]
    rn, fu = c["render"], c["fukui"]
    desc = data["descriptors"]
    n = 0 if desc is None or desc.empty else desc["molecule"].nunique()
    orca_vals = (desc["orca_version"].dropna()
                 if desc is not None and "orca_version" in desc else pd.Series(dtype=object))
    orca_v = man.get("orca_version") or (orca_vals.iloc[0] if len(orca_vals) else "")
    paras = []

    # --- geometry and frequencies ---------------------------------------------------
    fn = th["functional"]
    disp = str(th["dispersion"] or "none")
    if fn.lower() not in _FUNCTIONAL_REFS:
        cite.todo.append(f"add the citation for the functional {fn}")
    text = f"{fn} {cite(*_FUNCTIONAL_REFS[fn.lower()])}" if fn.lower() in _FUNCTIONAL_REFS else fn
    if disp.lower() not in ("none", ""):
        dref = _DISPERSION_REFS.get(disp.lower())
        text += f" with the {disp} dispersion correction" + (f" {cite(*dref)}" if dref else "")
        if not dref:
            cite.todo.append(f"add the citation for the dispersion correction {disp}")
    basis = th["basis_opt"]
    if "3c" not in str(fn):
        brefs = _basis_refs(basis)
        if brefs:
            text += f", the {basis} basis set {cite(*brefs)}"
        else:
            text += f", the {basis} basis set"
            cite.todo.append(f"add the citation for the basis set {basis}")
    ri = str(th.get("ri_approx") or "none")
    if ri.lower() != "none":
        text += f", the {ri} approximation" + (f" {cite('neese2009')}" if ri.upper() == "RIJCOSX" else "")
    extras = [x for x in (f"{th['scf_conv']} convergence" if th.get("scf_conv") else "",
                          f"the {th['grid']} integration grid" if th.get("grid") else "") if x]
    if extras:
        text += ", " + _join(extras)
    # A gas job gets no solvent block in its input, so the model applies to the liquids only.
    liquids = [x for x in so["solvents"] if x != "gas"]
    sm = str(so["model"]) if liquids else "none"
    solv_ref = {"smd": "marenich2009", "cpcm": "cpcm"}.get(sm.lower())
    if sm.lower() == "none":
        solv_clause = "in the gas phase"
    else:
        if not solv_ref:
            cite.todo.append(f"add the citation for the solvation model {sm}")
        where, model_scope = f"in {_join(liquids)}", ""
        if len(liquids) < len(so["solvents"]):
            where, model_scope = f"in the gas phase and {where}", f" {where}"
        solv_clause = (f"{where} with {text}, using the {sm} implicit solvent model{model_scope}"
                       + (f" {cite(solv_ref)}" if solv_ref else ""))
    orca_ref = "orca5" if str(orca_v).startswith("5") else "orca6"
    if not str(orca_v).startswith(("5", "6")):
        cite.todo.append("check which ORCA paper to cite for this version")
    if sm.lower() == "none":
        s = (f"Structures were optimized and harmonic vibrational frequencies calculated "
             f"{solv_clause} with {text} in ORCA {orca_v} {cite(orca_ref)}.")
    else:
        s = (f"Structures were optimized and harmonic vibrational frequencies calculated "
             f"{solv_clause} in ORCA {orca_v} {cite(orca_ref)}.")
    if desc is not None and "orca_keywords_opt" in desc:
        kws = desc["orca_keywords_opt"].dropna().value_counts()
        if len(kws) == 1:
            s += f" The ORCA keyword line was `{kws.index[0]}`."
        elif len(kws) > 1:
            s += (" The ORCA keyword lines, as echoed in the outputs, were: "
                  + "; ".join(f"`{k}` for {v} molecule{'s' if v > 1 else ''}" for k, v in kws.items()) + ".")
    if desc is not None and "is_minimum" in desc:
        mins = sum(1 for v in desc.drop_duplicates("molecule")["is_minimum"] if _is_true(v))
        s += f" {mins} of {n} optimized structures are minima (no imaginary frequency)."
        if "saddle_restarts" in desc:
            rs = desc.drop_duplicates("molecule")
            rs = rs[rs["saddle_restarts"].fillna(0) > 0]
            if len(rs):
                sd = data["saddles"]

                def last(m):
                    if sd is None or not len(sd[sd["molecule"] == m]):
                        return ""
                    return f", the last {sd[sd['molecule'] == m].iloc[-1]['strategy']}"
                s += (" Imaginary frequencies were removed by automatic restarts ("
                      + "; ".join(f"{r.molecule}: {int(r.saddle_restarts)} restart"
                                  f"{'s' if r.saddle_restarts > 1 else ''}{last(r.molecule)}"
                                  for r in rs.itertuples()) + ").")
    prot_ph = (c.get("molecules") or {}).get("protonation_ph")
    mol_df = data.get("molecules")
    if prot_ph is not None or (mol_df is not None and "protonation_ph" in mol_df and mol_df["protonation_ph"].notna().any()):
        ph_val = float(prot_ph) if prot_ph is not None else float(mol_df["protonation_ph"].dropna().iloc[0])
        engines: list[str] = []
        changed_desc: list[str] = []
        if mol_df is not None and "protonation_engine" in mol_df:
            raw_eng = [str(x) for x in mol_df["protonation_engine"].dropna()
                       if str(x) and not str(x).startswith("skipped")]
            for eng in sorted(set(raw_eng)):
                if eng.startswith("pkasso:"):
                    model = eng.split(":", 1)[1]
                    ks = ["pkasso"] + {"unipka": ["unipka"], "molgpka": ["molgpka"],
                                       "mixed": ["unipka", "molgpka"]}.get(model, [])
                    engines.append(f"pKasso ({model} model) {cite(*ks)}")
                elif eng == "smarts":
                    engines.append("the built-in SMARTS ionization rules")
                else:
                    engines.append(eng)
            if "protonation_changed" in mol_df:
                for mr in mol_df.itertuples():
                    if _as_bool(getattr(mr, "protonation_changed", False)):
                        iq = getattr(mr, "input_charge", 0)
                        q = getattr(mr, "charge", 0)
                        iq_s = f"{int(iq):+d}" if not pd.isna(iq) and int(iq) else "0"
                        q_s = f"{int(q):+d}" if not pd.isna(q) and int(q) else "0"
                        changed_desc.append(f"{mr.molecule} ({iq_s} to {q_s})")
        eng_text = f" using {_join(engines)}" if engines else ""
        chg_text = (f" Charge states were updated for {_join(changed_desc)}."
                    if changed_desc else " All input structures were already in their dominant microstate.")
        s += (f" Prior to DFT optimization, dominant protonation microspecies at pH {ph_val:g} were "
              f"generated{eng_text}.{chg_text} Physicochemical descriptors (Crippen logP, TPSA, HBD, "
              f"derived logD and CNS MPO) were evaluated on the neutral parent structures so ionization "
              f"was not double-counted.")
    paras.append(s)

    # --- property step, IE/EA, Fukui -------------------------------------------------
    if pr.get("enabled", True):
        fsp = pr.get("functional_sp") or fn
        refs2 = list(_FUNCTIONAL_REFS.get(str(fsp).lower(), ()))
        if str(fsp).lower() not in _FUNCTIONAL_REFS:
            cite.todo.append(f"add the citation for the property functional {fsp}")
        if "3c" not in str(fsp):
            brefs2 = _basis_refs(pr["basis_sp"])
            if brefs2:
                refs2.extend(brefs2)
            else:
                cite.todo.append(f"add the citation for the property basis set {pr['basis_sp']}")
        pop = pr.get("population", "Hirshfeld")
        pop_refs = _POPULATION_REFS.get(str(pop).lower(), ())
        cite_str = f" {cite(*refs2)}" if refs2 else ""
        s = (f"Electronic properties were taken from single-point calculations at "
             f"{_method_basis(fsp, pr['basis_sp'])}{cite_str} on the optimized geometries, "
             f"with {pop} atomic populations"
             + (f" {cite(*pop_refs)}" if pop_refs else "") + ".")
        if desc is not None and "IE_eV_deltascf" in desc and desc["IE_eV_deltascf"].notna().any():
            s += (f" Ionization energies and electron affinities are reported as Koopmans values "
                  f"(the negative orbital energies) {cite('koopmans1934')} and as delta-SCF values from "
                  f"single points with one electron removed or added at the same geometry.")
            if "IE_eV_adiabatic" in desc and desc["IE_eV_adiabatic"].notna().any():
                s += (" Adiabatic ionization energies and electron affinities were obtained from ions "
                      "re-optimized at the geometry-optimization level, each followed by a single point "
                      "at the property level; they are electronic energy differences without "
                      "zero-point correction.")
        if fu.get("enabled", True):
            s += (f" Condensed Fukui functions were obtained by finite differences of the {pop} charges "
                  f"of the N, N+1 and N-1 electron species {cite('yang1986')}.")
            has_cov = (
                (desc is not None and "max_omega_plus_eV" in desc and desc["max_omega_plus_eV"].notna().any())
                or any(p.stem == "covalent_reactivity" for p in data.get("figures", ()))
            )
            if has_cov:
                s += (f" Global electrophilicity {cite('parr1999')}, atom-condensed local electrophilicity "
                      f"(omega_k+ = omega * f_k+) {cite('chattaraj2003')} and the dual descriptor "
                      f"(Delta f_k = f_k+ - f_k-) {cite('morell2005')} were derived from the same "
                      f"condensed Fukui tables.")
        if desc is not None and "ecp_core_electrons" in desc and desc["ecp_core_electrons"].fillna(0).gt(0).any():
            heavy = sorted(desc.loc[desc["ecp_core_electrons"].fillna(0) > 0, "molecule"].unique())
            zs = _ecp_atomic_numbers(data, heavy)
            sp_basis = orca_io_stage_basis(c, "sp")
            sp_fam = _E.family(sp_basis)
            if sp_fam.ecp_kind == "pp":
                pp_refs: list[str] = []
                if zs & _PP_G13_15:
                    pp_refs.append("metz2000")
                if zs & _PP_G16_18:
                    pp_refs.append("peterson2003")
                pp_cite = f" {cite(*pp_refs)}" if pp_refs else ""
                s += (f" For {_join(heavy)}, core electrons were replaced by the effective core "
                      f"potentials paired with the {sp_basis} basis set{pp_cite}.")
                other_pp = {z for z in zs if z >= 21} - (_PP_G13_15 | _PP_G16_18)
                if other_pp or not zs:
                    cite.todo.append(f"cite the pseudopotential paper(s) for the heavy elements "
                                     f"treated with {sp_basis}")
            else:
                ecp_refs = ["weigend2005"]
                if zs & _ECP_TM_4D5D:
                    ecp_refs.append("andrae1990")
                if zs & _ECP_G13_15:
                    ecp_refs.append("metz2000")
                if zs & _ECP_G16_18:
                    ecp_refs.append("peterson2003")
                s += (f" For elements beyond krypton ({_join(heavy)}) the def2 effective core potentials "
                      f"{cite(*ecp_refs)} replaced the core electrons; "
                      f"elements not covered by a chosen basis set received the def2 basis of matching "
                      f"zeta (recorded in the ORCA inputs).")
                if zs & _ECP_SBLOCK:
                    cite.todo.append("cite the def2-ECP paper for heavy s-block elements "
                                     "(Rb, Sr, Cs, Ba: Leininger et al. 1996)")
                elif not (zs & (_ECP_TM_4D5D | _ECP_G13_15 | _ECP_G16_18)):
                    cite.todo.append("cite the element-specific def2-ECP paper for the heavy "
                                     "elements present")
        if desc is not None and "open_shell" in desc and desc["open_shell"].fillna(False).astype(bool).any():
            osh = desc[desc["open_shell"].fillna(False).astype(bool)].drop_duplicates("molecule")
            s2 = ""
            if "S2" in osh:
                s2 = "; <S²> was " + ", ".join(f"{r.molecule} {r.S2:.3f} (ideal {r.S2_ideal:.3f})"
                                              for r in osh.itertuples() if pd.notna(r.S2))
            s += (f" Open-shell species ({_join(list(osh['molecule']))}) were treated with "
                  f"unrestricted Kohn-Sham theory{s2}. Their frontier orbitals are reported per "
                  f"spin (alpha SOMO and LUMO in the figures).")
        if desc is not None and "e_lumo_eV" in desc:
            pos = int((desc.drop_duplicates('molecule')["e_lumo_eV"] > 0).sum())
            if pos:
                s += (f" The LUMO energy is positive at this level for {pos} of {n} molecules (an "
                      f"unbound virtual orbital), so the HOMO-LUMO gap is reported but is not an "
                      f"excitation energy.")
        paras.append(s)

    # --- surfaces ---------------------------------------------------------------------
    libs = man.get("libraries", {})
    pym = libs.get("pymol")
    s = (f"Orbital isosurfaces are drawn at +/-{rn['orbital_isovalue']} a.u. and the electrostatic "
         f"potential is mapped on the {rn['density_isovalue']} a.u. density surface with one colour "
         f"range shared by all panels"
         + (f", rendered with PyMOL {pym} {cite('pymol')}" if pym else "") + ".")
    if desc is not None and "esp_vs_max_kcal" in desc and desc["esp_vs_max_kcal"].notna().any():
        iso_esp = float((c.get("cubes") or {}).get("esp_analysis_isovalue", 0.001))
        s += (f" Quantitative Politzer-Murray surface electrostatic potential descriptors (Vs,max, "
              f"Vs,min, surface areas, average deviation Pi, variance sigma_tot^2 and balance "
              f"parameter nu) {cite('politzer2001', 'murray2011')} were evaluated on the native "
              f"rho = {iso_esp:g} a.u. density isosurface, with per-atom extrema partitioned by "
              f"van der Waals-scaled distance and directional halogen/chalcogen sigma-hole maxima "
              f"sampled over 45-degree rear polar caps along each covalent bond extension.")
    paras.append(s)

    # --- derived properties -------------------------------------------------------------
    props = data["properties"]
    s = (f"Molecular weight, topological polar surface area and hydrogen-bond donor counts were "
         f"calculated with RDKit {libs.get('rdkit', '')} {cite('rdkit')} and logP by the Crippen method "
         f"{cite('wildman1999')}.")
    if props is not None and "pKa_source" in props:
        src = sorted({str(x) for x in props["pKa_source"].dropna()})
        names = []
        for x in src:
            if x.startswith("pkasso"):
                model = x.split(":", 1)[1] if ":" in x else ""
                ks = ["pkasso"] + {"unipka": ["unipka"], "molgpka": ["molgpka"],
                                   "mixed": ["unipka", "molgpka"]}.get(model, [])
                names.append(f"pKasso with the {model or 'default'} model {cite(*ks)}")
            elif x in ("predict", "predicted", "smarts", "built-in", "builtin"):
                names.append("the built-in table of class-average pKa values (a lookup, accurate to "
                             "about 1.5 units for the classes it knows)")
            else:
                names.append(x)
        if names:
            s += f" pKa values came from {_join(names)}."
        s += (" logD(7.4) was derived from the Crippen logP and the neutral fraction of an "
              "independent-site Henderson-Hasselbalch model, which is a lower bound for strong bases.")
        if "cns_mpo" in props:
            s += f" The CNS multiparameter score follows Wager et al. {cite('wager2010')}."
    paras.append(s)
    if libs.get("morfeus"):
        paras[-1] += (f" Steric and shape descriptors were calculated from the optimized geometries "
                      f"with MORFEUS {libs['morfeus']} {cite('morfeus')}.")
    if data.get("nmr_env") is not None and len(data["nmr_env"]):
        nm_ = c.get("nmr") or cfg.get("nmr", {})
        fn = orca_io_stage_functional(c, "nmr")
        basis = nm_.get("basis") or pr["basis_sp"]
        nmr_refs = list(_FUNCTIONAL_REFS.get(str(fn).lower(), ()))
        if str(fn).lower() not in _FUNCTIONAL_REFS:
            cite.todo.append(f"add the citation for the NMR functional {fn}")
        if "3c" not in str(fn):
            nbrefs = _basis_refs(basis)
            if nbrefs:
                nmr_refs.extend(nbrefs)
            else:
                cite.todo.append(f"add the citation for the NMR basis set {basis}")
        nmr_lvl_cite = f" {cite(*nmr_refs)}" if nmr_refs else ""
        src = sorted({str(x).split(" over ")[0] for x in data["nmr_env"]["source"].dropna()})
        els = (sorted(set(data["nmr_env"]["element"].dropna().astype(str)),
                      key=lambda e: (0 if e == "H" else 1 if e == "C" else 9, e))
               if "element" in data["nmr_env"] else ["H"])
        nuc_labels = [{"H": "1H", "C": "13C"}.get(e, e) for e in els]
        nuc_str = _join(nuc_labels) or "1H"
        extra_nmr = []
        if "H" in els:
            extra_nmr.append("Shifts of OH, NH and SH protons are not reliable in an implicit solvent.")
        if "C" in els:
            extra_nmr.append("13C spectra are plotted as broadband proton-decoupled singlets.")
        extra_txt = (" " + " ".join(extra_nmr)) if extra_nmr else ""
        paras.append(
            f"{nuc_str} NMR isotropic shieldings were calculated with the gauge-including atomic orbital (GIAO) "
            f"method {cite('ditchfield1974', 'wolinski1990')} at {_method_basis(fn, basis)}{nmr_lvl_cite} "
            f"on the optimized geometries {_in_media(so['solvents'])} in ORCA {orca_v}. Chemical shifts are "
            f"delta = sigma(ref) - sigma, "
            f"with the reference ({nm_.get('reference_smiles', 'C[Si](C)(C)C')}) optimized and its "
            f"shielding calculated at the same level. Nuclei equivalent by molecular graph symmetry "
            f"(topological connectivity) were averaged (note: diastereotopic nuclei are grouped by "
            f"connectivity rather than fast exchange), so each environment is one line, and no "
            f"spin-spin coupling is modelled."
            f"{extra_txt} The shifts are from the {_join(src) or 'single optimized structure'}.")
        ms = data.get("nmr_env_microsolv")
        if ms is not None and len(ms):
            n_solv = int(nm_.get("explicit_solvent") or 0)
            co = data.get("cluster_opt")
            pre = bool(nm_.get("cluster_xtb_preopt", True))
            s = (f"For the cluster-continuum shifts, ORCA's SOLVATOR placed {n_solv} explicit "
                 f"{_join(sorted({str(x) for x in ms['medium'].dropna()})) if 'medium' in ms else 'solvent'} molecules "
                 f"around each optimized solute (stochastic placement with GFN2-xTB {cite('gfn2')} and the "
                 f"ALPB continuum {cite('alpb')}). ")
            if nm_.get("solvator_random"):
                s += ("The placement used a random seed (RANDOMSOLV), so these clusters cannot be "
                      "regenerated from the inputs. ")
            if pre:
                s += ("Each cluster was pre-relaxed with GFN2-xTB/ALPB, and its numerical xTB Hessian was "
                      "used as the initial Hessian of the subsequent cluster optimization at the same DFT level "
                      "and with the same continuum as the isolated solutes (no frequencies). ")
            else:
                s += ("Each cluster was optimized at the same DFT level and with the same continuum as the "
                      "isolated solutes (no frequencies). ")
            if co is not None and len(co) and "converged" in co:
                conv = co["converged"].astype(str).str.lower().eq("true")
                cont_clause = ""
                if "restarts" in co:
                    restarted = co[conv & (co["restarts"].fillna(0).astype(int) > 0)]
                    if len(restarted):
                        items = [
                            f"{r.molecule}/{r.solvent}: {int(r.restarts)} restart"
                            f"{'s' if int(r.restarts) > 1 else ''}"
                            for r in restarted.itertuples()
                        ]
                        cont_clause = f" ({len(restarted)} after automatic continuation: {'; '.join(items)})"
                s += (f"{int(conv.sum())} of {len(co)} cluster optimizations converged to ORCA's default "
                      f"criteria{cont_clause}; only converged clusters were used. ")
            s += ("Shieldings were computed for the whole cluster at the NMR level and only the solute "
                  "atoms were kept, referenced to the same TMS shielding. Each cluster is a single "
                  "stochastic sample of the solvent shell.")
            paras.append(s)
    if data.get("uv_summary") is not None and len(data["uv_summary"]):
        u = c.get("uvvis") or cfg.get("uvvis", {})
        fn = orca_io_stage_functional(c, "uv")
        uv_refs = list(_FUNCTIONAL_REFS.get(str(fn).lower(), ()))
        if "3c" not in str(fn):
            uv_refs.extend(_basis_refs(pr["basis_sp"]))
        uv_lvl_cite = f" {cite(*uv_refs)}" if uv_refs else ""
        paras.append(
            f"Vertical excitation energies and oscillator strengths were calculated by time-dependent "
            f"density functional theory at {_method_basis(fn, pr['basis_sp'])}{uv_lvl_cite} on the optimized geometries "
            f"{_in_media(so['solvents'])}, with {u.get('nroots', '')} singlet states"
            + (f" in the Tamm-Dancoff approximation {cite('tda1999')}" if u.get("tda", True) else "")
            + f" in ORCA {orca_v}. These are vertical transitions: they carry no vibronic structure, "
            f"and the spectrum is a sum of Gaussians placed on them.")
    if data.get("ens_summary") is not None and len(data["ens_summary"]):
        en = c.get("ensemble") or cfg.get("ensemble", {})
        temp = th.get("temperature", "")
        alpb = en.get("xtb_implicit_solvent", True)
        paras.append(
            f"Conformers were searched with the GOAT algorithm {cite('goat')} in ORCA {orca_v}, "
            f"using GFN2-xTB {cite('gfn2')}" + (f" with the ALPB implicit solvent {cite('alpb')}" if alpb else "")
            + f". Conformers within {en.get('window_kcal', 3.0)} kcal/mol of the lowest, at most "
            f"{en.get('max_dft', 5)} per molecule, were re-optimized with the same density functional "
            f"method as the main calculations and ranked by the free energy "
            f"G = E(property single point) + [G - E] from the frequency job at the optimization level, "
            f"at {temp} K. Structures that coincided after re-optimization (heavy-atom RMSD below "
            f"{en.get('duplicate_rmsd', 0.15)} A and free-energy difference below "
            f"{en.get('duplicate_dg', 0.1)} kcal/mol) were counted once, and conformers with an "
            f"imaginary frequency were left out of the weights unless none was a minimum. Descriptors "
            f"are Boltzmann-weighted means over the conformers that were calculated.")
    ps_df = data.get("pose_strain")
    if ps_df is not None and len(ps_df):
        st_cfg = c.get("strain") or cfg.get("strain", {})
        relax_h = bool(st_cfg.get("relax_hydrogens", True))
        levels = ({str(x).strip().lower() for x in ps_df["energy_level"].dropna()}
                  if "energy_level" in ps_df else {"sp"})
        opt_only = levels == {"opt"}
        if opt_only:
            eval_clause = (
                "Hydrogen positions on each supplied 3D pose were relaxed at the geometry-optimization "
                "level while holding all heavy atoms fixed (ORCA OptimizeHydrogens), and energies were "
                "compared directly at the optimization level in the same implicit medium, "
                if relax_h else
                "Each supplied 3D pose was evaluated directly with a single-point calculation at the "
                "geometry-optimization level in the same implicit medium, "
            )
        else:
            eval_clause = (
                "Hydrogen positions on each supplied 3D pose were relaxed at the geometry-optimization "
                "level while holding all heavy atoms fixed (ORCA OptimizeHydrogens), followed by a "
                "single-point calculation at the property level in the same implicit medium, "
                if relax_h else
                "Each supplied 3D pose was evaluated directly with a single-point calculation at the "
                "property level in the same implicit medium, "
            )
        paras.append(
            f"Bioactive pose conformational strain was evaluated against the unconstrained solution "
            f"DFT minimum (electronic energy differences without harmonic free-energy corrections, "
            f"following the triage thresholds of Perola and Charifson {cite('perola2004')}). "
            f"{eval_clause}"
            f"and symmetry-corrected heavy-atom RMSD values were computed with RDKit {cite('rdkit')}.")
    chg_df = data.get("charges_summary")
    if chg_df is not None and len(chg_df):
        schemes = sorted({str(x) for x in chg_df["scheme"].dropna()}) if "scheme" in chg_df else []
        fmts_s = sorted({f.strip() for row in chg_df["formats"].dropna() for f in str(row).split(",") if f.strip()}) if "formats" in chg_df else []
        sym_any = bool(chg_df["symmetry_averaged"].map(_as_bool).any()) if "symmetry_averaged" in chg_df else False
        paras.append(
            f"DFT partial charges ({_join(schemes) or 'property scheme'}) on the optimized geometries "
            f"were exported to {_join(fmts_s) or 'mol2, pqr and sdf'} format"
            + (" after averaging topologically equivalent atoms" if sym_any else "")
            + " with exact integer net-charge conservation to six decimal places for molecular "
              "dynamics and docking workflows.")
    return paras


def provenance_text(data: dict) -> str:
    man = data["manifest"]
    if man is None:
        return ("No manifest.json was found in the run folder, so the settings and file checksums "
                "could not be reported. Re-run a stage to write one.")
    commit = (man.get("dftfig_commit") or "")[:7]
    dirty = man.get("dftfig_commit_dirty")
    s = (f"dftfig {man.get('dftfig_version', '')}"
         + (f" (commit {commit}{', with uncommitted changes' if dirty else ''})" if commit else "")
         + f", configuration hash {man.get('config_sha', '')}, ORCA {man.get('orca_version', '')}, "
         f"generated {man.get('generated_utc', '')}.")
    libs = {k: v for k, v in (man.get("libraries") or {}).items() if v and str(v).strip()}
    if libs:
        s += " Library versions: " + ", ".join(f"{k} {v}" for k, v in libs.items()) + "."
    v = data["verify"]
    if v is not None:
        n_failed = len(v.get("failed_outputs") or [])
        bad = len(v["missing"]) + len(v["changed"]) + len(v["unlisted"]) + n_failed
        s += (f" Verification against the manifest at the time of this report: {v['ok']} file(s) match"
              + ("; none missing, changed, failed or unlisted." if not bad else
                 f"; {len(v['missing'])} missing, {len(v['changed'])} changed, "
                 f"{n_failed} failed output(s), {len(v['unlisted'])} not in the manifest."))
    return s


# --------------------------------------------------------------------------- the blocks
def _f(x, n=2, na: str = ""):
    if pd.isna(x):
        return na
    v = float(x)
    if abs(v) < 0.5 * (10 ** (-n)):
        v = 0.0
    return f"{v:.{n}f}"


def build_blocks(cfg: dict) -> tuple[list, Cites]:
    """The report as a list of ('h1'|'h2'|'p'|'table'|'image'|'list', ...) blocks."""
    data = gather(cfg)
    cite = Cites()
    blocks: list = [("h1", "dftfig report")]
    if data["descriptors"] is None or data["descriptors"].empty:
        blocks.append(("p", "No descriptors.csv was found in the run folder; run `dft run` first."))
        return blocks, cite
    desc = data["descriptors"]

    blocks += [("h2", "Methods"), *[("p", t) for t in methods(cfg, data, cite)]]

    blocks.append(("h2", "Molecules"))
    d1 = desc.drop_duplicates("molecule")
    mol = data["molecules"]
    lowest = (d1.set_index("molecule")["lowest_freq_cm-1"] if "lowest_freq_cm-1" in d1 else None)
    rows = []
    for r in d1.itertuples():
        formula = charge = ""
        if mol is not None and r.molecule in set(mol["molecule"]):
            m = mol[mol["molecule"] == r.molecule].iloc[0]
            formula = "" if pd.isna(m["formula"]) else str(m["formula"])
            charge = "" if pd.isna(m["charge"]) else (f"{int(m['charge']):+d}" if int(m["charge"]) else "0")
            if "protonation_changed" in m.index and _as_bool(m["protonation_changed"]):
                iq = m.get("input_charge")
                ph_m = m.get("protonation_ph")
                if not pd.isna(iq) and not pd.isna(ph_m):
                    iq_s = f"{int(iq):+d}" if int(iq) else "0"
                    charge = f"{charge} (from {iq_s} at pH {float(ph_m):g})"
        freq = _f(lowest[r.molecule], 1) if lowest is not None else ""
        is_min_raw = getattr(r, "is_minimum", None)
        min_cell = "-" if pd.isna(is_min_raw) else ("yes" if bool(is_min_raw) else "NO")
        restarts_raw = getattr(r, "saddle_restarts", 0)
        restarts_str = str(int(0 if pd.isna(restarts_raw) else restarts_raw))
        rows.append([str(r.molecule), formula, charge, restarts_str, freq, min_cell])
    blocks.append(("table", ["Molecule", "Formula", "Charge", "Restarts", "Lowest frequency (cm-1)",
                             "Minimum"], rows,
                   "Optimized structures. Restarts: saddle-point restarts needed."))

    cols = [("e_homo_eV", "HOMO (eV)"), ("e_lumo_eV", "LUMO (eV)"), ("gap_eV", "Gap (eV)"),
            ("IE_eV_koopmans", "IE Koopmans (eV)"), ("IE_eV_deltascf", "IE delta-SCF (eV)"),
            ("EA_eV_deltascf", "EA delta-SCF (eV)"), ("dipole_D", "Dipole (D)")]
    cols = [(k, h) for k, h in cols if k in desc]
    med = cfg["figures"].get("reference_solvent") or None
    has_med = bool(med and "medium" in desc and (desc["medium"] == med).any())
    sub = desc[desc["medium"] == med] if has_med else desc
    rows = [[str(r["molecule"])] + [_f(r[k]) for k, _ in cols] for _, r in sub.drop_duplicates("molecule").iterrows()]
    blocks.append(("table", ["Molecule"] + [h for _, h in cols], rows,
                   "Electronic descriptors from the property step"
                   + (f" {_in_medium(med)}." if has_med else ".")))

    if "esp_vs_max_kcal" in sub.columns and sub["esp_vs_max_kcal"].notna().any():
        esp_cols = [
            ("esp_vs_max_kcal", "Vs,max (kcal/mol)"),
            ("esp_vs_min_kcal", "Vs,min (kcal/mol)"),
            ("esp_area_total_A2", "Area (A^2)"),
            ("esp_pi_kcal", "Pi (kcal/mol)"),
            ("esp_var_pos_kcal2", "sigma_+^2"),
            ("esp_var_neg_kcal2", "sigma_-^2"),
            ("esp_var_tot_kcal2", "sigma_tot^2"),
            ("esp_nu", "nu"),
        ]
        esp_cols = [(k, h) for k, h in esp_cols if k in sub.columns]
        esp_rows = []
        for _, r in sub.drop_duplicates("molecule").iterrows():
            if pd.isna(r.get("esp_vs_max_kcal")):
                continue
            esp_rows.append([str(r["molecule"])] + [
                _f(r[k], 3 if k == "esp_nu" else (1 if k == "esp_area_total_A2" else 2), na="—")
                for k, _ in esp_cols
            ])
        if esp_rows:
            blocks.append(("table", ["Molecule"] + [h for _, h in esp_cols], esp_rows,
                           "Quantitative Politzer-Murray ESP surface descriptors on the electron-density "
                           "isosurface" + (f" {_in_medium(med)}." if has_med else ".")))

    ps_df = data.get("pose_strain")
    if ps_df is not None and len(ps_df):
        has_ens_col = ("pose_strain_vs_ensemble_kcal" in ps_df.columns
                       and ps_df["pose_strain_vs_ensemble_kcal"].notna().any())
        p_head = ["Molecule", "Medium", "Delta E_strain (kcal/mol)"]
        if has_ens_col:
            p_head.append("vs GOAT ensemble (kcal/mol)")
        p_head += ["Heavy RMSD (A)", "Triage", "Status"]
        p_rows = []
        for _, r in ps_df.iterrows():
            row_cells = [str(r.get("molecule", "")), str(r.get("medium", "")),
                         _f(r.get("pose_strain_kcal"), 2)]
            if has_ens_col:
                row_cells.append(_f(r.get("pose_strain_vs_ensemble_kcal"), 2))
            row_cells += [
                _f(r.get("pose_heavy_rmsd_A"), 3),
                "" if pd.isna(r.get("pose_strain_class")) else str(r.get("pose_strain_class")),
                "" if pd.isna(r.get("status")) else str(r.get("status")),
            ]
            p_rows.append(row_cells)
        blocks.append(("table", p_head, p_rows,
                       "Bioactive / docked pose conformational strain relative to the unconstrained "
                       "solution DFT minimum (electronic energy differences; < 3 low, 3-5 moderate, > 5 high kcal/mol)."))

    chg_df = data.get("charges_summary")
    if chg_df is not None and len(chg_df):
        c_rows = []
        for _, r in chg_df.iterrows():
            q_net = "" if pd.isna(r.get("net_charge")) else f"{int(r['net_charge']):+d}" if int(r["net_charge"]) else "0"
            c_rows.append([
                str(r.get("molecule", "")),
                str(r.get("medium", "")),
                str(r.get("scheme", "")),
                "yes" if _as_bool(r.get("symmetry_averaged")) else "no",
                q_net,
                _f(r.get("conserved_sum"), 6),
                str(r.get("formats", "")),
            ])
        blocks.append(("table", ["Molecule", "Medium", "Scheme", "Sym-avg", "Net Q", "Exported sum", "Formats"],
                       c_rows,
                       "Exported integer-conserved partial-charge files for MD parameterization and docking."))

    def _nmr_env_tags(r, is_h: bool) -> str:
        tags: list[str] = []
        if is_h and _as_bool(getattr(r, "exchangeable", False)):
            tags.append("exchangeable")
        if _as_bool(getattr(r, "diastereotopic", False)):
            tags.append("diastereotopic*")
        return (", " + ", ".join(tags)) if tags else ""

    nme = data.get("nmr_env")
    if nme is not None and len(nme):
        multi_med = "medium" in nme.columns and nme["medium"].dropna().nunique() > 1
        nrows = []
        has_diast_h = False
        for (mname, med_val), g in nme[nme["element"] == "H"].groupby(["molecule", "medium"], sort=False):
            parts = []
            for r in g.sort_values("shift_ppm", ascending=False).itertuples():
                if _as_bool(getattr(r, "diastereotopic", False)):
                    has_diast_h = True
                parts.append(f"{r.shift_ppm:.2f} ({int(r.n_atoms)}H{_nmr_env_tags(r, True)})")
            nrows.append([mname, str(med_val), "; ".join(parts)] if multi_med else [mname, "; ".join(parts)])
        if nrows:
            cols_h = (["Molecule", "Medium", "Computed 1H shifts, ppm (protons)"] if multi_med
                      else ["Molecule", "Computed 1H shifts, ppm (protons)"])
            cap_h = ("GIAO shifts against the computed reference, one entry per proton "
                     "environment. No coupling is modelled.")
            if has_diast_h:
                cap_h += (" * Diastereotopic nuclei are averaged by topological connectivity; "
                          "individual nuclei are chemically inequivalent.")
            blocks.append(("table", cols_h, nrows, cap_h))
        c13_rows = []
        has_diast_c = False
        for (mname, med_val), g in nme[nme["element"] == "C"].groupby(["molecule", "medium"], sort=False):
            parts = []
            for r in g.sort_values("shift_ppm", ascending=False).itertuples():
                if _as_bool(getattr(r, "diastereotopic", False)):
                    has_diast_c = True
                parts.append(f"{r.shift_ppm:.1f} ({int(r.n_atoms)}C{_nmr_env_tags(r, False)})")
            c13_rows.append([mname, str(med_val), "; ".join(parts)] if multi_med else [mname, "; ".join(parts)])
        if c13_rows:
            cols_c = (["Molecule", "Medium", "Computed 13C shifts, ppm (carbons)"] if multi_med
                      else ["Molecule", "Computed 13C shifts, ppm (carbons)"])
            cap_c = ("GIAO 13C chemical shifts against the computed reference, one entry per "
                     "symmetry-equivalent carbon environment (proton-decoupled).")
            if has_diast_c:
                cap_c += (" * Diastereotopic carbons are averaged by topological connectivity; "
                          "individual sites are chemically inequivalent.")
            blocks.append(("table", cols_c, c13_rows, cap_c))

    nms = data.get("nmr_env_microsolv")
    if nms is not None and len(nms) and "element" in nms:
        ms_rows = []
        has_ms_diast_h = False
        for (mname, med_val), g in nms[nms["element"] == "H"].groupby(["molecule", "medium"], sort=False):
            parts = []
            for r in g.sort_values("shift_ppm", ascending=False).itertuples():
                if _as_bool(getattr(r, "diastereotopic", False)):
                    has_ms_diast_h = True
                parts.append(f"{r.shift_ppm:.2f} ({int(r.n_atoms)}H{_nmr_env_tags(r, True)})")
            ms_rows.append([str(mname), str(med_val), "; ".join(parts)])
        if ms_rows:
            cap_msh = ("Cluster-continuum GIAO 1H shifts (explicit solvent shell + continuum) "
                       "against the computed reference, solute atoms only. Each cluster is a "
                       "single stochastic sample of the solvent shell.")
            if has_ms_diast_h:
                cap_msh += (" * Diastereotopic nuclei are averaged by topological connectivity; "
                            "individual nuclei are chemically inequivalent.")
            blocks.append(("table", ["Molecule", "Medium", "Cluster-continuum 1H shifts, ppm (protons)"],
                           ms_rows, cap_msh))
        ms_c13_rows = []
        has_ms_diast_c = False
        for (mname, med_val), g in nms[nms["element"] == "C"].groupby(["molecule", "medium"], sort=False):
            parts = []
            for r in g.sort_values("shift_ppm", ascending=False).itertuples():
                if _as_bool(getattr(r, "diastereotopic", False)):
                    has_ms_diast_c = True
                parts.append(f"{r.shift_ppm:.1f} ({int(r.n_atoms)}C{_nmr_env_tags(r, False)})")
            ms_c13_rows.append([str(mname), str(med_val), "; ".join(parts)])
        if ms_c13_rows:
            cap_msc = ("Cluster-continuum GIAO 13C shifts (explicit solvent shell + continuum) "
                       "against the computed reference, solute carbons only.")
            if has_ms_diast_c:
                cap_msc += (" * Diastereotopic carbons are averaged by topological connectivity; "
                            "individual sites are chemically inequivalent.")
            blocks.append(("table", ["Molecule", "Medium", "Cluster-continuum 13C shifts, ppm (carbons)"],
                           ms_c13_rows, cap_msc))

    co = data.get("cluster_opt")
    if co is not None and len(co):
        crows = []
        for _, r in co.iterrows():
            n_atoms = "" if pd.isna(r.get("n_atoms")) else str(int(r["n_atoms"]))
            pre = "yes" if _as_bool(r.get("xtb_preopt")) else "no"
            tot = r.get("total_cycles") if "total_cycles" in co.columns and not pd.isna(r.get("total_cycles")) else r.get("cycles")
            cycles = "" if pd.isna(tot) else str(int(tot))
            restarts = "0" if ("restarts" not in co.columns or pd.isna(r.get("restarts"))) else str(int(r["restarts"]))
            conv = "yes" if _as_bool(r.get("converged")) else "NO"
            state = "" if pd.isna(r.get("state")) else str(r["state"])
            crows.append([str(r.get("molecule", "")), str(r.get("solvent", "")),
                          n_atoms, pre, restarts, cycles, conv, state])
        blocks.append(("table", ["Molecule", "Solvent", "Cluster atoms", "xTB pre-opt",
                                 "Restarts", "Cycles", "Converged", "Status"], crows,
                       "Microsolvation cluster optimization convergence. Restarts: automatic "
                       "continuations required. Only converged clusters enter the cluster-continuum NMR table."))

    uvs = data.get("uv_summary")
    if uvs is not None and len(uvs):
        def nm(r, a, b):
            return "" if pd.isna(r[a]) else f"{r[a]:.0f} ({r[b]:.3f})"
        multi_uv = "medium" in uvs.columns and uvs["medium"].dropna().nunique() > 1
        urows = [
            ([r["molecule"], str(r["medium"]), str(int(r["n_states"])),
              nm(r, "first_bright_nm", "first_bright_fosc"),
              nm(r, "strongest_nm", "strongest_fosc"), f"{r['last_state_nm']:.0f}"]
             if multi_uv else
             [r["molecule"], str(int(r["n_states"])),
              nm(r, "first_bright_nm", "first_bright_fosc"),
              nm(r, "strongest_nm", "strongest_fosc"), f"{r['last_state_nm']:.0f}"])
            for _, r in uvs.iterrows()
        ]
        ucols = (["Molecule", "Medium", "States", "First bright band, nm (f)",
                  "Strongest band, nm (f)", "Last computed state (nm)"]
                 if multi_uv else
                 ["Molecule", "States", "First bright band, nm (f)",
                  "Strongest band, nm (f)", "Last computed state (nm)"])
        blocks.append(("table", ucols, urows,
                       "TDDFT vertical excitations. A bright band is one with oscillator strength "
                       "f of at least 0.01. The spectrum is complete only down to the wavelength of "
                       "the last computed state."))

    ens = data.get("ens_summary")
    if ens is not None and len(ens):
        def pm(r, col):
            if col not in r or pd.isna(r[col]):
                return ""
            sd_col = col + "_sd"
            if sd_col in r and not pd.isna(r[sd_col]):
                return f"{r[col]:.2f} \u00b1 {r[sd_col]:.2f}"
            return f"{r[col]:.2f}"

        def one(r, col):
            return _f(r[col + "_input_structure"], 2) if col + "_input_structure" in r and not pd.isna(
                r[col + "_input_structure"]) else ""
        erows = [[r["molecule"], str(int(r["n_goat_in_window"])), str(int(r["n_dft"])),
                  str(int(r["n_distinct"])), f"{r['effective_n']:.2f}", pm(r, "gap_eV"),
                  one(r, "gap_eV"), pm(r, "dipole_D"), one(r, "dipole_D")] for _, r in ens.iterrows()]
        blocks.append(("table", ["Molecule", "GOAT in window", "DFT", "Distinct", "Effective n",
                                 "Gap, ensemble (eV)", "Gap, input structure (eV)",
                                 "Dipole, ensemble (D)", "Dipole, input structure (D)"], erows,
                       "Conformer ensemble: Boltzmann-weighted mean \u00b1 weighted standard "
                       "deviation. 'Effective n' is the number of conformers that carry the "
                       "population; 'GOAT in window' versus 'DFT' shows whether the DFT set was "
                       "truncated."))

    props = data["properties"]
    if props is not None:
        pc = [("pKa_acidic", "pKa acidic"), ("pKa_basic", "pKa basic"), ("clogP_rdkit", "logP (Crippen)"),
              ("logD74", "logD 7.4"), ("TPSA", "TPSA"), ("cns_mpo", "CNS MPO")]
        pc = [(k, h) for k, h in pc if k in props]
        rows = [[r["molecule"]] + [(_f(r[k]) if k not in ("pKa_acidic", "pKa_basic") else
                                    ("" if pd.isna(r[k]) else str(r[k]))) for k, _ in pc]
                for _, r in props.iterrows()]
        blocks.append(("table", ["Molecule"] + [h for _, h in pc], rows,
                       "Properties derived from the structure. logD is a lower bound for strong bases."))

    warn_rows = []
    if "warnings" in desc:
        for r in desc.itertuples():
            if isinstance(r.warnings, str) and r.warnings.strip():
                warn_rows.append(f"{r.molecule}: {r.warnings}")
    if warn_rows:
        blocks += [("h2", "Warnings recorded in the run"), ("list", warn_rows)]

    if data["figures"]:
        blocks.append(("h2", "Figures"))
        for i, p in enumerate(data["figures"], 1):
            title = FIGURE_TITLES.get(p.stem, p.stem.replace("_", " "))
            blocks.append(("image", str(p), f"Figure {i}. {title}."))

    blocks += [("h2", "Provenance"), ("p", provenance_text(data))]
    if data["saddles"] is not None and len(data["saddles"]) and (data["saddles"]["attempt"] > 0).any():
        sd = data["saddles"]
        rows = [[r["molecule"], str(r["attempt"]), r["strategy"], str(r["n_imaginary"]),
                 _f(r["lowest_freq_cm-1"], 1)] for _, r in sd.iterrows()]
        blocks.append(("table", ["Molecule", "Attempt", "Strategy", "Imaginary modes", "Lowest frequency (cm-1)"],
                       rows, "Saddle-point restart history."))

    blocks.append(("h2", "References"))
    blocks.append(("list", cite.references()))
    if cite.todo:
        blocks += [("h2", "To complete before submission"), ("list", sorted(set(cite.todo)))]
    return blocks, cite


# ---------------------------------------------------------------------------- rendering
def _md_cell(val) -> str:
    return str(val).replace("|", "\\|").replace("\n", " ")


def _rel_img(path_str: str, base_dir: Path | None) -> str:
    if base_dir is None:
        return path_str
    try:
        return Path(path_str).resolve().relative_to(base_dir.resolve()).as_posix()
    except ValueError:
        return path_str


def to_markdown(blocks: list, base_dir: Path | None = None) -> str:
    out = []
    prev_h2 = ""
    for b in blocks:
        kind = b[0]
        if kind == "h1":
            out.append(f"# {b[1]}\n")
        elif kind == "h2":
            prev_h2 = str(b[1])
            out.append(f"## {b[1]}\n")
        elif kind == "p":
            out.append(b[1] + "\n")
        elif kind == "list":
            if prev_h2 == "References":
                out.append("\n".join(f"{i}. {t}" for i, t in enumerate(b[1], 1)) + "\n")
            else:
                out.append("\n".join(f"- {t}" for t in b[1]) + "\n")
        elif kind == "table":
            head, rows, cap = b[1], b[2], b[3]
            out.append(f"**{cap}**\n")
            out.append("| " + " | ".join(_md_cell(h) for h in head) + " |\n|"
                       + "|".join(["---"] * len(head)) + "|\n"
                       + "\n".join("| " + " | ".join(_md_cell(v) for v in r) + " |" for r in rows) + "\n")
        elif kind == "image":
            out.append(f"![{b[2]}]({_rel_img(b[1], base_dir)})\n\n*{b[2]}*\n")
    return "\n".join(out)


def to_docx(blocks: list, path: Path) -> Path:
    try:
        import docx
        from docx.shared import Inches, Pt
    except ImportError as exc:                               # pragma: no cover - message only
        raise ImportError("python-docx is needed for a Word report: pip install python-docx "
                          "(or run `dft report --format md`)") from exc
    doc = docx.Document()
    doc.styles["Normal"].font.name = "Calibri"
    doc.styles["Normal"].font.size = Pt(10)
    prev_h2 = ""
    for b in blocks:
        kind = b[0]
        if kind == "h1":
            doc.add_heading(b[1], level=0)
        elif kind == "h2":
            prev_h2 = str(b[1])
            doc.add_heading(b[1], level=1)
        elif kind == "p":
            doc.add_paragraph(b[1].replace("`", ""))
        elif kind == "list":
            style = "List Number" if prev_h2 == "References" else "List Bullet"
            for t in b[1]:
                doc.add_paragraph(str(t), style=style)
        elif kind == "table":
            head, rows, cap = b[1], b[2], b[3]
            doc.add_paragraph(cap).runs[0].italic = True
            t = doc.add_table(rows=1, cols=len(head))
            t.style = "Table Grid"
            for i, h in enumerate(head):
                t.rows[0].cells[i].text = str(h)
                for r in t.rows[0].cells[i].paragraphs[0].runs:
                    r.bold = True
            for row in rows:
                cells = t.add_row().cells
                for i, v in enumerate(row):
                    cells[i].text = str(v)
            for row in t.rows:
                for cell in row.cells:
                    for p in cell.paragraphs:
                        for r in p.runs:
                            r.font.size = Pt(8)
        elif kind == "image":
            img_p = Path(b[1])
            embedded = False
            if img_p.is_file() and img_p.stat().st_size > 0:
                try:
                    from PIL import Image
                    with Image.open(img_p) as im:
                        im.verify()
                    doc.add_picture(str(img_p), width=Inches(6.3))
                    embedded = True
                except Exception as exc:
                    from .theme import warn
                    warn(f"report: could not embed image {img_p.name} ({exc}) - skipped")
            else:
                from .theme import warn
                warn(f"report: skipping missing or empty image {img_p.name}")
            if embedded:
                doc.add_paragraph(b[2]).runs[0].italic = True
            else:
                doc.add_paragraph(f"[Image omitted: {img_p.name} unreadable or empty] {b[2]}").runs[0].italic = True
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(path))
    return path


def run(cfg: dict, output=None, fmt: str = "auto") -> int:
    """Write the report; returns a shell exit code."""
    from .theme import bad, note, ok, warn

    work = Path(cfg["execution"]["work_dir"])
    if fmt == "auto":
        try:
            import docx  # noqa: F401
            fmt = "docx"
        except ImportError:
            fmt = "md"
            note("python-docx is not installed, so the report is Markdown "
                 "(`pip install python-docx` for Word)")
    blocks, cite = build_blocks(cfg)
    if len(blocks) <= 2 and blocks[-1][0] == "p" and "No descriptors.csv" in blocks[-1][1]:
        bad(blocks[-1][1])
        return 2
    out = Path(output) if output else work / f"report.{fmt}"
    if fmt == "md":
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(to_markdown(blocks, base_dir=out.parent), encoding="utf-8")
    else:
        try:
            to_docx(blocks, out)
        except ImportError as exc:
            bad(str(exc))
            return 2
    ok(f"report written: {out}")
    for t in sorted(set(cite.todo)):
        warn(f"report: {t}")
    return 0
