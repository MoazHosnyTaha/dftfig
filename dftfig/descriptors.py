"""Global reactivity descriptors and condensed Fukui functions.

Conventions, stated explicitly because the literature is not consistent:

  IE  ionization energy          Koopmans: -e(HOMO)    delta-SCF: E(N-1) - E(N)
  EA  electron affinity          Koopmans: -e(LUMO)    delta-SCF: E(N) - E(N+1)
  chi electronegativity          (IE + EA) / 2
  mu  chemical potential         -chi
  eta chemical hardness          (IE - EA) / 2   [Parr-Pearson]
      `eta_full` = IE - EA is also reported, since some papers use that definition and
      the resulting electrophilicity index differs by a factor of two.
  S   chemical softness          1 / eta
  w   electrophilicity index     mu^2 / (2 eta)
  eps nucleophilicity index      1 / w

Condensed Fukui functions from atomic charges q (finite difference, frozen geometry):

  f+_k = q_k(N)   - q_k(N+1)      susceptibility to nucleophilic attack
  f-_k = q_k(N-1) - q_k(N)        susceptibility to electrophilic attack
  f0_k = (f+ + f-) / 2            radical attack
  df_k = f+_k - f-_k              dual descriptor   (>0 electrophilic site)
  dw_k = w * df_k                 multiphilic descriptor
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from . import esp_surface
from . import molecules as _M
from . import parsers
from . import provenance
from . import sterics
from .orca_io import DIELECTRIC
from .parsers import HARTREE_TO_EV
from .theme import bad, ok, warn

#: Cache parsed cube ESP analysis by (dens_path, dens_mtime, esp_mtime, iso) so collect()
#: and atom_table() never parse the same cube files twice in one run.
_ESP_CACHE: dict[tuple[str, int, int, float], tuple[dict[str, float], list[dict]]] = {}


def _load_mols_best_effort(cfg: dict) -> dict:
    try:
        return {n: s.mol for n, s in _M.load_molecules(cfg).items()}
    except Exception:
        return {}


def _esp_for(cfg: dict, name: str, solvent: str, mol=None) -> tuple[dict[str, float], list[dict]]:
    work = Path(cfg["execution"]["work_dir"])
    d = work / name / solvent
    dens, esp = d / "eldens.cube", d / "esp.cube"
    if not (dens.exists() and esp.exists()):
        return {}, []
    iso = float(cfg.get("cubes", {}).get("esp_analysis_isovalue", 0.001))
    key = (str(dens.resolve()), dens.stat().st_mtime_ns, esp.stat().st_mtime_ns, iso)
    if key in _ESP_CACHE:
        return _ESP_CACHE[key]
    res = esp_surface.analyze_cubes(dens, esp, isovalue=iso, mol=mol)
    _ESP_CACHE[key] = res
    return res


def global_descriptors(ie: float, ea: float) -> dict:
    """All global reactivity indices from an ionization energy and electron affinity in eV."""
    chi = (ie + ea) / 2.0
    mu = -chi
    eta = (ie - ea) / 2.0
    eta_full = ie - ea
    out = {"IE_eV": ie, "EA_eV": ea, "chi_eV": chi, "mu_eV": mu,
           "eta_eV": eta, "eta_full_eV": eta_full}
    if eta > 1e-9:
        out["S_eV-1"] = 1.0 / eta
        out["omega_eV"] = mu ** 2 / (2.0 * eta)
        out["epsilon_eV-1"] = 1.0 / out["omega_eV"] if abs(out["omega_eV"]) > 1e-12 else float("nan")
    else:
        out["S_eV-1"] = float("nan")
        out["omega_eV"] = float("nan")
        out["epsilon_eV-1"] = float("nan")
    return out


#: <S^2> above S(S+1) by more than this fraction marks a spin-contaminated solution.
SPIN_CONTAMINATION_FRACTION = 0.10


def ion_file(d: Path, name: str, solvent: str, stage: str) -> Path:
    """The output of the N+-1 species to use: the lower-energy spin state when two were run.

    Closed-shell molecules have one ion job. An open-shell neutral has the M-1 job and an
    `_alt` (M+1) job; the one with the lower converged energy is the ground state of that ion.
    """
    main = d / f"{name}_{solvent}_{stage}.out"
    alt = d / f"{name}_{solvent}_{stage}_alt.out"
    if not (alt.exists() and parsers.terminated_normally(alt)):
        return main
    if not (main.exists() and parsers.terminated_normally(main)):
        return alt
    e_main, e_alt = parsers.final_energy(main), parsers.final_energy(alt)
    return alt if (e_alt is not None and e_main is not None and e_alt < e_main) else main


def _open_shell_and_ecp(sp, row: dict, basis: str | None = None) -> list[str]:
    """Columns and warnings that only exist for open-shell species or ECP elements.

    Closed-shell organics get nothing from here, so their descriptors.csv is unchanged.
    """
    from . import elements as E
    from .runner import STABILITY_MARK
    notes = []
    osh = parsers.open_shell_orbitals(sp)
    row.update(osh)
    s2 = parsers.s_squared(sp) if osh else {}
    if s2:
        row.update(s2)
        ideal = s2["S2_ideal"]
        if ideal > 0 and s2["S2_excess"] > SPIN_CONTAMINATION_FRACTION * ideal:
            notes.append(f"spin contamination: <S^2> = {s2['S2']:.3f} vs {ideal:.3f} ideal - "
                         f"the unrestricted solution mixes in higher spin states")
    sp_path = Path(str(sp))
    inp = sp_path.with_suffix(".inp")
    stab_removed = False
    if sp_path.exists():
        sp_txt = sp_path.read_text(errors="replace")
        if "INPUT FILE" in sp_txt:
            echo = sp_txt.split("INPUT FILE", 1)[1].split("****END OF INPUT****", 1)[0]
            stab_removed = STABILITY_MARK in echo
    if not stab_removed and inp.exists():
        stab_removed = STABILITY_MARK in inp.read_text(errors="replace")
    if stab_removed:
        notes.append("SCF stability analysis failed and was skipped; the SCF solution is not "
                     "verified to be the lowest")
    syms = parsers.atom_symbols(sp)
    try:
        from rdkit import Chem
        pt = Chem.GetPeriodicTable()
        zs = [pt.GetAtomicNumber(x) for x in syms]
    except Exception:
        zs = []
    if zs:
        eff_basis = basis or "def2"
        fam = E.family(eff_basis)
        if max(zs) > 36 or fam.ecp_kind == "pp":
            core = E.ecp_core_electrons(eff_basis, zs)
            nel, q = parsers.n_electrons(sp), parsers.total_charge(sp)
            if core is None:
                # Explicit *-PP basis: infer the actual ECP core count from ORCA's echoed NEL
                # rather than fabricating a def2-ECP count or issuing a bogus warning.
                if nel is not None and q is not None:
                    inferred = sum(zs) - q - nel
                    if inferred > 0:
                        row["ecp_core_electrons"] = inferred
            else:
                row["ecp_core_electrons"] = core
                if nel is not None and q is not None and nel != sum(zs) - q - core:
                    if core == 0:
                        notes.append(f"electron count: ORCA treated {nel} electrons, expected "
                                     f"{sum(zs) - q} for all-electron basis {eff_basis} - "
                                     "check the basis/ECP assignment")
                    else:
                        notes.append(f"electron count: ORCA treated {nel} electrons, expected "
                                     f"{sum(zs) - q - core} with the def2-ECP - "
                                     "check the basis/ECP assignment")
    return notes


def collect(cfg: dict) -> pd.DataFrame:
    """Build the descriptor table over every molecule x medium that completed."""
    work = Path(cfg["execution"]["work_dir"])
    mode = cfg["property"]["koopmans_mode"]
    _restarts = _saddle_restarts(work)
    _flat = _flat_modes(work)
    # The version and the config hash are properties of the run, so they are computed
    # once; the ORCA version and the keyword lines are read per row from the files that
    # row was built from, because a resumed directory can legitimately mix them.
    _stamp = provenance.stamp(cfg)
    mols = _load_mols_best_effort(cfg)
    rows = []

    for name in _M.names(cfg):
        for solvent in cfg["solvation"]["solvents"]:
            d = work / name / solvent
            sp = d / f"{name}_{solvent}_sp.out"
            if not sp.exists() or not parsers.terminated_normally(sp):
                warn(f"{name}/{solvent}: no completed property single point - skipped")
                continue

            hl = parsers.homo_lumo(sp)
            row = {
                "molecule": name, "medium": solvent,
                "dielectric": DIELECTRIC.get(solvent, float("nan")),
                "E_sp_Eh": parsers.final_energy(sp),
                "dipole_D": parsers.dipole(sp),
                **hl,
            }
            from . import orca_io
            extra_notes = _open_shell_and_ecp(sp, row, basis=orca_io.stage_basis(cfg, "sp"))

            # Steric and shape descriptors, from the same optimized geometry the single
            # point was run on - so they describe the structure the electronic numbers
            # above belong to, not a force-field pose.
            if _want_sterics(cfg):
                syms, xyz = parsers.geometry(sp)
                row.update(sterics.molecular(syms, xyz))

            # Quantitative Politzer-Murray ESP surface descriptors when density + ESP cubes exist.
            esp_global, _ = _esp_for(cfg, name, solvent, mol=mols.get(name))
            if esp_global:
                row.update(esp_global)

            opt = d / f"{name}_{solvent}_opt.out"
            if opt.exists() and parsers.terminated_normally(opt):
                freqs = parsers.frequencies(opt)
                imag = parsers.imaginary_modes(opt, float(cfg["theory"]["imaginary_cutoff"]))
                row["n_imaginary"] = len(imag)
                row["lowest_freq_cm-1"] = min((f for f in freqs if abs(f) > 1e-6), default=float("nan"))
                row["is_minimum"] = (len(imag) == 0) if freqs else None
                row.update(parsers.thermochemistry(opt))

            # --- Koopmans ----------------------------------------------------------------
            if mode in ("koopmans", "both") and hl:
                k = global_descriptors(-hl["e_homo_eV"], -hl["e_lumo_eV"])
                row.update({f"{key}_koopmans": v for key, v in k.items()})

            # --- delta-SCF ---------------------------------------------------------------
            e_n = parsers.final_energy(sp)
            cat, ani = ion_file(d, name, solvent, "cat"), ion_file(d, name, solvent, "ani")
            for tag, f_ in (("cation", cat), ("anion", ani)):
                m_ion = parsers.multiplicity(f_) if f_.exists() else None
                if m_ion is not None and row.get("open_shell"):
                    row[f"{tag}_multiplicity"] = m_ion
            have_ions = all(p.exists() and parsers.terminated_normally(p) for p in (cat, ani))
            if mode in ("delta_scf", "both") and have_ions and e_n is not None:
                e_cat, e_ani = parsers.final_energy(cat), parsers.final_energy(ani)
                if e_cat is not None and e_ani is not None:
                    ie = (e_cat - e_n) * HARTREE_TO_EV
                    ea = (e_n - e_ani) * HARTREE_TO_EV
                    k = global_descriptors(ie, ea)
                    row.update({f"{key}_deltascf": v for key, v in k.items()})

            # --- adiabatic IE/EA (fukui.geometry = relaxed) ---------------------------
            if e_n is not None:
                for stg, tag, col, sign in (("cat_adiab", "cation", "IE_eV_adiabatic", +1),
                                            ("ani_adiab", "anion", "EA_eV_adiabatic", -1)):
                    f_ = ion_file(d, name, solvent, stg)
                    if f_.exists() and parsers.terminated_normally(f_):
                        e_ion = parsers.final_energy(f_)
                        if e_ion is not None:
                            row[col] = sign * (e_ion - e_n) * HARTREE_TO_EV
                        if row.get("open_shell"):
                            m_ion = parsers.multiplicity(f_)
                            if m_ion is not None:
                                row[f"adiabatic_{tag}_multiplicity"] = m_ion

            notes = list(extra_notes)
            if parsers.convergence_failed(sp):
                notes.append("property single point SCF did not converge")
            if opt.exists() and parsers.convergence_failed(opt):
                notes.append("geometry optimization did not converge")
            for ion_label, ion_p in (("cation", cat), ("anion", ani)):
                if ion_p.exists() and parsers.convergence_failed(ion_p):
                    notes.append(f"{ion_label} single point SCF did not converge")
            if hl and hl.get("e_lumo_eV", -1) > 0:
                notes.append("LUMO above vacuum level")
            k_ea = row.get("EA_eV_koopmans")
            d_ea = row.get("EA_eV_deltascf")
            if k_ea is not None and d_ea is not None and k_ea * d_ea < 0:
                notes.append("Koopmans and delta-SCF electron affinities disagree in sign")
            if row.get("n_imaginary"):
                lo = abs(float(row.get("lowest_freq_cm-1") or 0.0))
                if _flat.get((row.get("molecule"), row.get("medium"))):
                    notes.append(f"residual flat mode at -{lo:.0f} cm-1 - a free internal "
                                 f"rotation, not a reaction saddle; use a hindered-rotor "
                                 f"treatment for the thermochemistry")
                else:
                    notes.append(f"{row['n_imaginary']} imaginary mode(s) - not a minimum")
            # A structure that needed restarts is a valid minimum, but the reader should
            # know the published geometry is not the one the first optimization returned.
            r_n = _restarts.get((row.get("molecule"), row.get("medium")))
            if r_n:
                row["saddle_restarts"] = r_n
                notes.append(f"minimum reached after {r_n} saddle-point restart"
                             f"{'s' if r_n > 1 else ''}")
            else:
                row["saddle_restarts"] = 0
            row["flat_mode"] = bool(_flat.get((row.get("molecule"), row.get("medium"))))
            row["warnings"] = "; ".join(notes)

            # --- provenance: what produced this row -------------------------------
            # Last, so the chemistry stays in the leading columns, but in the same file:
            # a descriptors.csv that has been copied into a manuscript directory still
            # carries the version, the ORCA that ran, the two keyword lines and the
            # settings hash. `dftfig_version` and `config_sha` are also stamped on
            # the frontier_orbitals figure, which is what lets a printed figure be matched back to a row.
            row["dftfig_version"] = _stamp["dftfig_version"]
            row["dftfig_commit"] = _stamp["dftfig_commit"]
            row["orca_version"] = provenance.orca_version_of(sp)
            row.update(provenance.keyword_lines(cfg, name, solvent))
            row["config_sha"] = _stamp["config_sha"]
            rows.append(row)

    df = pd.DataFrame(rows)
    if not df.empty:
        # Preserve pose conformational strain columns if pose_strain.csv already exists.
        strain_csv = work / "pose_strain.csv"
        if strain_csv.exists():
            try:
                sdf = pd.read_csv(strain_csv)
            except Exception:
                sdf = pd.DataFrame()
            if not sdf.empty and "molecule" in sdf.columns and "medium" in sdf.columns:
                scols = ["pose_strain_kcal", "pose_strain_vs_ensemble_kcal",
                         "pose_heavy_rmsd_A", "pose_strain_class"]
                keep_s = [c for c in scols if c in sdf.columns
                          and (c != "pose_strain_vs_ensemble_kcal" or sdf[c].notna().any())]
                if keep_s:
                    df = df.merge(
                        sdf[["molecule", "medium", *keep_s]].drop_duplicates(["molecule", "medium"]),
                        on=["molecule", "medium"],
                        how="left",
                    )
        # Preserve covalent Fukui summary columns if fukui_<mol>_<medium>.csv already exists.
        fukui_rows: list[dict] = []
        for _, r in df[["molecule", "medium"]].drop_duplicates().iterrows():
            mname, med = str(r["molecule"]), str(r["medium"])
            fk_csv = work / mname / f"fukui_{mname}_{med}.csv"
            if not fk_csv.is_file():
                continue
            try:
                ft = pd.read_csv(fk_csv)
            except Exception:
                continue
            srow = _fukui_summary_row(mname, med, ft)
            if srow is not None:
                fukui_rows.append(srow)
        if fukui_rows:
            df = df.merge(pd.DataFrame(fukui_rows), on=["molecule", "medium"], how="left")

        out = work / "descriptors.csv"
        df.to_csv(out, index=False, float_format="%.6f")
        ok(f"descriptors for {len(df)} molecule/medium combinations -> {out}")

        for _, r in df.iterrows():
            if not r.get("warnings"):
                continue
            bad(f"{r['molecule']}/{r['medium']}: {r['warnings']}")

        if (df.get("e_lumo_eV", pd.Series(dtype=float)) > 0).any():
            warn("A positive LUMO energy means the orbital lies above the vacuum level: the "
                 "electron is not bound. With diffuse ('++'/'aug-') functions the lowest "
                 "virtuals are discretised continuum states, not valence antibonding "
                 "orbitals - so the HOMO-LUMO gap is not an excitation energy and the "
                 "Koopmans electron affinity is meaningless. Use the delta-SCF columns, "
                 "drop the diffuse functions for the orbital picture, or run TD-DFT for a "
                 "real excitation energy.")
    return df


def _fold_heavy_values(mol, values: list[float]) -> list[float] | None:
    """Sum bonded H values onto their heavy atom; return NaN on H rows, or None on mismatch."""
    if mol is None or mol.GetNumAtoms() != len(values):
        return None
    heavy_ids = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1}
    if not heavy_ids:
        return None
    acc = {i: float(values[i]) for i in heavy_ids}
    for a in mol.GetAtoms():
        if a.GetAtomicNum() == 1:
            v = float(values[a.GetIdx()])
            if pd.isna(v):
                continue
            for nb in a.GetNeighbors():
                if nb.GetIdx() in acc:
                    if not pd.isna(acc[nb.GetIdx()]):
                        acc[nb.GetIdx()] += v
    nan = float("nan")
    return [acc[i] if i in acc else nan for i in range(len(values))]


def _fukui_summary_row(name: str, medium: str, t: pd.DataFrame) -> dict | None:
    """Top heavy-atom electrophilic and nucleophilic sites from a condensed Fukui table.

    Prefers the hydrogen-folded heavy-atom columns (``omega_plus_folded_eV``,
    ``omega_minus_folded_eV``) when present and non-empty so ``descriptors.csv`` matches
    ``covalent_reactivity.png`` identically, falling back to raw ``omega_plus_eV`` /
    ``omega_minus_eV`` (or ``f_plus`` / ``f_minus``) otherwise.
    """
    if t is None or t.empty or "element" not in t.columns or "atom_index_1based" not in t.columns:
        return None
    heavy_t = t[t["element"].astype(str).str.upper() != "H"]
    pool = heavy_t if not heavy_t.empty else t
    if pool.empty:
        return None

    wp_col = (
        "omega_plus_folded_eV"
        if "omega_plus_folded_eV" in pool.columns and pool["omega_plus_folded_eV"].notna().any()
        else ("omega_plus_eV" if "omega_plus_eV" in pool.columns and pool["omega_plus_eV"].notna().any() else None)
    )
    if wp_col is not None:
        e_row = pool.loc[pool[wp_col].idxmax()]
    elif "f_plus" in pool.columns and pool["f_plus"].notna().any():
        e_row = pool.loc[pool["f_plus"].idxmax()]
    else:
        return None

    wm_col = (
        "omega_minus_folded_eV"
        if "omega_minus_folded_eV" in pool.columns and pool["omega_minus_folded_eV"].notna().any()
        else ("omega_minus_eV" if "omega_minus_eV" in pool.columns and pool["omega_minus_eV"].notna().any() else None)
    )
    if wm_col is not None:
        n_row = pool.loc[pool[wm_col].idxmax()]
    elif "f_minus" in pool.columns and pool["f_minus"].notna().any():
        n_row = pool.loc[pool["f_minus"].idxmax()]
    else:
        return None

    return {
        "molecule": name,
        "medium": medium,
        "most_electrophilic_atom": f"{e_row['element']}{int(e_row['atom_index_1based'])}",
        "max_omega_plus_eV": float(e_row[wp_col]) if wp_col is not None else float("nan"),
        "most_nucleophilic_atom": f"{n_row['element']}{int(n_row['atom_index_1based'])}",
        "max_omega_minus_eV": float(n_row[wm_col]) if wm_col is not None else float("nan"),
    }


def fukui(cfg: dict) -> dict[str, pd.DataFrame]:
    """Condensed Fukui functions per molecule, one CSV each. Keyed by molecule name."""
    work = Path(cfg["execution"]["work_dir"])
    scheme = cfg["property"]["population"]
    ref = cfg["figures"]["reference_solvent"]
    tables: dict[str, pd.DataFrame] = {}
    mols = _load_mols_best_effort(cfg)

    desc = work / "descriptors.csv"
    omega_lookup: dict[str, float] = {}
    if desc.exists():
        dd = pd.read_csv(desc)
        col = "omega_eV_deltascf" if "omega_eV_deltascf" in dd.columns else (
            "omega_eV_koopmans" if "omega_eV_koopmans" in dd.columns else None)
        if col:
            sub = dd[dd["medium"] == ref]
            omega_lookup = dict(zip(sub["molecule"], sub[col]))

    summary_rows: list[dict] = []
    for name in _M.names(cfg):
        d = work / name / ref
        files = {"sp": d / f"{name}_{ref}_sp.out", "cat": ion_file(d, name, ref, "cat"),
                 "ani": ion_file(d, name, ref, "ani")}
        if not all(p.exists() and parsers.terminated_normally(p) for p in files.values()):
            warn(f"{name}: Fukui needs completed sp/cat/ani single points in {ref} - skipped")
            continue

        q_n = parsers.populations(files["sp"], scheme)
        q_cat = parsers.populations(files["cat"], scheme)
        q_ani = parsers.populations(files["ani"], scheme)
        if not (q_n and q_cat and q_ani):
            warn(f"{name}: {scheme} charges missing from one of the ion calculations - skipped")
            continue

        syms = parsers.atom_symbols(files["sp"])
        omega = float(omega_lookup.get(name, float("nan")))
        rows = []
        for i in sorted(q_n):
            if i not in q_cat or i not in q_ani:
                continue
            fp = q_n[i] - q_ani[i]
            fm = q_cat[i] - q_n[i]
            df_ = fp - fm
            rows.append({
                "atom_index_0based": i,
                "atom_index_1based": i + 1,
                "element": syms[i] if i < len(syms) else "?",
                f"q_neutral_{scheme}": q_n[i],
                f"q_cation_{scheme}": q_cat[i],
                f"q_anion_{scheme}": q_ani[i],
                "f_plus": fp, "f_minus": fm, "f_zero": (fp + fm) / 2.0,
                "dual_descriptor": df_, "multiphilic_descriptor": omega * df_,
                "omega_plus_eV": omega * fp,
                "omega_minus_eV": omega * fm,
            })
        t = pd.DataFrame(rows)
        mol = mols.get(name)
        if (mol is not None and len(t) == mol.GetNumAtoms()
                and [a.GetSymbol().upper() for a in mol.GetAtoms()]
                == [str(e).strip().upper() for e in t["element"].tolist()]):
            wp_f = _fold_heavy_values(mol, t["omega_plus_eV"].tolist())
            wm_f = _fold_heavy_values(mol, t["omega_minus_eV"].tolist())
            df_f = _fold_heavy_values(mol, t["dual_descriptor"].tolist())
            if wp_f is not None:
                t["omega_plus_folded_eV"] = wp_f
            if wm_f is not None:
                t["omega_minus_folded_eV"] = wm_f
            if df_f is not None:
                t["dual_descriptor_folded"] = df_f

        out = work / name / f"fukui_{name}_{ref}.csv"
        t.to_csv(out, index=False, float_format="%.6f")
        tables[name] = t

        # Record top heavy-atom electrophilic / nucleophilic site for descriptors.csv.
        srow = _fukui_summary_row(name, ref, t)
        if srow is not None:
            summary_rows.append(srow)

        top_e = t.nlargest(3, "f_minus")["atom_index_1based"].tolist()
        top_n = t.nlargest(3, "f_plus")["atom_index_1based"].tolist()
        ok(f"{name}: Fukui -> {out.name}  (most electrophilic sites: atoms {top_n}; "
           f"most nucleophilic: atoms {top_e})")

    if summary_rows and desc.exists():
        try:
            dd = pd.read_csv(desc)
        except Exception:
            dd = pd.DataFrame()
        if not dd.empty and "molecule" in dd.columns and "medium" in dd.columns:
            fcols = ["most_electrophilic_atom", "max_omega_plus_eV",
                     "most_nucleophilic_atom", "max_omega_minus_eV"]
            dd = dd.drop(columns=[c for c in fcols if c in dd.columns])
            s_df = pd.DataFrame(summary_rows)
            dd = dd.merge(s_df, on=["molecule", "medium"], how="left")
            dd.to_csv(desc, index=False, float_format="%.6f")

    return tables


def _want_sterics(cfg: dict) -> bool:
    """Whether to compute steric descriptors, warning once if they were asked for and
    MORFEUS is not installed."""
    if not cfg.get("property", {}).get("sterics", True):
        return False
    usable, why = sterics.available()
    if not usable and not _want_sterics._warned:
        warn(f"steric descriptors requested but unavailable: {why}. "
             "Install it with `pip install morfeus-ml`, or set property.sterics to "
             "false to stop asking.")
        _want_sterics._warned = True
    return usable


_want_sterics._warned = False


def atom_table(cfg: dict, fukui_tables: dict[str, pd.DataFrame] | None = None) -> pd.DataFrame:
    """One row per molecule x medium x atom: steric, Fukui/covalent, and ESP surface descriptors.

    Built whenever any of sterics (MORFEUS), condensed Fukui indices, or quantitative ESP
    cube analysis is available — so local electrophilicity (omega_k+) and halogen/chalcogen
    sigma-hole strengths are written to ``atom_descriptors.csv`` even when ``property.sterics``
    is false or MORFEUS is not installed.
    """
    want_sterics = _want_sterics(cfg)
    work = Path(cfg["execution"]["work_dir"])
    ref = cfg["figures"]["reference_solvent"]
    fukui_tables = fukui_tables or {}
    mols = _load_mols_best_effort(cfg)
    rows = []

    for name in _M.names(cfg):
        for solvent in cfg["solvation"]["solvents"]:
            sp = work / name / solvent / f"{name}_{solvent}_sp.out"
            if not sp.exists() or not parsers.terminated_normally(sp):
                continue
            syms, xyz = parsers.geometry(sp)
            if not syms:
                continue

            steric_atoms = sterics.atomic(syms, xyz) if want_sterics else []

            fk = fukui_tables.get(name) if solvent == ref else None
            if fk is None and solvent == ref:
                cached = work / name / f"fukui_{name}_{ref}.csv"
                if cached.exists():
                    fk = pd.read_csv(cached)
            fk_by_atom: dict[int, dict] = {}
            if fk is not None and not fk.empty:
                drop = {"atom_index_0based", "atom_index_1based", "element"}
                keep = [c for c in fk.columns if c not in drop]
                fk_by_atom = {int(r["atom_index_0based"]): {c: r[c] for c in keep}
                              for _, r in fk.iterrows()}

            _, esp_atoms = _esp_for(cfg, name, solvent, mol=mols.get(name))
            esp_by_atom: dict[int, dict] = {}
            if esp_atoms and len(esp_atoms) == len(syms):
                esp_drop = {"atom_index_0based", "atom_index_1based", "element"}
                esp_by_atom = {
                    int(a["atom_index_0based"]): {k: v for k, v in a.items() if k not in esp_drop}
                    for a in esp_atoms
                }

            if not (steric_atoms or fk_by_atom or esp_by_atom):
                continue

            if steric_atoms and len(steric_atoms) == len(syms):
                spine = steric_atoms
            else:
                spine = [
                    {"atom_index_0based": i, "atom_index_1based": i + 1, "element": syms[i]}
                    for i in range(len(syms))
                ]

            for a in spine:
                idx = int(a["atom_index_0based"])
                row = {"molecule": name, "medium": solvent, **a}
                row.update(fk_by_atom.get(idx, {}))
                row.update(esp_by_atom.get(idx, {}))
                rows.append(row)

    df = pd.DataFrame(rows)
    if df.empty:
        return df
    out = work / "atom_descriptors.csv"
    df.to_csv(out, index=False, float_format="%.6f")
    n_mol = df["molecule"].nunique()
    ok(f"atom-centred descriptors for {len(df)} atoms across {n_mol} "
       f"molecule{'s' if n_mol != 1 else ''} -> {out}")
    return df


def _saddle_restarts(work) -> dict:
    """{(molecule, medium): restarts} from the history the opt stage wrote."""
    path = Path(work) / "saddle_history.csv"
    if not path.exists():
        return {}
    try:
        h = pd.read_csv(path)
    except Exception:
        return {}
    out = {}
    for (name, medium), g in h.groupby(["molecule", "medium"]):
        if bool(g["resolved"].iloc[-1]):
            out[(name, medium)] = int(g["attempt"].max())
    return out


def _flat_modes(work) -> dict:
    """{(molecule, medium): True} where the leftover imaginary mode is an internal rotation."""
    path = Path(work) / "saddle_history.csv"
    if not path.exists():
        return {}
    try:
        h = pd.read_csv(path)
    except Exception:
        return {}
    if "flat_mode" not in h.columns:
        return {}
    out = {}
    for (name, medium), g in h.groupby(["molecule", "medium"]):
        out[(name, medium)] = bool(g["flat_mode"].iloc[-1])
    return out
