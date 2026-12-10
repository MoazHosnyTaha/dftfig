"""Post-run analyzer for the 3-Part Journal of Cheminformatics dftfig benchmark suite.

Reads finished (or partially finished) benchmark outputs under ``--root`` and writes
manuscript-ready CSV + Markdown tables, 600-DPI parity/runtime comparison figures, and a
master ``BENCHMARK_REPORT.md`` into ``<root>/manuscript_summary/``.
"""
from __future__ import annotations

import argparse
import math
import os
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def _metrics(calc: np.ndarray, exp: np.ndarray) -> dict[str, float]:
    mask = np.isfinite(calc) & np.isfinite(exp)
    c, e = calc[mask], exp[mask]
    if len(c) == 0:
        return {"n": 0, "mae": float("nan"), "rmse": float("nan"),
                "max_err": float("nan"), "r2": float("nan")}
    diff = c - e
    mae = float(np.mean(np.abs(diff)))
    rmse = float(np.sqrt(np.mean(diff ** 2)))
    max_err = float(np.max(np.abs(diff)))
    if len(c) >= 2 and np.std(c) > 1e-12 and np.std(e) > 1e-12:
        r = float(np.corrcoef(c, e)[0, 1])
        r2 = r * r
    else:
        r2 = float("nan")
    return {"n": int(len(c)), "mae": mae, "rmse": rmse, "max_err": max_err, "r2": r2}


def _df_to_markdown(df: pd.DataFrame) -> str:
    if df.empty:
        return "_No completed rows found yet._\n"
    cols = list(df.columns)
    header = "| " + " | ".join(str(c) for c in cols) + " |"
    sep = "| " + " | ".join("---" for _ in cols) + " |"
    lines = [header, sep]
    for _, row in df.iterrows():
        cells = []
        for col in cols:
            v = row[col]
            if isinstance(v, float):
                cells.append("" if math.isnan(v) else f"{v:.3f}")
            else:
                cells.append(str(v))
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


def _load_timings(root: Path) -> dict[str, float]:
    tfile = root / "benchmark_timings.csv"
    if not tfile.is_file():
        return {}
    df = pd.read_csv(tfile)
    out: dict[str, float] = {}
    for _, r in df.iterrows():
        out[str(r["job_id"])] = float(r["wall_seconds"])
    return out


# ------------------------------------------------------------------ Suite 1: FDA Drugs
def analyze_fda_showcase(root: Path, out_dir: Path, timings: dict[str, float]) -> pd.DataFrame:
    work = root / "01_fda_drug_showcase" / "runs"
    desc_p = work / "descriptors.csv"
    if not desc_p.is_file():
        return pd.DataFrame()

    desc = pd.read_csv(desc_p)
    props_p = work / "figures" / "properties_resolved.csv"
    props = pd.read_csv(props_p) if props_p.is_file() else pd.DataFrame()
    atoms_p = work / "atom_descriptors.csv"
    atoms = pd.read_csv(atoms_p) if atoms_p.is_file() else pd.DataFrame()
    mols_p = work / "molecules.csv"
    mols = pd.read_csv(mols_p) if mols_p.is_file() else pd.DataFrame()

    rows = []
    for _, r in desc.iterrows():
        mol = str(r["molecule"])
        med = str(r["medium"])
        charge = 0
        if not mols.empty and "molecule" in mols.columns and "charge" in mols.columns:
            m_hit = mols[mols["molecule"] == mol]
            if len(m_hit):
                charge = int(m_hit["charge"].iloc[0])

        mw = tpsa = clogp = logd = mpo = float("nan")
        if not props.empty and "molecule" in props.columns:
            p_hit = props[props["molecule"] == mol]
            if len(p_hit):
                pr = p_hit.iloc[0]
                mw = float(pr.get("MW", float("nan")))
                tpsa = float(pr.get("TPSA", float("nan")))
                clogp = float(pr.get("clogP_rdkit", pr.get("logP", float("nan"))))
                logd = float(pr.get("logD74", pr.get("logD_7.4", pr.get("logD", float("nan")))))
                mpo = float(pr.get("cns_mpo", float("nan")))

        top_som = ""
        if not atoms.empty and {"molecule", "medium", "f_zero"}.issubset(atoms.columns):
            sub_a = atoms[(atoms["molecule"] == mol) & (atoms["medium"] == med)]
            # Focus on non-hydrogen or top reactive site
            if "element" in sub_a.columns:
                heavy = sub_a[sub_a["element"] != "H"]
                if not heavy.empty:
                    sub_a = heavy
            sub_a = sub_a.dropna(subset=["f_zero"])
            if not sub_a.empty:
                best = sub_a.sort_values("f_zero", ascending=False).iloc[0]
                idx1 = int(best.get("atom_index_1based", int(best["atom_index_0based"]) + 1))
                el = str(best.get("element", "Atom"))
                top_som = f"{el}{idx1} ({float(best['f_zero']):.3f})"

        rows.append({
            "Drug": mol,
            "Charge": charge,
            "MW": mw,
            "HOMO_eV": float(r.get("e_homo_eV", float("nan"))),
            "LUMO_eV": float(r.get("e_lumo_eV", float("nan"))),
            "Gap_eV": float(r.get("gap_eV", float("nan"))),
            "IE_dSCF_eV": float(r.get("IE_eV_deltascf", float("nan"))),
            "Dipole_D": float(r.get("dipole_D", float("nan"))),
            "SASA_A2": float(r.get("sasa_area_A2", float("nan"))),
            "TPSA_A2": tpsa,
            "clogP": clogp,
            "logD_7.4": logd,
            "CNS_MPO": mpo,
            "Top_CYP_Fukui_f0": top_som,
            "Minimum": bool(r.get("is_minimum", False)),
        })

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "Table1_FDA_Drug_Showcase.csv", index=False)
    (out_dir / "Table1_FDA_Drug_Showcase.md").write_text(_df_to_markdown(df), encoding="utf-8")
    return df


# ------------------------------------------------------------------ Suite 2A: NIST IE & Dipole Tiers
TIER_SPECS = [
    ("tier1_r2scan3c_sp_wb97xd4", "r2SCAN-3c // wB97X-D4/def2-TZVP"),
    ("tier2_b3lyp_d3bj", "B3LYP-D3(BJ)/def2-SVP // def2-TZVP"),
    ("tier3_wb97xd4", "wB97X-D4/def2-SVP // def2-TZVP"),
    ("tier4_diffuse_6311ppgdp", "wB97X-D4/def2-SVP // 6-311++G(d,p)"),
]


def analyze_nist_tiers(
    root: Path, out_dir: Path, timings: dict[str, float]
) -> tuple[pd.DataFrame, pd.DataFrame]:
    base = root / "02_method_accuracy_speed" / "2a_nist_ie_dipole_tiers"
    ref_p = base / "reference_nist.csv"
    if not ref_p.is_file():
        return pd.DataFrame(), pd.DataFrame()
    ref = pd.read_csv(ref_p)

    summary_rows = []
    detail_rows = []
    for folder_name, label in TIER_SPECS:
        desc_p = base / folder_name / "runs" / "descriptors.csv"
        if not desc_p.is_file():
            continue
        desc = pd.read_csv(desc_p)
        merged = pd.merge(ref, desc, on="molecule", how="inner")
        if merged.empty:
            continue

        ie_dscf = merged["IE_eV_deltascf"].to_numpy(dtype=float) if "IE_eV_deltascf" in merged else np.full(len(merged), np.nan)
        ie_koop = merged["IE_eV_koopmans"].to_numpy(dtype=float) if "IE_eV_koopmans" in merged else np.full(len(merged), np.nan)
        ie_exp = merged["exp_vertical_ie_ev"].to_numpy(dtype=float)

        dip_calc = merged["dipole_D"].to_numpy(dtype=float)
        dip_exp = merged["exp_dipole_d"].to_numpy(dtype=float)

        lumo_ev = merged["e_lumo_eV"].to_numpy(dtype=float)
        n_unbound = int(np.sum(lumo_ev > 0.0))

        m_ie = _metrics(ie_dscf, ie_exp)
        m_koop = _metrics(ie_koop, ie_exp)
        m_dip = _metrics(dip_calc, dip_exp)
        wall_s = timings.get(f"2a_{folder_name}", float("nan"))

        summary_rows.append({
            "Tier": folder_name,
            "Method": label,
            "N": m_ie["n"],
            "IE_dSCF_MAE_eV": m_ie["mae"],
            "IE_dSCF_RMSE_eV": m_ie["rmse"],
            "IE_dSCF_R2": m_ie["r2"],
            "IE_Koopmans_MAE_eV": m_koop["mae"],
            "Dipole_MAE_D": m_dip["mae"],
            "Dipole_RMSE_D": m_dip["rmse"],
            "Dipole_R2": m_dip["r2"],
            "Mean_LUMO_eV": float(np.nanmean(lumo_ev)),
            "Unbound_LUMOs_gt_0eV": f"{n_unbound}/{len(merged)}",
            "Total_Wall_s": wall_s,
            "Sec_per_Molecule": wall_s / len(merged) if np.isfinite(wall_s) and len(merged) else float("nan"),
        })

        for _, mr in merged.iterrows():
            detail_rows.append({
                "Tier": folder_name,
                "Method": label,
                "Molecule": mr["molecule"],
                "Exp_IE_eV": float(mr["exp_vertical_ie_ev"]),
                "Calc_IE_dSCF_eV": float(mr.get("IE_eV_deltascf", float("nan"))),
                "Calc_IE_Koopmans_eV": float(mr.get("IE_eV_koopmans", float("nan"))),
                "Exp_Dipole_D": float(mr["exp_dipole_d"]),
                "Calc_Dipole_D": float(mr.get("dipole_D", float("nan"))),
                "Calc_HOMO_eV": float(mr.get("e_homo_eV", float("nan"))),
                "Calc_LUMO_eV": float(mr.get("e_lumo_eV", float("nan"))),
                "Calc_Gap_eV": float(mr.get("gap_eV", float("nan"))),
                "Warnings": str(mr.get("warnings", "") or ""),
            })

    sum_df = pd.DataFrame(summary_rows)
    det_df = pd.DataFrame(detail_rows)
    if not sum_df.empty:
        sum_df.to_csv(out_dir / "Table2_NIST_Method_Accuracy_and_Speed.csv", index=False)
        (out_dir / "Table2_NIST_Method_Accuracy_and_Speed.md").write_text(
            _df_to_markdown(sum_df), encoding="utf-8"
        )
    if not det_df.empty:
        det_df.to_csv(out_dir / "Table2_Per_Molecule_NIST.csv", index=False)
    return sum_df, det_df


# ------------------------------------------------------------------ Suite 2B: 1H NMR Validation
def analyze_nmr_validation(
    root: Path, out_dir: Path
) -> tuple[pd.DataFrame, dict[str, float]]:
    base = root / "02_method_accuracy_speed" / "2b_nmr_1h_cdcl3_fulmer2010"
    ref_p = base / "reference_nmr_1h.csv"
    env_p = base / "runs" / "nmr_environments.csv"
    if not ref_p.is_file() or not env_p.is_file():
        return pd.DataFrame(), {}

    ref = pd.read_csv(ref_p)
    env = pd.read_csv(env_p)
    env = env[env["element"] == "H"].copy()

    matched_rows = []
    for mol, grp_ref in ref.groupby("molecule", sort=False):
        grp_calc = env[env["molecule"] == mol].sort_values("shift_ppm").reset_index(drop=True)
        grp_ref_s = grp_ref.sort_values("exp_shift_ppm").reset_index(drop=True)
        if len(grp_calc) != len(grp_ref_s):
            # Fallback nearest-shift matching if symmetry splitting yields extra lines
            if grp_calc.empty:
                continue
            for _, rr in grp_ref_s.iterrows():
                exp_v = float(rr["exp_shift_ppm"])
                idx_near = int((grp_calc["shift_ppm"] - exp_v).abs().idxmin())
                calc_v = float(grp_calc.loc[idx_near, "shift_ppm"])
                matched_rows.append({
                    "Molecule": mol,
                    "Group": str(rr["proton_group"]),
                    "Exp_1H_ppm": exp_v,
                    "Calc_1H_ppm": calc_v,
                    "Signed_Err_ppm": calc_v - exp_v,
                    "Abs_Err_ppm": abs(calc_v - exp_v),
                })
        else:
            for k in range(len(grp_ref_s)):
                exp_v = float(grp_ref_s.loc[k, "exp_shift_ppm"])
                calc_v = float(grp_calc.loc[k, "shift_ppm"])
                matched_rows.append({
                    "Molecule": mol,
                    "Group": str(grp_ref_s.loc[k, "proton_group"]),
                    "Exp_1H_ppm": exp_v,
                    "Calc_1H_ppm": calc_v,
                    "Signed_Err_ppm": calc_v - exp_v,
                    "Abs_Err_ppm": abs(calc_v - exp_v),
                })

    df = pd.DataFrame(matched_rows)
    if df.empty:
        return df, {}
    stats = _metrics(df["Calc_1H_ppm"].to_numpy(dtype=float), df["Exp_1H_ppm"].to_numpy(dtype=float))
    df.to_csv(out_dir / "Table3_1H_NMR_Fulmer2010_Validation.csv", index=False)
    (out_dir / "Table3_1H_NMR_Fulmer2010_Validation.md").write_text(
        _df_to_markdown(df), encoding="utf-8"
    )
    return df, stats


# ------------------------------------------------------------------ Suite 3: Robustness & Saddle Recovery
def analyze_robustness(root: Path, out_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    mc_work = root / "03_robustness_stress_test" / "3a_mixed_charges_multisolvent" / "runs"
    mc_df = pd.DataFrame()
    if (mc_work / "descriptors.csv").is_file():
        desc = pd.read_csv(mc_work / "descriptors.csv")
        mols = pd.read_csv(mc_work / "molecules.csv") if (mc_work / "molecules.csv").is_file() else pd.DataFrame()
        charge_map = dict(zip(mols["molecule"], mols["charge"])) if {"molecule", "charge"}.issubset(mols.columns) else {}
        rows = []
        for _, r in desc.iterrows():
            mol = str(r["molecule"])
            rows.append({
                "Species": mol,
                "Formal_Charge": charge_map.get(mol, ""),
                "Solvent": str(r["medium"]),
                "E_sp_Eh": float(r.get("E_sp_Eh", float("nan"))),
                "HOMO_eV": float(r.get("e_homo_eV", float("nan"))),
                "LUMO_eV": float(r.get("e_lumo_eV", float("nan"))),
                "Gap_eV": float(r.get("gap_eV", float("nan"))),
                "Dipole_D": float(r.get("dipole_D", float("nan"))),
                "Minimum": bool(r.get("is_minimum", False)),
            })
        mc_df = pd.DataFrame(rows)
        mc_df.to_csv(out_dir / "Table4a_Mixed_Charges_Multisolvent.csv", index=False)
        (out_dir / "Table4a_Mixed_Charges_Multisolvent.md").write_text(
            _df_to_markdown(mc_df), encoding="utf-8"
        )

    sd_work = root / "03_robustness_stress_test" / "3b_saddle_point_recovery" / "runs"
    sd_df = pd.DataFrame()
    if (sd_work / "saddle_history.csv").is_file():
        sd_df = pd.read_csv(sd_work / "saddle_history.csv")
        sd_df.to_csv(out_dir / "Table4b_Saddle_Point_Recovery.csv", index=False)
        (out_dir / "Table4b_Saddle_Point_Recovery.md").write_text(
            _df_to_markdown(sd_df), encoding="utf-8"
        )
    return mc_df, sd_df


# ------------------------------------------------------------------ Summary Benchmark Figure
def build_summary_figure(
    out_dir: Path,
    nist_sum: pd.DataFrame,
    nist_det: pd.DataFrame,
    nmr_df: pd.DataFrame,
    nmr_stats: dict[str, float],
) -> Path | None:
    if nist_det.empty and nmr_df.empty:
        return None

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 9.5), dpi=300)
    palette = {
        "tier1_r2scan3c_sp_wb97xd4": ("#0F766E", "o", "r2SCAN-3c // wB97X-D4/TZVP"),
        "tier2_b3lyp_d3bj": ("#D97706", "s", "B3LYP-D3(BJ) // def2-TZVP"),
        "tier3_wb97xd4": ("#2563EB", "^", "wB97X-D4 // def2-TZVP"),
        "tier4_diffuse_6311ppgdp": ("#DC2626", "D", "wB97X-D4 // 6-311++G(d,p)"),
    }

    # Panel A: NIST Vertical IE parity
    ax = axes[0, 0]
    if not nist_det.empty:
        vals = nist_det["Exp_IE_eV"].dropna()
        lo, hi = float(vals.min()) - 0.35, float(vals.max()) + 0.35
        ax.plot([lo, hi], [lo, hi], "--", color="#64748B", lw=1.2, label="y = x (NIST)")
        for tier, grp in nist_det.groupby("Tier", sort=False):
            col, mk, lbl = palette.get(str(tier), ("#334155", "o", str(tier)))
            ax.scatter(grp["Exp_IE_eV"], grp["Calc_IE_dSCF_eV"], c=col, marker=mk, s=46, alpha=0.88, label=lbl)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.legend(fontsize=7.8, frameon=True, loc="upper left")
    ax.set_title("A. Gas-Phase Vertical Ionization Energy (delta-SCF vs NIST)", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Experimental NIST Vertical IE (eV)")
    ax.set_ylabel("Calculated delta-SCF IE (eV)")
    ax.grid(alpha=0.22)

    # Panel B: NIST Gas-Phase Dipole Moment parity
    ax = axes[0, 1]
    if not nist_det.empty:
        lo, hi = -0.15, float(nist_det["Exp_Dipole_D"].max()) + 0.35
        ax.plot([lo, hi], [lo, hi], "--", color="#64748B", lw=1.2)
        for tier, grp in nist_det.groupby("Tier", sort=False):
            col, mk, lbl = palette.get(str(tier), ("#334155", "o", str(tier)))
            ax.scatter(grp["Exp_Dipole_D"], grp["Calc_Dipole_D"], c=col, marker=mk, s=46, alpha=0.88, label=lbl)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
    ax.set_title("B. Gas-Phase Dipole Moment (DFT vs NIST CCCBDB)", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Experimental NIST Dipole Moment (D)")
    ax.set_ylabel("Calculated Dipole Moment (D)")
    ax.grid(alpha=0.22)

    # Panel C: LUMO energy comparison (bound def2-TZVP vs diffuse 6-311++G(d,p))
    ax = axes[1, 0]
    if not nist_det.empty and {"tier3_wb97xd4", "tier4_diffuse_6311ppgdp"} <= set(nist_det["Tier"]):
        t2 = (
            nist_det[nist_det["Tier"] == "tier2_b3lyp_d3bj"].set_index("Molecule")
            if "tier2_b3lyp_d3bj" in set(nist_det["Tier"])
            else None
        )
        t3 = nist_det[nist_det["Tier"] == "tier3_wb97xd4"].set_index("Molecule")
        t4 = nist_det[nist_det["Tier"] == "tier4_diffuse_6311ppgdp"].set_index("Molecule").reindex(t3.index)
        x = np.arange(len(t3))
        if t2 is not None:
            t2 = t2.reindex(t3.index)
            w = 0.27
            ax.bar(x - w, t2["Calc_LUMO_eV"], width=w, color="#D97706", label="B3LYP-D3(BJ) // def2-TZVP")
            ax.bar(x, t3["Calc_LUMO_eV"], width=w, color="#2563EB", label="wB97X-D4 // def2-TZVP")
            ax.bar(x + w, t4["Calc_LUMO_eV"], width=w, color="#DC2626", label="wB97X-D4 // 6-311++G(d,p)")
        else:
            w = 0.36
            ax.bar(x - w / 2, t3["Calc_LUMO_eV"], width=w, color="#2563EB", label="def2-TZVP (bound valence pi*)")
            ax.bar(x + w / 2, t4["Calc_LUMO_eV"], width=w, color="#DC2626", label="6-311++G(d,p) (diffuse continuum)")
        ax.axhline(0.0, color="#0F172A", lw=1.1, ls=":")
        ax.set_xticks(x)
        ax.set_xticklabels(list(t3.index), rotation=25, ha="right", fontsize=8.5)
        ax.legend(fontsize=7.6, frameon=True)
    elif not nist_sum.empty:
        ax.bar(nist_sum["Tier"], nist_sum["IE_dSCF_MAE_eV"], color="#0F766E")
        ax.tick_params(axis="x", rotation=20)
    ax.set_title("C. Frontier LUMO Energy: Bound def2-TZVP vs Diffuse ++ Artifact", fontsize=10.5, fontweight="bold")
    ax.set_ylabel("LUMO Orbital Energy (eV; >0 = unbound)")
    ax.grid(axis="y", alpha=0.22)

    # Panel D: 1H NMR GIAO vs Fulmer et al. 2010 CDCl3 experimental shifts
    ax = axes[1, 1]
    if not nmr_df.empty:
        lo, hi = 1.2, 8.6
        ax.plot([lo, hi], [lo, hi], "--", color="#64748B", lw=1.2)
        ax.scatter(nmr_df["Exp_1H_ppm"], nmr_df["Calc_1H_ppm"], c="#0F766E", s=54, edgecolor="white", lw=0.7, zorder=3)
        offsets = {
            "DMF (N-CH3 cis (s))": (6, -9),
            "DMF (N-CH3 trans (s))": (-48, 8),
            "Acetone (CH3 (s))": (-54, 7),
            "Acetonitrile (CH3 (s))": (6, -6),
            "THF (CH2-3,4 (m))": (6, -8),
            "Benzene (Ar-H (s))": (-48, 7),
            "DMF (CHO (s))": (-46, 6),
        }
        for _, nr in nmr_df.iterrows():
            tag = f"{nr['Molecule']} ({nr['Group']})"
            dx, dy = offsets.get(tag, (5, 3))
            ax.annotate(
                tag,
                (float(nr["Exp_1H_ppm"]), float(nr["Calc_1H_ppm"])),
                textcoords="offset points",
                xytext=(dx, dy),
                fontsize=6.8,
                color="#334155",
            )
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        stat_txt = (
            f"N = {nmr_stats.get('n', 0)} environments\n"
            f"MAE = {nmr_stats.get('mae', float('nan')):.2f} ppm\n"
            f"RMSE = {nmr_stats.get('rmse', float('nan')):.2f} ppm\n"
            f"R^2 = {nmr_stats.get('r2', float('nan')):.4f}"
        )
        ax.text(
            0.04, 0.95, stat_txt, transform=ax.transAxes, va="top", fontsize=8.5,
            bbox={"boxstyle": "round,pad=0.4", "facecolor": "#F8FAFC", "edgecolor": "#CBD5E1"},
        )
    ax.set_title("D. 1H NMR Shifts in CDCl3 (GIAO PBE0/pcSseg-2 vs Fulmer 2010)", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Experimental 1H Shift in CDCl3 (ppm)")
    ax.set_ylabel("Calculated GIAO 1H Shift vs TMS (ppm)")
    ax.grid(alpha=0.22)

    fig.tight_layout()
    png_out = out_dir / "Fig_Benchmark_Overview.png"
    pdf_out = out_dir / "Fig_Benchmark_Overview.pdf"
    fig.savefig(png_out, dpi=600)
    fig.savefig(pdf_out)
    plt.close(fig)
    return png_out


def run_analysis(root: str | Path) -> Path:
    root_p = Path(root).expanduser().resolve()
    out_dir = root_p / "manuscript_summary"
    out_dir.mkdir(parents=True, exist_ok=True)
    timings = _load_timings(root_p)

    fda_df = analyze_fda_showcase(root_p, out_dir, timings)
    nist_sum, nist_det = analyze_nist_tiers(root_p, out_dir, timings)
    nmr_df, nmr_stats = analyze_nmr_validation(root_p, out_dir)
    mc_df, sd_df = analyze_robustness(root_p, out_dir)
    fig_path = build_summary_figure(out_dir, nist_sum, nist_det, nmr_df, nmr_stats)

    sections = [
        "# dftfig Manuscript Benchmark Summary\n",
        f"Benchmark root: `{root_p}`\n",
        "## 1. FDA-Approved Drug Discovery Showcase (8 Compounds)\n",
        _df_to_markdown(fda_df),
        "## 2A. DFT Method Accuracy & Speed vs NIST Chemistry WebBook / CCCBDB\n",
        _df_to_markdown(nist_sum),
        "## 2B. Solution-Phase GIAO 1H NMR Validation in CDCl3 (Fulmer et al. 2010)\n",
        (
            f"**Summary statistics ({nmr_stats.get('n', 0)} proton environments):** "
            f"MAE = {nmr_stats.get('mae', float('nan')):.3f} ppm, "
            f"RMSE = {nmr_stats.get('rmse', float('nan')):.3f} ppm, "
            f"Max |error| = {nmr_stats.get('max_err', float('nan')):.3f} ppm, "
            f"R^2 = {nmr_stats.get('r2', float('nan')):.4f}.\n\n"
            if nmr_stats else ""
        ),
        _df_to_markdown(nmr_df),
        "## 3A. Robustness: Mixed Formal Charges (+1 / 0 / -1 / Zwitterion) Across Solvents\n",
        _df_to_markdown(mc_df),
        "## 3B. Robustness: Automatic First-Order Saddle-Point Detection & Recovery\n",
        _df_to_markdown(sd_df),
    ]
    if fig_path is not None:
        sections.append(f"\n## Summary Figure\nSaved 600-DPI overview figure to `{fig_path.name}` and `Fig_Benchmark_Overview.pdf`.\n")

    report_md = out_dir / "BENCHMARK_REPORT.md"
    report_md.write_text("\n".join(sections), encoding="utf-8")
    return report_md


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Analyze completed dftfig benchmark runs.")
    parser.add_argument(
        "--root",
        default=str(Path(__file__).resolve().parent),
        help="Root directory of the benchmark campaign.",
    )
    args = parser.parse_args(argv)
    rep = run_analysis(args.root)
    print(f"Wrote manuscript benchmark summary -> {rep}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
