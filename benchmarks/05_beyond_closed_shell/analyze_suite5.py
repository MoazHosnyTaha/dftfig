#!/usr/bin/env python3
"""Suite 5 analysis - beyond closed-shell organics. Writes analysis/ beside this script.

5a/5b  delta-SCF IE and dipole vs NIST/CCCBDB; spin state, <S^2>, ECP electron count,
       def2 substitution in the NMR input, largest spin population, minima.
5c     1H shifts, implicit SMD vs cluster-continuum (SOLVATOR), exchangeable vs C-H groups,
       against Fulmer et al. 2010 (DMSO-d6).
5d     metals smoke test: completion, minima, <S^2>, key distances and angles.
Every check is reported as found; nothing is fitted or dropped silently.
"""
import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(Path(__file__).resolve().parent))
ROOT = Path(ap.parse_args().root)
OUT = ROOT / "analysis"
OUT.mkdir(exist_ok=True)
from dftfig import parsers  # noqa: E402

md = ["# Suite 5 - beyond closed-shell organics\n"]
commit = (ROOT / "dftfig_commit.txt")
if commit.exists():
    md.append(f"dftfig commit: `{commit.read_text().strip()}`\n")


def table(df, fmt="{:.3f}"):
    f = lambda v: fmt.format(v) if isinstance(v, (float, np.floating)) and not pd.isna(v) else ("" if v is None or (isinstance(v, float) and pd.isna(v)) else str(v))
    lines = ["| " + " | ".join(map(str, df.columns)) + " |", "|" + "---|" * len(df.columns)]
    lines += ["| " + " | ".join(f(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(lines)


def read_xyz(p):
    rows = [l.split() for l in Path(p).read_text().splitlines()[2:] if l.strip()]
    return [r[0] for r in rows], np.array([[float(x) for x in r[1:4]] for r in rows])


# ----------------------------------------------------------------------- 5a and 5b
EXPECT_MULT = {"Dioxygen": 3, "NitricOxide": 2, "NitrogenDioxide": 2, "Methyl": 2, "TEMPO": 2}
EXPECT_CORE = {"Iodomethane": 28, "Iodobenzene": 28, "Bromomethane": 0, "Bromobenzene": 0}


def gas_suite(name):
    P = ROOT / name
    run = P / "runs"
    if not (run / "descriptors.csv").exists():
        md.append(f"\n## {name}\n\nnot run (no runs/descriptors.csv)\n")
        return None
    d = pd.read_csv(run / "descriptors.csv")
    mols = pd.read_csv(run / "molecules.csv") if (run / "molecules.csv").exists() else pd.DataFrame()
    ref = pd.read_csv(P / "reference_gasphase.csv")
    rows = []
    for r in ref.itertuples():
        row = {"molecule": r.molecule}
        hit = d[d["molecule"] == r.molecule]
        sp = run / r.molecule / "gas" / f"{r.molecule}_gas_sp.out"
        if hit.empty or not sp.exists():
            row["status"] = "missing"
            rows.append(row)
            continue
        h = hit.iloc[0]
        mrow = mols[mols["molecule"] == r.molecule] if "molecule" in mols else pd.DataFrame()
        row["mult"] = int(mrow["multiplicity"].iloc[0]) if len(mrow) and "multiplicity" in mrow else None
        row["mult_expected"] = EXPECT_MULT.get(r.molecule, 1)
        row["minimum"] = h.get("is_minimum")
        row["IE_vert"] = h.get("IE_eV_deltascf")
        row["IE_adiab"] = h.get("IE_eV_adiabatic")
        adiab = pd.notna(row["IE_adiab"])
        row["IE_dSCF"] = row["IE_adiab"] if adiab else row["IE_vert"]
        row["IE_kind"] = "adiabatic" if adiab else "vertical"
        row["IE_exp"] = r.IE_eV
        row["IE_err"] = row["IE_dSCF"] - r.IE_eV if pd.notna(row["IE_dSCF"]) else np.nan
        row["IE_in_MAE"] = not bool(r.exclude_from_IE_MAE)
        row["dipole"] = h.get("dipole_D")
        row["dipole_exp"] = r.dipole_D
        row["dipole_err"] = row["dipole"] - r.dipole_D if pd.notna(r.dipole_D) else np.nan
        row["NEL"] = parsers.n_electrons(sp)
        row["ecp_core"] = h.get("ecp_core_electrons", 0) if "ecp_core_electrons" in d else 0
        if r.molecule in EXPECT_CORE:
            row["ecp_core_expected"] = EXPECT_CORE[r.molecule]
            nmr_inp = run / r.molecule / "gas" / f"{r.molecule}_gas_nmr.inp"
            row["nmr_def2_substitute"] = ("NewGTO I" in nmr_inp.read_text()) if nmr_inp.exists() else None
        s2 = parsers.s_squared(sp)
        if s2:
            row["S2"], row["S2_ideal"] = s2["S2"], s2["S2_ideal"]
            spin = parsers.spin_populations(sp, "Loewdin")
            syms = parsers.atom_symbols(sp)
            if spin:
                k = max(spin, key=lambda i: abs(spin[i]))
                row["largest_spin"] = f"{syms[k]}{k + 1} {spin[k]:+.2f}"
        row["warnings"] = h.get("warnings") if pd.notna(h.get("warnings")) else ""
        rows.append(row)
    t = pd.DataFrame(rows)
    t.to_csv(OUT / f"{name}.csv", index=False, float_format="%.4f")
    md.append(f"\n## {name}\n\n" + table(t.drop(columns=[c for c in ("warnings",) if c in t])))
    used = t[(t["IE_in_MAE"] == True) & t["IE_err"].notna()] if "IE_in_MAE" in t else t.iloc[:0]  # noqa: E712
    kinds = "/".join(sorted(used["IE_kind"].unique())) if len(used) else "none"
    ie = t[t.get("IE_in_MAE", False) == True]["IE_err"].dropna() if "IE_in_MAE" in t else pd.Series(dtype=float)  # noqa: E712
    dp = t["dipole_err"].dropna() if "dipole_err" in t else pd.Series(dtype=float)
    md.append(f"\n\ndelta-SCF IE ({kinds}): MAE {ie.abs().mean():.3f} eV, bias {ie.mean():+.3f} eV (n = {len(ie)}); "
              f"dipole: MAE {dp.abs().mean():.3f} D (n = {len(dp)}).")
    if "mult" in t:
        bad = t[(t["mult"].notna()) & (t["mult"] != t["mult_expected"])]
        md.append(f" Spin states as expected: {len(t) - len(bad)}/{len(t)}.")
    if "ecp_core_expected" in t:
        sub = t[t["ecp_core_expected"].notna()]
        okc = (sub["ecp_core"].fillna(0).astype(int) == sub["ecp_core_expected"].astype(int)).sum()
        md.append(f" ECP core electrons as expected: {okc}/{len(sub)}.")
    w = t[t.get("warnings", "") != ""] if "warnings" in t else pd.DataFrame()
    if len(w):
        md.append("\n\nWarnings:\n" + "\n".join(f"- {r.molecule}: {r.warnings}" for r in w.itertuples()))
    return t


t5a = gas_suite("5a_heavy_halogens_ecp")
t5b = gas_suite("5b_open_shell_radicals")

# ------------------------------------------------------------------------------- 5c
P = ROOT / "5c_microsolvation_nmr_dmso"
run = P / "runs"
t5c = None
if (run / "nmr_shieldings.csv").exists():
    from rdkit import Chem
    import yaml
    defs = yaml.safe_load((P / "config.yaml").read_text())["molecules"]["definitions"]
    ref = pd.read_csv(P / "reference_nmr_dmso.csv")
    imp = pd.read_csv(run / "nmr_shieldings.csv")
    clu = pd.read_csv(run / "nmr_shieldings_microsolv.csv") if (run / "nmr_shieldings_microsolv.csv").exists() else None

    def group_mean(tab, mol, name, heavy):
        if tab is None:
            return np.nan
        hs = [n.GetIdx() for i in heavy for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetSymbol() == "H"]
        v = tab[(tab["molecule"] == name) & (tab["atom_index_0based"].isin(hs))]["shift_ppm"]
        return float(v.mean()) if len(v) == len(hs) else np.nan
    rows = []
    for r in ref.itertuples():
        mol = Chem.AddHs(Chem.MolFromSmiles(defs[r.molecule]))
        heavy = [int(x) for x in str(r.heavy_atoms_0based).split()]
        a, c = group_mean(imp, mol, r.molecule, heavy), group_mean(clu, mol, r.molecule, heavy)
        rows.append({"molecule": r.molecule, "group": r.proton_group, "exchangeable": bool(r.exchangeable),
                     "exp": r.exp_shift_ppm, "implicit": a, "cluster": c,
                     "err_implicit": a - r.exp_shift_ppm, "err_cluster": c - r.exp_shift_ppm})
    t5c = pd.DataFrame(rows)
    t5c.to_csv(OUT / "5c_microsolvation_nmr_dmso.csv", index=False, float_format="%.3f")
    md.append("\n\n## 5c_microsolvation_nmr_dmso\n\n" + table(t5c))
    for lab, sub in (("exchangeable OH/NH", t5c[t5c.exchangeable]), ("C-H", t5c[~t5c.exchangeable])):
        m = sub.dropna(subset=["err_implicit", "err_cluster"])    # same rows for both means
        md.append(f"\n\n{lab} (n = {len(m)} of {len(sub)}): MAE implicit {m.err_implicit.abs().mean():.2f} ppm, "
                  f"cluster {m.err_cluster.abs().mean():.2f} ppm.")
    if (run / "cluster_opt_microsolv.csv").exists():
        co = pd.read_csv(run / "cluster_opt_microsolv.csv")
        n_conv = int(co["converged"].astype(str).str.lower().eq("true").sum())
        md.append("\n\nCluster optimizations:\n\n" + table(co))
        md.append(f"\n\n{n_conv} of {len(co)} clusters converged.")
    md.append("\n\nOne SOLVATOR cluster per molecule is one stochastic sample of the solvent shell.")
else:
    md.append("\n\n## 5c_microsolvation_nmr_dmso\n\nnot run\n")

# ------------------------------------------------------------------------------- 5d
P = ROOT / "5d_metals_experimental"
run = P / "runs"
rows = []
for name, spec in {"ZnCl2": ("Zn", "Cl"), "CuCl2": ("Cu", "Cl"), "Cisplatin": ("Pt", None), "Ferrocene": ("Fe", "C")}.items():
    row = {"molecule": name}
    opt = run / name / "gas" / f"{name}_gas_opt.out"
    xyz = run / name / "gas" / f"{name}_gas_opt.xyz"
    row["xtb_preopt"] = (run / name / "xtb_preopt" / f"{name}_xtb.xyz").exists()
    row["opt_done"] = opt.exists() and parsers.terminated_normally(opt)
    if row["opt_done"]:
        row["n_imag"] = len(parsers.imaginary_modes(opt, -10.0))
    sp = run / name / "gas" / f"{name}_gas_sp.out"
    if sp.exists():
        s2 = parsers.s_squared(sp)
        if s2:
            row["S2"] = s2["S2"]
    if xyz.exists():
        syms, X = read_xyz(xyz)
        m = syms.index(spec[0])
        dist = lambda el: sorted(float(np.linalg.norm(X[i] - X[m])) for i, s in enumerate(syms) if s == el)
        if name in ("ZnCl2", "CuCl2"):
            cl = [i for i, s in enumerate(syms) if s == "Cl"]
            v1, v2 = X[cl[0]] - X[m], X[cl[1]] - X[m]
            row["M-Cl"] = float(np.mean(dist("Cl")))
            row["Cl-M-Cl"] = float(np.degrees(np.arccos(np.dot(v1, v2) / np.linalg.norm(v1) / np.linalg.norm(v2))))
        if name == "Cisplatin":
            row["Pt-N"] = float(np.mean(dist("N")))
            row["Pt-Cl"] = float(np.mean(dist("Cl")))
        if name == "Ferrocene":
            row["Fe-C mean"] = float(np.mean(dist("C")[:10]))
    rows.append(row)
t5d = pd.DataFrame(rows)
t5d.to_csv(OUT / "5d_metals_experimental.csv", index=False, float_format="%.3f")
md.append("\n\n## 5d_metals_experimental (smoke test, no accuracy claim)\n\n" + table(t5d))

# ---------------------------------------------------------------------------- figure
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
plotted_kinds = set()
for t, mk, lab in ((t5a, "o", "5a halogens"), (t5b, "s", "5b open shell")):
    if t is not None and "IE_dSCF" in t:
        s = t.dropna(subset=["IE_dSCF"])
        plotted_kinds |= set(s["IE_kind"])
        ax[0].scatter(s["IE_exp"], s["IE_dSCF"], marker=mk, label=lab)
        for r in s.itertuples():
            ax[0].annotate(r.molecule, (r.IE_exp, r.IE_dSCF), fontsize=6,
                           xytext=(3, -8) if r.molecule == "Methyl" else (3, 2), textcoords="offset points")
lim = ax[0].get_xlim()
ax[0].plot(lim, lim, "--", color="grey", lw=1)
ax[0].set_xlabel("experimental IE (eV)")
ax[0].set_ylabel({frozenset({"adiabatic"}): "delta-SCF adiabatic IE (eV)",
                  frozenset({"vertical"}): "delta-SCF vertical IE (eV)"}.get(frozenset(plotted_kinds),
                                                                            "delta-SCF IE (eV)"))
ax[0].legend(frameon=False, fontsize=8)
ax[0].set_title("a  ionization energies", loc="left", fontsize=10)
if t5c is not None:
    x = np.arange(len(t5c))
    ax[1].bar(x - 0.2, t5c["err_implicit"].abs(), 0.4, color="#bbbbbb", label="implicit SMD")
    ax[1].bar(x + 0.2, t5c["err_cluster"].abs(), 0.4, color="#2166ac", label="cluster-continuum")
    ax[1].set_xticks(x)
    ax[1].set_xticklabels([f"{m} {g}" for m, g in zip(t5c.molecule, t5c.group)], rotation=90, fontsize=7)
    ax[1].set_ylabel("|error| vs DMSO-d6 (ppm)")
    ax[1].legend(frameon=False, fontsize=8)
ax[1].set_title("b  1H shifts in DMSO", loc="left", fontsize=10)
for a in ax:
    a.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(OUT / "Fig_suite5.png", dpi=600)
fig.savefig(OUT / "Fig_suite5.pdf")
(OUT / "suite5_summary.md").write_text("\n".join(md) + "\n")
print("\n".join(md))
