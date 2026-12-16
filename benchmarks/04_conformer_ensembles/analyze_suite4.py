#!/usr/bin/env python3
"""Suite 4a analysis: single structure vs GOAT/Boltzmann ensemble for 1H NMR (CDCl3) and descriptors.

Reads (inside --project):
  reference_nmr_1h.csv           experimental shifts (copy of the TEMPLATE, filled in, with sources)
  molecules/<name>.sdf           atom order used to map proton groups
  results_single/nmr_shieldings.csv   pass 1 (single optimized structure)
  runs/nmr_shieldings.csv        pass 2 (Boltzmann average over the ensemble)
  runs/ensemble_summary.csv, runs/ensemble_conformers.csv
Writes analysis/: nmr_groups.csv, nmr_stats.csv, ensemble_descriptors.csv, cost.csv,
                  suite4_summary.md, Fig_suite4_ensemble_nmr.png/.pdf
"""
import argparse, re, sys
from pathlib import Path
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--project", required=True)
ap.add_argument("--reference", default="reference_nmr_1h.csv")
a = ap.parse_args()
P = Path(a.project); OUT = P / "analysis"; OUT.mkdir(exist_ok=True)
from rdkit import Chem

ref = pd.read_csv(P / a.reference)
if ref["exp_shift_ppm"].isna().any():
    sys.exit(f"{a.reference}: exp_shift_ppm is empty for {int(ref['exp_shift_ppm'].isna().sum())} rows - "
             "fill every row (free base, CDCl3, with its source) or delete the row")

def h_of(mol, heavy):
    return sorted(n.GetIdx() for i in heavy for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetSymbol() == "H")

def check_order(name, mol):
    xyz = P / "runs" / name / f"{name}_start.xyz"
    if not xyz.exists():
        return
    el = [l.split()[0] for l in xyz.read_text().splitlines()[2:] if l.strip()]
    sdf = [x.GetSymbol() for x in mol.GetAtoms()]
    if el != sdf:
        sys.exit(f"{name}: atom order in {xyz.name} differs from the SDF - group mapping would be wrong")

def shifts(path, label):
    d = pd.read_csv(path); d = d[d["element"] == "H"]
    return {(r.molecule, int(r.atom_index_0based)): (r.shift_ppm, r.source) for r in d.itertuples()}, label

sets = [shifts(P / "results_single" / "nmr_shieldings.csv", "single"), shifts(P / "runs" / "nmr_shieldings.csv", "ensemble")]
rows = []
for r in ref.itertuples():
    mol = Chem.MolFromMolFile(str(P / "molecules" / f"{r.molecule}.sdf"), removeHs=False)
    check_order(r.molecule, mol)
    hs = h_of(mol, [int(x) for x in str(r.heavy_atoms_0based).split()])
    row = {"molecule": r.molecule, "proton_group": r.proton_group, "n_H": len(hs), "exp_ppm": r.exp_shift_ppm}
    for table, label in sets:
        vals = [table[(r.molecule, h)][0] for h in hs if (r.molecule, h) in table]
        if len(vals) != len(hs):
            sys.exit(f"{r.molecule}/{r.proton_group}: {len(hs) - len(vals)} H missing in the {label} table")
        row[f"{label}_ppm"] = float(np.mean(vals))
        row[f"{label}_source"] = table[(r.molecule, hs[0])][1]
        row[f"{label}_err"] = row[f"{label}_ppm"] - r.exp_shift_ppm
    rows.append(row)
g = pd.DataFrame(rows); g.to_csv(OUT / "nmr_groups.csv", index=False, float_format="%.3f")
if not g["ensemble_source"].str.contains("Boltzmann").all():
    print("WARNING: some ensemble rows are not Boltzmann averages:",
          g.loc[~g["ensemble_source"].str.contains("Boltzmann"), "molecule"].unique())

def stats(d):
    out = {"n_groups": len(d)}
    for k in ("single", "ensemble"):
        e = d[f"{k}_err"]
        out.update({f"{k}_MAE": e.abs().mean(), f"{k}_RMSE": float(np.sqrt((e ** 2).mean())),
                    f"{k}_max": e.abs().max(), f"{k}_bias": e.mean()})
    return out
st = [{"molecule": m, **stats(d)} for m, d in g.groupby("molecule", sort=False)] + [{"molecule": "ALL", **stats(g)}]
flex = g[g["molecule"] != "Caffeine"]
if len(flex) < len(g):
    st.append({"molecule": "ALL flexible (no caffeine)", **stats(flex)})
st = pd.DataFrame(st); st.to_csv(OUT / "nmr_stats.csv", index=False, float_format="%.3f")
# paired bootstrap of the MAE difference (groups resampled)
rng = np.random.default_rng(0)
d_err = (g["ensemble_err"].abs() - g["single_err"].abs()).to_numpy()
boot = [rng.choice(d_err, len(d_err)).mean() for _ in range(10000)]
lo, hi = np.percentile(boot, [2.5, 97.5])

# ensemble descriptors
es = pd.read_csv(P / "runs" / "ensemble_summary.csv")
ec = pd.read_csv(P / "runs" / "ensemble_conformers.csv")
keep = ["molecule", "n_goat_in_window", "n_dft", "n_distinct", "effective_n", "lowest_conformer"]
for col in ("dipole_D", "gap_eV", "e_homo_eV", "e_lumo_eV"):
    for suf in ("_input_structure", "", "_sd", "_range"):
        if col + suf in es:
            keep.append(col + suf)
ed = es[[c for c in keep if c in es]].copy()
for col in ("dipole_D", "gap_eV", "e_homo_eV"):
    if col in ed and col + "_input_structure" in ed:
        ed[col + "_ens_minus_input"] = ed[col] - ed[col + "_input_structure"]
ed.to_csv(OUT / "ensemble_descriptors.csv", index=False, float_format="%.3f")
used = ec[ec["used"].astype(bool)]
n_not_min = int((used["n_imaginary"] > 0).sum()) if "n_imaginary" in used else -1
# is the input structure the lowest conformer?  (input dipole within 0.05 D of the lowest conformer's)

# cost from ORCA outputs
def orca_s(f):
    m = re.search(r"TOTAL RUN TIME:\s+(\d+) days (\d+) hours (\d+) minutes (\d+) seconds (\d+) msec", f.read_text(errors="ignore"))
    return None if not m else int(m[1]) * 86400 + int(m[2]) * 3600 + int(m[3]) * 60 + int(m[4]) + int(m[5]) / 1000
cost = []
for f in (P / "runs").rglob("*.out"):
    s = orca_s(f)
    if s is None:
        continue
    rel = f.relative_to(P / "runs").parts
    part = "GOAT" if rel[:2] == ("ensemble", "goat") else ("conformers" if rel[0] == "ensemble" else "single structure")
    mol = rel[2] if part == "GOAT" else (rel[2].rsplit("_c", 1)[0] if part == "conformers" else rel[0])
    cost.append({"part": part, "molecule": mol, "file": "/".join(rel), "orca_s": s})
cost = pd.DataFrame(cost); cost.to_csv(OUT / "cost.csv", index=False, float_format="%.1f")
cs = cost.pivot_table(index="molecule", columns="part", values="orca_s", aggfunc="sum").fillna(0) / 60

# figure
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(10, 4.6))
cols = dict(zip(g["molecule"].unique(), ["#1b9e77", "#d95f02", "#7570b3", "#666666"]))
for m, d in g.groupby("molecule", sort=False):
    ax[0].scatter(d["exp_ppm"], d["single_ppm"], marker="o", facecolors="none", edgecolors=cols[m], s=36)
    ax[0].scatter(d["exp_ppm"], d["ensemble_ppm"], marker="o", color=cols[m], s=22, label=m)
lim = [min(g["exp_ppm"].min(), g[["single_ppm", "ensemble_ppm"]].min().min()) - 0.3,
       max(g["exp_ppm"].max(), g[["single_ppm", "ensemble_ppm"]].max().max()) + 0.3]
ax[0].plot(lim, lim, "--", color="grey", lw=1); ax[0].set_xlim(lim); ax[0].set_ylim(lim)
ax[0].set_xlabel("Experimental δ in CDCl$_3$ (ppm)"); ax[0].set_ylabel("Computed δ vs TMS (ppm)")
ax[0].set_title("a  open: single structure; filled: ensemble", loc="left", fontsize=10)
ax[0].legend(frameon=False, fontsize=8)
x = np.arange(len(g)); w = 0.4
ax[1].bar(x - w / 2, g["single_err"].abs(), w, color="#bbbbbb", label="single structure")
ax[1].bar(x + w / 2, g["ensemble_err"].abs(), w, color="#2166ac", label="Boltzmann ensemble")
ax[1].set_xticks(x); ax[1].set_xticklabels([f"{m[:4]}: {p}" for m, p in zip(g["molecule"], g["proton_group"])],
                                          rotation=90, fontsize=6)
ax[1].set_ylabel("|error| (ppm)"); ax[1].legend(frameon=False, fontsize=8)
ax[1].set_title("b  per proton group", loc="left", fontsize=10)
for s in ("top", "right"):
    ax[0].spines[s].set_visible(False); ax[1].spines[s].set_visible(False)
fig.tight_layout(); fig.savefig(OUT / "Fig_suite4_ensemble_nmr.png", dpi=600); fig.savefig(OUT / "Fig_suite4_ensemble_nmr.pdf")

def md_table(df, fmt="{:.3f}", index=False):
    """Markdown table without the optional tabulate dependency."""
    d = df.reset_index() if index else df
    f = lambda v: fmt.format(v) if isinstance(v, (float, np.floating)) else str(v)
    lines = ["| " + " | ".join(map(str, d.columns)) + " |", "|" + "---|" * len(d.columns)]
    lines += ["| " + " | ".join(f(v) for v in row) + " |" for row in d.itertuples(index=False)]
    return "\n".join(lines)

A = st.set_index("molecule").loc["ALL"]
md = [f"# Suite 4a - conformer ensembles, 1H NMR in CDCl3\n",
      f"Proton groups: {len(g)} ({', '.join(g['molecule'].unique())}).\n",
      f"MAE single structure {A.single_MAE:.3f} ppm -> ensemble {A.ensemble_MAE:.3f} ppm "
      f"(paired bootstrap 95% CI of the MAE change: {lo:+.3f} to {hi:+.3f} ppm).\n",
      f"Conformers used (DFT, distinct, weighted): {len(used)}; not minima: {n_not_min}.\n",
      "\n## NMR statistics\n", md_table(st),
      "\n\n## Ensemble descriptors (ensemble mean vs input structure)\n", md_table(ed),
      "\n\n## ORCA time (min)\n", md_table(cs, "{:.1f}", index=True), "\n"]
(OUT / "suite4_summary.md").write_text("\n".join(md))
print("\n".join(md))
