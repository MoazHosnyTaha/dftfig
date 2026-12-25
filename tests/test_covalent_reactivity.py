"""Offline regression tests for Feature 4: covalent reactivity descriptors & figure."""
from __future__ import annotations

import matplotlib.pyplot as plt
import pandas as pd
import pytest
from rdkit import Chem

from dftfig import descriptors as D
from dftfig import figureapi
from dftfig import molecules as M
from dftfig import params as P
from dftfig.figures import covalent_reactivity as CR

_OK = "\n                             ****ORCA TERMINATED NORMALLY****\n"


def _fake_ion_out(mol: Chem.Mol, energy: float, charges: list[float], *,
                  homo_ev: float = -7.5, lumo_ev: float = -2.0) -> str:
    coords = "\n".join(f"  {a.GetSymbol():<2s}  {float(i):10.6f}   0.000000   0.000000"
                       for i, a in enumerate(mol.GetAtoms()))
    hirsh = "\n".join(f"  {i:3d} {a.GetSymbol():<2s}  {q:10.6f}   0.000000"
                      for i, (a, q) in enumerate(zip(mol.GetAtoms(), charges)))
    return (
        "Program Version 6.1.0\n"
        "CARTESIAN COORDINATES (ANGSTROEM)\n"
        "---------------------------------\n"
        f"{coords}\n\n"
        "ORBITAL ENERGIES\n"
        "----------------\n"
        "  NO   OCC          E(Eh)            E(eV)\n"
        f"   0   2.0000      {homo_ev / 27.211386:10.6f}     {homo_ev:10.4f}\n"
        f"   1   0.0000      {lumo_ev / 27.211386:10.6f}     {lumo_ev:10.4f}\n\n"
        "HIRSHFELD ANALYSIS\n"
        "  ATOM     CHARGE      SPIN\n"
        f"{hirsh}\n"
        "------------------\n\n"
        f"FINAL SINGLE POINT ENERGY     {energy:.8f}\n"
        "Magnitude (Debye)      : 3.1000\n"
        f"{_OK}"
    )


def test_local_electrophilicity_and_summary_columns_in_descriptors(tmp_path):
    # Acrolein (CH2=CH-CHO): atom 0 = C_beta (terminal electrophilic Michael acceptor carbon!)
    mol = Chem.AddHs(Chem.MolFromSmiles("C=CC=O"))
    n = mol.GetNumAtoms()
    assert mol.GetAtomWithIdx(0).GetSymbol() == "C"

    work = tmp_path / "runs"
    cfg = P.defaults()
    cfg["molecules"]["structure_source"] = "smiles"
    cfg["molecules"]["definitions"] = {"Acrolein": "C=CC=O"}
    cfg["solvation"]["solvents"] = ["water"]
    cfg["figures"]["reference_solvent"] = "water"
    cfg["property"]["sterics"] = False
    cfg["execution"]["work_dir"] = str(work)

    d = work / "Acrolein" / "water"
    d.mkdir(parents=True, exist_ok=True)
    # Construct neutral, cation, anion charges so atom 3 (carbonyl O) has slightly higher
    # RAW f+ (0.46) than atom 0 (C_beta, raw f+ = 0.40), while folding the two bonded H's
    # (+0.08 each) onto atom 0 gives folded f+(0) = 0.56 > 0.46 — proving summary columns
    # prefer folded heavy-atom values and match covalent_reactivity.png identically!
    q_n = [0.0] * n
    q_ani = [0.0] * n
    q_cat = [0.0] * n
    q_ani[0] = -0.40     # raw f+(0) = +0.40; folded with H4/H5 (+0.08 each) -> +0.56 (folded winner!)
    q_ani[1] = +0.02     # f+(1) = -0.02 -> small negative artifact
    q_ani[2] = -0.10     # f+(2) = +0.10
    q_ani[3] = -0.46     # raw f+(3) = +0.46 (raw winner, but no bonded H -> folded stays +0.46)
    q_ani[4] = -0.08     # H on C0 -> folded f+(0) becomes 0.48
    q_ani[5] = -0.08     # H on C0 -> folded f+(0) becomes 0.56
    q_cat[3] = +0.40     # f-(3) = +0.40 -> top nucleophilic atom (carbonyl O)
    q_cat[0] = +0.10     # f-(0) = +0.10

    (d / "Acrolein_water_sp.out").write_text(_fake_ion_out(mol, -191.8000, q_n))
    (d / "Acrolein_water_cat.out").write_text(_fake_ion_out(mol, -191.4500, q_cat))
    (d / "Acrolein_water_ani.out").write_text(_fake_ion_out(mol, -191.8500, q_ani))

    df = D.collect(cfg)
    omega = float(df.iloc[0]["omega_eV_deltascf"])
    assert omega > 1.0

    tables = D.fukui(cfg)
    fk = tables["Acrolein"]
    assert "omega_plus_eV" in fk.columns
    assert "omega_minus_eV" not in fk.columns
    assert "omega_plus_folded_eV" in fk.columns
    assert "f_minus_folded" in fk.columns
    assert "omega_minus_folded_eV" not in fk.columns
    assert "dual_descriptor_folded" in fk.columns

    # Raw signed values preserved (including negative artifact on atom 1)
    assert fk.loc[0, "omega_plus_eV"] == pytest.approx(omega * 0.40, rel=1e-5)
    assert fk.loc[1, "omega_plus_eV"] == pytest.approx(omega * (-0.02), rel=1e-5)
    # Folded heavy-atom column sums bonded H contributions onto C0 and sets H rows to NaN
    assert fk.loc[0, "omega_plus_folded_eV"] == pytest.approx(omega * 0.56, rel=1e-5)
    h_rows = fk[fk["element"] == "H"]
    assert h_rows["omega_plus_folded_eV"].isna().all()
    assert h_rows["dual_descriptor_folded"].isna().all()

    # Cross-check folded winner directly against covalent_reactivity.folded_covalent_weights
    w_plus_fig, _, heavy_fig, _, _ = CR.folded_covalent_weights(mol, fk, omega)
    top_fig_i = int(w_plus_fig.argmax())
    fig_winner = f"{heavy_fig[top_fig_i].GetSymbol()}{heavy_fig[top_fig_i].GetIdx() + 1}"
    assert fig_winner == "C1"

    # descriptors.csv prefers folded heavy-atom columns -> matches covalent_reactivity.png!
    desc = pd.read_csv(work / "descriptors.csv")
    assert desc.loc[0, "most_electrophilic_atom"] == fig_winner
    assert desc.loc[0, "max_omega_plus_eV"] == pytest.approx(float(w_plus_fig[top_fig_i]), rel=1e-5)
    assert desc.loc[0, "most_nucleophilic_atom"] == "O4"
    assert desc.loc[0, "max_f_minus"] == pytest.approx(0.40, rel=1e-5)
    assert "max_omega_minus_eV" not in desc.columns

    # Re-running collect() (as `dft figures` does) must preserve the exact folded summary columns
    D.collect(cfg)
    desc_after = pd.read_csv(work / "descriptors.csv")
    assert desc_after.loc[0, "most_electrophilic_atom"] == "C1"
    assert desc_after.loc[0, "max_omega_plus_eV"] == pytest.approx(omega * 0.56, rel=1e-5)
    assert desc_after.loc[0, "most_nucleophilic_atom"] == "O4"
    assert desc_after.loc[0, "max_f_minus"] == pytest.approx(0.40, rel=1e-5)

    # Fallback when folded columns are absent: _fukui_summary_row uses raw omega_plus_eV and f_minus
    raw_only = fk.drop(columns=["omega_plus_folded_eV", "f_minus_folded"])
    srow_raw = D._fukui_summary_row("Acrolein", "water", raw_only)
    assert srow_raw["most_electrophilic_atom"] == "O4"
    assert srow_raw["max_omega_plus_eV"] == pytest.approx(omega * 0.46, rel=1e-5)
    assert srow_raw["most_nucleophilic_atom"] == "O4"
    assert srow_raw["max_f_minus"] == pytest.approx(0.40, rel=1e-5)

    # atom_descriptors.csv populated even with property.sterics=False!
    adf = D.atom_table(cfg, tables)
    assert len(adf) == n
    assert "omega_plus_eV" in adf.columns
    assert "omega_plus_folded_eV" in adf.columns


def test_covalent_reactivity_figure_panels_edge_cases_and_cleanup(tmp_path):
    # Registry & default opt-in check: 9 built-ins, opt-in only!
    assert "covalent_reactivity" in figureapi.BUILTIN_MODULES
    assert len(figureapi.BUILTIN_MODULES) == 9
    assert "covalent_reactivity" not in P.defaults()["figures"]["which"]
    assert any(c.value == "covalent_reactivity" for c in P.ALL_PARAMS["figures.which"].choices)

    work = tmp_path / "runs"
    cfg = P.defaults()
    cfg["molecules"]["structure_source"] = "smiles"
    cfg["molecules"]["definitions"] = {
        "Acrolein": "C=CC=O",
        "Methane": "C",          # single heavy atom -> highlight-disc fallback
        "NoFukui": "CC",         # missing Fukui table -> placeholder card
        "Dihydrogen": "[H][H]",  # all-H species -> skipped with warning
    }
    cfg["solvation"]["solvents"] = ["water"]
    cfg["figures"]["reference_solvent"] = "water"
    cfg["figures"]["formats"] = ["png"]
    cfg["figures"]["which"] = ["covalent_reactivity"]
    cfg["execution"]["work_dir"] = str(work)

    specs = M.load_molecules(cfg)
    # Mark Acrolein as open-shell in descriptors to also exercise the UKS footnote branch
    desc_df = pd.DataFrame([
        {"molecule": "Acrolein", "medium": "water", "omega_eV_deltascf": 3.2, "open_shell": True},
        {"molecule": "Methane", "medium": "water", "omega_eV_deltascf": 1.1, "open_shell": False},
        {"molecule": "NoFukui", "medium": "water", "omega_eV_deltascf": 1.0, "open_shell": False},
        {"molecule": "Dihydrogen", "medium": "water", "omega_eV_deltascf": 1.0, "open_shell": False},
    ])

    # Write Fukui CSV for Acrolein (with one negative condensed f+ artifact) and Methane
    acr = specs["Acrolein"].mol
    (work / "Acrolein").mkdir(parents=True, exist_ok=True)
    acr_rows = []
    for i, a in enumerate(acr.GetAtoms()):
        fp = 0.45 if i == 0 else (-0.05 if i == 1 else 0.05)
        fm = 0.40 if a.GetAtomicNum() == 8 else 0.05
        acr_rows.append({
            "atom_index_0based": i, "atom_index_1based": i + 1, "element": a.GetSymbol(),
            "f_plus": fp, "f_minus": fm, "f_zero": (fp + fm) / 2.0,
            "dual_descriptor": fp - fm,
            "omega_plus_eV": 3.2 * fp,
        })
    pd.DataFrame(acr_rows).to_csv(work / "Acrolein" / "fukui_Acrolein_water.csv", index=False)

    ch4 = specs["Methane"].mol
    (work / "Methane").mkdir(parents=True, exist_ok=True)
    ch4_rows = [
        {"atom_index_0based": i, "atom_index_1based": i + 1, "element": a.GetSymbol(),
         "f_plus": 0.2, "f_minus": 0.1, "f_zero": 0.15, "dual_descriptor": 0.1,
         "omega_plus_eV": 0.22}
        for i, a in enumerate(ch4.GetAtoms())
    ]
    pd.DataFrame(ch4_rows).to_csv(work / "Methane" / "fukui_Methane_water.csv", index=False)

    ctx = figureapi.build_context(cfg, specs, desc_df, pd.DataFrame())
    captured_texts: list[str] = []
    orig_save = ctx.save

    def _capture_save(fig, name, **kw):
        captured_texts.extend(t.get_text() for t in fig.texts)
        return orig_save(fig, name, **kw)

    ctx.save = _capture_save  # type: ignore[method-assign]
    plt.close("all")
    out = CR.build(ctx)
    assert len(out) == 1
    assert out[0].name == "covalent_reactivity.png"
    assert out[0].stat().st_size > 10_000
    assert plt.get_fignums() == []  # guaranteed cleanup in finally
    expected_stamp = (
        f"dftfig {ctx.provenance['dftfig_version']}"
        + (f" ({ctx.provenance['dftfig_commit']})" if ctx.provenance.get("dftfig_commit") else "")
    )
    assert any(expected_stamp in txt and ctx.provenance["config_sha"] in txt for txt in captured_texts)

    # When NO molecule has Fukui data, build() returns [] cleanly without crashing.
    (work / "Acrolein" / "fukui_Acrolein_water.csv").unlink()
    (work / "Methane" / "fukui_Methane_water.csv").unlink()
    assert CR.build(ctx) == []
    assert plt.get_fignums() == []
