"""Heavy elements (ECPs), open shells, explicit microsolvation and metal handling.

None of these tests runs ORCA: they check the inputs dftfig writes, the parsers on stored
outputs, and the decisions taken from the structure.
"""
from __future__ import annotations

import copy

import numpy as np
import pytest
from rdkit import Chem

from dftfig import elements as E
from dftfig import molecules as M
from dftfig import orca_io, parsers, provenance
from dftfig import params as P
from dftfig import properties
from dftfig.figures import spin_density

from pathlib import Path
DEMO = str(Path(__file__).resolve().parent.parent / "dftfig" / "demo_data" / "runs" / "PHEN" / "water") + "/"


def _cfg(**over):
    cfg = P.defaults()
    cfg["molecules"]["structure_source"] = "smiles"
    for k, v in over.items():
        sec, key = k.split("__")
        cfg[sec][key] = v
    return cfg


def _spec(smiles, cfg, name="X"):
    return M._from_smiles(name, smiles, cfg)


# ------------------------------------------------------------------------- elements / ECP
def test_def2_ecp_core_counts():
    assert E.def2_ecp_core(35) == 0           # Br is all-electron in def2
    assert E.def2_ecp_core(53) == 28          # I
    assert E.def2_ecp_core(56) == 46          # Ba
    assert E.def2_ecp_core(78) == 60          # Pt
    with pytest.raises(ValueError):
        E.def2_ecp_core(64)                   # Gd: lanthanides unsupported


def test_basis_coverage_and_substitute():
    assert E.covers("def2-TZVP", 53) and E.covers("r2SCAN-3c", 53)
    assert not E.covers("pcSseg-2", 53) and E.covers("pcSseg-2", 35)
    assert not E.covers("6-311G(d,p)", 30) and E.covers("6-31G(d)", 30)
    assert E.substitute_basis("pcSseg-2") == "def2-TZVP"
    assert E.substitute_basis("6-31G(d)") == "def2-SVP"
    block = E.basis_block("pcSseg-2", [1, 6, 8, 53])
    assert 'NewGTO I "def2-TZVP" end' in block and 'NewECP I "def2-ECP" end' in block
    assert E.basis_block("def2-TZVP", [1, 6, 53]) == ""


def test_homo_cube_index_leaves_out_ecp_core_electrons():
    cfg = _cfg(cubes__enabled=True)
    spec = _spec("COc1ccc(I)cc1", cfg)              # C7H7IO, 110 electrons, 28 in the I core
    block = orca_io._plots_block(cfg, spec)
    homo = (110 - 28) // 2 - 1
    assert f'MO("homo.cube", {homo}, 0);' in block
    assert f'MO("lumo.cube", {homo + 1}, 0);' in block


def test_organic_plots_block_is_unchanged():
    cfg = _cfg(cubes__enabled=True)
    spec = _spec("c1ccccc1O", cfg)                  # phenol, 50 electrons
    assert 'MO("homo.cube", 24, 0);' in orca_io._plots_block(cfg, spec)


def test_nmr_input_gets_def2_substitute_for_iodine(tmp_path):
    cfg = _cfg(execution__work_dir=str(tmp_path), nmr__enabled=True, nmr__basis="pcSseg-2")
    spec = _spec("COc1ccc(I)cc1", cfg, "IA")
    text = orca_io.write_input(cfg, spec, "chloroform", "nmr").read_text()
    assert "pcSseg-2" in text and 'NewGTO I "def2-TZVP" end' in text
    sp = orca_io.write_input(cfg, spec, "chloroform", "sp").read_text()
    assert "NewGTO" not in sp                      # def2-TZVP covers iodine itself


def test_unsupported_element_is_refused():
    cfg = _cfg(molecules__definitions={"GdX": "[Gd]"})
    with pytest.raises(ValueError):
        M.load_molecules(cfg)


# --------------------------------------------------------------------------- spin states
def test_radical_electrons_set_the_multiplicity():
    cfg = _cfg()
    assert _spec("[O][O]", cfg).multiplicity == 3          # triplet O2, was singlet
    assert _spec("CC1(C)CCCC(C)(C)N1[O]", cfg).multiplicity == 2
    assert _spec("[CH2]", cfg).multiplicity == 3
    assert _spec("c1ccccc1", cfg).multiplicity == 1


def test_per_molecule_overrides():
    cfg = _cfg(molecules__charges={"Cu": 2}, molecules__multiplicities={"Cu": 2})
    s = _spec("[Cu]", cfg, "Cu")
    assert (s.charge, s.multiplicity) == (2, 2)
    cfg["molecules"]["multiplicities"] = {"Cu": 1}
    with pytest.raises(ValueError):                         # 27 electrons cannot be a singlet
        _spec("[Cu]", cfg, "Cu")


def test_open_shell_plots_block_has_somo_and_spin_density():
    cfg = _cfg(cubes__enabled=True)
    spec = _spec("CC1(C)CCCC(C)(C)N1[O]", cfg)              # TEMPO, 86 electrons? see below
    ne = spec.n_electrons
    n_alpha = (ne + 1) // 2
    block = orca_io._plots_block(cfg, spec)
    assert f'MO("homo.cube", {n_alpha - 1}, 0);' in block
    assert f'MO("lumo.cube", {n_alpha}, 0);' in block
    assert 'SpinDens("spindens.cube");' in block


def test_stability_check_block_only_when_asked(tmp_path):
    cfg = _cfg(execution__work_dir=str(tmp_path))
    spec = _spec("CC1(C)CCCC(C)(C)N1[O]", cfg, "T")
    assert "StabPerform" not in orca_io.write_input(cfg, spec, "water", "sp").read_text()
    cfg["theory"]["stability_check"] = True
    assert "StabPerform true" in orca_io.write_input(cfg, spec, "water", "sp").read_text()


# ------------------------------------------------------------------------------ parsers
def test_open_shell_parsers_on_a_uks_output():
    f = DEMO + "PHEN_water_cat.out"
    assert parsers.is_unrestricted(f)
    assert parsers.n_electrons(f) == 49 and parsers.total_charge(f) == 1
    s2 = parsers.s_squared(f)
    assert s2["S2"] == pytest.approx(0.764347) and s2["S2_ideal"] == pytest.approx(0.75)
    spin = parsers.spin_populations(f, "Mulliken")
    assert len(spin) == 13 and sum(spin.values()) == pytest.approx(1.0, abs=1e-3)
    o = parsers.open_shell_orbitals(f)
    assert o["n_alpha"] == 25 and o["n_beta"] == 24
    assert o["e_homo_anyspin_eV"] >= parsers.homo_lumo(f)["e_homo_eV"]


def test_closed_shell_output_has_no_open_shell_summary():
    f = DEMO + "PHEN_water_sp.out"
    assert parsers.open_shell_orbitals(f) == {} and parsers.s_squared(f) == {}


def test_spin_contamination_warning():
    from dftfig import descriptors as D
    f = DEMO + "PHEN_water_cat.out"
    row = {}
    notes = D._open_shell_and_ecp(f, row)
    assert row["open_shell"] and notes == []                # 0.764 vs 0.750 is clean
    old = D.SPIN_CONTAMINATION_FRACTION
    try:
        D.SPIN_CONTAMINATION_FRACTION = 0.01
        assert any("spin contamination" in n for n in D._open_shell_and_ecp(f, {}))
    finally:
        D.SPIN_CONTAMINATION_FRACTION = old


# ------------------------------------------------------------------------- config hash
def test_new_keys_at_default_leave_the_hash_unchanged():
    cfg = P.defaults()
    base = provenance.config_sha(cfg)
    legacy = copy.deepcopy(cfg)
    for key in provenance.HASH_NEUTRAL_AT_DEFAULT:
        sec, k = key.split(".")
        legacy[sec].pop(k, None)
    assert provenance.config_sha(legacy) == base
    cfg["molecules"]["multiplicities"] = {"X": 3}
    assert provenance.config_sha(cfg) != base


# ------------------------------------------------------------------------ microsolvation
def test_solvator_input():
    from dftfig import microsolv as MS
    text = MS.solvator_input("A", "A_opt.xyz", 0, 1, "chloroform", 5, 6)
    assert text.splitlines()[0] == "! XTB ALPB(chloroform)"
    assert "NSOLV 5" in text and "CLUSTERMODE STOCHASTIC" in text
    assert "* xyzfile 0 1 A_opt.xyz" in text
    assert "RANDOMSOLV" not in text            # fixed seed: the same cluster every time


def test_solvator_random_is_off_by_default_and_reaches_the_input(tmp_path, monkeypatch):
    assert _cfg()["nmr"]["solvator_random"] is False
    for folder, value in (("fixed", False), ("random", True)):
        _run_cluster(tmp_path / folder, monkeypatch, {}, nmr__solvator_random=value)
        inp = tmp_path / folder / "W" / "dmso" / "microsolv" / "W_dmso_solvator.inp"
        assert ("RANDOMSOLV TRUE" in inp.read_text()) is value


@pytest.mark.parametrize("value", [False, True])
def test_methods_text_says_when_the_cluster_cannot_be_regenerated(tmp_path, value):
    import pandas as pd

    from dftfig import report as R
    cfg = _cfg(solvation__solvents=["dmso"], nmr__explicit_solvent=1, nmr__solvator_random=value)
    cfg["execution"]["work_dir"] = str(tmp_path)
    data = R.gather(cfg)
    env = pd.DataFrame([{"molecule": "W", "medium": "dmso", "source": "single optimized structure"}])
    data["nmr_env"] = data["nmr_env_microsolv"] = env
    text = " ".join(R.methods(cfg, data, R.Cites()))
    assert "cluster-continuum shifts" in text
    assert ("cannot be regenerated" in text) is value


def test_cluster_solute_mapping():
    from dftfig import microsolv as MS
    assert MS.solute_matches(["O", "H", "H"], ["O", "H", "H", "C", "H"])
    assert not MS.solute_matches(["O", "H", "H"], ["C", "O", "H", "H"])
    cfg = _cfg()
    cs = MS.cluster_spec(_spec("O", cfg), ["O", "H", "H", "O", "H", "H"], "w_microsolv")
    assert cs.mol.GetNumAtoms() == 6 and cs.n_electrons == 20 and cs.multiplicity == 1


# ------------------------------------------------------------------- metals and domain
def test_drug_layer_is_skipped_outside_its_domain():
    def mk(s):
        return Chem.AddHs(Chem.MolFromSmiles(s))

    assert properties.outside_drug_domain(mk("Cl[Zn]Cl")) == "transition-metal complex"
    assert properties.outside_drug_domain(mk("CC1(C)CCCC(C)(C)N1[O]")) == "open-shell structure"
    assert properties.outside_drug_domain(mk("CC(=O)Nc1ccc(O)cc1")) == ""


def test_xtb_preopt_decision():
    from dftfig import geom
    cfg = _cfg()
    assert "transition metal" in geom.needs_xtb_preopt(cfg, _spec("Cl[Zn]Cl", cfg))
    assert geom.needs_xtb_preopt(cfg, _spec("CC(=O)Nc1ccc(O)cc1", cfg)) == ""
    cfg["conformers"]["xtb_preopt"] = True
    assert geom.needs_xtb_preopt(cfg, _spec("c1ccccc1", cfg))


# --------------------------------------------------------------------- spin_density figure
def test_spin_is_folded_onto_heavy_atoms():
    mol = Chem.AddHs(Chem.MolFromSmiles("[CH3]"))         # C + 3 H
    w = spin_density.folded_spin(mol, {0: 1.2, 1: -0.05, 2: -0.05, 3: -0.05})
    assert w.shape == (1,) and w[0] == pytest.approx(1.05)
    img = spin_density._image(Chem.AddHs(Chem.MolFromSmiles("CC1(C)CCCC(C)(C)N1[O]")),
                              np.linspace(-0.1, 0.6, 11))
    assert img.ndim == 3


def test_spin_density_is_registered():
    from dftfig import figureapi
    assert "spin_density" in figureapi.BUILTIN_MODULES
    assert any(c.value == "spin_density" for c in P.ALL_PARAMS["figures.which"].choices)



# ===================================================== fixes after the first Suite 5 run
def test_stability_block_is_removed_and_noted(tmp_path):
    from dftfig import runner
    inp = tmp_path / "a.inp"
    inp.write_text("! UKS SP\n%pal nprocs 6 end\n%scf\n  StabPerform true\nend\n%output\n  Print[P_Mulliken] 1\nend\n* xyzfile 0 2 a.xyz\n")
    assert runner._drop_stability(inp, "test") is True
    txt = inp.read_text()
    assert "StabPerform" not in txt
    assert txt.startswith(runner.STABILITY_MARK) and "%output" in txt and "* xyzfile 0 2 a.xyz" in txt
    inp.write_text("%scf\n  MaxIter 200\n  StabPerform true\nend\n")
    runner._drop_stability(inp, "test")
    assert "MaxIter 200" in inp.read_text() and "StabPerform true" not in inp.read_text()
    assert runner._drop_stability(tmp_path / "a.inp", "again") is False      # nothing left to drop


def test_job_is_rerun_without_stability_when_that_step_diverges(tmp_path):
    import stat

    from dftfig import runner
    fake = tmp_path / "orca"
    fake.write_text(
        "#!/bin/sh\n"
        "if grep -qi StabPerform \"$1\"; then\n"
        "  echo 'Error (ORCA_LEANSCF/STAB): Stability equations did not converge!'\n"
        "  echo 'ORCA finished by error termination in LEANSCF'\n"
        "else\n"
        "  echo 'FINAL SINGLE POINT ENERGY      -39.123456789'\n"
        "  echo '                             ****ORCA TERMINATED NORMALLY****'\n"
        "fi\n")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    cfg = _cfg(execution__orca_path=str(fake), execution__scratch_dir=str(tmp_path / "s"),
               execution__resume=False)
    inp = tmp_path / "m.inp"
    inp.write_text("! UKS SP\n%scf\n  StabPerform true\nend\n* xyzfile 0 2 m.xyz\n")
    res = runner.run_job(cfg, inp, "Methyl")
    assert res["ok"] and res.get("stability_skipped") is True
    assert "stability analysis removed" in inp.read_text()
    # a job that fails for another reason is not retried
    inp2 = tmp_path / "n.inp"
    inp2.write_text("! SP\n* xyzfile 0 1 n.xyz\n")
    fake.write_text("#!/bin/sh\necho 'something else broke'\n")
    assert not runner.run_job(cfg, inp2, "N")["ok"]


def test_stability_skip_becomes_a_warning():
    import tempfile
    from pathlib import Path

    from dftfig import descriptors as D
    from dftfig import runner
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        (t / "x_sp.out").write_text("nothing\n")
        (t / "x_sp.inp").write_text(runner.STABILITY_MARK + " after: x\n! SP\n")
        notes = D._open_shell_and_ecp(t / "x_sp.out", {})
        assert any("stability analysis failed" in n for n in notes)


def test_ion_spin_states_of_open_shell_molecules():
    cfg = _cfg()
    no = _spec("[N]=O", cfg)                 # doublet
    assert no.ion(-1) == (1, 1) and no.ion(-1, alt=True) == (1, 3)
    assert no.ion(+1) == (-1, 1) and no.ion(+1, alt=True) == (-1, 3)   # NO- is a triplet
    o2 = _spec("[O][O]", cfg)                # triplet
    assert o2.ion(-1) == (1, 2) and o2.ion(-1, alt=True) == (1, 4)
    benzene = _spec("c1ccccc1", cfg)
    assert benzene.ion(-1) == (1, 2) and benzene.ion(+1) == (-1, 2) and not benzene.open_shell


def test_alt_ion_input_and_choice_of_the_lower_energy(tmp_path):
    from dftfig import descriptors as D
    cfg = _cfg(execution__work_dir=str(tmp_path))
    no = _spec("[N]=O", cfg, "NO")
    inp = orca_io.write_input(cfg, no, "gas", "ani", spin_alt=True)
    assert inp.name == "NO_gas_ani_alt.inp" and "* xyzfile -1 3" in inp.read_text()
    prim = orca_io.write_input(cfg, no, "gas", "ani")
    assert prim.name == "NO_gas_ani.inp" and "* xyzfile -1 1" in prim.read_text()
    d = inp.parent
    ok = "****ORCA TERMINATED NORMALLY****\n"
    (d / "NO_gas_ani.out").write_text(f"FINAL SINGLE POINT ENERGY   -129.800000\n{ok}")
    (d / "NO_gas_ani_alt.out").write_text(f"FINAL SINGLE POINT ENERGY   -129.900000\n{ok}")
    assert D.ion_file(d, "NO", "gas", "ani").name == "NO_gas_ani_alt.out"
    (d / "NO_gas_ani_alt.out").write_text(f"FINAL SINGLE POINT ENERGY   -129.700000\n{ok}")
    assert D.ion_file(d, "NO", "gas", "ani").name == "NO_gas_ani.out"
    (d / "NO_gas_ani_alt.out").write_text("crashed\n")                # alt failed: use the main
    assert D.ion_file(d, "NO", "gas", "ani").name == "NO_gas_ani.out"


def test_spin_map_uses_a_signed_scale_and_plain_labels():
    mol = Chem.AddHs(Chem.MolFromSmiles("[O][O]"))
    img = spin_density._image(mol, np.array([1.0, 1.0]), 1.0)
    reds = (img[..., 0].astype(int) - img[..., 2].astype(int) > 60).sum()    # red-dominant pixels
    blues = (img[..., 2].astype(int) - img[..., 0].astype(int) > 60).sum()
    assert reds > 500 and blues == 0         # alpha excess is red; no element-colour blue
    assert spin_density.CMAP == "bwr"


def test_spin_map_for_a_single_heavy_atom_does_not_fail():
    # RDKit's similarity map refuses fewer than two atoms; a methyl radical has one.
    mol = Chem.AddHs(Chem.MolFromSmiles("[CH3]"))
    w = spin_density.folded_spin(mol, {0: 0.99, 1: 0.0, 2: 0.0, 3: 0.0})
    img = spin_density._image(mol, w, 1.0)
    reds = (img[..., 0].astype(int) - img[..., 2].astype(int) > 60).sum()
    assert img.ndim == 3 and reds > 500


def test_spin_figure_uses_one_shared_scale_and_a_fitting_layout():
    import matplotlib
    matplotlib.use("Agg")

    def panel(smi, idx, vals, name):
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        full = dict.fromkeys(range(m.GetNumAtoms()), 0.0)
        full.update(dict(zip(idx, vals)))
        return (name, m, spin_density.folded_spin(m, full), {"S2": 0.76, "S2_ideal": 0.75})
    two = [panel("O=O", [0, 1], [1.0, 1.0], "A"), panel("[N]=O", [0, 1], [0.3, 0.1], "B")]
    fig = spin_density.compose(two, lambda x: x, "gas", "footer")
    cbar = fig.axes[-1]
    assert cbar.get_xlim() == (-1.0, 1.0)            # the colour bar spans the largest |spin| of all panels
    one = [panel("Cl[Cu]Cl", [1, 0, 2], [0.58, 0.2, 0.2], "CuCl2")]
    fig1 = spin_density.compose(one, lambda x: x, "gas", "a long footer " * 6)
    assert fig1.axes[-1].get_xlim() == (-0.58, 0.58)
    assert fig1.get_figwidth() >= 7.4                # a single panel still has room for title and bar


# ================================ cluster convergence and adiabatic ions (Suite 5 fixes 2)
_DONE = "\n                             ****ORCA TERMINATED NORMALLY****\n"


def test_xtb_preopt_input_and_cluster_status(tmp_path):
    from dftfig import microsolv as MS
    text = MS.xtb_preopt_input("W_start.xyz", 0, 1, "dmso", 6)
    assert text.splitlines()[0] == "! XTB ALPB(dmso) Opt NumFreq"
    assert "* xyzfile 0 1 W_start.xyz" in text
    out = tmp_path / "a.out"
    assert MS.cluster_opt_status(out)["state"] == "missing"
    out.write_text("GEOMETRY OPTIMIZATION CYCLE\n" * 3 + "The optimization did not converge" + _DONE)
    st = MS.cluster_opt_status(out)
    assert st == {"cycles": 3, "converged": False, "state": "not converged (step limit)"}
    out.write_text("GEOMETRY OPTIMIZATION CYCLE\nHURRAY" + _DONE)
    assert MS.cluster_opt_status(out)["converged"]


def _fake_orca(results_for):
    """runner.run_many stand-in: writes an output (and .xyz/.hess) for every job."""
    def run_many(cfg, jobs):
        res = []
        for inp, label in jobs:
            inp = Path(inp)
            out = inp.with_suffix(".out")
            reused = out.exists() and parsers.terminated_normally(out)     # as runner.run_job
            if not reused:
                out.write_text(results_for(inp))
                inp.with_suffix(".xyz").write_text(
                    "3\n\nO 0 0 0\nH 0 0 1\nH 0 1 0\n" if "solvator" not in inp.name else "")
                if "xtbopt" in inp.name:
                    inp.with_suffix(".hess").write_text("$orca_hessian_file\n")
            res.append({"ok": True, "input": str(inp), "output": str(out), "reused": reused,
                        "label": label})
        return res
    return run_many


def test_microsolv_gates_unconverged_clusters_and_reads_xtb_hessian(tmp_path, monkeypatch):
    from dftfig import microsolv as MS
    from dftfig import nmr as N
    from dftfig import runner
    cfg = _cfg(solvation__solvents=["dmso"], nmr__explicit_solvent=1, nmr__cluster_opt_maxiter=80)
    cfg["execution"]["work_dir"] = str(tmp_path)
    cfg["execution"]["dry_run"] = False
    spec = _spec("O", cfg, name="W")
    d = tmp_path / "W" / "dmso"
    d.mkdir(parents=True)
    (d / "W_dmso_opt.xyz").write_text("3\n\nO 0 0 0\nH 0 0 1\nH 0 1 0\n")
    sdir = d / "microsolv"
    sdir.mkdir()
    (sdir / "W_dmso_solvator.solvator.xyz").write_text(
        "6\n\nO 0 0 0\nH 0 0 1\nH 0 1 0\nO 3 0 0\nH 3 0 1\nH 3 1 0\n")
    # An earlier, unconverged cluster optimization and the GIAO run made on it.
    cdir = tmp_path / "W_microsolv" / "dmso"
    cdir.mkdir(parents=True)
    (cdir / "W_microsolv_dmso_opt.out").write_text("The optimization did not converge" + _DONE)
    (cdir / "W_microsolv_dmso_nmr.out").write_text("old" + _DONE)

    converge = {"value": True}

    def results_for(inp):
        if inp.name.endswith("_opt.inp") and "W_microsolv" in inp.name:
            return ("GEOMETRY OPTIMIZATION CYCLE\n" + ("HURRAY" if converge["value"]
                    else "The optimization did not converge") + _DONE)
        return "HURRAY" + _DONE
    monkeypatch.setattr(runner, "run_many", _fake_orca(results_for))
    seen = {}

    def fake_nmr(cfg_, specs, label, manifest_tag="nmr", **_kw):
        seen["specs"] = sorted(specs)
        return {}
    monkeypatch.setattr(N, "_run_nmr_jobs", fake_nmr)

    MS.run(cfg, {"W": spec}, {}, lambda s: {"H": 31.0})
    opt_inp = (cdir / "W_microsolv_dmso_opt.inp").read_text()
    assert "* xyzfile 0 1 W_microsolv_dmso_xtbopt.xyz" in opt_inp
    assert 'InHessName "W_microsolv_dmso_xtbopt.hess"' in opt_inp and "MaxIter 80" in opt_inp
    assert (cdir / "W_microsolv_dmso_opt.unconverged.out").exists()
    assert (cdir / "W_microsolv_dmso_nmr.stale.out").exists()       # old GIAO set aside
    assert not (cdir / "W_microsolv_dmso_nmr.out").exists()
    assert seen["specs"] == ["W_microsolv"]
    import pandas as pd
    st = pd.read_csv(tmp_path / "cluster_opt_microsolv.csv")
    assert bool(st.loc[0, "converged"]) and st.loc[0, "xtb_preopt"]

    # Second pass: the new optimization also hits the step limit -> no NMR for it.
    (cdir / "W_microsolv_dmso_opt.out").unlink()
    converge["value"] = False
    MS.run(cfg, {"W": spec}, {}, lambda s: {"H": 31.0})
    assert seen["specs"] == []
    st = pd.read_csv(tmp_path / "cluster_opt_microsolv.csv")
    assert not bool(st.loc[0, "converged"])


# ---------------------------------------------- continuing an unfinished cluster optimization
_STEP_LIMIT = "GEOMETRY OPTIMIZATION CYCLE\nThe optimization did not converge" + _DONE
_INTERRUPTED = "GEOMETRY OPTIMIZATION CYCLE\n"                    # killed: no end message
_STEM = "W_microsolv_dmso"
_START = "6\n\nO 0 0 0\nH 0 0 1\nH 0 1 0\nO 3 0 0\nH 3 0 1\nH 3 1 0\n"
_LAST = _START.replace("O 3 0 0", "O 2.8 0 0")


def _run_cluster(tmp_path, monkeypatch, files, previous=None, **over):
    """MS.run on a water + 1 solvent cluster whose directory already holds `files`.

    Returns (cluster directory, DFT optimization input, what ORCA saw when it was launched).
    """
    from dftfig import microsolv as MS
    from dftfig import nmr as N
    from dftfig import runner
    cfg = _cfg(solvation__solvents=["dmso"], nmr__explicit_solvent=1, **over)
    cfg["execution"]["work_dir"] = str(tmp_path)
    cfg["execution"]["dry_run"] = False
    d = tmp_path / "W" / "dmso"
    (d / "microsolv").mkdir(parents=True)
    (d / "W_dmso_opt.xyz").write_text("3\n\nO 0 0 0\nH 0 0 1\nH 0 1 0\n")
    (d / "microsolv" / "W_dmso_solvator.solvator.xyz").write_text(_START)
    cdir = tmp_path / "W_microsolv" / "dmso"
    cdir.mkdir(parents=True)
    if previous is not None:                       # the cluster those files were computed for
        (cdir / "W_microsolv_start.xyz").write_text(previous)
    for suffix, text in files.items():
        (cdir / f"{_STEM}_{suffix}").write_text(text)

    launched = {}

    def results_for(inp):
        if inp.name == f"{_STEM}_opt.inp":
            hess = inp.with_suffix(".carthess")
            launched["carthess"] = hess.read_text() if hess.exists() else None
            hess.write_text("hessian of the new run")          # ORCA overwrites both files
            return "GEOMETRY OPTIMIZATION CYCLE\nHURRAY" + _DONE
        return "HURRAY" + _DONE
    monkeypatch.setattr(runner, "run_many", _fake_orca(results_for))
    monkeypatch.setattr(N, "_run_nmr_jobs", lambda *a, **k: {})
    MS.run(cfg, {"W": _spec("O", cfg, name="W")}, {}, lambda s: {"H": 31.0})
    return cdir, (cdir / f"{_STEM}_opt.inp").read_text(), launched


@pytest.mark.parametrize("output", [_STEP_LIMIT, _INTERRUPTED], ids=["step_limit", "interrupted"])
def test_unfinished_cluster_optimization_continues_where_it_stopped(tmp_path, monkeypatch, output):
    cdir, inp, launched = _run_cluster(tmp_path, monkeypatch, {
        "opt.out": output, "opt.xyz": _LAST, "opt.carthess": "updated hessian"})
    assert f"* xyzfile 0 1 {_STEM}_restart.xyz" in inp
    assert "InHess Read" in inp and f'InHessName "{_STEM}_restart.carthess"' in inp
    assert (cdir / f"{_STEM}_restart.xyz").read_text() == _LAST             # survive the new run
    assert (cdir / f"{_STEM}_restart.carthess").read_text() == "updated hessian"
    assert launched["carthess"] == "updated hessian"      # ORCA may open <jobname>.carthess itself


def test_cluster_restart_without_updated_hessian_omits_mismatched_xtb_hessian(tmp_path, monkeypatch):
    _, inp, _ = _run_cluster(tmp_path, monkeypatch, {"opt.out": _STEP_LIMIT, "opt.xyz": _LAST})
    assert f"* xyzfile 0 1 {_STEM}_restart.xyz" in inp
    assert "InHess" not in inp


def test_cluster_restart_without_xtb_preopt(tmp_path, monkeypatch):
    _, inp, _ = _run_cluster(tmp_path, monkeypatch, {"opt.out": _STEP_LIMIT, "opt.xyz": _LAST},
                             nmr__cluster_xtb_preopt=False)
    assert f"* xyzfile 0 1 {_STEM}_restart.xyz" in inp and "InHess" not in inp


def test_cluster_restart_that_never_started_is_not_lost(tmp_path, monkeypatch):
    # The step-limit output was already set aside, then the run stopped before this job began.
    _, inp, _ = _run_cluster(tmp_path, monkeypatch, {
        "opt.unconverged.out": _STEP_LIMIT, "opt.xyz": _LAST, "opt.carthess": "updated hessian"})
    assert f"* xyzfile 0 1 {_STEM}_restart.xyz" in inp
    assert f'InHessName "{_STEM}_restart.carthess"' in inp


@pytest.mark.parametrize("last", [None, "", "6\n\nO 0 0 0\n", "3\n\nO 0 0 0\nH 0 0 1\nH 0 1 0\n"],
                         ids=["missing", "empty", "truncated", "other_cluster"])
def test_cluster_without_usable_last_geometry_starts_from_xtb(tmp_path, monkeypatch, last):
    files = {"opt.out": _INTERRUPTED, "opt.carthess": "hessian of another geometry"}
    if last is not None:
        files["opt.xyz"] = last
    cdir, inp, launched = _run_cluster(tmp_path, monkeypatch, files)
    assert f"* xyzfile 0 1 {_STEM}_xtbopt.xyz" in inp
    assert f'InHessName "{_STEM}_xtbopt.hess"' in inp
    assert launched["carthess"] is None            # or ORCA could read it instead of the xTB one
    assert (cdir / f"{_STEM}_opt.stale.carthess").read_text() == "hessian of another geometry"


def test_converged_cluster_optimization_is_reused_not_restarted(tmp_path, monkeypatch):
    cdir, inp, launched = _run_cluster(tmp_path, monkeypatch, {
        "opt.out": "GEOMETRY OPTIMIZATION CYCLE\nHURRAY" + _DONE, "opt.xyz": _LAST,
        "opt.carthess": "final hessian", "opt.unconverged.out": _STEP_LIMIT})
    assert launched == {}
    assert "restart" not in inp and not (cdir / f"{_STEM}_restart.xyz").exists()
    assert (cdir / f"{_STEM}_opt.xyz").read_text() == _LAST
    assert (cdir / f"{_STEM}_opt.carthess").read_text() == "final hessian"


@pytest.mark.parametrize("output", [_STEP_LIMIT, "GEOMETRY OPTIMIZATION CYCLE\nHURRAY" + _DONE],
                         ids=["unfinished", "converged"])
def test_results_of_an_earlier_cluster_are_not_reused_for_a_new_one(tmp_path, monkeypatch, output):
    other = _START.replace("O 3 0 0", "O 0 3 0")          # SOLVATOR placed the solvent elsewhere
    cdir, inp, launched = _run_cluster(tmp_path, monkeypatch, {
        "xtbopt.out": "HURRAY" + _DONE, "opt.out": output, "opt.xyz": _LAST,
        "opt.carthess": "hessian of the old cluster", "nmr.out": "old" + _DONE}, previous=other)
    assert f"* xyzfile 0 1 {_STEM}_xtbopt.xyz" in inp and "restart" not in inp
    assert launched == {"carthess": None}                  # optimized again, from scratch
    for job in ("xtbopt", "opt", "nmr"):
        assert (cdir / f"{_STEM}_{job}.stale.out").exists()


def test_results_of_the_same_cluster_are_kept(tmp_path, monkeypatch):
    cdir, _, launched = _run_cluster(tmp_path, monkeypatch, {
        "opt.out": "GEOMETRY OPTIMIZATION CYCLE\nHURRAY" + _DONE, "nmr.out": "old" + _DONE},
        previous=_START)
    assert launched == {} and (cdir / f"{_STEM}_nmr.out").exists()


def test_relaxed_fukui_writes_ion_optimizations_and_adiabatic_ie(tmp_path, monkeypatch):
    from dftfig import __main__ as MAIN
    from dftfig import descriptors as D
    from dftfig import runner
    cfg = _cfg(solvation__solvents=["gas"], fukui__geometry="relaxed")
    cfg["execution"]["work_dir"] = str(tmp_path)
    cfg["execution"]["dry_run"] = False
    cfg["theory"]["run_freq"] = True
    spec = _spec("[CH3]", cfg, name="Me")
    d = tmp_path / "Me" / "gas"
    d.mkdir(parents=True)
    (d / "Me_gas_opt.xyz").write_text("4\n\nC 0 0 0\nH 0 0 1\nH 0 1 0\nH 1 0 0\n")

    def results_for(inp):
        e = {"cat_adiab": -39.5, "cat_adiab_alt": -39.2}.get(inp.stem.split("Me_gas_")[-1], -39.0)
        return f"HURRAY\nFINAL SINGLE POINT ENERGY {e}" + _DONE
    monkeypatch.setattr(runner, "run_many", _fake_orca(results_for))
    monkeypatch.setattr(runner, "write_manifest", lambda *a, **k: None)
    MAIN.stage_fukui(cfg, {"Me": spec})
    relax = (d / "Me_gas_cat_relax.inp").read_text()
    assert relax.startswith("! ") and " Opt" in relax and "FREQ" not in relax
    assert "* xyzfile 1 1 Me_gas_opt.xyz" in relax                 # CH3+ singlet
    assert "* xyzfile 1 3 Me_gas_opt.xyz" in (d / "Me_gas_cat_relax_alt.inp").read_text()
    sp = (d / "Me_gas_cat_adiab.inp").read_text()
    assert "Me_gas_cat_relax.xyz" in sp and " SP " in sp
    assert D.ion_file(d, "Me", "gas", "cat_adiab").name == "Me_gas_cat_adiab.out"


# ============================================================ Week 1 v1.2.0 bug-fix regressions
def test_solvator_invalidates_when_solute_geometry_changes_and_preserves_legacy_v110(tmp_path, monkeypatch):
    from dftfig import microsolv as MS
    from dftfig import nmr as N
    from dftfig import runner

    solute_v1 = "3\n\nO 0 0 0\nH 0 0 1\nH 0 1 0\n"
    solute_v2 = "3\n\nO 0 0 0\nH 0 0 1.05\nH 0 1 0\n"
    cluster_v1 = _START
    cluster_v2 = _START.replace("O 3 0 0", "O 0 3 0")

    cfg = _cfg(solvation__solvents=["dmso"], nmr__explicit_solvent=1)
    cfg["execution"]["work_dir"] = str(tmp_path)
    cfg["execution"]["dry_run"] = False
    spec = _spec("O", cfg, name="W")

    d = tmp_path / "W" / "dmso"
    sdir = d / "microsolv"
    sdir.mkdir(parents=True)
    (d / "W_dmso_opt.xyz").write_text(solute_v1)
    # Simulate an archived v1.1.0 SOLVATOR output (no `# dftfig: solute_sha256` in INPUT FILE).
    (sdir / "W_dmso_opt.xyz").write_text(solute_v1)
    (sdir / "W_dmso_solvator.out").write_text(
        "INPUT FILE\n"
        "|  1> ! XTB ALPB(dmso)\n"
        "|  2> %SOLVATOR\n"
        "|  3>   NSOLV 1\n"
        "|  4>   CLUSTERMODE STOCHASTIC\n"
        "|  5> END\n"
        "|  6> * xyzfile 0 1 W_dmso_opt.xyz\n"
        "****END OF INPUT****\n"
        + _DONE
    )
    (sdir / "W_dmso_solvator.solvator.xyz").write_text(cluster_v1)
    cdir = tmp_path / "W_microsolv" / "dmso"
    cdir.mkdir(parents=True)
    (cdir / "W_microsolv_start.xyz").write_text(cluster_v1)
    (cdir / f"{_STEM}_xtbopt.out").write_text("HURRAY" + _DONE)
    (cdir / f"{_STEM}_opt.out").write_text("GEOMETRY OPTIMIZATION CYCLE\nHURRAY" + _DONE)
    (cdir / f"{_STEM}_nmr.out").write_text("old" + _DONE)

    ran = []

    def fake_run_many(cfg_, jobs):
        res = []
        for inp, label in jobs:
            inp = Path(inp)
            out = inp.with_suffix(".out")
            reused = (cfg_["execution"]["resume"] and out.exists()
                      and parsers.terminated_normally(out)
                      and runner._keywords_changed(inp, out) is None)
            if not reused and not cfg_["execution"].get("dry_run"):
                ran.append(inp.name)
                echo = "".join(f"|{i:3d}> {ln}\n" for i, ln in enumerate(inp.read_text().splitlines(), 1))
                out.write_text("INPUT FILE\n" + echo + "****END OF INPUT****\nGEOMETRY OPTIMIZATION CYCLE\nHURRAY" + _DONE)
                if "solvator" in inp.name:
                    inp.with_suffix(".solvator.xyz").write_text(cluster_v2)
                else:
                    inp.with_suffix(".xyz").write_text(cluster_v2)
                    if "xtbopt" in inp.name:
                        inp.with_suffix(".hess").write_text("$orca_hessian_file\n")
            res.append({"ok": True, "input": str(inp), "output": str(out), "reused": reused, "label": label})
        return res

    monkeypatch.setattr(runner, "run_many", fake_run_many)
    monkeypatch.setattr(N, "_run_nmr_jobs", lambda *a, **k: {})

    # 1. Legacy v1.1.0 directory with unchanged solute: SOLVATOR is reused untouched.
    MS.run(cfg, {"W": spec}, {}, lambda s: {"H": 31.0})
    assert ran == []
    assert not (sdir / "W_dmso_solvator.stale.out").exists()

    # 2. Change solute geometry, but run dry_run=True: neither stale-rename nor overwrite cached opt.xyz.
    (d / "W_dmso_opt.xyz").write_text(solute_v2)
    cfg["execution"]["dry_run"] = True
    MS.run(cfg, {"W": spec}, {}, lambda s: {"H": 31.0})
    assert (sdir / "W_dmso_opt.xyz").read_text() == solute_v1
    assert (sdir / "W_dmso_solvator.out").exists()
    assert not (sdir / "W_dmso_solvator.stale.out").exists()

    # 3. Real run with changed solute: invalidates SOLVATOR and downstream cluster outputs.
    cfg["execution"]["dry_run"] = False
    MS.run(cfg, {"W": spec}, {}, lambda s: {"H": 31.0})
    assert "W_dmso_solvator.inp" in ran
    assert (sdir / "W_dmso_solvator.stale.out").exists()
    assert (sdir / "W_dmso_solvator.solvator.stale.xyz").exists()
    assert (sdir / "W_dmso_opt.xyz").read_text() == solute_v2
    assert (cdir / f"{_STEM}_opt.stale.out").exists()
    assert (cdir / f"{_STEM}_nmr.stale.out").exists()

    # 4. Subsequent run with unchanged v2 solute reuses SOLVATOR cleanly.
    ran.clear()
    MS.run(cfg, {"W": spec}, {}, lambda s: {"H": 31.0})
    assert ran == []


def test_outside_drug_domain_respects_open_shell_overrides_and_skips_cns_mpo(tmp_path):
    import pandas as pd

    from dftfig import figureapi, mlp, report
    from dftfig.figures import mpo_metabolism

    o2_mol = Chem.AddHs(Chem.MolFromSmiles("O=O"))          # no explicit radical electrons drawn
    etoh_mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))

    assert properties.outside_drug_domain(o2_mol) == ""
    assert properties.outside_drug_domain(o2_mol, multiplicity=3) == "open-shell structure"

    # Case 1: molecules.multiplicities override (via mols only AND via specs)
    cfg = _cfg(execution__work_dir=str(tmp_path),
               molecules__definitions={"O2": "O=O", "ETOH": "CCO"},
               molecules__multiplicities={"O2": 3})
    mols = {"O2": o2_mol, "ETOH": etoh_mol}
    rd = {n: mlp.rdkit_properties(m) for n, m in mols.items()}
    df_mols = properties.load_properties(cfg, rd, mols=mols)
    row_o2 = df_mols[df_mols["molecule"] == "O2"].iloc[0]
    row_et = df_mols[df_mols["molecule"] == "ETOH"].iloc[0]
    assert row_o2["pKa_source"] == "not predicted (open-shell structure)"
    assert row_o2["logD74_source"] == "not derived (open-shell structure)"
    assert pd.isna(row_o2["logD74"]) and pd.isna(row_o2["cns_mpo"])
    assert pd.notna(row_et["cns_mpo"])

    # Same with specs passed directly (stage_figures path)
    specs = M.load_molecules(cfg)
    assert specs["O2"].open_shell
    df_specs = properties.load_properties(cfg, rd, mols=mols, specs=specs)
    assert pd.isna(df_specs[df_specs["molecule"] == "O2"].iloc[0]["cns_mpo"])

    # Case 2: multiplicity_mode = fixed (> 1)
    cfg_fix = _cfg(execution__work_dir=str(tmp_path),
                   molecules__definitions={"O2": "O=O"},
                   molecules__multiplicity_mode="fixed",
                   molecules__multiplicity=3)
    df_fix = properties.load_properties(cfg_fix, {"O2": rd["O2"]}, mols={"O2": o2_mol})
    assert df_fix.iloc[0]["pKa_source"] == "not predicted (open-shell structure)"
    assert pd.isna(df_fix.iloc[0]["cns_mpo"])

    # Downstream mpo_metabolism and report handle all-NaN cns_mpo rows cleanly without errors.
    o2_only_specs = {"O2": specs["O2"]}
    ctx = figureapi.build_context(cfg_fix, o2_only_specs, pd.DataFrame([{"molecule": "O2", "medium": "water"}]), df_fix)
    paths = mpo_metabolism.build(ctx)
    assert paths and all(Path(p).exists() for p in paths)

    (tmp_path / "descriptors.csv").write_text("molecule,medium,e_homo_eV,e_lumo_eV,gap_eV,is_minimum\nO2,water,-12.0,1.0,13.0,True\n")
    (tmp_path / "figures").mkdir(exist_ok=True)
    df_fix.to_csv(tmp_path / "figures" / "properties_resolved.csv", index=False)
    blocks, _ = report.build_blocks(cfg_fix)
    assert any(b[0] == "table" and "CNS MPO" in b[1] for b in blocks)


def test_stage_figures_handles_metal_and_radical_specs_without_parent_mol(tmp_path):
    """v1.2.2 regression: stage_figures must pass multiplicity= (not spec=) when parent_mol is None."""
    import pandas as pd

    from dftfig import __main__ as dftmain

    cfg = _cfg(
        execution__work_dir=str(tmp_path),
        molecules__definitions={
            "ZnCl2": "Cl[Zn]Cl",
            "O2": "O=O",
            "TEMPO": "CC1(C)CCCC(C)(C)N1[O]",
        },
        molecules__multiplicities={"O2": 3},
        figures__which=[],
    )
    specs = M.load_molecules(cfg)
    assert specs["ZnCl2"].parent_mol is None
    assert specs["O2"].parent_mol is None and specs["O2"].multiplicity == 3
    assert specs["TEMPO"].parent_mol is None and specs["TEMPO"].multiplicity == 2

    df = pd.DataFrame([
        {"molecule": n, "medium": "water"} for n in ("ZnCl2", "O2", "TEMPO")
    ])
    made = dftmain.stage_figures(cfg, specs, df)
    assert made == []
    resolved = pd.read_csv(tmp_path / "figures" / "properties_resolved.csv").set_index("molecule")
    assert resolved.loc["ZnCl2", "pKa_source"] == "not predicted (transition-metal complex)"
    assert resolved.loc["O2", "pKa_source"] == "not predicted (open-shell structure)"
    assert resolved.loc["TEMPO", "pKa_source"] == "not predicted (open-shell structure)"
    assert resolved["cns_mpo"].isna().all()


def test_custom_relativistic_and_pp_bases_in_elements_orca_io_and_descriptors(tmp_path):
    from dftfig import descriptors as D

    # All-electron relativistic bases: no NewGTO/NewECP substitution, 0 ECP core electrons.
    for rel_basis in ("x2c-TZVPall", "DKH-def2-TZVP", "ZORA-def2-TZVP", "SARC-DKH-TZVP",
                      "old-DKH-TZVP", "old-ZORA-TZVP", "cc-pVTZ-DK", "aug-cc-pVTZ-DK3"):
        assert E.family(rel_basis).name == "all_electron_rel"
        assert E.basis_block(rel_basis, [1, 6, 53, 78]) == ""
        assert E.ecp_core_electrons(rel_basis, [1, 6, 53, 78]) == 0

    # Explicit *-PP bases: no def2 substitution; None for Z >= 21, 0 for H-Ca.
    for pp_basis in ("cc-pVTZ-PP", "aug-cc-pVTZ-PP", "cc-pwCVTZ-PP"):
        assert E.family(pp_basis).ecp_kind == "pp"
        assert E.basis_block(pp_basis, [1, 6, 35, 53, 78]) == ""
        assert E.ecp_core_electrons(pp_basis, [1, 6, 8]) == 0
        assert E.ecp_core_electrons(pp_basis, [1, 6, 35]) is None      # Br uses 10e MDF ECP
        assert E.ecp_core_electrons(pp_basis, [1, 6, 53]) is None      # I uses 28e MDF ECP

    # Regression: def2-TZVPP (no hyphen before pp) stays in the def2 family!
    assert E.family("def2-TZVPP").ecp_kind == "def2"
    assert E.ecp_core_electrons("def2-TZVPP", [1, 6, 53]) == 28
    assert E.ecp_core_electrons("def2-TZVPP", [1, 6, 35]) == 0

    # orca_io._plots_block: all-electron relativistic uses full electron count; *-PP skips MO() cleanly.
    spec_i = _spec("CI", _cfg())            # CH3I: 6 + 3 + 53 = 62 electrons
    cfg_rel = _cfg(cubes__enabled=True, property__basis_sp="x2c-TZVPall")
    blk_rel = orca_io._plots_block(cfg_rel, spec_i)
    assert f'MO("homo.cube", {62 // 2 - 1}, 0);' in blk_rel

    cfg_pp = _cfg(cubes__enabled=True, property__basis_sp="cc-pVTZ-PP")
    blk_pp = orca_io._plots_block(cfg_pp, spec_i)
    assert 'ElDens("eldens.cube");' in blk_pp and 'MO("homo.cube"' not in blk_pp

    # descriptors._open_shell_and_ecp: infers ECP core from NEL for *-PP without bogus warnings,
    # and validates full all-electron count for x2c-TZVPall.
    sp_pp = tmp_path / "CH3Br_sp.out"
    sp_pp.write_text(
        "CARTESIAN COORDINATES (ANGSTROEM)\n"
        "---------------------------------\n"
        "  C  0.0 0.0 0.0\n  Br 1.9 0.0 0.0\n  H  0.0 1.0 0.0\n  H  0.0 0.0 1.0\n  H -1.0 0.0 0.0\n\n"
        "Total Charge           Charge          ....    0\n"
        "Number of Electrons    NEL             ....   34\n"   # 44 total - 10 MDF ECP on Br
    )
    row_pp = {}
    notes_pp = D._open_shell_and_ecp(sp_pp, row_pp, basis="cc-pVTZ-PP")
    assert row_pp["ecp_core_electrons"] == 10 and notes_pp == []

    sp_rel = tmp_path / "CH3I_sp.out"
    sp_rel.write_text(
        "CARTESIAN COORDINATES (ANGSTROEM)\n"
        "---------------------------------\n"
        "  C  0.0 0.0 0.0\n  I  2.1 0.0 0.0\n  H  0.0 1.0 0.0\n  H  0.0 0.0 1.0\n  H -1.0 0.0 0.0\n\n"
        "Total Charge           Charge          ....    0\n"
        "Number of Electrons    NEL             ....   62\n"   # full all-electron count
    )
    row_rel = {}
    notes_rel = D._open_shell_and_ecp(sp_rel, row_rel, basis="x2c-TZVPall")
    assert row_rel["ecp_core_electrons"] == 0 and notes_rel == []


def test_spin_density_edge_cases_title_labels_and_cleanup(tmp_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd

    from dftfig import figureapi

    # 1. All-hydrogen open-shell species returns None from folded_spin (no crash).
    h_rad = Chem.MolFromSmiles("[H]")
    assert spin_density.folded_spin(h_rad, {0: 1.0}) is None

    # 2. build() on an all-H open-shell batch returns [] gracefully without raising.
    cfg_h = _cfg(execution__work_dir=str(tmp_path), solvation__solvents=["gas"],
                 figures__reference_solvent="gas")
    spec_h = M.MoleculeSpec(name="Hrad", mol=h_rad, charge=0, multiplicity=2, source="smiles")
    d_h = tmp_path / "Hrad" / "gas"
    d_h.mkdir(parents=True)
    (d_h / "Hrad_gas_sp.out").write_text(
        "ORBITAL ENERGIES\nSPIN UP ORBITALS\n  0  1.0000  -0.5  -13.6\n"
        "LOEWDIN ATOMIC CHARGES AND SPIN POPULATIONS\n   0 H :  0.000000  1.000000\n"
        "Sum of atomic charges: 0.0\n"
    )
    ctx_h = figureapi.build_context(cfg_h, {"Hrad": spec_h}, pd.DataFrame([{"molecule": "Hrad", "medium": "gas"}]), pd.DataFrame())
    assert spin_density.build(ctx_h) == []

    # 3. Title wording (Mulliken fallback + gas phase), panel_label_style, and >12 panels without wrapping.
    m_o2 = Chem.AddHs(Chem.MolFromSmiles("[O][O]"))
    w_o2 = spin_density.folded_spin(m_o2, {0: 1.0, 1: 1.0})
    panels_14 = [(f"M{i}", m_o2, w_o2, {"S2": 2.01, "S2_ideal": 2.0}) for i in range(14)]
    fig_m = spin_density.compose(panels_14, lambda x: x, "gas", "foot",
                                 scheme="Mulliken", label_style="paren_upper")
    try:
        sup = fig_m._suptitle.get_text()
        assert "Mulliken" in sup and "in the gas phase" in sup and "in gas;" not in sup
        titles = [ax.get_title(loc="left") for ax in fig_m.axes[:-1]]
        assert titles[0].startswith("(A)  M0")
        assert titles[12].startswith("(M)  M12") and titles[13].startswith("(N)  M13")
    finally:
        plt.close(fig_m)

    fig_none = spin_density.compose(panels_14[:2], lambda x: x, "water", "foot",
                                    scheme="Loewdin", label_style="none")
    try:
        sup = fig_none._suptitle.get_text()
        assert "Löwdin" in sup and "in water" in sup
        assert fig_none.axes[0].get_title(loc="left") == "M0"
    finally:
        plt.close(fig_none)

    # 4. build() closes its matplotlib figure even if ctx.save() raises, and detects Mulliken fallback.
    cfg_m = _cfg(execution__work_dir=str(tmp_path / "mull"), solvation__solvents=["gas"],
                 figures__reference_solvent="gas", figures__panel_label_style="lower")
    spec_o2 = _spec("[O][O]", cfg_m, name="O2")
    d_o2 = Path(cfg_m["execution"]["work_dir"]) / "O2" / "gas"
    d_o2.mkdir(parents=True)
    (d_o2 / "O2_gas_sp.out").write_text(
        "ORBITAL ENERGIES\nSPIN UP ORBITALS\n  0  1.0000  -0.5  -13.6\n"
        "MULLIKEN ATOMIC CHARGES AND SPIN POPULATIONS\n"
        "   0 O :  0.000000  1.000000\n   1 O :  0.000000  1.000000\nSum of atomic charges: 0.0\n"
    )
    ctx_m = figureapi.build_context(cfg_m, {"O2": spec_o2}, pd.DataFrame([{"molecule": "O2", "medium": "gas"}]), pd.DataFrame())
    seen_fig = {}

    def boom_save(fig, stem):
        seen_fig["title"] = fig._suptitle.get_text()
        seen_fig["ax0"] = fig.axes[0].get_title(loc="left")
        raise RuntimeError("save failed")

    ctx_m.save = boom_save
    before_figs = set(plt.get_fignums())
    with pytest.raises(RuntimeError, match="save failed"):
        spin_density.build(ctx_m)
    assert set(plt.get_fignums()) == before_figs
    assert "Mulliken" in seen_fig["title"] and "in the gas phase" in seen_fig["title"]
    assert seen_fig["ax0"].startswith("a  O2")


def test_descriptors_tracks_adiabatic_ion_spin_state_switches(tmp_path):
    from dftfig import descriptors as D

    def _sp_text(energy, mult, *, unrestricted=True):
        orb = (
            "ORBITAL ENERGIES\nSPIN UP ORBITALS\n  0  1.0000  -0.4000  -10.8845\n"
            "  1  0.0000   0.0500    1.3606\n"
            "SPIN DOWN ORBITALS\n  0  1.0000  -0.4200  -11.4288\n"
            "  1  0.0000   0.0400    1.0885\n"
            if unrestricted
            else "ORBITAL ENERGIES\n  0  2.0000  -0.4000  -10.8845\n  1  0.0000   0.0500    1.3606\n"
        )
        return (
            " Program Version 6.1.0 -  RELEASE  -\n"
            "CARTESIAN COORDINATES (ANGSTROEM)\n"
            "---------------------------------\n"
            "  N  0.0 0.0 0.0\n  O  0.0 0.0 1.15\n\n"
            f"Multiplicity           Mult            ....    {mult}\n"
            f"{orb}"
            f"FINAL SINGLE POINT ENERGY      {energy:.6f}\n"
            "Magnitude (Debye)      :      0.160\n"
            + _DONE
        )

    # 1. Open-shell relaxed Fukui: vertical cation is singlet (1), relaxed cation switches to triplet (3);
    #    vertical anion is triplet (3), relaxed anion switches to singlet (1).
    work = tmp_path / "open_relaxed"
    d = work / "NO" / "gas"
    d.mkdir(parents=True)
    cfg = _cfg(
        execution__work_dir=str(work),
        molecules__definitions={"NO": "[N]=O"},
        solvation__model="none",
        solvation__solvents=["gas"],
        figures__reference_solvent="gas",
        fukui__geometry="relaxed",
        property__sterics=False,
    )
    (d / "NO_gas_sp.out").write_text(_sp_text(-129.800000, 2, unrestricted=True))
    # Vertical cation: singlet lower (-129.45) than triplet (-129.40) -> mult 1
    (d / "NO_gas_cat.out").write_text(_sp_text(-129.450000, 1, unrestricted=False))
    (d / "NO_gas_cat_alt.out").write_text(_sp_text(-129.400000, 3, unrestricted=True))
    # Adiabatic cation: triplet lower (-129.52) than singlet (-129.47) -> mult 3 (spin switch!)
    (d / "NO_gas_cat_adiab.out").write_text(_sp_text(-129.470000, 1, unrestricted=False))
    (d / "NO_gas_cat_adiab_alt.out").write_text(_sp_text(-129.520000, 3, unrestricted=True))
    # Vertical anion: triplet lower (-129.85) than singlet (-129.81) -> mult 3
    (d / "NO_gas_ani.out").write_text(_sp_text(-129.810000, 1, unrestricted=False))
    (d / "NO_gas_ani_alt.out").write_text(_sp_text(-129.850000, 3, unrestricted=True))
    # Adiabatic anion: singlet lower (-129.90) than triplet (-129.86) -> mult 1 (spin switch!)
    (d / "NO_gas_ani_adiab.out").write_text(_sp_text(-129.900000, 1, unrestricted=False))
    (d / "NO_gas_ani_adiab_alt.out").write_text(_sp_text(-129.860000, 3, unrestricted=True))

    df = D.collect(cfg)
    r = df.iloc[0]
    assert r["cation_multiplicity"] == 1
    assert r["adiabatic_cation_multiplicity"] == 3
    assert r["anion_multiplicity"] == 3
    assert r["adiabatic_anion_multiplicity"] == 1
    assert r["IE_eV_adiabatic"] == pytest.approx((-129.52 - -129.80) * parsers.HARTREE_TO_EV)
    assert r["EA_eV_adiabatic"] == pytest.approx((-129.80 - -129.90) * parsers.HARTREE_TO_EV)

    # 2. Open-shell vertical-only run omits adiabatic multiplicity columns.
    work_v = tmp_path / "open_vert"
    dv = work_v / "NO" / "gas"
    dv.mkdir(parents=True)
    cfg_v = copy.deepcopy(cfg)
    cfg_v["execution"]["work_dir"] = str(work_v)
    cfg_v["fukui"]["geometry"] = "frozen"
    (dv / "NO_gas_sp.out").write_text(_sp_text(-129.800000, 2, unrestricted=True))
    (dv / "NO_gas_cat.out").write_text(_sp_text(-129.450000, 1, unrestricted=False))
    (dv / "NO_gas_ani.out").write_text(_sp_text(-129.810000, 1, unrestricted=False))
    df_v = D.collect(cfg_v)
    assert df_v.iloc[0]["cation_multiplicity"] == 1
    assert "adiabatic_cation_multiplicity" not in df_v.columns
    assert "adiabatic_anion_multiplicity" not in df_v.columns

    # 3. Closed-shell relaxed run omits all ion multiplicity columns.
    work_c = tmp_path / "closed_relaxed"
    dc = work_c / "N2" / "gas"
    dc.mkdir(parents=True)
    cfg_c = copy.deepcopy(cfg)
    cfg_c["execution"]["work_dir"] = str(work_c)
    cfg_c["molecules"]["definitions"] = {"N2": "N#N"}
    (dc / "N2_gas_sp.out").write_text(_sp_text(-109.500000, 1, unrestricted=False))
    (dc / "N2_gas_cat.out").write_text(_sp_text(-109.000000, 2, unrestricted=True))
    (dc / "N2_gas_ani.out").write_text(_sp_text(-109.400000, 2, unrestricted=True))
    (dc / "N2_gas_cat_adiab.out").write_text(_sp_text(-109.050000, 2, unrestricted=True))
    (dc / "N2_gas_ani_adiab.out").write_text(_sp_text(-109.420000, 2, unrestricted=True))
    df_c = D.collect(cfg_c)
    assert "IE_eV_adiabatic" in df_c.columns
    for col in ("cation_multiplicity", "anion_multiplicity",
                "adiabatic_cation_multiplicity", "adiabatic_anion_multiplicity"):
        assert col not in df_c.columns


# =========================================================== Week 3 v1.2.0 scientific upgrades
def test_cluster_continuation_escalates_ram_safely_and_reuses_on_resume(tmp_path, monkeypatch):
    import pandas as pd

    from dftfig import microsolv as MS
    from dftfig import nmr as N
    from dftfig import parsers, runner

    cfg = _cfg(solvation__solvents=["dmso"], nmr__explicit_solvent=1, nmr__cluster_max_restarts=2)
    cfg["execution"]["work_dir"] = str(tmp_path)
    cfg["execution"]["dry_run"] = False
    spec = _spec("O", cfg, name="W")

    d = tmp_path / "W" / "dmso"
    d.mkdir(parents=True)
    (d / "W_dmso_opt.xyz").write_text("3\n\nO 0 0 0\nH 0 0 1\nH 0 1 0\n")

    opt_inputs: list[str] = []
    nmr_called = []

    def fake_run_many(cfg_, jobs):
        res = []
        for inp, label in jobs:
            inp = Path(inp)
            out = inp.with_suffix(".out")
            reused = (cfg_["execution"]["resume"] and out.exists()
                      and parsers.terminated_normally(out)
                      and runner._keywords_changed(inp, out) is None)
            if not reused:
                txt = inp.read_text()
                echo = "".join(f"|{i:3d}> {ln}\n" for i, ln in enumerate(txt.splitlines(), 1))
                header = "INPUT FILE\n" + echo + "****END OF INPUT****\n"
                if "solvator" in inp.name:
                    out.write_text(header + _DONE)
                    inp.with_suffix(".solvator.xyz").write_text(_START)
                elif "xtbopt" in inp.name:
                    out.write_text(header + "GEOMETRY OPTIMIZATION CYCLE\nHURRAY" + _DONE)
                    inp.with_suffix(".xyz").write_text(_START)
                    inp.with_suffix(".hess").write_text("$orca_hessian_file\n")
                else:
                    opt_inputs.append(txt)
                    attempt_idx = len(opt_inputs) - 1
                    inp.with_suffix(".xyz").write_text(_LAST)
                    if attempt_idx == 0:
                        # Attempt 0: step limit after 3 cycles, writes carthess (_STEP_LIMIT has 1 cycle)
                        inp.with_suffix(".carthess").write_text("updated_hess_0")
                        out.write_text(header + "GEOMETRY OPTIMIZATION CYCLE\n" * 2 + _STEP_LIMIT)
                    elif attempt_idx == 1:
                        # Attempt 1: step limit after 4 cycles (_STEP_LIMIT has 1 cycle)
                        out.write_text(header + "GEOMETRY OPTIMIZATION CYCLE\n" * 3 + _STEP_LIMIT)
                    else:
                        # Attempt 2 (Cartesian L-BFGS): converges in 5 cycles
                        out.write_text(header + "GEOMETRY OPTIMIZATION CYCLE\n" * 5 + "HURRAY" + _DONE)
            res.append({"ok": True, "input": str(inp), "output": str(out), "reused": reused, "label": label})
        return res

    monkeypatch.setattr(runner, "run_many", fake_run_many)

    def fake_nmr(cfg_, specs_, label, manifest_tag="nmr", **_kw):
        nmr_called.extend(specs_.keys())
        return {("W_microsolv", "dmso"): [
            {"index": 0, "element": "O", "sigma": 300.0},
            {"index": 1, "element": "H", "sigma": 26.0},
            {"index": 2, "element": "H", "sigma": 26.0},
        ]}

    monkeypatch.setattr(N, "_run_nmr_jobs", fake_nmr)

    atoms, envs = MS.run(cfg, {"W": spec}, {}, lambda s: {"H": 31.8})
    assert len(opt_inputs) == 3
    # DFT level (! keyword line) and %cpcm block stay strictly identical across all 3 attempts.
    kw_lines = [t.splitlines()[0] for t in opt_inputs]
    assert kw_lines[0] == kw_lines[1] == kw_lines[2]
    # Attempt 1: damped RFO using *_restart.carthess (never xtbopt.hess), no Calc_Hess.
    assert "Trust -0.15" in opt_inputs[1] and "MaxStep 0.20" in opt_inputs[1]
    assert 'InHessName "W_microsolv_dmso_restart.carthess"' in opt_inputs[1]
    assert "xtbopt.hess" not in opt_inputs[1] and "Calc_Hess" not in opt_inputs[1]
    # Attempt 2: RAM-safe Cartesian L-BFGS (no Calc_Hess).
    assert "Update LBFGS" in opt_inputs[2] and "Coordsys Cartesian" in opt_inputs[2]
    assert "Trust -0.10" in opt_inputs[2] and "MaxStep 0.15" in opt_inputs[2]
    assert "Calc_Hess" not in opt_inputs[2] and "xtbopt.hess" not in opt_inputs[2]

    cdir = tmp_path / "W_microsolv" / "dmso"
    assert (cdir / f"{_STEM}_opt_attempt1.out").exists()
    assert (cdir / f"{_STEM}_opt_attempt2.out").exists()

    co = pd.read_csv(tmp_path / "cluster_opt_microsolv.csv")
    assert len(co) == 1
    r = co.iloc[0]
    assert bool(r["converged"]) is True
    assert int(r["restarts"]) == 2
    assert int(r["cycles"]) == 5
    assert int(r["total_cycles"]) == 3 + 4 + 5
    assert "Cartesian L-BFGS" in str(r["strategy"])
    assert nmr_called == ["W_microsolv"] and envs is not None and len(envs) == 1

    # Subsequent run with resume=True reuses converged output immediately (0 new opt runs).
    opt_inputs.clear()
    MS.run(cfg, {"W": spec}, {}, lambda s: {"H": 31.8})
    assert opt_inputs == []


def test_cluster_continuation_attempt3_uses_exact_hessian_and_strict_gate_holds(tmp_path, monkeypatch):
    import pandas as pd

    from dftfig import microsolv as MS
    from dftfig import nmr as N
    from dftfig import runner

    cfg = _cfg(solvation__solvents=["dmso"], nmr__explicit_solvent=1,
               nmr__cluster_max_restarts=3, nmr__cluster_opt_maxiter=40)
    cfg["execution"]["work_dir"] = str(tmp_path)
    cfg["execution"]["dry_run"] = False
    spec = _spec("O", cfg, name="W")

    d = tmp_path / "W" / "dmso"
    d.mkdir(parents=True)
    (d / "W_dmso_opt.xyz").write_text("3\n\nO 0 0 0\nH 0 0 1\nH 0 1 0\n")

    opt_inputs: list[str] = []
    nmr_called = []

    def fake_run_many(cfg_, jobs):
        res = []
        for inp, label in jobs:
            inp = Path(inp)
            out = inp.with_suffix(".out")
            txt = inp.read_text()
            if "solvator" in inp.name:
                out.write_text(_DONE)
                inp.with_suffix(".solvator.xyz").write_text(_START)
            elif "xtbopt" in inp.name:
                out.write_text("GEOMETRY OPTIMIZATION CYCLE\nHURRAY" + _DONE)
                inp.with_suffix(".xyz").write_text(_START)
                inp.with_suffix(".hess").write_text("$orca_hessian_file\n")
            else:
                opt_inputs.append(txt)
                # Never converges, no carthess written -> Attempt 1 must use InHess Almloef,
                # Attempt 2 Cartesian L-BFGS, Attempt 3 exact Hessian refresh (2 cycles each).
                inp.with_suffix(".xyz").write_text(_LAST)
                out.write_text("GEOMETRY OPTIMIZATION CYCLE\n" + _STEP_LIMIT)
            res.append({"ok": True, "input": str(inp), "output": str(out), "reused": False, "label": label})
        return res

    monkeypatch.setattr(runner, "run_many", fake_run_many)
    monkeypatch.setattr(N, "_run_nmr_jobs", lambda c, sp, *a, **k: nmr_called.extend(sp.keys()) or {})

    assert MS.run(cfg, {"W": spec}, {}, lambda s: {"H": 31.8}) is None
    assert len(opt_inputs) == 4          # initial + 3 restarts
    # Every attempt honors explicit cluster_opt_maxiter=40 as per-attempt cap.
    assert all("MaxIter 40" in t for t in opt_inputs)
    assert "InHess Almloef" in opt_inputs[1] and "Calc_Hess" not in opt_inputs[1]
    assert "Update LBFGS" in opt_inputs[2] and "Calc_Hess" not in opt_inputs[2]
    assert "Calc_Hess true" in opt_inputs[3] and "Recalc_Hess 25" in opt_inputs[3]
    # Strict convergence gate: unconverged cluster must NOT enter NMR.
    assert nmr_called == []
    co = pd.read_csv(tmp_path / "cluster_opt_microsolv.csv")
    assert bool(co.iloc[0]["converged"]) is False
    assert int(co.iloc[0]["restarts"]) == 3
    assert int(co.iloc[0]["total_cycles"]) == 8


def test_cluster_continuation_stops_immediately_on_zero_cycle_crash(tmp_path, monkeypatch):
    from dftfig import microsolv as MS
    from dftfig import nmr as N
    from dftfig import runner

    cfg = _cfg(solvation__solvents=["dmso"], nmr__explicit_solvent=1, nmr__cluster_max_restarts=2)
    cfg["execution"]["work_dir"] = str(tmp_path)
    cfg["execution"]["dry_run"] = False
    spec = _spec("O", cfg, name="W")

    d = tmp_path / "W" / "dmso"
    d.mkdir(parents=True)
    (d / "W_dmso_opt.xyz").write_text("3\n\nO 0 0 0\nH 0 0 1\nH 0 1 0\n")

    opt_runs = []

    def fake_run_many(cfg_, jobs):
        res = []
        for inp, label in jobs:
            inp = Path(inp)
            out = inp.with_suffix(".out")
            if "solvator" in inp.name:
                out.write_text(_DONE)
                inp.with_suffix(".solvator.xyz").write_text(_START)
            elif "xtbopt" in inp.name:
                out.write_text("HURRAY" + _DONE)
                inp.with_suffix(".xyz").write_text(_START)
            else:
                opt_runs.append(inp.name)
                out.write_text("SCF NOT CONVERGED\nORCA finished by error termination\n")
            res.append({"ok": False, "input": str(inp), "output": str(out), "reused": False, "label": label})
        return res

    monkeypatch.setattr(runner, "run_many", fake_run_many)
    monkeypatch.setattr(N, "_run_nmr_jobs", lambda *a, **k: {})

    assert MS.run(cfg, {"W": spec}, {}, lambda s: {"H": 31.8}) is None
    assert len(opt_runs) == 1             # zero-cycle SCF crash is NOT retried


def test_week3_hash_neutral_keys_preserve_legacy_config_sha():
    cfg = P.defaults()
    base = provenance.config_sha(cfg)
    assert "molecules.protonation_ph" in provenance.HASH_NEUTRAL_AT_DEFAULT
    assert "nmr.cluster_max_restarts" in provenance.HASH_NEUTRAL_AT_DEFAULT
    assert "figures.nmr_13c_fwhm_ppm" in provenance.HASH_NEUTRAL_AT_DEFAULT
    assert "figures.nmr_13c_range_ppm" in provenance.HASH_NEUTRAL_AT_DEFAULT

    legacy = copy.deepcopy(cfg)
    for k in provenance.HASH_NEUTRAL_AT_DEFAULT:
        sec, name = k.split(".", 1)
        legacy[sec].pop(name, None)
    assert provenance.config_sha(legacy) == base

    # Setting protonation_ph to a pH changes chemistry and MUST change config_sha.
    cfg_ph = copy.deepcopy(cfg)
    cfg_ph["molecules"]["protonation_ph"] = 7.4
    assert provenance.config_sha(cfg_ph) != base


def test_medchem_bridges_hash_neutral_keys_keep_exact_legacy_sha():
    cfg = P.defaults()
    base = provenance.config_sha(cfg)
    assert base == "6fb99591d8ba"
    for key in (
        "strain.enabled", "strain.relax_hydrogens",
        "export.charges", "export.charge_scheme", "export.symmetry_average", "export.formats",
        "cubes.esp_analysis_isovalue",
    ):
        assert key in provenance.HASH_NEUTRAL_AT_DEFAULT

    # Changing cubes.esp_analysis_isovalue changes quantitative ESP surface outputs -> changes sha.
    cfg_iso = copy.deepcopy(cfg)
    cfg_iso["cubes"]["esp_analysis_isovalue"] = 0.002
    assert provenance.config_sha(cfg_iso) != base

    # M2 (v1.2.1): enabling strain/nmr/uvvis/ensemble changes computed chemistry -> changes sha,
    # whereas post-processing export.charges and hardware ensemble.goat_nprocs remain hash-neutral.
    cfg_strain = copy.deepcopy(cfg)
    cfg_strain["strain"]["enabled"] = True
    assert provenance.config_sha(cfg_strain) != base

    cfg_export = copy.deepcopy(cfg)
    cfg_export["export"]["charges"] = True
    cfg_export["ensemble"]["goat_nprocs"] = 4
    assert provenance.config_sha(cfg_export) == base
