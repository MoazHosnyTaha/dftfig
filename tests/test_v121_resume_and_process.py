"""Behavioral regression tests for v1.2.1 resume invalidation, subprocess cleanup,
exit codes, convergence gates, and provenance integrity (B1, B2, B3, B8, B9, B11, M1, M2, M4, M5).

All tests are offline (no ORCA binary required).
"""
from __future__ import annotations

import copy
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest

from dftfig import __main__ as main_mod
from dftfig import config as C
from dftfig import cubes, descriptors, microsolv, molecules, orca_io, params, provenance, runner

FIXTURE_SP = Path(__file__).parent / "fixtures" / "ANIL_water_sp.out"


def _echo_out(inp: Path, *, converged: bool = True, terminated: bool = True, extra_body: str = "") -> str:
    """Build a synthetic ORCA output echoing `inp` verbatim so runner._keywords_changed sees real echoes."""
    lines = ["INPUT FILE", f"NAME = {inp.name}"]
    for i, raw in enumerate(inp.read_text(encoding="utf-8").splitlines(), 1):
        lines.append(f"| {i:2d}> {raw}")
    lines.append("| 99>                          ****END OF INPUT****")
    lines.append("")
    if not converged:
        lines.append("The optimization did not converge but reached the maximum number of")
    lines.append("FINAL SINGLE POINT ENERGY        -100.1234567890")
    if extra_body:
        lines.append(extra_body)
    if terminated:
        lines.append("****ORCA TERMINATED NORMALLY****")
        lines.append("TOTAL RUN TIME: 0 days 0 hours 0 minutes 1 seconds 100 msec")
    return "\n".join(lines) + "\n"


def _base_cfg(tmp_path: Path, smiles: str = "O") -> dict:
    cfg = params.defaults()
    cfg["execution"]["work_dir"] = str(tmp_path / "runs")
    cfg["execution"]["scratch_dir"] = str(tmp_path / "scratch")
    cfg["execution"]["resume"] = True
    cfg["execution"]["dry_run"] = False
    cfg["execution"]["orca_path"] = "/nonexistent/orca"
    cfg["molecules"]["structure_source"] = "smiles"
    cfg["molecules"]["definitions"] = {"Mol": smiles}
    cfg["solvation"]["solvents"] = ["water"]
    return cfg


def _write_xyz(path: Path, shift_x: float = 0.0) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        f"3\nwater\n"
        f"O  {0.0 + shift_x:10.6f}  0.000000  0.000000\n"
        f"H  {0.95 + shift_x:10.6f}  0.000000  0.000000\n"
        f"H {-0.24 + shift_x:10.6f}  0.920000  0.000000\n",
        encoding="utf-8",
    )


# ------------------------------------------------------------------ Resume invalidation matrix
def test_resume_invalidation_matrix(tmp_path: Path):
    """Covers B3, M1, M4, M5, B9: every chemistry/geometry/block delta invalidates; unchanged & saddle-promoted reuse."""
    cfg = _base_cfg(tmp_path, smiles="O")
    work = Path(cfg["execution"]["work_dir"])
    _write_xyz(work / "Mol" / "Mol_start.xyz", shift_x=0.0)
    specs = molecules.load_molecules(cfg)
    spec = specs["Mol"]

    # 0. Baseline unchanged opt -> reused
    inp = orca_io.write_input(cfg, spec, "water", "opt")
    assert "# dftfig_geom_sha256:" in inp.read_text()
    out = inp.with_suffix(".out")
    out.write_text(_echo_out(inp), encoding="utf-8")
    assert runner._keywords_changed(inp, out) is None
    res = runner.run_job(cfg, inp, "baseline")
    assert res["ok"] and res["reused"]

    # 1. Charge change (0 -> -1) invalidates even with identical keywords (B3)
    spec_q = copy.copy(spec)
    spec_q.charge = -1
    inp_q = orca_io.write_input(cfg, spec_q, "water", "opt")
    delta = runner._keywords_changed(inp_q, out)
    assert delta is not None and "charge/multiplicity" in delta[0]

    # 2. Multiplicity change (1 -> 3) invalidates (B3)
    spec_m = copy.copy(spec)
    spec_m.multiplicity = 3
    inp_m = orca_io.write_input(cfg, spec_m, "water", "opt")
    delta = runner._keywords_changed(inp_m, out)
    assert delta is not None

    # 3. Geometry / pH coordinate change invalidates via # dftfig_geom_sha256: (B3 / M4)
    _write_xyz(work / "Mol" / "Mol_start.xyz", shift_x=0.5)
    inp_g = orca_io.write_input(cfg, spec, "water", "opt")
    delta = runner._keywords_changed(inp_g, out)
    assert delta is not None and "geom_sha256" in delta[0]

    # Restore original xyz for subsequent checks
    _write_xyz(work / "Mol" / "Mol_start.xyz", shift_x=0.0)

    # 4. %output population scheme change (Hirshfeld -> Loewdin) invalidates cached SP (M1)
    d = work / "Mol" / "water"
    _write_xyz(d / "Mol_water_opt.xyz", shift_x=0.0)
    inp_sp1 = orca_io.write_input(cfg, spec, "water", "sp", geom_xyz="Mol_water_opt.xyz")
    out_sp = inp_sp1.with_suffix(".out")
    out_sp.write_text(_echo_out(inp_sp1), encoding="utf-8")
    assert runner._keywords_changed(inp_sp1, out_sp) is None

    cfg_loew = copy.deepcopy(cfg)
    cfg_loew["property"]["population"] = "Loewdin"
    inp_sp2 = orca_io.write_input(cfg_loew, spec, "water", "sp", geom_xyz="Mol_water_opt.xyz")
    delta = runner._keywords_changed(inp_sp2, out_sp)
    assert delta is not None and "%output" in delta[0]

    # 5. strain.relax_hydrogens (%geom OptimizeHydrogens true vs absent) invalidates (M4)
    inp_hopt_on = orca_io.write_input(
        cfg, spec, "water", "opt",
        geom_xyz="Mol_water_opt.xyz",
        basename="Mol_water_pose_hopt",
        extra_blocks=["%geom\n  OptimizeHydrogens true\nend"],
    )
    out_hopt = inp_hopt_on.with_suffix(".out")
    out_hopt.write_text(_echo_out(inp_hopt_on), encoding="utf-8")
    assert runner._keywords_changed(inp_hopt_on, out_hopt) is None
    inp_hopt_off = orca_io.write_input(
        cfg, spec, "water", "opt",
        geom_xyz="Mol_water_opt.xyz",
        basename="Mol_water_pose_hopt",
    )
    delta = runner._keywords_changed(inp_hopt_off, out_hopt)
    assert delta is not None and "OptimizeHydrogens" in delta[0]

    # 6. Unconverged opt (even with normal ORCA termination banner) is rejected on resume (B9)
    inp_opt = orca_io.write_input(cfg, spec, "water", "opt")
    out_opt = inp_opt.with_suffix(".out")
    out_opt.write_text(_echo_out(inp_opt, converged=False, terminated=True), encoding="utf-8")
    res_unconv = runner.run_job(cfg, inp_opt, "unconv")
    assert not res_unconv.get("reused")
    assert not res_unconv["ok"]  # tried to invoke missing /nonexistent/orca rather than reusing

    # 7. Post-saddle-escape idempotency (M5): promoted TightOpt/DefGrid3/TightSCF minimum is reused
    #    when baseline config/geometry is unchanged, and invalidated when geometry or functional changes.
    saddle_out = d / "Mol_water_opt_saddle.out"
    saddle_out.write_text(_echo_out(inp_opt, converged=True, terminated=True), encoding="utf-8")
    _write_xyz(d / "Mol_water_opt_r1_start.xyz", shift_x=0.15)
    inp_r1 = orca_io.write_input(
        cfg, spec, "water", "opt",
        geom_xyz="Mol_water_opt_r1_start.xyz",
        extra_keywords=["DefGrid3", "TightOpt", "TightSCF"],
        basename="Mol_water_opt_r1",
    )
    # Simulate _promote copying r1.out -> opt.out
    out_opt.write_text(_echo_out(inp_r1, converged=True, terminated=True), encoding="utf-8")
    inp_resume = orca_io.write_input(cfg, spec, "water", "opt")
    assert runner._keywords_changed(inp_resume, out_opt) is None
    res_saddle = runner.run_job(cfg, inp_resume, "saddle_idempotent")
    assert res_saddle["ok"] and res_saddle["reused"]

    # Changing the initial geometry STILL invalidates the saddle-promoted minimum
    _write_xyz(work / "Mol" / "Mol_start.xyz", shift_x=1.2)
    inp_changed_geom = orca_io.write_input(cfg, spec, "water", "opt")
    assert runner._keywords_changed(inp_changed_geom, out_opt) is not None


# ------------------------------------------------------------------ B8: esp.cube validation
def test_esp_cube_grid_mismatch_invalidates_and_guards_stats(tmp_path: Path):
    cfg = _base_cfg(tmp_path, smiles="O")
    d = Path(cfg["execution"]["work_dir"]) / "Mol" / "water"
    d.mkdir(parents=True)

    iso = float(cfg["render"]["density_isovalue"])
    c_dens = cubes.Cube(
        "dens", "dens",
        origin=np.array([0.0, 0.0, 0.0]),
        shape=(3, 3, 3),
        axes=np.eye(3) * 0.5,
        atom_z=[8], atom_q=[8.0], atom_xyz=np.array([[0.0, 0.0, 0.0]]),
        data=np.full((3, 3, 3), iso),
    )
    c_esp_bad = cubes.Cube(
        "esp", "esp",
        origin=np.array([0.0, 0.0, 0.0]),
        shape=(2, 2, 2),
        axes=np.eye(3) * 0.5,
        atom_z=[8], atom_q=[8.0], atom_xyz=np.array([[0.0, 0.0, 0.0]]),
        data=np.zeros((2, 2, 2)),
    )
    cubes.write_cube(c_dens, d / "eldens.cube")
    cubes.write_cube(c_esp_bad, d / "esp.cube")

    # Mismatched shape: esp_cube() must NOT reuse cached esp.cube (no gbw -> returns None cleanly)
    assert cubes.esp_cube(cfg, "Mol", "water") is None
    # surface_esp_stats() must not crash with IndexError on mismatched shapes
    assert cubes.surface_esp_stats(cfg, "Mol", "water") == {}

    # Matching cube: reused cleanly when mtime >= eldens.cube
    c_esp_ok = cubes.Cube(
        "esp", "esp",
        origin=np.array([0.0, 0.0, 0.0]),
        shape=(3, 3, 3),
        axes=np.eye(3) * 0.5,
        atom_z=[8], atom_q=[8.0], atom_xyz=np.array([[0.0, 0.0, 0.0]]),
        data=np.full((3, 3, 3), -0.02),
    )
    cubes.write_cube(c_esp_ok, d / "esp.cube")
    assert cubes.esp_cube(cfg, "Mol", "water") == d / "esp.cube"
    stats = cubes.surface_esp_stats(cfg, "Mol", "water")
    assert stats and stats["n_surface_points"] == 27


# ------------------------------------------------------------------ B9: descriptors + status on unconverged
def test_unconverged_opt_flagged_in_descriptors_and_status(tmp_path: Path, capsys):
    cfg = _base_cfg(tmp_path, smiles="Nc1ccccc1")
    cfg["molecules"]["definitions"] = {"ANIL": "Nc1ccccc1"}
    work = Path(cfg["execution"]["work_dir"])
    d = work / "ANIL" / "water"
    d.mkdir(parents=True)
    (d / "ANIL_water_sp.out").write_text(FIXTURE_SP.read_text(), encoding="utf-8")
    (d / "ANIL_water_opt.out").write_text(
        "The optimization did not converge\n****ORCA TERMINATED NORMALLY****\n",
        encoding="utf-8",
    )
    df = descriptors.collect(cfg)
    assert len(df) == 1
    assert "geometry optimization did not converge" in str(df.loc[0, "warnings"])

    specs = molecules.load_molecules(cfg)
    main_mod.stage_status(cfg, specs)
    captured = capsys.readouterr().out
    assert "unconverged" in captured


# ------------------------------------------------------------------ B1 & B2: real subprocess kill tests
def _make_fake_orca_sleeper(tmp_path: Path, pid_file: Path) -> Path:
    script = tmp_path / "fake_orca.py"
    script.write_text(
        f"#!/usr/bin/env python3\n"
        f"import os, time\n"
        f"from pathlib import Path\n"
        f"Path({str(pid_file)!r}).write_text(str(os.getpid()))\n"
        f"time.sleep(60)\n",
        encoding="utf-8",
    )
    script.chmod(0o755)
    return script


def _pid_alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
        return True
    except ProcessLookupError:
        return False
    except PermissionError:
        return True


@pytest.mark.skipif(os.name != "posix", reason="POSIX signal/process-group test")
def test_serial_keyboard_interrupt_kills_orca_before_unregister(tmp_path: Path, monkeypatch):
    """B2 + Guard 2: max_parallel_jobs=1 KeyboardInterrupt kills active ORCA child before _unregister and re-raises."""
    pid_file = tmp_path / "child.pid"
    fake_orca = _make_fake_orca_sleeper(tmp_path, pid_file)
    cfg = _base_cfg(tmp_path, smiles="O")
    cfg["execution"]["orca_path"] = str(fake_orca)
    cfg["execution"]["max_parallel_jobs"] = 1
    cfg["execution"]["resume"] = False
    inp = tmp_path / "runs" / "Mol" / "water" / "Mol_water_opt.inp"
    inp.parent.mkdir(parents=True)
    inp.write_text("! r2SCAN-3c Opt\n", encoding="utf-8")

    # Raise KeyboardInterrupt once the child process is spawned and registered
    orig_wait = subprocess.Popen.wait

    def _interrupt_wait(self, timeout=None):
        deadline = time.time() + 5.0
        while not pid_file.exists() and time.time() < deadline:
            time.sleep(0.02)
        if timeout is None or timeout > 10:
            raise KeyboardInterrupt("simulated Ctrl+C")
        return orig_wait(self, timeout=timeout)

    monkeypatch.setattr(subprocess.Popen, "wait", _interrupt_wait)
    with pytest.raises(KeyboardInterrupt):
        runner.run_many(cfg, [(inp, "sleep job")])

    child_pid = int(pid_file.read_text().strip())
    deadline = time.time() + 3.0
    while _pid_alive(child_pid) and time.time() < deadline:
        time.sleep(0.05)
    assert not _pid_alive(child_pid), f"orphaned child PID {child_pid} survived serial KeyboardInterrupt"


@pytest.mark.skipif(os.name != "posix", reason="POSIX SIGTERM test")
def test_sigterm_kills_active_orca_and_exits_130(tmp_path: Path):
    """B1: SIGTERM to `python -m dftfig opt` stops the active ORCA child and exits 130."""
    pid_file = tmp_path / "sigterm_child.pid"
    fake_orca = _make_fake_orca_sleeper(tmp_path, pid_file)
    cfg = _base_cfg(tmp_path, smiles="O")
    cfg["execution"]["orca_path"] = str(fake_orca)
    cfg["execution"]["max_parallel_jobs"] = 1
    cfg["execution"]["resume"] = False
    cfg_path = tmp_path / "config.yaml"
    C.save(cfg, cfg_path)
    _write_xyz(Path(cfg["execution"]["work_dir"]) / "Mol" / "Mol_start.xyz")

    proc = subprocess.Popen(
        [sys.executable, "-m", "dftfig", "opt", "-c", str(cfg_path)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    try:
        deadline = time.time() + 10.0
        while not pid_file.exists() and time.time() < deadline:
            assert proc.poll() is None, f"dftfig exited early: {proc.stderr.read()}"
            time.sleep(0.05)
        assert pid_file.exists(), "fake ORCA child never started"
        child_pid = int(pid_file.read_text().strip())
        proc.send_signal(signal.SIGTERM)
        rc = proc.wait(timeout=10)
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait()

    assert rc == 130
    deadline = time.time() + 3.0
    while _pid_alive(child_pid) and time.time() < deadline:
        time.sleep(0.05)
    assert not _pid_alive(child_pid), f"orphaned child PID {child_pid} survived SIGTERM"


# ------------------------------------------------------------------ B11 + Guard 1 + M2
def test_main_returns_nonzero_on_failed_orca_and_verify_flags_failed_outputs(tmp_path: Path):
    """B11: failed ORCA job causes main() to exit 1, and provenance.verify() flags crashed .out."""
    bad_orca = tmp_path / "fail_orca.py"
    bad_orca.write_text(
        "#!/usr/bin/env python3\n"
        "import sys\n"
        "print('ORCA finished by error termination in SCF')\n"
        "sys.exit(1)\n",
        encoding="utf-8",
    )
    bad_orca.chmod(0o755)

    cfg = _base_cfg(tmp_path, smiles="O")
    cfg["execution"]["orca_path"] = str(bad_orca)
    cfg["execution"]["resume"] = False
    cfg_path = tmp_path / "config.yaml"
    C.save(cfg, cfg_path)
    _write_xyz(Path(cfg["execution"]["work_dir"]) / "Mol" / "Mol_start.xyz")

    rc = main_mod.main(["opt", "-c", str(cfg_path)])
    assert rc == 1

    # Provenance manifest was still written, and verify() must flag the failed active .out
    v = provenance.verify(cfg)
    assert any(p.endswith("Mol_water_opt.out") for p in v["failed_outputs"])
    assert provenance.verify_report(cfg) == 1

    # Archived restart/stale outputs that did not converge must NOT trigger failed_outputs
    work = Path(cfg["execution"]["work_dir"])
    d = work / "Mol" / "water"
    (d / "Mol_water_opt.out").write_text(FIXTURE_SP.read_text(), encoding="utf-8")
    (d / "Mol_water_opt_attempt0.out").write_text("The optimization did not converge\n", encoding="utf-8")
    (d / "Mol_water_opt_saddle.out").write_text("The optimization did not converge\n", encoding="utf-8")
    (d / "Mol_water_opt.unconverged.out").write_text("The optimization did not converge\n", encoding="utf-8")
    provenance.write(cfg)
    v2 = provenance.verify(cfg)
    assert v2["failed_outputs"] == []
    assert provenance.verify_report(cfg) == 0


def test_self_healed_microsolv_continuation_exits_zero(tmp_path: Path, monkeypatch):
    """Guard 1: Attempt 0 MAXITER healed by Continuation 1 converging must report 0 final failures."""
    cfg = _base_cfg(tmp_path, smiles="CO")
    cfg["molecules"]["definitions"] = {"MeOH": "CO"}
    cfg["solvation"]["solvents"] = ["dmso"]
    cfg["nmr"]["enabled"] = True
    cfg["nmr"]["explicit_solvent"] = 1
    cfg["nmr"]["cluster_xtb_preopt"] = False
    cfg["nmr"]["cluster_max_restarts"] = 2

    work = Path(cfg["execution"]["work_dir"])
    specs = molecules.load_molecules(cfg)
    spec = specs["MeOH"]
    opt_dir = work / "MeOH" / "dmso"
    opt_dir.mkdir(parents=True)
    # Write solute opt xyz matching MeOH atoms
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.Mol(spec.mol)
    AllChem.EmbedMolecule(m, randomSeed=42)
    (opt_dir / "MeOH_dmso_opt.xyz").write_text(Chem.MolToXYZBlock(m), encoding="utf-8")

    # Build a fake cluster xyz (solute + 1 extra H atom as dummy solvent)
    solute_lines = Chem.MolToXYZBlock(m).splitlines()
    n_sol = int(solute_lines[0].strip())
    cluster_xyz = "\n".join([str(n_sol + 1), "cluster", *solute_lines[2:], "H  5.0  0.0  0.0"]) + "\n"

    call_counts = {"opt": 0}

    def _fake_run_many(run_cfg, jobs):
        out_res = []
        for inp, label in jobs:
            inp = Path(inp)
            out = inp.with_suffix(".out")
            if inp.stem.endswith("_solvator"):
                out.write_text("****ORCA TERMINATED NORMALLY****\n", encoding="utf-8")
                (inp.parent / f"{inp.stem}.solvator.xyz").write_text(cluster_xyz, encoding="utf-8")
                out_res.append(runner.JobResult(ok=True, input=str(inp), output=str(out), label=label))
            elif inp.stem.endswith("_opt"):
                call_counts["opt"] += 1
                (inp.parent / f"{inp.stem}.xyz").write_text(cluster_xyz, encoding="utf-8")
                if call_counts["opt"] == 1:
                    # Attempt 0 hits MAXITER -> ok=False under B9, 5 cycles completed
                    out.write_text(
                        "GEOMETRY OPTIMIZATION CYCLE   5\n"
                        "The optimization did not converge\n"
                        "****ORCA TERMINATED NORMALLY****\n",
                        encoding="utf-8",
                    )
                    out_res.append(runner.JobResult(ok=False, input=str(inp), output=str(out),
                                                    label=label, error="did not converge"))
                else:
                    # Continuation 1 converges cleanly!
                    out.write_text(
                        "GEOMETRY OPTIMIZATION CYCLE   3\n"
                        "***               THE OPTIMIZATION HAS CONVERGED     ***\n"
                        "HURRAY\n"
                        "****ORCA TERMINATED NORMALLY****\n",
                        encoding="utf-8",
                    )
                    out_res.append(runner.JobResult(ok=True, input=str(inp), output=str(out), label=label))
            elif inp.stem.endswith("_nmr"):
                # Minimal valid GIAO shielding table for solute atoms
                rows = ["CHEMICAL SHIELDING SUMMARY (ppm)", "Nucleus  Element    Isotropic     Anisotropy", "-------  -------  ------------   ------------"]
                for idx, a in enumerate(m.GetAtoms()):
                    rows.append(f"  {idx:3d}      {a.GetSymbol():2s}       28.000         1.000")
                rows.append("****ORCA TERMINATED NORMALLY****")
                out.write_text("\n".join(rows) + "\n", encoding="utf-8")
                out_res.append(runner.JobResult(ok=True, input=str(inp), output=str(out), label=label))
        return out_res

    monkeypatch.setattr(runner, "run_many", _fake_run_many)
    failures: list[str] = []
    res = microsolv.run(cfg, specs, {"dmso": []}, lambda _s: {"H": 31.8}, failures=failures)
    assert res is not None
    assert call_counts["opt"] == 2  # Attempt 0 + Continuation 1
    assert failures == [], f"self-healed cluster must not report failure: {failures}"


def test_m2_optional_sections_hash_when_non_default_and_legacy_verify_works(tmp_path: Path):
    """M2: default sha stays 6fb99591d8ba; non-default nmr/uvvis/ensemble/strain change sha; legacy manifests verify."""
    d = params.defaults()
    assert provenance.config_sha(d) == "6fb99591d8ba"
    for sec, key, val in [
        ("strain", "enabled", True),
        ("nmr", "enabled", True),
        ("nmr", "nuclei", "H,C"),
        ("uvvis", "enabled", True),
        ("ensemble", "enabled", True),
    ]:
        c2 = copy.deepcopy(d)
        c2[sec][key] = val
        assert provenance.config_sha(c2) != "6fb99591d8ba", f"{sec}.{key} should affect config_sha"

    # Hardware-only ensemble.goat_nprocs and post-processing export remain hash-neutral
    c_neutral = copy.deepcopy(d)
    c_neutral["ensemble"]["goat_nprocs"] = 2
    c_neutral["export"]["charges"] = True
    assert provenance.config_sha(c_neutral) == "6fb99591d8ba"

    # Legacy v1.2.0 manifest where `nmr` was in config_sha_excludes.sections still verifies cleanly!
    cfg = _base_cfg(tmp_path, smiles="Nc1ccccc1")
    cfg["molecules"]["definitions"] = {"ANIL": "Nc1ccccc1"}
    cfg["nmr"]["enabled"] = True
    work = Path(cfg["execution"]["work_dir"])
    (work / "ANIL" / "water").mkdir(parents=True)
    (work / "ANIL" / "water" / "ANIL_water_sp.out").write_text(FIXTURE_SP.read_text(), encoding="utf-8")
    man_path = provenance.write(cfg)
    man = json.loads(man_path.read_text())
    # Simulate a legacy v1.2.0 manifest that excluded nmr from config_sha
    legacy_excl = ("render", "figures", "ensemble", "uvvis", "nmr", "strain", "export")
    man["config_sha_excludes"]["sections"] = list(legacy_excl)
    man["config_sha"] = provenance.config_sha(cfg, excluded_sections=legacy_excl)
    man_path.write_text(json.dumps(man, indent=2))
    v = provenance.verify(cfg)
    assert not v["config_changed"]
    assert provenance.verify_report(cfg) == 0
