"""The saddle-point escape: mode parsing, the displacement, the strategy table and the retry loop.

The retry loop is the part of dftfig that turns "this geometry is a saddle point" into a
minimum, and it used to be exercised only by real ORCA runs. These tests drive it with
scripted outputs: a fake `run_many` writes the .out/.xyz a job would have written, with the
frequencies the scenario calls for, so every branch can be reached in milliseconds - the
restart that works, the one that lands on a worse structure, the mode too small to follow,
and the output that has no NORMAL MODES block.
"""
from __future__ import annotations

import csv
from types import SimpleNamespace

import numpy as np
import pytest

from dftfig import __main__ as pipeline
from dftfig import orca_io, parsers, refine, runner

SYMBOLS = ["O", "H", "H"]
START = np.array([[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]])


# ----------------------------------------------------------------------------- helpers
def orca_freq_output(freqs, with_modes=True, natoms=3):
    """The parts of an ORCA frequency output the parsers read."""
    n = 3 * natoms
    freqs = list(freqs) + [0.0] * (n - len(freqs))
    lines = ["-----------------------", "VIBRATIONAL FREQUENCIES", "-----------------------", ""]
    lines += [f"{i:6d}:{f:>14.2f} cm**-1" for i, f in enumerate(freqs)]
    lines += ["", "------------", "NORMAL MODES", "------------", ""]
    if with_modes:
        rng = np.random.default_rng(7)
        mat = rng.normal(size=(n, n))
        for start in range(0, n, 6):
            cols = list(range(start, min(start + 6, n)))
            lines.append("      " + "".join(f"{c:>12d}" for c in cols))
            for r in range(n):
                lines.append(f"{r:>6d}" + "".join(f"{mat[r, c]:>12.6f}" for c in cols))
            lines.append("")
    lines += ["-----------", "IR SPECTRUM", "-----------", "",
              "                     ****ORCA TERMINATED NORMALLY****"]
    return "\n".join(lines) + "\n"


# ------------------------------------------------------------------------ mode parsing
def test_the_normal_mode_matrix_is_read_across_column_blocks(tmp_path):
    out = tmp_path / "x.out"
    out.write_text(orca_freq_output([-300.0, 120.0]))
    mat = refine.normal_modes(out)
    assert mat.shape == (9, 9)                    # 3N rows and columns, in blocks of six
    assert np.all(np.isfinite(mat)) and np.any(mat != 0)


def test_no_normal_modes_block_gives_none(tmp_path):
    out = tmp_path / "x.out"
    out.write_text("FINAL SINGLE POINT ENERGY -76.4\n")
    assert refine.normal_modes(out) is None


def test_imaginary_modes_come_back_worst_first_and_as_cartesian_displacements(tmp_path):
    out = tmp_path / "x.out"
    out.write_text(orca_freq_output([-12.0, -300.0, 150.0]))
    vecs = refine.imaginary_mode_vectors(out, SYMBOLS)
    assert [round(f) for f, _ in vecs] == [-300, -12]
    assert all(v.shape == (3, 3) for _, v in vecs)


def test_a_frequency_above_the_cutoff_is_not_an_imaginary_mode(tmp_path):
    out = tmp_path / "x.out"
    out.write_text(orca_freq_output([-5.0, 80.0]))
    assert refine.imaginary_mode_vectors(out, SYMBOLS) == []


def test_an_output_without_the_mode_block_yields_no_vectors(tmp_path):
    out = tmp_path / "x.out"
    out.write_text(orca_freq_output([-300.0], with_modes=False))
    assert refine.imaginary_mode_vectors(out, SYMBOLS) == []


# ------------------------------------------------------------------------- displacement
def test_the_atom_that_moves_most_moves_exactly_the_step():
    mode = np.array([[0.0, 0.0, 0.1], [0.0, 0.0, 0.4], [0.3, 0.0, 0.0]])
    moved = refine.displaced_geometry(SYMBOLS, START, mode, step_angstrom=0.30)
    shifts = np.linalg.norm(moved - START, axis=1)
    assert shifts.max() == pytest.approx(0.30)
    assert shifts.argmax() == 1


def test_the_two_signs_displace_in_opposite_directions():
    mode = np.array([[0.0, 0.0, 0.1], [0.0, 0.0, 0.4], [0.3, 0.0, 0.0]])
    plus = refine.displaced_geometry(SYMBOLS, START, mode, 0.3, +1)
    minus = refine.displaced_geometry(SYMBOLS, START, mode, 0.3, -1)
    assert np.allclose(plus - START, -(minus - START))


def test_a_zero_mode_leaves_the_geometry_alone():
    assert np.array_equal(refine.displaced_geometry(SYMBOLS, START, np.zeros((3, 3))), START)


def test_xyz_round_trip(tmp_path):
    path = refine.write_xyz(tmp_path / "g.xyz", SYMBOLS, START, "comment")
    symbols, coords = refine.read_xyz(path)
    assert symbols == SYMBOLS and np.allclose(coords, START, atol=1e-9)


# ------------------------------------------------------------------------- the strategies
def test_a_small_mode_tries_a_finer_grid_before_it_displaces_anything():
    labels = [refine.plan(-44.0, i)[0] for i in range(3)]
    assert labels == ["finer grid, tighter optimization",
                      "displaced along the imaginary mode (+)",
                      "displaced along the imaginary mode (-)"]
    assert refine.plan(-44.0, 0)[1] is False        # no displacement on the first try


def test_a_real_saddle_is_displaced_at_once_and_the_other_sign_follows():
    assert [refine.plan(-300.0, i)[2] for i in range(3)] == [+1, -1, +1]
    assert refine.plan(-300.0, 0)[1] is True


def test_the_boundary_between_a_flat_mode_and_a_saddle_is_the_threshold():
    assert refine.plan(-49.9, 0)[1] is False
    assert refine.plan(-50.0, 0)[1] is True
    assert refine.plan(-49.9, 0, small_mode_cm=40.0)[1] is True


def test_the_budget_runs_out_cleanly():
    assert refine.plan(-300.0, 3) is None and refine.plan(-44.0, 3) is None


@pytest.mark.parametrize("attempts,resolved,flat,expected", [
    ([0], True, False, "minimum confirmed"),
    ([0, 1], True, False, "minimum reached after 1 restart (s1)"),
    ([0, 1, 2], True, False, "minimum reached after 2 restarts (s2)"),
])
def test_the_summary_says_what_happened(attempts, resolved, flat, expected):
    o = refine.Outcome("X", "water", resolved=resolved, flat_mode=flat)
    for i in attempts:
        o.attempts.append(refine.Attempt(i, f"s{i}", 0, 0.0))
    assert o.summary() == expected


def test_the_summary_of_a_flat_mode_does_not_call_it_a_saddle():
    o = refine.Outcome("X", "water", flat_mode=True, best_residual_cm=28.0)
    o.attempts += [refine.Attempt(0, "a", 1, -31.0), refine.Attempt(1, "b", 1, -28.0)]
    assert "free internal rotation" in o.summary() and "-28" in o.summary()


def test_the_summary_of_a_failure_counts_the_attempts():
    o = refine.Outcome("X", "water")
    o.attempts += [refine.Attempt(0, "a", 2, -300.0), refine.Attempt(1, "b", 1, -250.0)]
    assert o.summary() == "still 1 imaginary mode(s) after 2 attempts"


# ----------------------------------------------------------------------- the retry loop
@pytest.fixture
def world(tmp_path, monkeypatch):
    """A work folder, a scripted ORCA and a record of every input that was written."""
    work = tmp_path / "runs" / "X" / "water"
    work.mkdir(parents=True)
    cfg = {"execution": {"work_dir": str(tmp_path / "runs")},
           "theory": {"saddle_step_angstrom": 0.30, "saddle_small_mode_cm": 50.0,
                      "saddle_max_attempts": 2, "run_freq": True,
                      "imaginary_cutoff": -10.0},
           "solvation": {"solvents": ["water"]}}
    spec = SimpleNamespace(name="X")
    state = SimpleNamespace(work=work, cfg=cfg, spec=spec, inputs=[], script={}, with_modes=True)

    def start(freqs, with_modes=True):
        refine.write_xyz(work / "X_water_opt.xyz", SYMBOLS, START, "original")
        (work / "X_water_opt.out").write_text(orca_freq_output(freqs, with_modes))

    def fake_write_input(cfg_, spec_, solvent, stage, geom_xyz=None, extra_keywords=None,
                         basename=None):
        state.inputs.append({"geom": geom_xyz, "keywords": list(extra_keywords or []),
                             "basename": basename})
        inp = work / f"{basename}.inp"
        inp.write_text("! fake\n")
        return inp

    def fake_run_many(cfg_, jobs):
        for inp, _label in jobs:
            base = inp.stem                                   # X_water_opt_r1
            tag = base.rsplit("_", 1)[-1]
            freqs = state.script[tag]
            geom = work / state.inputs[-1]["geom"]
            (work / f"{base}.xyz").write_text(geom.read_text())
            (work / f"{base}.out").write_text(orca_freq_output(freqs))
        return []

    monkeypatch.setattr(orca_io, "write_input", fake_write_input)
    monkeypatch.setattr(runner, "run_many", fake_run_many)
    state.start = start
    return state


def _outcome():
    return refine.Outcome(name="X", solvent="water")


def _retry(world, imag_first, script, max_attempts=2):
    world.script = script
    out = world.work / "X_water_opt.out"
    outcome = _outcome()
    outcome.attempts.append(refine.Attempt(0, "as optimized", 1, imag_first))
    return pipeline._retry_until_minimum(world.cfg, world.spec, "water", outcome,
                                         max_attempts, -10.0), out


def test_a_real_saddle_is_displaced_and_the_minimum_becomes_the_canonical_output(world):
    world.start([-300.0, 120.0])
    outcome, out = _retry(world, -300.0, {"r1": [120.0, 400.0]})
    assert outcome.resolved and outcome.n_restarts == 1
    assert outcome.summary() == ("minimum reached after 1 restart "
                                 "(displaced along the imaginary mode (+))")
    assert parsers.imaginary_modes(out) == []                       # promoted
    assert parsers.imaginary_modes(world.work / "X_water_opt_saddle.out") == [-300.0]
    start = refine.read_xyz(world.work / "X_water_opt_r1_start.xyz")[1]
    assert np.linalg.norm(start - START, axis=1).max() == pytest.approx(0.30, abs=1e-6)
    assert world.inputs[0]["keywords"] == ["TightOpt"]


def test_the_other_sign_is_tried_when_the_first_falls_back_into_the_saddle(world):
    world.start([-300.0, 120.0])
    outcome, _ = _retry(world, -300.0, {"r1": [-250.0, 120.0], "r2": [120.0, 400.0]})
    assert outcome.resolved and outcome.n_restarts == 2
    labels = [a.strategy for a in outcome.attempts]
    assert labels[1].endswith("(+)") and labels[2].endswith("(-)")


def test_a_small_mode_gets_a_finer_grid_first_then_a_displacement(world):
    """Caffeine's history in the case study: -44, -41 after the finer grid, gone after a push."""
    world.start([-44.0, 90.0])
    outcome, _ = _retry(world, -44.0, {"r1": [-41.0, 90.0], "r2": [90.0, 300.0]})
    assert [a.strategy for a in outcome.attempts] == [
        "as optimized", "finer grid, tighter optimization",
        "displaced along the imaginary mode (+)"]
    assert outcome.resolved
    assert world.inputs[0]["keywords"] == ["DefGrid3", "TightOpt", "TightSCF"]
    first_start = refine.read_xyz(world.work / "X_water_opt_r1_start.xyz")[1]
    assert np.allclose(first_start, START, atol=1e-8)               # nothing displaced yet


def test_the_best_attempt_is_promoted_not_the_last_one(world):
    """Toluene: -31 -> -28 -> -53 cm-1. Shipping the last geometry would ship the worst."""
    world.start([-31.0, 90.0])
    outcome, out = _retry(world, -31.0, {"r1": [-28.0, 90.0], "r2": [-53.0, 90.0]})
    assert not outcome.resolved and outcome.flat_mode
    assert outcome.best_residual_cm == pytest.approx(28.0)
    assert parsers.imaginary_modes(out) == [-28.0]


def test_a_residual_mode_below_the_threshold_is_flagged_flat_not_a_saddle(world):
    world.start([-35.0, 90.0])
    outcome, _ = _retry(world, -35.0, {"r1": [-33.0, 90.0], "r2": [-32.0, 90.0]})
    assert outcome.flat_mode and not outcome.resolved


def test_a_real_saddle_that_never_resolves_is_not_called_flat(world):
    world.start([-300.0, 90.0])
    outcome, _ = _retry(world, -300.0, {"r1": [-280.0, 90.0], "r2": [-270.0, 90.0]})
    assert not outcome.flat_mode and not outcome.resolved
    assert outcome.best_residual_cm == pytest.approx(270.0)


def test_a_missing_mode_block_falls_back_to_a_finer_grid(world):
    world.start([-300.0, 90.0], with_modes=False)
    outcome, _ = _retry(world, -300.0, {"r1": [90.0, 400.0]})
    assert outcome.resolved
    assert world.inputs[0]["keywords"] == ["DefGrid3", "TightOpt", "TightSCF"]
    start = refine.read_xyz(world.work / "X_water_opt_r1_start.xyz")[1]
    assert np.allclose(start, START, atol=1e-8)


def test_the_original_saddle_files_are_kept_once_and_never_overwritten(world):
    world.start([-300.0, 120.0])
    _retry(world, -300.0, {"r1": [120.0, 400.0]})
    kept = (world.work / "X_water_opt_saddle.out").read_text()
    (world.work / "X_water_opt_r9.out").write_text(orca_freq_output([500.0]))
    pipeline._promote(world.work, "X", "water", "r9")
    assert (world.work / "X_water_opt_saddle.out").read_text() == kept


def test_with_a_zero_budget_nothing_is_run_and_the_saddle_is_reported(world):
    world.start([-300.0, 120.0])
    world.cfg["theory"]["saddle_max_attempts"] = 0
    outcomes = pipeline._escape_saddles(world.cfg, {"X": world.spec})
    assert len(outcomes) == 1 and not outcomes[0].resolved and world.inputs == []


def test_a_molecule_that_is_already_a_minimum_costs_no_restart(world):
    world.start([120.0, 400.0])
    outcomes = pipeline._escape_saddles(world.cfg, {"X": world.spec})
    assert outcomes[0].resolved and outcomes[0].n_restarts == 0 and world.inputs == []


def test_the_restart_history_is_written_as_a_table(world):
    world.start([-300.0, 120.0])
    outcome, _ = _retry(world, -300.0, {"r1": [120.0, 400.0]})
    outcome.resolved = True
    pipeline._record_saddle_outcomes(world.cfg, [outcome])
    rows = list(csv.DictReader((world.work.parents[1] / "saddle_history.csv").open()))
    assert [r["attempt"] for r in rows] == ["0", "1"]
    assert rows[1]["resolved"] == "True" and "restart" in rows[1]["summary"]
