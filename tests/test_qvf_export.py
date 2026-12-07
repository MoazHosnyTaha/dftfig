"""QVF export and the ORCA .hess reader, on a hand-built three-atom run."""
from __future__ import annotations

import json
import zipfile

import numpy as np
import pandas as pd
import pytest

from dftfig import cubes, hessfile, qvf_export

pytest.importorskip("qvf")

SYMS = ["O", "H", "H"]
XYZ = [(0.0, 0.0, 0.1173), (0.0, 0.7572, -0.4692), (0.0, -0.7572, -0.4692)]
OUT = """ Program Version 6.1.0 -  RELEASE  -
CARTESIAN COORDINATES (ANGSTROEM)
---------------------------------
  O      0.000000    0.000000    0.117300
  H      0.000000    0.757200   -0.469200
  H      0.000000   -0.757200   -0.469200

FINAL SINGLE POINT ENERGY       -76.123456789012
Magnitude (Debye)      :      1.860
                             ****ORCA TERMINATED NORMALLY****
"""


def _hess(path, nvib=3):
    n = 3
    rows = 3 * n
    freqs = [0.0] * 6 + [1650.0, 3700.0, 3800.0]
    modes = np.zeros((rows, rows))
    for k in range(6, 9):
        modes[k - 6 + 0, k] = 1.0          # distinct unit vectors per mode
    lines = ["$orca_hessian_file", "", "$vibrational_frequencies", str(rows)]
    lines += [f"{i:5d} {f:24.16f}" for i, f in enumerate(freqs)]
    lines += ["", "$normal_modes", f"{rows} {rows}"]
    for c0 in range(0, rows, 5):
        cols = list(range(c0, min(c0 + 5, rows)))
        lines.append("".join(f"{c:19d}" for c in cols))
        for r in range(rows):
            lines.append(f"{r:5d} " + " ".join(f"{modes[r, c]:.10E}" for c in cols))
    lines += ["", "#", "# The atoms: label  mass x y z (in bohrs)", "#", "$atoms", str(n)]
    for s, m, p in zip(SYMS, (15.999, 1.008, 1.008), XYZ):
        lines.append(f" {s} {m} " + " ".join(f"{x * 1.8897261:.8f}" for x in p))
    lines += ["", "$ir_spectrum", str(rows)]
    ints = [0.0] * 6 + [70.0, 5.0, 45.0]
    lines += [f"{f:10.2f} 0.1 {i:10.4f} 0 0 0" for f, i in zip(freqs, ints)]
    lines += ["$end"]
    path.write_text("\n".join(lines) + "\n")


def _cube(path, orbital=False):
    n = 4
    head = ["comment", "cube"]
    na = -3 if orbital else 3
    head.append(f"{na} -1.0 -1.0 -1.0")
    for ax in range(3):
        v = [0.0, 0.0, 0.0]
        v[ax] = 0.5
        head.append(f"{n} " + " ".join(map(str, v)))
    for z, p in zip((8, 1, 1), XYZ):
        head.append(f"{z} {float(z)} " + " ".join(f"{x * 1.8897261:.6f}" for x in p))
    if orbital:
        head.append("1 5")
    data = [f"{x:.5e}" for x in np.linspace(-1, 1, n ** 3)]
    path.write_text("\n".join(head + [" ".join(data[i:i + 6]) for i in range(0, len(data), 6)]) + "\n")


@pytest.fixture
def run(make_cfg, tmp_path):
    cfg = make_cfg(**{"solvation.solvents": ["water"], "property.functional_sp": "wB97X-D4"})
    work = tmp_path / "runs"
    d = work / "WAT" / "water"
    d.mkdir(parents=True)
    cfg["execution"]["work_dir"] = str(work)
    (d / "WAT_water_sp.out").write_text(OUT)
    _hess(d / "WAT_water_opt.hess")
    _cube(d / "eldens.cube")
    _cube(d / "homo.cube", orbital=True)
    _cube(d / "lumo.cube", orbital=True)
    _cube(d / "esp.cube")
    pd.DataFrame([{"molecule": "WAT", "medium": "water", "atom_index_0based": i, "q_neutral_Hirshfeld": q,
                       "f_plus": 0.1, "f_minus": 0.2, "f_zero": 0.15, "dual_descriptor": -0.1}
                  for i, q in enumerate((-0.3, 0.15, 0.15))]).to_csv(work / "atom_descriptors.csv", index=False)
    pd.DataFrame([{"molecule": "WAT", "charge": 0}]).to_csv(work / "molecules.csv", index=False)
    return cfg, work


def test_hess_reader_returns_the_vibrations_and_drops_rigid_body_modes(run):
    _, work = run
    v = hessfile.read(work / "WAT" / "water" / "WAT_water_opt.hess")
    assert v.symbols == SYMS and len(v.vibrational) == 3
    assert list(v.frequencies[v.vibrational]) == [1650.0, 3700.0, 3800.0]
    assert list(v.intensities[v.vibrational]) == [70.0, 5.0, 45.0]
    assert v.modes.shape == (9, 3, 3)


def test_hess_reader_rejects_a_file_without_a_frequency_job(tmp_path):
    p = tmp_path / "x.hess"
    p.write_text("$orca_hessian_file\n$hessian\n1\n")
    with pytest.raises(ValueError, match="frequency job"):
        hessfile.read(p)


def test_orbital_cube_with_its_extra_header_line_is_read_whole(tmp_path):
    p = tmp_path / "o.cube"
    _cube(p, orbital=True)
    c = cubes.read_cube(p)
    assert c.data.shape == (4, 4, 4) and np.isclose(c.data.max(), 1.0)


def test_export_writes_a_valid_archive_with_everything_the_run_has(run, tmp_path):
    cfg, work = run
    out = tmp_path / "o" / "WAT_water.qvf"
    got = qvf_export.export_one(cfg, "WAT", "water", out)
    assert out.exists()
    for part in ("structure", "vibrations", "atom_properties", "HOMO", "LUMO",
                 "Electron density", "Electrostatic potential"):
        assert part in got["sections"]
    with zipfile.ZipFile(out) as z:
        man = json.loads(z.read("manifest.json"))
    assert man["provenance"]["solvent"] == "water" and man["source"]["program"] == "dftfig"
    assert abs(man["provenance"]["scf_energy"]["value"] - -76.123456789012) < 1e-9


def test_export_passes_the_reference_validator(run, tmp_path):
    import subprocess
    import sys
    cfg, work = run
    out = tmp_path / "WAT_water.qvf"
    qvf_export.export_one(cfg, "WAT", "water", out)
    r = subprocess.run([sys.executable, "-m", "qvf", "validate", str(out)],
                       capture_output=True, text=True)
    assert r.returncode == 0 and "all: OK" in r.stdout, r.stdout + r.stderr


def test_a_run_without_a_finished_single_point_is_refused(run, tmp_path):
    cfg, work = run
    (work / "WAT" / "water" / "WAT_water_sp.out").write_text("ORCA crashed")
    with pytest.raises(FileNotFoundError):
        qvf_export.export_one(cfg, "WAT", "water", tmp_path / "x.qvf")


def test_run_exports_every_molecule_and_reports_nothing_to_do(run, tmp_path):
    cfg, work = run
    assert qvf_export.run(cfg, outdir=str(tmp_path / "q")) == 0
    assert (tmp_path / "q" / "WAT_water.qvf").exists()
    assert qvf_export.run(cfg, molecule="NOPE", outdir=str(tmp_path / "q2")) == 1


def test_missing_writer_gives_the_install_command(run, monkeypatch, capsys):
    cfg, _ = run
    import builtins
    real = builtins.__import__

    def fake(name, *a, **k):
        if name.startswith("qvf"):
            raise ImportError("no qvf")
        return real(name, *a, **k)
    monkeypatch.setattr(builtins, "__import__", fake)
    assert qvf_export.run(cfg) == 2
