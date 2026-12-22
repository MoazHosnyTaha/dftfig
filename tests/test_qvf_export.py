"""QVF export and the ORCA .hess reader, on a hand-built three-atom run."""
from __future__ import annotations

import json
import zipfile

import numpy as np
import pandas as pd
import pytest

from dftfig import cubes, qvf_export

pytest.importorskip("qvf")

from hess_helper import XYZ, _hess  # noqa: E402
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


def test_open_shell_gas_phase_and_composite_geometry_level_export(make_cfg, tmp_path):
    import subprocess
    import sys

    out_uks = """ Program Version 6.1.0 -  RELEASE  -
CARTESIAN COORDINATES (ANGSTROEM)
---------------------------------
  O      0.000000    0.000000    0.117300
  H      0.000000    0.757200   -0.469200
  H      0.000000   -0.757200   -0.469200

Total Charge           Charge          ....    1
Multiplicity           Mult            ....    2
ORBITAL ENERGIES
SPIN UP ORBITALS
  NO   OCC          E(Eh)            E(eV)
   0   1.0000    -0.500000       -13.6057
   1   0.0000     0.100000         2.7211
SPIN DOWN ORBITALS
  NO   OCC          E(Eh)            E(eV)
   0   0.0000     0.120000         3.2654
FINAL SINGLE POINT ENERGY       -75.901234567890
Magnitude (Debye)      :      2.110
                             ****ORCA TERMINATED NORMALLY****
"""
    cfg = make_cfg(**{
        "theory.functional": "r2SCAN-3c",
        "theory.dispersion": "none",
        "theory.basis_opt": "def2-SVP",
        "property.functional_sp": "wB97X-D4",
        "property.basis_sp": "def2-TZVP",
        "solvation.model": "SMD",
        "solvation.solvents": ["gas"],
        "figures.reference_solvent": "gas",
    })
    work = tmp_path / "runs"
    d = work / "RAD" / "gas"
    d.mkdir(parents=True)
    cfg["execution"]["work_dir"] = str(work)
    (d / "RAD_gas_sp.out").write_text(out_uks)
    _cube(d / "eldens.cube")
    _cube(d / "homo.cube", orbital=True)
    _cube(d / "lumo.cube", orbital=True)
    _cube(d / "spindens.cube")

    out = tmp_path / "RAD_gas.qvf"
    got = qvf_export.export_one(cfg, "RAD", "gas", out)
    assert "α-SOMO" in got["sections"] and "α-LUMO" in got["sections"]
    assert "Spin density" in got["sections"]
    assert "HOMO" not in got["sections"] and "LUMO" not in got["sections"]

    with zipfile.ZipFile(out) as z:
        man = json.loads(z.read("manifest.json"))
    prov = man["provenance"]
    assert prov["solvent"] == "gas" and "solvation_model" not in prov
    assert prov["geometry_level"] == "r2SCAN-3c"
    assert prov["charge"] == 1 and prov["multiplicity"] == 2
    spin_secs = [s for s in man["sections"] if s["kind"] == "volume.spin"]
    assert len(spin_secs) == 1 and spin_secs[0]["label"] == "Spin density"

    r = subprocess.run([sys.executable, "-m", "qvf", "validate", str(out)],
                       capture_output=True, text=True)
    assert r.returncode == 0 and "all: OK" in r.stdout, r.stdout + r.stderr

    # Verify geometry_level formatting across functional/dispersion combinations.
    assert qvf_export._geometry_level(make_cfg(**{
        "theory.functional": "wB97X-D4", "theory.dispersion": "none", "theory.basis_opt": "def2-SVP",
    })) == "wB97X-D4/def2-SVP"
    assert qvf_export._geometry_level(make_cfg(**{
        "theory.functional": "B3LYP", "theory.dispersion": "D3BJ", "theory.basis_opt": "def2-SVP",
    })) == "B3LYP-D3BJ/def2-SVP"
    assert qvf_export._geometry_level(make_cfg(**{
        "theory.functional": "PBE0", "theory.dispersion": "none", "theory.basis_opt": "def2-TZVP",
    })) == "PBE0/def2-TZVP"
