"""Offline regression tests for Feature 3: quantitative ESP surface descriptors & sigma-holes."""
from __future__ import annotations

import math
import warnings

import numpy as np
import pandas as pd
import pytest

from dftfig import cubes, descriptors, esp_surface
from dftfig import params as P

BOHR_TO_ANG = esp_surface.BOHR_TO_ANGSTROM
ANG_TO_BOHR = 1.0 / BOHR_TO_ANG


def _make_grid(n: int = 40, half_bohr: float = 8.0):
    origin = np.array([-half_bohr, -half_bohr, -half_bohr], dtype=np.float64)
    step = (2.0 * half_bohr) / (n - 1)
    axes = np.diag([step, step, step])
    xs = np.linspace(-half_bohr, half_bohr, n)
    X, Y, Z = np.meshgrid(xs, xs, xs, indexing="ij")
    return origin, axes, X, Y, Z


def _write_pair(tmp_path, name: str, origin, axes, atom_z, atom_xyz_bohr, dens_data, esp_data):
    c_d = cubes.Cube("dens", "test", origin, dens_data.shape, axes,
                     np.array(atom_z), np.array(atom_z, dtype=float),
                     np.array(atom_xyz_bohr, dtype=np.float64), dens_data)
    c_e = cubes.Cube("esp", "test", origin, esp_data.shape, axes,
                     np.array(atom_z), np.array(atom_z, dtype=float),
                     np.array(atom_xyz_bohr, dtype=np.float64), esp_data)
    dp = tmp_path / f"{name}_eldens.cube"
    ep = tmp_path / f"{name}_esp.cube"
    cubes.write_cube(c_d, dp)
    cubes.write_cube(c_e, ep)
    return dp, ep


def test_headless_isosurface_analytic_sphere_area_and_politzer_murray(tmp_path):
    origin, axes, X, Y, Z = _make_grid(n=41, half_bohr=6.0)
    R_bohr = 3.5
    R_ang = R_bohr * BOHR_TO_ANG
    # Slater-like radial density tail rho(r) = 0.001 * exp(-1.5 * (r - R_bohr)) == 0.001 at r = R_bohr
    r = np.sqrt(X * X + Y * Y + Z * Z)
    dens = 0.001 * np.exp(-1.5 * (r - R_bohr))

    # Dipole potential V(r) = k * z (Hartree) -> on sphere of radius R:
    # Vs_max = +k*R, Vs_min = -k*R, Pi = k*R/2, sigma+^2 = sigma-^2 = (k*R)^2/12, nu = 0.25 exactly!
    k_ha_per_bohr = 0.01
    esp_dipole = k_ha_per_bohr * Z
    dp, ep = _write_pair(tmp_path, "sphere", origin, axes, [6], [[0.0, 0.0, 0.0]], dens, esp_dipole)

    g, atoms = esp_surface.analyze_cubes(dp, ep, isovalue=0.001)
    assert len(atoms) == 1
    expected_area = 4.0 * math.pi * (R_ang ** 2)
    vmax_expected = k_ha_per_bohr * R_bohr * esp_surface.HARTREE_TO_KCAL
    assert g["esp_area_total_A2"] == pytest.approx(expected_area, rel=0.025)
    assert g["esp_area_pos_A2"] == pytest.approx(expected_area / 2.0, rel=0.03)
    assert g["esp_area_neg_A2"] == pytest.approx(expected_area / 2.0, rel=0.03)
    assert g["esp_vs_max_kcal"] == pytest.approx(vmax_expected, rel=0.03)
    assert g["esp_vs_min_kcal"] == pytest.approx(-vmax_expected, rel=0.03)
    assert g["esp_pi_kcal"] == pytest.approx(vmax_expected / 2.0, rel=0.04)
    assert g["esp_nu"] == pytest.approx(0.25, abs=0.01)

    # All-positive (cation) and all-negative (anion) surfaces: no RuntimeWarning / ZeroDivisionError!
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        dp_p, ep_p = _write_pair(tmp_path, "cat", origin, axes, [6], [[0.0, 0.0, 0.0]],
                                 dens, np.full_like(dens, +0.05))
        g_pos, _ = esp_surface.analyze_cubes(dp_p, ep_p, isovalue=0.001)
        dp_n, ep_n = _write_pair(tmp_path, "ani", origin, axes, [6], [[0.0, 0.0, 0.0]],
                                 dens, np.full_like(dens, -0.05))
        g_neg, _ = esp_surface.analyze_cubes(dp_n, ep_n, isovalue=0.001)
    assert not rec
    assert g_pos["esp_area_neg_A2"] == 0.0 and np.isnan(g_pos["esp_mean_neg_kcal"]) and g_pos["esp_nu"] == 0.0
    assert g_neg["esp_area_pos_A2"] == 0.0 and np.isnan(g_neg["esp_mean_pos_kcal"]) and g_neg["esp_nu"] == 0.0


def test_halogen_and_divalent_chalcogen_sigma_holes_without_polar_h_false_positive(tmp_path):
    origin, axes, X, Y, Z = _make_grid(n=45, half_bohr=10.0)

    # 1. C-Br along +z with a nearby polar O-H at -z/+x:
    # C at (0,0,0), Br at (0,0,1.94 A), O at (0,0,-1.4 A), H at (0.95, 0, -1.4 A)
    pts_ang = np.array([
        [0.0, 0.0, 0.0],     # 0: C
        [0.0, 0.0, 1.94],    # 1: Br (monovalent halogen, bond C -> Br is +z)
        [0.0, 0.0, -1.40],   # 2: O
        [0.95, 0.0, -1.40],  # 3: polar H
    ])
    pts_bohr = pts_ang * ANG_TO_BOHR
    # Build density as sum of atom Gaussians whose 0.001 isosurface sits near each atom's VdW sphere.
    dens = np.zeros_like(X)
    radii_bohr = [1.70 * ANG_TO_BOHR, 1.85 * ANG_TO_BOHR, 1.52 * ANG_TO_BOHR, 1.10 * ANG_TO_BOHR]
    for p, r0 in zip(pts_bohr, radii_bohr):
        s2 = (r0 ** 2) / (-math.log(0.001))
        dens += np.exp(-((X - p[0]) ** 2 + (Y - p[1]) ** 2 + (Z - p[2]) ** 2) / s2)

    # Potential: positive sigma-hole on Br rear cap (+z beyond Br), negative equatorial belt around Br,
    # strong positive peak on polar H.
    bx, by, bz = pts_bohr[1]
    dx, dy, dz = X - bx, Y - by, Z - bz
    br_r = np.sqrt(dx * dx + dy * dy + dz * dz) + 1e-9
    cos_theta = dz / br_r  # +1 along C->Br extension, 0 on equatorial belt
    hx, hy, hz = pts_bohr[3]
    h_r2 = (X - hx) ** 2 + (Y - hy) ** 2 + (Z - hz) ** 2
    # Negative everywhere on Br equator (-0.02 Ha), positive +0.04 Ha on Br +z pole, +0.09 Ha near polar H
    esp = (-0.02 + 0.06 * np.clip((cos_theta - 0.5) / 0.5, 0.0, 1.0)) * np.exp(-((br_r - radii_bohr[1]) / 3.0) ** 2)
    esp += 0.09 * np.exp(-h_r2 / 2.5)

    dp, ep = _write_pair(tmp_path, "cbr", origin, axes, [6, 35, 8, 1], pts_bohr, dens, esp)
    _, atoms = esp_surface.analyze_cubes(dp, ep, isovalue=0.001)
    by_idx = {a["atom_index_0based"]: a for a in atoms}

    # Br detects positive sigma-hole (~ +0.04 Ha ~ +25 kcal/mol), NOT contaminated by polar H (+56 kcal/mol)!
    br_sh = by_idx[1]["sigma_hole_max_kcal"]
    assert np.isfinite(br_sh)
    assert 15.0 < br_sh < 35.0
    # C, O, H are not sigma-hole elements -> NaN
    assert np.isnan(by_idx[0]["sigma_hole_max_kcal"])
    assert np.isnan(by_idx[2]["sigma_hole_max_kcal"])
    assert np.isnan(by_idx[3]["sigma_hole_max_kcal"])

    # If the halogen rear cap is purely negative (no positive sigma-hole), sigma_hole_max_kcal is NaN.
    dp_neg, ep_neg = _write_pair(tmp_path, "ccl_neg", origin, axes, [6, 17, 8, 1], pts_bohr,
                                 dens, np.full_like(dens, -0.02))
    _, atoms_neg = esp_surface.analyze_cubes(dp_neg, ep_neg, isovalue=0.001)
    assert np.isnan(atoms_neg[1]["sigma_hole_max_kcal"])

    # 2. Divalent chalcogen (C1-S-C2, bent ~100 deg): test UNION over individual R_j -> S bonds!
    # S at origin; C1 at (-1.80, 0, 0) so C1->S is +x; C2 at (0, -1.80, 0) so C2->S is +y.
    # Bisector of (C1->S, C2->S) is (+1, +1, 0)/sqrt(2), angle 45 deg from +x and +y.
    # Place positive sigma-hole ONLY along the +x rear extension (cos > 0.85 with +x), and make
    # the bisector (+1,+1,0)/sqrt(2) strictly NEGATIVE! Union-over-bonds MUST detect it.
    s_pts_ang = np.array([
        [0.0, 0.0, 0.0],    # 0: S (divalent)
        [-1.80, 0.0, 0.0],  # 1: C1 (C1 -> S = +x)
        [0.0, -1.80, 0.0],  # 2: C2 (C2 -> S = +y)
    ])
    s_pts_bohr = s_pts_ang * ANG_TO_BOHR
    dens_s = np.zeros_like(X)
    for p, r0 in zip(s_pts_bohr, [1.80 * ANG_TO_BOHR, 1.70 * ANG_TO_BOHR, 1.70 * ANG_TO_BOHR]):
        s2 = (r0 ** 2) / (-math.log(0.001))
        dens_s += np.exp(-((X - p[0]) ** 2 + (Y - p[1]) ** 2 + (Z - p[2]) ** 2) / s2)

    sr = np.sqrt(X * X + Y * Y + Z * Z) + 1e-9
    cos_x = X / sr
    # Positive ONLY inside a tight cone around +x (cos_x > 0.90); negative (-0.03 Ha) everywhere else including bisector!
    esp_s = np.where(cos_x > 0.90, +0.035, -0.03)
    dp_s, ep_s = _write_pair(tmp_path, "csc", origin, axes, [16, 6, 6], s_pts_bohr, dens_s, esp_s)
    _, atoms_s = esp_surface.analyze_cubes(dp_s, ep_s, isovalue=0.001)
    s_sh = atoms_s[0]["sigma_hole_max_kcal"]
    assert np.isfinite(s_sh) and s_sh > 15.0


def test_esp_non_bracketing_isovalue_and_descriptors_integration(tmp_path):
    origin, axes, X, Y, Z = _make_grid(n=25, half_bohr=5.0)
    # All values below isovalue -> clean empty return
    dens_low = np.full_like(X, 1e-6)
    esp_flat = np.zeros_like(X)
    dp, ep = _write_pair(tmp_path, "low", origin, axes, [6], [[0.0, 0.0, 0.0]], dens_low, esp_flat)
    g_empty, a_empty = esp_surface.analyze_cubes(dp, ep, isovalue=0.001)
    assert g_empty == {} and a_empty == []

    # End-to-end descriptors.collect() + descriptors.atom_table() with property.sterics=False!
    work = tmp_path / "runs"
    cfg = P.defaults()
    cfg["molecules"]["structure_source"] = "smiles"
    cfg["molecules"]["definitions"] = {"Methane": "C"}
    cfg["solvation"]["solvents"] = ["water"]
    cfg["figures"]["reference_solvent"] = "water"
    cfg["property"]["sterics"] = False
    cfg["execution"]["work_dir"] = str(work)

    d = work / "Methane" / "water"
    d.mkdir(parents=True, exist_ok=True)
    # 5-atom minimal SP output matching cube atom count
    sp_text = (
        "Program Version 6.1.0\n"
        "CARTESIAN COORDINATES (ANGSTROEM)\n"
        "---------------------------------\n"
        "  C   0.000000  0.000000  0.000000\n"
        "  H   0.630000  0.630000  0.630000\n"
        "  H  -0.630000 -0.630000  0.630000\n"
        "  H  -0.630000  0.630000 -0.630000\n"
        "  H   0.630000 -0.630000 -0.630000\n\n"
        "ORBITAL ENERGIES\n"
        "----------------\n"
        "  NO   OCC          E(Eh)            E(eV)\n"
        "   0   2.0000      -0.400000       -10.8846\n"
        "   1   0.0000      -0.020000        -0.5442\n\n"
        "FINAL SINGLE POINT ENERGY     -40.50000000\n"
        "Magnitude (Debye)      : 0.0000\n"
        "                             ****ORCA TERMINATED NORMALLY****\n"
    )
    (d / "Methane_water_sp.out").write_text(sp_text)

    r2 = X * X + Y * Y + Z * Z
    dens = np.exp(-r2 / 3.0)
    esp = 0.02 * Z
    atom_xyz_bohr = np.array([
        [0.0, 0.0, 0.0],
        [0.63, 0.63, 0.63],
        [-0.63, -0.63, 0.63],
        [-0.63, 0.63, -0.63],
        [0.63, -0.63, -0.63],
    ]) * ANG_TO_BOHR
    c_d = cubes.Cube("d", "d", origin, dens.shape, axes, np.array([6, 1, 1, 1, 1]),
                     np.array([6., 1., 1., 1., 1.]), atom_xyz_bohr, dens)
    c_e = cubes.Cube("e", "e", origin, esp.shape, axes, np.array([6, 1, 1, 1, 1]),
                     np.array([6., 1., 1., 1., 1.]), atom_xyz_bohr, esp)
    cubes.write_cube(c_d, d / "eldens.cube")
    cubes.write_cube(c_e, d / "esp.cube")

    df = descriptors.collect(cfg)
    for col in esp_surface.GLOBAL_COLUMNS:
        assert col in df.columns
        assert pd.notna(df.iloc[0][col])

    adf = descriptors.atom_table(cfg)
    assert len(adf) == 5
    assert "esp_atom_vs_max_kcal" in adf.columns
    assert "esp_atom_vs_min_kcal" in adf.columns
    assert "sigma_hole_max_kcal" in adf.columns
    assert (work / "atom_descriptors.csv").exists()
