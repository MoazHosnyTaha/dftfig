"""Quantitative Politzer-Murray ESP surface descriptors and directional sigma-hole analysis.

100% headless (pure NumPy only; no Qt or rendering dependency). Extracts the
exact native-grid electron-density isosurface (default rho = 0.001 a.u.) by
vectorized Marching Tetrahedra (zero smoothing), trilinearly interpolates
``esp.cube`` onto every triangle centroid, and computes:

  * 12 area-weighted global Politzer-Murray surface descriptors (kcal/mol, A^2):
    ``esp_vs_max_kcal``, ``esp_vs_min_kcal``, ``esp_area_total_A2``,
    ``esp_area_pos_A2``, ``esp_area_neg_A2``, ``esp_mean_pos_kcal``,
    ``esp_mean_neg_kcal``, ``esp_pi_kcal``, ``esp_var_pos_kcal2``,
    ``esp_var_neg_kcal2``, ``esp_var_tot_kcal2``, ``esp_nu``
  * Per-atom surface extrema via VdW-scaled nearest-atom partitioning:
    ``esp_atom_vs_max_kcal``, ``esp_atom_vs_min_kcal``
  * Directional rear-cap sigma-hole strength (``sigma_hole_max_kcal``) for
    monovalent heavy halogens (Cl, Br, I) and divalent chalcogens (S, Se),
    evaluated as the union of rear 45-degree polar caps along each covalent
    R -> X bond extension so neighboring polar hydrogens cannot cause false
    positives and equatorial lone-pair belts are excluded.

Sign convention: matches ORCA's ``orca_vpot`` and ``frontier_orbitals.py`` —
V(r) > 0 is electron-poor (electropositive / sigma-hole), V(r) < 0 is
electron-rich (electronegative / lone pair).
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from . import cubes as _cubes
from . import elements as _elements
from .parsers import HARTREE_TO_KCAL
from .radii import cov_radius, vdw_radius
from .theme import warn

BOHR_TO_ANGSTROM = 0.529177210903
SIGMA_HOLE_HALOGENS = frozenset({17, 35, 53})       # Cl, Br, I (monovalent)
SIGMA_HOLE_CHALCOGENS = frozenset({16, 34})         # S, Se (divalent)
COS_CAP_ANGLE = math.cos(math.radians(45.0))        # rear polar cap half-angle

_TETRA_VERTS = (
    (0, 5, 1, 6),
    (0, 1, 2, 6),
    (0, 2, 3, 6),
    (0, 3, 7, 6),
    (0, 7, 4, 6),
    (0, 4, 5, 6),
)
_TETRA_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
_TETRA_TRIS = {
    1: ((0, 3, 2),),
    2: ((0, 1, 4),),
    3: ((1, 4, 2), (2, 4, 3)),
    4: ((1, 2, 5),),
    5: ((0, 3, 5), (0, 5, 1)),
    6: ((0, 2, 5), (0, 5, 4)),
    7: ((3, 5, 4),),
    8: ((3, 4, 5),),
    9: ((0, 4, 5), (0, 5, 2)),
    10: ((0, 1, 5), (0, 5, 3)),
    11: ((1, 5, 2),),
    12: ((1, 3, 4), (1, 2, 3)),
    13: ((0, 4, 1),),
    14: ((0, 2, 3),),
}
_CORNER_OFFSETS = np.array(
    [
        [0, 0, 0],
        [1, 0, 0],
        [1, 1, 0],
        [0, 1, 0],
        [0, 0, 1],
        [1, 0, 1],
        [1, 1, 1],
        [0, 1, 1],
    ],
    dtype=np.float64,
)

GLOBAL_COLUMNS = (
    "esp_vs_max_kcal",
    "esp_vs_min_kcal",
    "esp_area_total_A2",
    "esp_area_pos_A2",
    "esp_area_neg_A2",
    "esp_mean_pos_kcal",
    "esp_mean_neg_kcal",
    "esp_pi_kcal",
    "esp_var_pos_kcal2",
    "esp_var_neg_kcal2",
    "esp_var_tot_kcal2",
    "esp_nu",
)


def extract_isosurface_triangles(
    dens_cube: _cubes.Cube,
    iso: float = 0.001,
) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    """Extract native-grid Marching-Tetrahedra triangles at ``dens_cube.data == iso``.

    Returns ``(centroids_ang, areas_A2, tris_ang)`` in Angstrom / A^2, or ``None``
    if the volume does not bracket ``iso``.
    """
    vol = np.asarray(dens_cube.data, dtype=np.float64)
    if vol.ndim != 3 or min(vol.shape) < 2:
        return None
    vmin = float(vol.min())
    vmax = float(vol.max())
    if not (vmin < iso <= vmax):
        return None

    c_vals = np.stack(
        [
            vol[:-1, :-1, :-1],
            vol[1:, :-1, :-1],
            vol[1:, 1:, :-1],
            vol[:-1, 1:, :-1],
            vol[:-1, :-1, 1:],
            vol[1:, :-1, 1:],
            vol[1:, 1:, 1:],
            vol[:-1, 1:, 1:],
        ],
        axis=-1,
    )
    active = (c_vals.max(axis=-1) >= iso) & (c_vals.min(axis=-1) < iso)
    if not np.any(active):
        return None

    ijk = np.argwhere(active).astype(np.float64)
    cell_v = c_vals[active]
    cell_p = ijk[:, None, :] + _CORNER_OFFSETS[None, :, :]

    tris_grid: list[np.ndarray] = []
    for tv in _TETRA_VERTS:
        tv_idx = list(tv)
        tv_val = cell_v[:, tv_idx]
        tv_pos = cell_p[:, tv_idx, :]
        mask = (
            (tv_val[:, 0] >= iso).astype(np.int32)
            | ((tv_val[:, 1] >= iso).astype(np.int32) << 1)
            | ((tv_val[:, 2] >= iso).astype(np.int32) << 2)
            | ((tv_val[:, 3] >= iso).astype(np.int32) << 3)
        )
        for case_id, tri_edges in _TETRA_TRIS.items():
            sel = mask == case_id
            if not np.any(sel):
                continue
            sv = tv_val[sel]
            sp = tv_pos[sel]
            for e0, e1, e2 in tri_edges:
                verts = []
                for ei in (e0, e1, e2):
                    a, b = _TETRA_EDGES[ei]
                    va, vb = sv[:, a], sv[:, b]
                    denom = vb - va
                    t = np.where(np.abs(denom) > 1e-14, (iso - va) / denom, 0.5)
                    t = np.clip(t, 0.0, 1.0)[:, None]
                    verts.append(sp[:, a, :] + t * (sp[:, b, :] - sp[:, a, :]))
                tris_grid.append(np.stack(verts, axis=1))

    if not tris_grid:
        return None

    mesh_grid = np.concatenate(tris_grid, axis=0)
    tris_bohr = dens_cube.origin[None, None, :] + mesh_grid @ dens_cube.axes
    tris_ang = tris_bohr * BOHR_TO_ANGSTROM

    e1 = tris_ang[:, 1, :] - tris_ang[:, 0, :]
    e2 = tris_ang[:, 2, :] - tris_ang[:, 0, :]
    areas = 0.5 * np.linalg.norm(np.cross(e1, e2), axis=1)
    keep = areas > 1e-12
    if not np.any(keep):
        return None

    tris_ang = tris_ang[keep]
    areas = areas[keep]
    centroids_ang = tris_ang.mean(axis=1)
    return centroids_ang, areas, tris_ang


def trilinear_sample_cube(cube: _cubes.Cube, pts_bohr: np.ndarray) -> np.ndarray:
    """Vectorized trilinear interpolation of ``cube.data`` at ``pts_bohr`` (shape M x 3)."""
    inv_axes = np.linalg.inv(np.asarray(cube.axes, dtype=np.float64))
    rel = (np.asarray(pts_bohr, dtype=np.float64) - np.asarray(cube.origin, dtype=np.float64)[None, :]) @ inv_axes
    d = np.asarray(cube.data, dtype=np.float64)
    nx, ny, nz = d.shape

    ix = np.clip(np.floor(rel[:, 0]).astype(np.int64), 0, max(nx - 2, 0))
    iy = np.clip(np.floor(rel[:, 1]).astype(np.int64), 0, max(ny - 2, 0))
    iz = np.clip(np.floor(rel[:, 2]).astype(np.int64), 0, max(nz - 2, 0))
    fx = np.clip(rel[:, 0] - ix, 0.0, 1.0)
    fy = np.clip(rel[:, 1] - iy, 0.0, 1.0)
    fz = np.clip(rel[:, 2] - iz, 0.0, 1.0)

    ix1 = np.minimum(ix + 1, nx - 1)
    iy1 = np.minimum(iy + 1, ny - 1)
    iz1 = np.minimum(iz + 1, nz - 1)

    c00 = d[ix, iy, iz] * (1.0 - fx) + d[ix1, iy, iz] * fx
    c01 = d[ix, iy, iz1] * (1.0 - fx) + d[ix1, iy, iz1] * fx
    c10 = d[ix, iy1, iz] * (1.0 - fx) + d[ix1, iy1, iz] * fx
    c11 = d[ix, iy1, iz1] * (1.0 - fx) + d[ix1, iy1, iz1] * fx
    c0 = c00 * (1.0 - fy) + c10 * fy
    c1 = c01 * (1.0 - fy) + c11 * fy
    return c0 * (1.0 - fz) + c1 * fz


def _symbol_for_z(z: int) -> str:
    if 0 < z < len(_elements.SYMBOL):
        return _elements.SYMBOL[z]
    return "X"


def _bond_neighbors(
    atom_z: np.ndarray,
    atom_xyz_ang: np.ndarray,
    syms: list[str],
    mol=None,
) -> list[list[int]]:
    n = len(atom_z)
    if mol is not None and mol.GetNumAtoms() == n:
        mol_z = [a.GetAtomicNum() for a in mol.GetAtoms()]
        if mol_z == [int(z) for z in atom_z]:
            return [[nb.GetIdx() for nb in mol.GetAtomWithIdx(i).GetNeighbors()] for i in range(n)]
    nbrs: list[list[int]] = [[] for _ in range(n)]
    r_cov = [cov_radius(s) for s in syms]
    for i in range(n):
        for j in range(i + 1, n):
            dist = float(np.linalg.norm(atom_xyz_ang[i] - atom_xyz_ang[j]))
            if 0.35 < dist <= 1.25 * (r_cov[i] + r_cov[j]):
                nbrs[i].append(j)
                nbrs[j].append(i)
    return nbrs


def _assign_nearest_atoms(
    centroids_ang: np.ndarray,
    atom_xyz_ang: np.ndarray,
    vdw: np.ndarray,
    chunk_size: int = 8192,
) -> np.ndarray:
    """Assign each surface centroid to the atom minimizing ``||p - r_a|| / R_vdW(a)``."""
    m = len(centroids_ang)
    owner = np.empty(m, dtype=np.int64)
    inv_vdw2 = 1.0 / np.maximum(vdw, 0.5) ** 2
    for start in range(0, m, chunk_size):
        end = min(start + chunk_size, m)
        diff = centroids_ang[start:end, None, :] - atom_xyz_ang[None, :, :]
        scaled_d2 = np.sum(diff * diff, axis=-1) * inv_vdw2[None, :]
        owner[start:end] = np.argmin(scaled_d2, axis=1)
    return owner


def analyze_cubes(
    dens_path: str | Path,
    esp_path: str | Path,
    *,
    isovalue: float = 0.001,
    mol=None,
) -> tuple[dict[str, float], list[dict]]:
    """Compute global Politzer-Murray descriptors and per-atom ESP / sigma-hole stats.

    Returns ``(global_dict, per_atom_list)``. Returns ``({}, [])`` with a warning
    if files are missing or the density grid does not bracket ``isovalue``.
    """
    dp, ep = Path(dens_path), Path(esp_path)
    if not (dp.exists() and ep.exists()):
        return {}, []
    dens = _cubes.read_cube(dp)
    esp = _cubes.read_cube(ep)

    extracted = extract_isosurface_triangles(dens, float(isovalue))
    if extracted is None:
        warn(f"{dp.parent.name}: density cube {dp.name} does not bracket isovalue "
             f"{isovalue:g} a.u. (range {float(dens.data.min()):.5g}..{float(dens.data.max()):.5g}) "
             "- quantitative ESP surface descriptors skipped")
        return {}, []

    centroids_ang, areas, _tris_ang = extracted
    centroids_bohr = centroids_ang / BOHR_TO_ANGSTROM
    vals_kcal = trilinear_sample_cube(esp, centroids_bohr) * HARTREE_TO_KCAL

    nan = float("nan")
    area_tot = float(areas.sum())
    if area_tot <= 0.0:
        return {}, []

    v_mean = float(np.sum(areas * vals_kcal) / area_tot)
    pi_kcal = float(np.sum(areas * np.abs(vals_kcal - v_mean)) / area_tot)

    pos = vals_kcal > 0.0
    neg = vals_kcal < 0.0
    area_pos = float(areas[pos].sum()) if np.any(pos) else 0.0
    area_neg = float(areas[neg].sum()) if np.any(neg) else 0.0

    if area_pos > 0.0:
        mean_pos = float(np.sum(areas[pos] * vals_kcal[pos]) / area_pos)
        var_pos = float(np.sum(areas[pos] * (vals_kcal[pos] - mean_pos) ** 2) / area_pos)
    else:
        mean_pos = nan
        var_pos = nan

    if area_neg > 0.0:
        mean_neg = float(np.sum(areas[neg] * vals_kcal[neg]) / area_neg)
        var_neg = float(np.sum(areas[neg] * (vals_kcal[neg] - mean_neg) ** 2) / area_neg)
    else:
        mean_neg = nan
        var_neg = nan

    vp_eff = 0.0 if np.isnan(var_pos) else var_pos
    vn_eff = 0.0 if np.isnan(var_neg) else var_neg
    var_tot = vp_eff + vn_eff
    nu = (
        float((var_pos * var_neg) / (var_tot * var_tot))
        if (not np.isnan(var_pos) and not np.isnan(var_neg) and var_tot > 1e-12)
        else 0.0
    )

    global_desc: dict[str, float] = {
        "esp_vs_max_kcal": float(vals_kcal.max()),
        "esp_vs_min_kcal": float(vals_kcal.min()),
        "esp_area_total_A2": area_tot,
        "esp_area_pos_A2": area_pos,
        "esp_area_neg_A2": area_neg,
        "esp_mean_pos_kcal": mean_pos,
        "esp_mean_neg_kcal": mean_neg,
        "esp_pi_kcal": pi_kcal,
        "esp_var_pos_kcal2": var_pos,
        "esp_var_neg_kcal2": var_neg,
        "esp_var_tot_kcal2": var_tot,
        "esp_nu": nu,
    }

    # --- per-atom partitioning & directional sigma-hole detection ----------------------
    atom_z = np.asarray(dens.atom_z, dtype=np.int64)
    atom_xyz_ang = np.asarray(dens.atom_xyz, dtype=np.float64) * BOHR_TO_ANGSTROM
    n_atoms = len(atom_z)
    if n_atoms == 0:
        return global_desc, []

    syms = [_symbol_for_z(int(z)) for z in atom_z]
    vdw = np.array([vdw_radius(s) for s in syms], dtype=np.float64)
    owner = _assign_nearest_atoms(centroids_ang, atom_xyz_ang, vdw)
    nbrs = _bond_neighbors(atom_z, atom_xyz_ang, syms, mol=mol)

    per_atom: list[dict] = []
    for i in range(n_atoms):
        z = int(atom_z[i])
        mask = owner == i
        if np.any(mask):
            vi = vals_kcal[mask]
            amax = float(vi.max())
            amin = float(vi.min())
        else:
            amax = nan
            amin = nan

        sigma_hole = nan
        eligible_hal = (z in SIGMA_HOLE_HALOGENS and len(nbrs[i]) == 1)
        eligible_chal = (z in SIGMA_HOLE_CHALCOGENS and len(nbrs[i]) == 2)
        if (eligible_hal or eligible_chal) and np.any(mask):
            rel = centroids_ang[mask] - atom_xyz_ang[i][None, :]
            rnorm = np.linalg.norm(rel, axis=1, keepdims=True)
            vhat = rel / np.maximum(rnorm, 1e-12)
            # Union of rear 45-degree polar caps along each individual covalent bond R_j -> X
            # (for divalent chalcogens R1-S-R2, both sigma* axes get their own polar cap).
            in_cap = np.zeros(len(rel), dtype=bool)
            for nb_idx in nbrs[i]:
                bvec = atom_xyz_ang[i] - atom_xyz_ang[nb_idx]
                bnorm = float(np.linalg.norm(bvec))
                if bnorm < 1e-6:
                    continue
                uhat = bvec / bnorm
                in_cap |= (vhat @ uhat) >= COS_CAP_ANGLE
            if np.any(in_cap):
                cap_max = float(vals_kcal[mask][in_cap].max())
                if cap_max > 0.0:
                    sigma_hole = cap_max

        per_atom.append({
            "atom_index_0based": i,
            "atom_index_1based": i + 1,
            "element": syms[i],
            "esp_atom_vs_max_kcal": amax,
            "esp_atom_vs_min_kcal": amin,
            "sigma_hole_max_kcal": sigma_hole,
        })

    return global_desc, per_atom
