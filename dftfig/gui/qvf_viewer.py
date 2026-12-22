"""Interactive pure-Python / NumPy / PySide6 3D viewer for QVF (.qvf) archives."""
from __future__ import annotations

import json
import math
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets

from .themes import get_palette

BOHR_TO_ANGSTROM = 0.529177210903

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
    dtype=np.float32,
)

# Element covalent (Cordero et al. 2008) & vdW radii (Angstrom) and CPK RGB colors
_COV_RADII = {
    "H": 0.31, "HE": 0.28, "LI": 1.28, "BE": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66,
    "F": 0.57, "NE": 0.58, "NA": 1.66, "MG": 1.41, "AL": 1.21, "SI": 1.11, "P": 1.07, "S": 1.05,
    "CL": 1.02, "AR": 1.06, "K": 2.03, "CA": 1.76,
    # 3d transition metals
    "SC": 1.70, "TI": 1.60, "V": 1.53, "CR": 1.39, "MN": 1.39,
    "FE": 1.32, "CO": 1.26, "NI": 1.24, "CU": 1.32, "ZN": 1.22,
    # 4p & 5s
    "GA": 1.22, "GE": 1.20, "AS": 1.19, "SE": 1.20, "BR": 1.20, "KR": 1.16,
    "RB": 2.20, "SR": 1.95,
    # 4d transition metals
    "Y": 1.90, "ZR": 1.75, "NB": 1.64, "MO": 1.54, "TC": 1.47,
    "RU": 1.46, "RH": 1.42, "PD": 1.39, "AG": 1.45, "CD": 1.44,
    # 5p & 6s
    "IN": 1.42, "SN": 1.39, "SB": 1.39, "TE": 1.38, "I": 1.39, "XE": 1.40,
    "CS": 2.44, "BA": 2.15, "LA": 2.07,
    # 5d transition metals & 6p
    "HF": 1.75, "TA": 1.70, "W": 1.62, "RE": 1.51, "OS": 1.44,
    "IR": 1.41, "PT": 1.36, "AU": 1.36, "HG": 1.32,
    "TL": 1.45, "PB": 1.46, "BI": 1.48,
}
_VDW_RADII = {
    "H": 1.10, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "P": 1.80, "S": 1.80,
    "CL": 1.75, "BR": 1.85, "I": 1.98, "SI": 2.10, "B": 1.92, "SE": 1.90, "TE": 2.06,
    "SN": 2.17, "PB": 2.02, "BI": 2.07,
    "SC": 2.11, "TI": 2.00, "V": 2.00, "CR": 2.00, "MN": 2.00,
    "FE": 2.00, "CO": 2.00, "NI": 1.63, "CU": 1.40, "ZN": 1.39,
    "Y": 2.19, "ZR": 2.00, "NB": 2.00, "MO": 2.00, "TC": 2.00,
    "RU": 2.05, "RH": 2.00, "PD": 1.63, "AG": 1.72, "CD": 1.58,
    "LA": 2.40, "HF": 2.12, "TA": 2.17, "W": 2.10, "RE": 2.05,
    "OS": 2.00, "IR": 2.00, "PT": 1.75, "AU": 1.66, "HG": 1.55,
}
_CPK_COLORS = {
    "H": (232, 236, 242),
    "C": (86, 94, 108),
    "N": (59, 130, 246),
    "O": (239, 68, 68),
    "F": (74, 222, 128),
    "CL": (34, 197, 94),
    "BR": (161, 61, 45),
    "I": (147, 51, 234),
    "S": (234, 179, 8),
    "P": (249, 115, 22),
    "B": (244, 114, 182),
    "SI": (209, 165, 120),
    "SE": (255, 161, 0),
    "TE": (212, 122, 0),
    "SN": (102, 128, 128),
    "PB": (87, 89, 97),
    "BI": (158, 79, 181),
    # 3d transition metals
    "SC": (230, 230, 230),
    "TI": (191, 194, 199),
    "V": (166, 166, 171),
    "CR": (138, 153, 199),
    "MN": (156, 122, 199),
    "FE": (217, 119, 6),
    "CO": (240, 144, 160),
    "NI": (80, 208, 80),
    "CU": (200, 128, 51),
    "ZN": (124, 136, 168),
    # 4d transition metals
    "Y": (148, 255, 255),
    "ZR": (148, 224, 224),
    "NB": (115, 194, 201),
    "MO": (84, 181, 181),
    "TC": (59, 158, 158),
    "RU": (36, 143, 143),
    "RH": (10, 125, 140),
    "PD": (0, 105, 133),
    "AG": (192, 192, 192),
    "CD": (255, 217, 143),
    # 5d transition metals (+ La)
    "LA": (112, 212, 255),
    "HF": (77, 194, 255),
    "TA": (77, 166, 255),
    "W": (33, 148, 214),
    "RE": (38, 125, 171),
    "OS": (38, 102, 150),
    "IR": (23, 84, 135),
    "PT": (208, 208, 224),
    "AU": (255, 209, 35),
    "HG": (184, 184, 208),
}

_PROP_LABELS = {
    "hirshfeld_charge": "Hirshfeld Charge",
    "fukui_zero": "Fukui Radical (f0)",
    "fukui_plus": "Fukui Nucleophilic (f+)",
    "fukui_minus": "Fukui Electrophilic (f-)",
    "dual_descriptor": "Dual Descriptor (df)",
}


@dataclass
class VolumeGrid:
    section_id: str
    kind: str
    label: str
    origin_ang: np.ndarray          # (3,) float64
    voxel_vecs_ang: np.ndarray      # (3, 3) float64 rows
    data: np.ndarray                # (nx, ny, nz) float32


@dataclass
class SurfaceMesh:
    label: str
    tris: np.ndarray                # (M, 3, 3) float32 in Angstrom
    normals: np.ndarray             # (M, 3) float32
    colors: np.ndarray              # (M, 3) uint8 RGB
    opacity: float = 0.55
    scalar_range: tuple[float, float] | None = None
    scalar_name: str = ""


@dataclass
class QvfData:
    path: Path
    calculation: str
    program: str
    version: str
    provenance: dict
    dipole_debye: float | None
    symbols: list[str]
    atomic_numbers: list[int]
    positions_ang: np.ndarray       # (N, 3) float64
    bonds: list[tuple[int, int, float]]
    atom_properties: dict[str, np.ndarray] = field(default_factory=dict)
    frequencies: np.ndarray = field(default_factory=lambda: np.zeros((0,), dtype=np.float64))
    ir_intensities: np.ndarray = field(default_factory=lambda: np.zeros((0,), dtype=np.float64))
    modes: np.ndarray = field(default_factory=lambda: np.zeros((0, 0, 3), dtype=np.float64))
    volumes: dict[str, VolumeGrid] = field(default_factory=dict)
    section_names: list[str] = field(default_factory=list)


def _infer_bonds(symbols: list[str], pos: np.ndarray) -> list[tuple[int, int, float]]:
    n = len(symbols)
    bonds: list[tuple[int, int, float]] = []
    for i in range(n):
        ri = _COV_RADII.get(symbols[i].upper(), 0.77)
        for j in range(i + 1, n):
            rj = _COV_RADII.get(symbols[j].upper(), 0.77)
            d = float(np.linalg.norm(pos[i] - pos[j]))
            if 0.35 < d <= 1.25 * (ri + rj):
                bonds.append((i, j, 1.0))
    return bonds


def _read_tensor(zf: zipfile.ZipFile, member: dict) -> np.ndarray:
    raw = zf.read(member["path"])
    dt = np.dtype(member["dtype"]).newbyteorder("<")
    return np.frombuffer(raw, dtype=dt).reshape(tuple(member["shape"])).copy()


def load_qvf_archive(path: str | Path) -> QvfData:
    """Read a ``.qvf`` zip archive into memory without requiring the external ``qvf`` package."""
    p = Path(path)
    with zipfile.ZipFile(p, "r") as zf:
        manifest = json.loads(zf.read("manifest.json").decode("utf-8"))
        src = manifest.get("source") or {}
        prov = manifest.get("provenance") or {}
        dip_obj = manifest.get("dipole_moment") or {}
        dip_val = dip_obj.get("total_debye") if isinstance(dip_obj, dict) else None
        dipole_debye = float(dip_val) if dip_val is not None else None

        symbols: list[str] = []
        atomic_numbers: list[int] = []
        positions = np.zeros((0, 3), dtype=np.float64)
        bonds: list[tuple[int, int, float]] = []
        atom_props: dict[str, np.ndarray] = {}
        freqs = np.zeros((0,), dtype=np.float64)
        intens = np.zeros((0,), dtype=np.float64)
        modes = np.zeros((0, 0, 3), dtype=np.float64)
        volumes: dict[str, VolumeGrid] = {}
        sec_names: list[str] = []

        for sec in manifest.get("sections") or []:
            kind = str(sec.get("kind") or "")
            sec_id = str(sec.get("id") or kind)
            label = str(sec.get("label") or sec_id)
            members = sec.get("members") or {}
            sec_names.append(label if label != sec_id else kind)

            if kind == "structure" and "structure" in members:
                st = json.loads(zf.read(members["structure"]["path"]).decode("utf-8"))
                atoms = st.get("atoms") or []
                symbols = [str(a.get("symbol", "C")) for a in atoms]
                atomic_numbers = [int(a.get("atomic_number", 6)) for a in atoms]
                positions = np.array(
                    [a.get("position", [0.0, 0.0, 0.0]) for a in atoms], dtype=np.float64
                )
            elif kind == "bonds" and "bonds" in members:
                bd = json.loads(zf.read(members["bonds"]["path"]).decode("utf-8"))
                pairs = bd.get("pairs") if isinstance(bd, dict) else bd
                for entry in pairs or []:
                    bonds.append((int(entry["i"]), int(entry["j"]), float(entry.get("order", 1.0))))
            elif kind == "atom_properties":
                for role, mem in members.items():
                    if mem.get("format") == "binary":
                        atom_props[role] = _read_tensor(zf, mem).astype(np.float64)
            elif kind == "vibrations" and "metadata" in members and "displacements" in members:
                meta = json.loads(zf.read(members["metadata"]["path"]).decode("utf-8"))
                freqs = np.array(meta.get("frequencies") or [], dtype=np.float64)
                intens = np.array(meta.get("ir_intensities") or [], dtype=np.float64)
                modes = _read_tensor(zf, members["displacements"]).astype(np.float64)
            elif kind.startswith("volume.") and "grid" in members and "data" in members:
                g = json.loads(zf.read(members["grid"]["path"]).decode("utf-8"))
                arr = _read_tensor(zf, members["data"]).astype(np.float32)
                units = str(g.get("units", "bohr")).lower()
                scale = 1.0 if units.startswith("ang") else BOHR_TO_ANGSTROM
                orig = np.array(g.get("origin", [0.0, 0.0, 0.0]), dtype=np.float64) * scale
                vecs = np.array(
                    g.get("voxel_vectors", [[0.2, 0.0, 0.0], [0.0, 0.2, 0.0], [0.0, 0.0, 0.2]]),
                    dtype=np.float64,
                ) * scale
                key = f"{kind}:{label}"
                volumes[key] = VolumeGrid(
                    section_id=sec_id,
                    kind=kind,
                    label=label,
                    origin_ang=orig,
                    voxel_vecs_ang=vecs,
                    data=arr,
                )

        if not bonds and len(positions):
            bonds = _infer_bonds(symbols, positions)

    return QvfData(
        path=p,
        calculation=str(src.get("calculation") or p.stem),
        program=str(src.get("program") or "dftfig"),
        version=str(src.get("version") or ""),
        provenance=prov,
        dipole_debye=dipole_debye,
        symbols=symbols,
        atomic_numbers=atomic_numbers,
        positions_ang=positions,
        bonds=bonds,
        atom_properties=atom_props,
        frequencies=freqs,
        ir_intensities=intens,
        modes=modes,
        volumes=volumes,
        section_names=sec_names,
    )


def _rwb_colors(values: np.ndarray, vmax: float) -> np.ndarray:
    """Map scalar array in ``[-vmax, vmax]`` to Red (neg) - White (0) - Blue (pos) RGB uint8."""
    v = np.clip(values / max(vmax, 1e-8), -1.0, 1.0)
    rgb = np.empty((len(v), 3), dtype=np.float32)
    neg = v < 0.0
    t_neg = 1.0 + v[neg]  # 0 at -vmax -> 1 at 0
    rgb[neg, 0] = 225.0 + 25.0 * t_neg
    rgb[neg, 1] = 52.0 + 198.0 * t_neg
    rgb[neg, 2] = 52.0 + 198.0 * t_neg

    t_pos = 1.0 - v[~neg]  # 1 at 0 -> 0 at +vmax
    rgb[~neg, 0] = 52.0 + 198.0 * t_pos
    rgb[~neg, 1] = 108.0 + 142.0 * t_pos
    rgb[~neg, 2] = 240.0 + 10.0 * t_pos
    return np.clip(rgb, 0, 255).astype(np.uint8)


def _trilinear_sample(grid: VolumeGrid, pts_ang: np.ndarray) -> np.ndarray:
    """Evaluate a 3D volume at Cartesian points (Angstrom) by trilinear interpolation."""
    inv_axes = np.linalg.inv(grid.voxel_vecs_ang)
    rel = (pts_ang - grid.origin_ang[None, :]) @ inv_axes
    nx, ny, nz = grid.data.shape
    ix = np.clip(np.floor(rel[:, 0]).astype(np.int32), 0, max(nx - 2, 0))
    iy = np.clip(np.floor(rel[:, 1]).astype(np.int32), 0, max(ny - 2, 0))
    iz = np.clip(np.floor(rel[:, 2]).astype(np.int32), 0, max(nz - 2, 0))
    fx = np.clip(rel[:, 0] - ix, 0.0, 1.0)
    fy = np.clip(rel[:, 1] - iy, 0.0, 1.0)
    fz = np.clip(rel[:, 2] - iz, 0.0, 1.0)

    d = grid.data
    ix1 = np.minimum(ix + 1, nx - 1)
    iy1 = np.minimum(iy + 1, ny - 1)
    iz1 = np.minimum(iz + 1, nz - 1)
    c00 = d[ix, iy, iz] * (1.0 - fx) + d[ix1, iy, iz] * fx
    c01 = d[ix, iy, iz1] * (1.0 - fx) + d[ix1, iy, iz1] * fx
    c10 = d[ix, iy1, iz] * (1.0 - fx) + d[ix1, iy1, iz] * fx
    c11 = d[ix, iy1, iz1] * (1.0 - fx) + d[ix1, iy1, iz1] * fx
    c0 = c00 * (1.0 - fy) + c10 * fy
    c1 = c01 * (1.0 - fy) + c11 * fy
    return (c0 * (1.0 - fz) + c1 * fz).astype(np.float64)


def _upsample_volume_linear(arr: np.ndarray, target_max_dim: int) -> tuple[np.ndarray, np.ndarray]:
    """Separable 3D trilinear upsampling in pure NumPy; returns ``(vol, index_scale_xyz)``."""
    old_shape = arr.shape
    cur_max = max(old_shape)
    if target_max_dim <= cur_max or min(old_shape) < 2:
        return arr, np.ones(3, dtype=np.float64)

    ratio = float(target_max_dim) / float(cur_max)
    out = arr.astype(np.float32, copy=False)
    scales = np.ones(3, dtype=np.float64)
    for axis in range(3):
        old_n = old_shape[axis]
        new_n = max(old_n, int(round(old_n * ratio)))
        if new_n <= old_n:
            continue
        pos = np.linspace(0.0, float(old_n - 1), new_n, dtype=np.float32)
        i0 = np.clip(np.floor(pos).astype(np.int32), 0, old_n - 2)
        i1 = i0 + 1
        bshape = [1, 1, 1]
        bshape[axis] = new_n
        t = (pos - i0).reshape(bshape)
        out = np.take(out, i0, axis=axis) * (1.0 - t) + np.take(out, i1, axis=axis) * t
        scales[axis] = float(old_n - 1) / float(new_n - 1)
    return out, scales


def _taubin_smooth_and_normals(
    tris_ang: np.ndarray,
    n_iters: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Apply shrink-free Taubin (lambda/mu) mesh fairing and compute smooth vertex-averaged normals."""
    if len(tris_ang) == 0:
        return tris_ang, np.zeros((0, 3), dtype=np.float32)

    verts = tris_ang.reshape(-1, 3)
    quant = np.round(verts * 10000.0).astype(np.int64)
    _, uniq_idx, inv = np.unique(quant, axis=0, return_index=True, return_inverse=True)
    u_verts = verts[uniq_idx].astype(np.float64)
    faces = inv.reshape(-1, 3)
    n_u = len(u_verts)

    if n_iters > 0 and n_u > 3:
        src = np.concatenate([faces[:, 0], faces[:, 1], faces[:, 1], faces[:, 2], faces[:, 2], faces[:, 0]])
        dst = np.concatenate([faces[:, 1], faces[:, 0], faces[:, 2], faces[:, 1], faces[:, 0], faces[:, 2]])
        deg = np.bincount(src, minlength=n_u).astype(np.float64)
        has_nb = (deg > 0)[:, None]
        inv_deg = np.where(deg > 0, 1.0 / np.maximum(deg, 1.0), 0.0)[:, None]

        for _ in range(n_iters):
            for w_step in (0.50, -0.53):
                dv = u_verts[dst]
                avg = np.column_stack(
                    [
                        np.bincount(src, weights=dv[:, 0], minlength=n_u),
                        np.bincount(src, weights=dv[:, 1], minlength=n_u),
                        np.bincount(src, weights=dv[:, 2], minlength=n_u),
                    ]
                ) * inv_deg
                u_verts = u_verts + w_step * np.where(has_nb, avg - u_verts, 0.0)

    smoothed = u_verts[faces].astype(np.float32)
    e1 = smoothed[:, 1, :] - smoothed[:, 0, :]
    e2 = smoothed[:, 2, :] - smoothed[:, 0, :]
    face_n = np.cross(e1, e2).astype(np.float64)

    # Accumulate area-weighted face normals onto welded vertices for smooth Phong-like shading
    corner_idx = faces.reshape(-1)
    fn_rep = np.repeat(face_n, 3, axis=0)
    v_normals = np.column_stack(
        [
            np.bincount(corner_idx, weights=fn_rep[:, 0], minlength=n_u),
            np.bincount(corner_idx, weights=fn_rep[:, 1], minlength=n_u),
            np.bincount(corner_idx, weights=fn_rep[:, 2], minlength=n_u),
        ]
    )
    vn_len = np.linalg.norm(v_normals, axis=1, keepdims=True)
    v_normals = v_normals / np.maximum(vn_len, 1e-8)

    tri_n = v_normals[faces].mean(axis=1)
    tn_len = np.linalg.norm(tri_n, axis=1, keepdims=True)
    fn_unit = face_n / np.maximum(np.linalg.norm(face_n, axis=1, keepdims=True), 1e-8)
    tri_n = np.where(tn_len > 1e-6, tri_n / np.maximum(tn_len, 1e-8), fn_unit)
    flip = np.sum(tri_n * fn_unit, axis=1, keepdims=True) < 0.0
    tri_n = np.where(flip, -tri_n, tri_n)
    return smoothed, tri_n.astype(np.float32)


def extract_isosurface(
    grid: VolumeGrid,
    iso: float,
    color_rgb: tuple[int, int, int] = (79, 209, 197),
    *,
    color_grid: VolumeGrid | None = None,
    opacity: float = 0.55,
    smoothness: int = 75,
    max_dim: int | None = None,
) -> SurfaceMesh | None:
    """Extract an oriented Marching-Tetrahedra triangle mesh for ``grid.data == iso``."""
    arr = grid.data
    if arr.ndim != 3 or min(arr.shape) < 2:
        return None

    s = int(np.clip(smoothness, 0, 100))
    if max_dim is not None:
        eff_max_dim = max(4, int(max_dim))
    elif s <= 80:
        eff_max_dim = int(round(32 + (s / 80.0) * 32))
    else:
        eff_max_dim = int(round(64 + ((s - 80) / 20.0) * 12))

    if s > 80 and max_dim is None and max(arr.shape) < eff_max_dim:
        vol, axis_scales = _upsample_volume_linear(arr, eff_max_dim)
    else:
        stride = max(1, int(math.ceil(max(arr.shape) / float(eff_max_dim))))
        vol = arr[::stride, ::stride, ::stride]
        if min(vol.shape) < 2:
            vol = arr
            stride = 1
        axis_scales = np.full(3, float(stride), dtype=np.float64)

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

    ijk = np.argwhere(active).astype(np.float32)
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
                    t = np.where(np.abs(denom) > 1e-12, (iso - va) / denom, 0.5)
                    t = np.clip(t, 0.0, 1.0)[:, None]
                    verts.append(sp[:, a, :] + t * (sp[:, b, :] - sp[:, a, :]))
                tris_grid.append(np.stack(verts, axis=1))

    if not tris_grid:
        return None

    mesh_grid = np.concatenate(tris_grid, axis=0).astype(np.float64) * axis_scales[None, None, :]
    tris_ang = (grid.origin_ang[None, None, :] + mesh_grid @ grid.voxel_vecs_ang).astype(np.float32)

    if s > 0:
        n_iters = max(1, int(round((s / 100.0) * 14)))
        tris_ang, normals = _taubin_smooth_and_normals(tris_ang, n_iters)
    else:
        e1 = tris_ang[:, 1, :] - tris_ang[:, 0, :]
        e2 = tris_ang[:, 2, :] - tris_ang[:, 0, :]
        normals = np.cross(e1, e2)
        nlen = np.linalg.norm(normals, axis=1, keepdims=True)
        normals = (normals / np.maximum(nlen, 1e-8)).astype(np.float32)

    scalar_range: tuple[float, float] | None = None
    scalar_name = ""
    if color_grid is not None:
        centroids = tris_ang.mean(axis=1)
        vals = _trilinear_sample(color_grid, centroids)
        vmax = float(np.percentile(np.abs(vals), 98)) if len(vals) else 0.05
        vmax = max(vmax, 1e-4)
        tri_colors = _rwb_colors(vals, vmax)
        scalar_range = (-vmax, vmax)
        scalar_name = color_grid.label
    else:
        tri_colors = np.tile(np.array(color_rgb, dtype=np.uint8), (len(tris_ang), 1))

    return SurfaceMesh(
        label=grid.label,
        tris=tris_ang,
        normals=normals.astype(np.float32),
        colors=tri_colors,
        opacity=opacity,
        scalar_range=scalar_range,
        scalar_name=scalar_name,
    )


def make_3d_viewer_icon(accent_hex: str = "#4FD1C5", size: int = 20) -> QtGui.QIcon:
    """Create a crisp 3D molecular hexagon + orbital icon programmatically."""
    pm = QtGui.QPixmap(size, size)
    pm.fill(QtCore.Qt.GlobalColor.transparent)
    painter = QtGui.QPainter(pm)
    painter.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing, True)

    accent = QtGui.QColor(accent_hex)
    cx, cy = size * 0.5, size * 0.5
    rad = size * 0.35

    # Elliptical orbital rings
    pen_orb = QtGui.QPen(accent, max(1.3, size * 0.08))
    pen_orb.setColor(QtGui.QColor(accent.red(), accent.green(), accent.blue(), 175))
    painter.setPen(pen_orb)
    painter.setBrush(QtCore.Qt.BrushStyle.NoBrush)
    painter.save()
    painter.translate(cx, cy)
    painter.rotate(-28.0)
    painter.drawEllipse(QtCore.QPointF(0.0, 0.0), rad * 1.12, rad * 0.48)
    painter.rotate(68.0)
    painter.drawEllipse(QtCore.QPointF(0.0, 0.0), rad * 1.12, rad * 0.48)
    painter.restore()

    # 3D wireframe hexagon
    pts = [
        QtCore.QPointF(
            cx + rad * math.cos(math.radians(60 * k - 30)),
            cy + rad * math.sin(math.radians(60 * k - 30)),
        )
        for k in range(6)
    ]
    pen_hex = QtGui.QPen(accent, max(1.4, size * 0.085))
    painter.setPen(pen_hex)
    painter.drawPolygon(QtGui.QPolygonF(pts))

    # Central + vertex spheres
    painter.setPen(QtCore.Qt.PenStyle.NoPen)
    painter.setBrush(accent)
    r_dot = max(1.8, size * 0.11)
    for k in (0, 2, 4):
        painter.drawEllipse(pts[k], r_dot, r_dot)
    painter.setBrush(QtGui.QColor("#FBBF24"))
    painter.drawEllipse(QtCore.QPointF(cx, cy), r_dot * 1.05, r_dot * 1.05)

    painter.end()
    return QtGui.QIcon(pm)


class QvfCanvas3D(QtWidgets.QWidget):
    """Interactive PySide6 trackball 3D canvas for QVF molecules, surfaces, and modes."""

    atomPicked = QtCore.Signal(str)

    def __init__(self, theme_name: str = "dark", parent=None) -> None:
        super().__init__(parent)
        self.setMinimumSize(460, 420)
        self.setMouseTracking(True)
        self._theme = "light" if theme_name == "light" else "dark"

        self._data: QvfData | None = None
        self._center = np.zeros(3, dtype=np.float64)
        self._radius = 3.0
        self._rot = np.array(
            [
                [0.92, -0.18, 0.35],
                [0.24, 0.95, -0.18],
                [-0.30, 0.25, 0.92],
            ],
            dtype=np.float64,
        )
        # Re-orthonormalize initial camera orientation
        u, _, vt = np.linalg.svd(self._rot)
        self._rot = u @ vt
        self._zoom = 1.0
        self._pan = np.zeros(2, dtype=np.float64)

        self._rep_mode = "ball_stick"     # ball_stick | stick | spacefill
        self._color_mode = "cpk"          # cpk | <atom_property>
        self._show_labels = False
        self._meshes: list[SurfaceMesh] = []
        self._drag_meshes: list[SurfaceMesh] = []
        self._mode_idx = -1
        self._show_vectors = False
        self._vib_amp = 0.45
        self._vib_phase = 0.0
        self._selected: list[int] = []
        self._screen_atoms: list[tuple[int, float, float, float]] = []

        self._drag_btn: QtCore.Qt.MouseButton | None = None
        self._last_pos = QtCore.QPointF()
        self._press_pos = QtCore.QPointF()

    def set_theme(self, theme_name: str) -> None:
        self._theme = "light" if theme_name == "light" else "dark"
        self.update()

    def set_data(self, data: QvfData | None) -> None:
        self._data = data
        self._meshes = []
        self._drag_meshes = []
        self._mode_idx = -1
        self._vib_phase = 0.0
        self._selected = []
        if data is not None and len(data.positions_ang):
            self._center = data.positions_ang.mean(axis=0)
            rel = data.positions_ang - self._center[None, :]
            self._radius = max(float(np.linalg.norm(rel, axis=1).max()), 1.5)
        else:
            self._center = np.zeros(3, dtype=np.float64)
            self._radius = 3.0
        self.reset_camera()

    def reset_camera(self) -> None:
        rot = np.array(
            [
                [0.92, -0.18, 0.35],
                [0.24, 0.95, -0.18],
                [-0.30, 0.25, 0.92],
            ],
            dtype=np.float64,
        )
        u, _, vt = np.linalg.svd(rot)
        self._rot = u @ vt
        self._zoom = 1.0
        self._pan = np.zeros(2, dtype=np.float64)
        self.update()

    def set_representation(self, rep: str) -> None:
        self._rep_mode = rep
        self.update()

    def set_color_mode(self, mode: str) -> None:
        self._color_mode = mode
        self.update()

    def set_show_labels(self, show: bool) -> None:
        self._show_labels = show
        self.update()

    def set_meshes(
        self,
        meshes: list[SurfaceMesh],
        drag_meshes: list[SurfaceMesh] | None = None,
    ) -> None:
        self._meshes = list(meshes)
        self._drag_meshes = list(drag_meshes) if drag_meshes is not None else []
        self.update()

    def set_vibration(self, mode_idx: int, show_vectors: bool, amplitude: float) -> None:
        self._mode_idx = mode_idx
        self._show_vectors = show_vectors
        self._vib_amp = amplitude
        self.update()

    def advance_phase(self, delta: float) -> None:
        self._vib_phase = (self._vib_phase + delta) % (2.0 * math.pi)
        self.update()

    def _displaced_positions(self) -> np.ndarray:
        assert self._data is not None
        pos = self._data.positions_ang.copy()
        if (
            0 <= self._mode_idx < len(self._data.modes)
            and self._data.modes.shape[1:] == pos.shape
        ):
            pos = pos + self._vib_amp * math.sin(self._vib_phase) * self._data.modes[self._mode_idx]
        return pos

    def _project(self, pts: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
        w, h = max(self.width(), 1), max(self.height(), 1)
        scale = min(w, h) * 0.37 * self._zoom / max(self._radius, 1.0)
        rel = (pts - self._center[None, :]) @ self._rot.T
        sx = w * 0.5 + self._pan[0] + rel[:, 0] * scale
        sy = h * 0.5 + self._pan[1] - rel[:, 1] * scale
        sz = rel[:, 2]
        return np.column_stack([sx, sy]), sz, scale

    def _atom_colors_and_legend(self) -> tuple[list[QtGui.QColor], tuple[str, float, float] | None]:
        assert self._data is not None
        if self._color_mode != "cpk" and self._color_mode in self._data.atom_properties:
            vals = self._data.atom_properties[self._color_mode]
            vmax = max(float(np.max(np.abs(vals))) if len(vals) else 0.1, 1e-4)
            rgb = _rwb_colors(vals, vmax)
            cols = [QtGui.QColor(int(r), int(g), int(b)) for r, g, b in rgb]
            lbl = _PROP_LABELS.get(self._color_mode, self._color_mode)
            return cols, (lbl, -vmax, vmax)
        cols = []
        for sym in self._data.symbols:
            r, g, b = _CPK_COLORS.get(sym.upper(), (148, 163, 184))
            cols.append(QtGui.QColor(r, g, b))
        return cols, None

    def paintEvent(self, _event: QtGui.QPaintEvent) -> None:
        pal = get_palette(self._theme)
        painter = QtGui.QPainter(self)
        painter.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing, True)

        bg = QtGui.QColor("#0F141E" if self._theme == "dark" else "#F8FAFC")
        painter.fillRect(self.rect(), bg)
        painter.setPen(QtGui.QPen(QtGui.QColor(pal["border"]), 1))
        painter.drawRoundedRect(self.rect().adjusted(0, 0, -1, -1), 8, 8)

        if self._data is None or len(self._data.positions_ang) == 0:
            painter.setPen(QtGui.QColor(pal["text_muted"]))
            painter.drawText(
                self.rect().adjusted(24, 24, -24, -24),
                QtCore.Qt.AlignmentFlag.AlignCenter | QtCore.Qt.TextFlag.TextWordWrap,
                "No .qvf archive loaded yet.\n\n"
                "Click 'Export && View .qvf' above (or run ORCA first, then export) to inspect "
                "3D structures, HOMO/LUMO lobes, MEP surfaces, Fukui charges, and vibrational modes.",
            )
            painter.end()
            return

        pos = self._displaced_positions()
        pts_2d, z_vals, scale = self._project(pos)
        atom_cols, atom_legend = self._atom_colors_and_legend()

        # Build back-to-front draw queue of (depth_z, kind, payload)
        items: list[tuple[float, str, object]] = []

        # 1. Half-bonds for crisp atom occlusion
        for i, j, order in self._data.bonds:
            if i >= len(pos) or j >= len(pos):
                continue
            mid_z = 0.5 * (z_vals[i] + z_vals[j])
            items.append((float(mid_z - 0.05), "bond", (i, j, order)))

        # 2. Atoms (spheres)
        screen_atoms: list[tuple[int, float, float, float]] = []
        for i, sym in enumerate(self._data.symbols):
            su = sym.upper()
            if self._rep_mode == "spacefill":
                rad_px = _VDW_RADII.get(su, 1.7) * scale * 0.85
            elif self._rep_mode == "stick":
                rad_px = max(3.5, 0.14 * scale)
            else:
                rad_px = (0.28 if su == "H" else 0.42) * scale
            rad_px = float(np.clip(rad_px, 3.5, 95.0))
            screen_atoms.append((i, float(pts_2d[i, 0]), float(pts_2d[i, 1]), rad_px))
            items.append((float(z_vals[i]), "atom", (i, rad_px)))
        self._screen_atoms = screen_atoms

        # 3. Vibrational arrows
        if (
            self._show_vectors
            and 0 <= self._mode_idx < len(self._data.modes)
            and self._data.modes.shape[1:] == pos.shape
        ):
            tips = pos + self._data.modes[self._mode_idx] * max(1.2, self._vib_amp * 2.5)
            tips_2d, tips_z, _ = self._project(tips)
            for i in range(len(pos)):
                items.append((float(max(z_vals[i], tips_z[i]) + 0.08), "vec", (i, tips_2d[i])))

        # 4. 3D Quantum Surface triangles
        surf_legend: tuple[str, float, float] | None = None
        light_dir = np.array([0.45, 0.65, 0.61], dtype=np.float64)
        light_dir /= np.linalg.norm(light_dir)
        w, h = max(self.width(), 1), max(self.height(), 1)
        active_meshes = (
            self._drag_meshes
            if (self._drag_btn is not None and self._drag_meshes)
            else self._meshes
        )
        for mesh in active_meshes:
            if mesh.scalar_range is not None:
                surf_legend = (mesh.scalar_name, mesh.scalar_range[0], mesh.scalar_range[1])
            flat = mesh.tris.reshape(-1, 3)
            rel_tri = (flat - self._center[None, :]) @ self._rot.T
            sx = w * 0.5 + self._pan[0] + rel_tri[:, 0] * scale
            sy = h * 0.5 + self._pan[1] - rel_tri[:, 1] * scale
            sz = rel_tri[:, 2]
            tri_xy = np.round(np.column_stack([sx, sy])).astype(np.int32).reshape(-1, 3, 2)
            tri_z = sz.reshape(-1, 3).mean(axis=1)
            n_rot = mesh.normals @ self._rot.T
            lambert = np.abs(n_rot @ light_dir)
            shade = np.clip(0.36 + 0.58 * lambert, 0.25, 1.0)
            spec = (lambert ** 12) * 26.0
            rgb_all = np.clip(
                mesh.colors.astype(np.float64) * shade[:, None] + spec[:, None],
                0.0,
                255.0,
            ).astype(np.int32)
            alpha = int(np.clip(mesh.opacity * 255.0, 20, 235))
            for k in range(len(tri_xy)):
                r_c, g_c, b_c = int(rgb_all[k, 0]), int(rgb_all[k, 1]), int(rgb_all[k, 2])
                col = QtGui.QColor(r_c, g_c, b_c, alpha)
                items.append((float(tri_z[k]), "tri", (tri_xy[k], col)))

        items.sort(key=lambda it: it[0])

        bond_width = max(2.2, 0.14 * scale) if self._rep_mode == "ball_stick" else max(3.5, 0.22 * scale)
        dark_bg = self._theme == "dark"

        aa_on = True
        for _z, kind, payload in items:
            want_aa = kind != "tri"
            if want_aa != aa_on:
                painter.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing, want_aa)
                aa_on = want_aa
            if kind == "bond":
                i, j, order = payload  # type: ignore[misc]
                p1 = QtCore.QPointF(float(pts_2d[i, 0]), float(pts_2d[i, 1]))
                p2 = QtCore.QPointF(float(pts_2d[j, 0]), float(pts_2d[j, 1]))
                mid = QtCore.QPointF(0.5 * (p1.x() + p2.x()), 0.5 * (p1.y() + p2.y()))
                offsets = [QtCore.QPointF(0.0, 0.0)]
                if order >= 1.5 and self._rep_mode != "spacefill":
                    dx, dy = p2.x() - p1.x(), p2.y() - p1.y()
                    blen = max(math.hypot(dx, dy), 1e-4)
                    nx, ny = -dy / blen * (bond_width * 0.65), dx / blen * (bond_width * 0.65)
                    offsets = [QtCore.QPointF(nx, ny), QtCore.QPointF(-nx, -ny)]
                    if order >= 2.5:
                        offsets.append(QtCore.QPointF(0.0, 0.0))
                w_line = bond_width * (0.62 if len(offsets) > 1 else 1.0)
                for off in offsets:
                    for pa, pb, c in ((p1, mid, atom_cols[i]), (mid, p2, atom_cols[j])):
                        pen = QtGui.QPen(c.lighter(115) if dark_bg else c.darker(108), w_line)
                        pen.setCapStyle(QtCore.Qt.PenCapStyle.RoundCap)
                        painter.setPen(pen)
                        painter.drawLine(pa + off, pb + off)
            elif kind == "atom":
                i, rad_px = payload  # type: ignore[misc]
                cx, cy = float(pts_2d[i, 0]), float(pts_2d[i, 1])
                base = atom_cols[i]
                grad = QtGui.QRadialGradient(cx - rad_px * 0.32, cy - rad_px * 0.32, rad_px * 1.35)
                grad.setColorAt(0.0, base.lighter(155))
                grad.setColorAt(0.55, base)
                grad.setColorAt(1.0, base.darker(175))
                painter.setBrush(grad)
                if i in self._selected:
                    painter.setPen(QtGui.QPen(QtGui.QColor("#FBBF24"), 2.4))
                else:
                    painter.setPen(QtGui.QPen(base.darker(190), 0.9))
                painter.drawEllipse(QtCore.QPointF(cx, cy), rad_px, rad_px)
                if self._show_labels:
                    lbl = f"{self._data.symbols[i]}{i + 1}"
                    if self._color_mode in self._data.atom_properties:
                        lbl = f"{self._data.atom_properties[self._color_mode][i]:+.3f}"
                    painter.setPen(QtGui.QColor("#FFFFFF" if dark_bg else "#0F172A"))
                    painter.drawText(
                        QtCore.QRectF(cx - 28, cy - rad_px - 16, 56, 16),
                        QtCore.Qt.AlignmentFlag.AlignCenter,
                        lbl,
                    )
            elif kind == "vec":
                i, tip = payload  # type: ignore[misc]
                p1 = QtCore.QPointF(float(pts_2d[i, 0]), float(pts_2d[i, 1]))
                p2 = QtCore.QPointF(float(tip[0]), float(tip[1]))
                pen = QtGui.QPen(QtGui.QColor("#FBBF24"), 2.2)
                pen.setCapStyle(QtCore.Qt.PenCapStyle.RoundCap)
                painter.setPen(pen)
                painter.drawLine(p1, p2)
                painter.setBrush(QtGui.QColor("#FBBF24"))
                painter.drawEllipse(p2, 3.0, 3.0)
            elif kind == "tri":
                pts, col = payload  # type: ignore[misc]
                painter.setPen(QtCore.Qt.PenStyle.NoPen)
                painter.setBrush(col)
                painter.drawPolygon(
                    [
                        QtCore.QPoint(int(pts[0, 0]), int(pts[0, 1])),
                        QtCore.QPoint(int(pts[1, 0]), int(pts[1, 1])),
                        QtCore.QPoint(int(pts[2, 0]), int(pts[2, 1])),
                    ]
                )

        if not aa_on:
            painter.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing, True)

        # HUD overlay: title + controls hint + colorbar legend
        painter.setPen(QtGui.QColor(pal["text"]))
        hud_font = painter.font()
        hud_font.setBold(True)
        painter.setFont(hud_font)
        painter.drawText(14, 24, f"{self._data.calculation}  ({len(self._data.symbols)} atoms)")
        hud_font.setBold(False)
        hud_font.setPointSize(max(8, hud_font.pointSize() - 1))
        painter.setFont(hud_font)
        painter.setPen(QtGui.QColor(pal["text_muted"]))
        painter.drawText(14, self.height() - 12,
                         "Left-drag: rotate  |  Right-drag / Shift+drag: pan  |  Wheel: zoom  |  Click atom: inspect")

        legend = surf_legend or atom_legend
        if legend is not None:
            lname, vmin, vmax = legend
            lx, ly, lw, lh = self.width() - 190, 14, 174, 42
            painter.setPen(QtGui.QPen(QtGui.QColor(pal["border"]), 1))
            painter.setBrush(QtGui.QColor(pal["card"]))
            painter.drawRoundedRect(lx, ly, lw, lh, 6, 6)
            painter.setPen(QtGui.QColor(pal["text"]))
            painter.drawText(lx + 8, ly + 15, lname[:24])
            grad_bar = QtGui.QLinearGradient(lx + 8, 0, lx + lw - 8, 0)
            grad_bar.setColorAt(0.0, QtGui.QColor(225, 52, 52))
            grad_bar.setColorAt(0.5, QtGui.QColor(245, 245, 245))
            grad_bar.setColorAt(1.0, QtGui.QColor(52, 108, 240))
            painter.setPen(QtCore.Qt.PenStyle.NoPen)
            painter.setBrush(grad_bar)
            painter.drawRoundedRect(lx + 8, ly + 21, lw - 16, 8, 3, 3)
            painter.setPen(QtGui.QColor(pal["text_muted"]))
            painter.drawText(lx + 8, ly + 39, f"{vmin:+.2f}")
            painter.drawText(lx + lw - 46, ly + 39, f"{vmax:+.2f}")

        painter.end()

    def mousePressEvent(self, event: QtGui.QMouseEvent) -> None:
        self._drag_btn = event.button()
        self._last_pos = event.position()
        self._press_pos = event.position()

    def mouseMoveEvent(self, event: QtGui.QMouseEvent) -> None:
        if self._drag_btn is None:
            return
        pos = event.position()
        dx = float(pos.x() - self._last_pos.x())
        dy = float(pos.y() - self._last_pos.y())
        self._last_pos = pos

        if self._drag_btn == QtCore.Qt.MouseButton.LeftButton and not (
            event.modifiers() & QtCore.Qt.KeyboardModifier.ShiftModifier
        ):
            ay = dx * 0.011
            ax = dy * 0.011
            ry = np.array(
                [[math.cos(ay), 0.0, math.sin(ay)],
                 [0.0, 1.0, 0.0],
                 [-math.sin(ay), 0.0, math.cos(ay)]],
                dtype=np.float64,
            )
            rx = np.array(
                [[1.0, 0.0, 0.0],
                 [0.0, math.cos(ax), -math.sin(ax)],
                 [0.0, math.sin(ax), math.cos(ax)]],
                dtype=np.float64,
            )
            self._rot = rx @ ry @ self._rot
            u, _, vt = np.linalg.svd(self._rot)
            self._rot = u @ vt
            self.update()
        elif self._drag_btn in (
            QtCore.Qt.MouseButton.RightButton,
            QtCore.Qt.MouseButton.MiddleButton,
            QtCore.Qt.MouseButton.LeftButton,
        ):
            self._pan[0] += dx
            self._pan[1] += dy
            self.update()

    def mouseReleaseEvent(self, event: QtGui.QMouseEvent) -> None:
        moved = (event.position() - self._press_pos).manhattanLength()
        was_dragging = self._drag_btn is not None
        self._drag_btn = None
        if moved < 4.0 and event.button() == QtCore.Qt.MouseButton.LeftButton and self._data is not None:
            px, py = float(event.position().x()), float(event.position().y())
            best_idx = -1
            best_d = 1e9
            for idx, sx, sy, rad in self._screen_atoms:
                d = math.hypot(px - sx, py - sy)
                if d <= max(rad, 10.0) and d < best_d:
                    best_d = d
                    best_idx = idx
            if best_idx >= 0:
                if best_idx in self._selected:
                    self._selected.remove(best_idx)
                else:
                    self._selected = (self._selected[-1:] + [best_idx])
                self._emit_selection()
            else:
                self._selected = []
                self.atomPicked.emit("")
            self.update()
        elif was_dragging:
            self.update()

    def _emit_selection(self) -> None:
        if self._data is None or not self._selected:
            self.atomPicked.emit("")
            return
        parts = []
        for idx in self._selected:
            sym = self._data.symbols[idx]
            props = [
                f"{_PROP_LABELS.get(k, k)}={v[idx]:+.4f}"
                for k, v in self._data.atom_properties.items()
                if idx < len(v)
            ]
            line = f"Atom #{idx + 1} ({sym})" + (": " + ", ".join(props) if props else "")
            parts.append(line)
        if len(self._selected) == 2:
            i, j = self._selected
            dist = float(np.linalg.norm(self._data.positions_ang[i] - self._data.positions_ang[j]))
            parts.append(f"Distance #{i + 1}-#{j + 1}: {dist:.3f} A")
        self.atomPicked.emit("\n".join(parts))

    def wheelEvent(self, event: QtGui.QWheelEvent) -> None:
        delta = event.angleDelta().y()
        if delta != 0:
            factor = 1.12 if delta > 0 else (1.0 / 1.12)
            self._zoom = float(np.clip(self._zoom * factor, 0.25, 8.0))
            self.update()


class QvfViewerWidget(QtWidgets.QWidget):
    """Full 3D QVF Viewer tab with archive selector, surface/vibration controls, and metadata."""

    exportRequested = QtCore.Signal()

    def __init__(self, theme_name: str = "dark", parent=None) -> None:
        super().__init__(parent)
        self._theme = "light" if theme_name == "light" else "dark"
        self._data: QvfData | None = None
        self._mesh_cache: dict[tuple[str, float, float, int], list[SurfaceMesh]] = {}
        self._timer = QtCore.QTimer(self)
        self._timer.setInterval(33)
        self._timer.timeout.connect(self._on_anim_tick)

        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(10, 10, 10, 10)
        lay.setSpacing(10)

        # Toolbar
        bar = QtWidgets.QHBoxLayout()
        bar.addWidget(QtWidgets.QLabel("Archive:"))
        self._archive_combo = QtWidgets.QComboBox()
        self._archive_combo.setMinimumWidth(230)
        self._archive_combo.currentIndexChanged.connect(self._on_archive_selected)
        bar.addWidget(self._archive_combo, 1)

        self._btn_export = QtWidgets.QPushButton("Export && View .qvf")
        self._btn_export.setProperty("kind", "primary")
        self._btn_export.setIcon(make_3d_viewer_icon())
        self._btn_export.clicked.connect(self.exportRequested.emit)
        bar.addWidget(self._btn_export)

        btn_open = QtWidgets.QPushButton("Open .qvf...")
        btn_open.clicked.connect(self._pick_archive)
        bar.addWidget(btn_open)

        btn_reset = QtWidgets.QPushButton("Reset View")
        bar.addWidget(btn_reset)

        btn_snap = QtWidgets.QPushButton("Save 3D PNG...")
        btn_snap.clicked.connect(self._save_snapshot)
        bar.addWidget(btn_snap)
        lay.addLayout(bar)

        # Main splitter: 3D canvas + controls/provenance sidebar
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        split.setChildrenCollapsible(False)

        self.canvas = QvfCanvas3D(theme_name=self._theme)
        btn_reset.clicked.connect(self.canvas.reset_camera)
        self.canvas.atomPicked.connect(self._on_atom_picked)
        split.addWidget(self.canvas)

        side_card = QtWidgets.QFrame()
        side_card.setProperty("card", True)
        side_card.setMinimumWidth(300)
        side_card.setMaximumWidth(370)
        sl = QtWidgets.QVBoxLayout(side_card)
        sl.setContentsMargins(14, 12, 14, 12)
        sl.setSpacing(8)

        # Structure appearance
        sl.addWidget(self._sec_lbl("Molecular Representation"))
        self._rep_combo = QtWidgets.QComboBox()
        self._rep_combo.addItem("Ball & Stick", "ball_stick")
        self._rep_combo.addItem("Stick", "stick")
        self._rep_combo.addItem("Spacefill (vdW)", "spacefill")
        self._rep_combo.currentIndexChanged.connect(
            lambda: self.canvas.set_representation(str(self._rep_combo.currentData()))
        )
        sl.addWidget(self._rep_combo)

        self._color_combo = QtWidgets.QComboBox()
        self._color_combo.addItem("Element (CPK)", "cpk")
        self._color_combo.currentIndexChanged.connect(
            lambda: self.canvas.set_color_mode(str(self._color_combo.currentData()))
        )
        sl.addWidget(self._color_combo)

        self._labels_chk = QtWidgets.QCheckBox("Show Atom Labels / Values")
        self._labels_chk.toggled.connect(self.canvas.set_show_labels)
        sl.addWidget(self._labels_chk)

        # Quantum surfaces
        sl.addWidget(self._sec_lbl("3D Quantum Surface"))
        self._surf_combo = QtWidgets.QComboBox()
        self._surf_combo.addItem("None (Structure Only)", "none")
        self._surf_combo.currentIndexChanged.connect(self._on_surface_type_changed)
        sl.addWidget(self._surf_combo)

        iso_row = QtWidgets.QHBoxLayout()
        self._iso_lbl = QtWidgets.QLabel("Isovalue: 0.030")
        self._iso_slider = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal)
        self._iso_slider.setRange(1, 120)
        self._iso_slider.setValue(30)
        self._iso_slider.valueChanged.connect(self._on_surface_sliders)
        iso_row.addWidget(self._iso_lbl)
        iso_row.addWidget(self._iso_slider, 1)
        sl.addLayout(iso_row)

        op_row = QtWidgets.QHBoxLayout()
        self._op_lbl = QtWidgets.QLabel("Opacity: 55%")
        self._op_slider = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal)
        self._op_slider.setRange(15, 95)
        self._op_slider.setValue(55)
        self._op_slider.valueChanged.connect(self._on_surface_sliders)
        op_row.addWidget(self._op_lbl)
        op_row.addWidget(self._op_slider, 1)
        sl.addLayout(op_row)

        sm_row = QtWidgets.QHBoxLayout()
        self._smooth_lbl = QtWidgets.QLabel("Smoothness: 75%")
        self._smooth_slider = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal)
        self._smooth_slider.setRange(0, 100)
        self._smooth_slider.setValue(75)
        self._smooth_slider.setToolTip(
            "Control surface mesh resolution and volume-preserving Taubin smoothing "
            "(0% = raw grid facets, 75% = smooth recommended default, 100% = ultra-smooth upsampled mesh)."
        )
        self._smooth_slider.valueChanged.connect(self._on_surface_sliders)
        sm_row.addWidget(self._smooth_lbl)
        sm_row.addWidget(self._smooth_slider, 1)
        sl.addLayout(sm_row)

        # Vibrational modes
        sl.addWidget(self._sec_lbl("Harmonic Vibrations"))
        self._mode_combo = QtWidgets.QComboBox()
        self._mode_combo.addItem("Static Equilibrium Geometry", -1)
        self._mode_combo.currentIndexChanged.connect(self._on_mode_changed)
        sl.addWidget(self._mode_combo)

        vib_row = QtWidgets.QHBoxLayout()
        self._anim_btn = QtWidgets.QPushButton("Animate Mode")
        self._anim_btn.setCheckable(True)
        self._anim_btn.setEnabled(False)
        self._anim_btn.toggled.connect(self._on_anim_toggled)
        self._vec_chk = QtWidgets.QCheckBox("Show Vectors")
        self._vec_chk.setEnabled(False)
        self._vec_chk.toggled.connect(self._on_mode_changed)
        vib_row.addWidget(self._anim_btn)
        vib_row.addWidget(self._vec_chk)
        sl.addLayout(vib_row)

        # Archive info & picked atom box
        sl.addWidget(self._sec_lbl("Archive Provenance & Atom Inspector"))
        self._info_box = QtWidgets.QLabel("No archive loaded.")
        self._info_box.setProperty("role", "guidance")
        self._info_box.setWordWrap(True)
        self._info_box.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        sl.addWidget(self._info_box)

        self._atom_box = QtWidgets.QLabel("Click any atom on the 3D canvas to inspect charges/Fukui.")
        self._atom_box.setProperty("role", "muted")
        self._atom_box.setWordWrap(True)
        sl.addWidget(self._atom_box)

        sl.addStretch(1)
        split.addWidget(side_card)
        split.setStretchFactor(0, 1)
        lay.addWidget(split, 1)

        self.set_theme(self._theme)

    @staticmethod
    def _sec_lbl(text: str) -> QtWidgets.QLabel:
        lbl = QtWidgets.QLabel(text)
        lbl.setProperty("role", "section-title")
        return lbl

    def set_theme(self, theme_name: str) -> None:
        self._theme = "light" if theme_name == "light" else "dark"
        pal = get_palette(self._theme)
        self._btn_export.setIcon(make_3d_viewer_icon(pal["accent_text"]))
        self.canvas.set_theme(self._theme)

    def stop_animation(self) -> None:
        self._timer.stop()
        if self._anim_btn.isChecked():
            self._anim_btn.setChecked(False)

    def load_directory(self, qvf_dir: Path, select_file: Path | None = None) -> int:
        """Scan ``qvf_dir/*.qvf`` and load the first valid archive (or ``select_file``)."""
        files = sorted(qvf_dir.glob("*.qvf")) if qvf_dir.is_dir() else []
        self._archive_combo.blockSignals(True)
        self._archive_combo.clear()
        for f in files:
            self._archive_combo.addItem(f.name, str(f))
        self._archive_combo.blockSignals(False)

        if not files:
            self._set_empty("No .qvf files found yet. Click 'Export && View .qvf' after running ORCA.")
            return 0

        target_idx = 0
        if select_file is not None:
            for idx, f in enumerate(files):
                if f.resolve() == select_file.resolve():
                    target_idx = idx
                    break
        self._archive_combo.setCurrentIndex(target_idx)
        self.load_archive(files[target_idx])
        return len(files)

    def load_archive(self, path: str | Path) -> bool:
        """Load one ``.qvf`` file into the 3D viewer. Returns ``False`` on unreadable/invalid files."""
        self.stop_animation()
        p = Path(path)
        try:
            data = load_qvf_archive(p)
        except Exception as exc:
            self._set_empty(f"Could not read {p.name}: {exc}")
            return False

        self._data = data
        self._mesh_cache.clear()
        self.canvas.set_data(data)

        # Ensure external Open .qvf... archive appears in combo box
        existing = self._archive_combo.findData(str(p))
        if existing < 0:
            self._archive_combo.blockSignals(True)
            self._archive_combo.addItem(p.name, str(p))
            self._archive_combo.setCurrentIndex(self._archive_combo.count() - 1)
            self._archive_combo.blockSignals(False)

        # Populate atom coloring modes
        self._color_combo.blockSignals(True)
        self._color_combo.clear()
        self._color_combo.addItem("Element (CPK)", "cpk")
        for role in data.atom_properties:
            self._color_combo.addItem(_PROP_LABELS.get(role, role), role)
        self._color_combo.blockSignals(False)
        self.canvas.set_color_mode("cpk")

        # Populate available 3D quantum surfaces
        self._surf_combo.blockSignals(True)
        self._surf_combo.clear()
        self._surf_combo.addItem("None (Structure Only)", "none")
        dens_key = next((k for k, v in data.volumes.items() if v.kind == "volume.density"), "")
        pot_key = next((k for k, v in data.volumes.items() if v.kind == "volume.potential"), "")
        if dens_key and pot_key:
            self._surf_combo.addItem("MEP on Electron Density (V(r))", f"mep|{dens_key}|{pot_key}")
        for k, v in data.volumes.items():
            if v.kind == "volume.orbital":
                self._surf_combo.addItem(f"Orbital: {v.label} (+/- lobes)", f"orb|{k}")
            elif v.kind == "volume.spin":
                self._surf_combo.addItem(f"Spin Density: {v.label} (α/β lobes)", f"spin|{k}")
            elif v.kind == "volume.density":
                self._surf_combo.addItem(f"Surface: {v.label}", f"dens|{k}")
        # Default to HOMO/α-SOMO orbital or MEP if present
        default_surf = next(
            (i for i in range(self._surf_combo.count())
             if any(tok in self._surf_combo.itemText(i).lower() for tok in ("homo", "somo"))),
            -1,
        )
        if default_surf < 0 and self._surf_combo.count() > 1:
            default_surf = 1
        if default_surf >= 0:
            self._surf_combo.setCurrentIndex(default_surf)
        self._surf_combo.blockSignals(False)

        # Populate vibrations
        self._mode_combo.blockSignals(True)
        self._mode_combo.clear()
        self._mode_combo.addItem("Static Equilibrium Geometry", -1)
        for idx, freq in enumerate(data.frequencies):
            inten = data.ir_intensities[idx] if idx < len(data.ir_intensities) else 0.0
            self._mode_combo.addItem(f"Mode {idx + 1}: {freq:.1f} cm^-1 (IR {inten:.1f})", idx)
        self._mode_combo.blockSignals(False)
        has_modes = len(data.frequencies) > 0 and len(data.modes) == len(data.frequencies)
        self._anim_btn.setEnabled(has_modes)
        self._vec_chk.setEnabled(has_modes)
        self._vec_chk.setChecked(False)

        # Provenance summary
        prov = data.provenance
        func_p, basis_p = str(prov.get("functional", "?")), str(prov.get("basis", "?"))
        lvl = func_p if ("3c" in func_p.lower() and basis_p == func_p) else f"{func_p}/{basis_p}"
        solv_model = str(prov.get("solvation_model") or "").strip()
        solv_name = str(prov.get("solvent") or "").strip()
        if solv_name == "gas" and not solv_model:
            solv_clause = " in the gas phase"
        elif solv_model or solv_name:
            solv_clause = f" in {f'{solv_model} {solv_name}'.strip()}"
        else:
            solv_clause = ""
        lines = [
            f"Calculation: {data.calculation}",
            f"Level: {lvl}{solv_clause}",
        ]
        scf_e = prov.get("scf_energy_eh")
        if scf_e is None and isinstance(prov.get("scf_energy"), dict):
            scf_e = prov["scf_energy"].get("value")
        if scf_e is not None:
            lines.append(f"SCF Energy: {float(scf_e):.6f} Eh")
        if data.dipole_debye is not None:
            lines.append(f"Dipole: {data.dipole_debye:.3f} D")
        lines.append("Sections: " + ", ".join(data.section_names))
        self._info_box.setText("\n".join(lines))
        self._atom_box.setText("Click any atom on the 3D canvas to inspect charges/Fukui.")

        self._sync_default_isovalue()
        self._rebuild_surface()
        return True

    def _set_empty(self, msg: str) -> None:
        self.stop_animation()
        self._data = None
        self.canvas.set_data(None)
        self._info_box.setText(msg)
        self._atom_box.setText("")

    def _on_archive_selected(self, idx: int) -> None:
        if idx < 0:
            return
        path = self._archive_combo.itemData(idx)
        if path:
            self.load_archive(Path(path))

    def _pick_archive(self) -> None:
        p, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Open QVF Archive", str(Path.cwd()), "QVF Archives (*.qvf)"
        )
        if p:
            self.load_archive(Path(p))

    def _sync_default_isovalue(self) -> None:
        spec = str(self._surf_combo.currentData() or "none")
        if spec.startswith(("mep|", "dens|")):
            target = 6   # 0.006 a.u. smooth electron-density envelope
        elif spec.startswith("spin|"):
            target = 4   # 0.004 a.u. standard spin-density envelope
        elif spec.startswith("orb|"):
            target = 30  # 0.030 a.u. standard frontier-orbital lobe
        else:
            return
        self._iso_slider.blockSignals(True)
        self._iso_slider.setValue(target)
        self._iso_slider.blockSignals(False)
        self._iso_lbl.setText(f"Isovalue: {target / 1000.0:.3f}")

    def _on_surface_type_changed(self) -> None:
        self._sync_default_isovalue()
        self._rebuild_surface()

    def _on_surface_sliders(self) -> None:
        iso = self._iso_slider.value() / 1000.0
        op = self._op_slider.value()
        sm = self._smooth_slider.value()
        self._iso_lbl.setText(f"Isovalue: {iso:.3f}")
        self._op_lbl.setText(f"Opacity: {op}%")
        self._smooth_lbl.setText(f"Smoothness: {sm}%")
        self._rebuild_surface()

    def _build_meshes_for(self, spec: str, iso: float, opacity: float, smoothness: int) -> list[SurfaceMesh]:
        assert self._data is not None
        cache_key = (spec, round(iso, 4), round(opacity, 2), int(smoothness))
        if cache_key in self._mesh_cache:
            return self._mesh_cache[cache_key]

        meshes: list[SurfaceMesh] = []
        parts = spec.split("|")
        kind = parts[0]
        if kind in ("orb", "spin"):
            grid = self._data.volumes.get(parts[1])
            if grid is not None:
                pos_col = (239, 68, 68) if kind == "spin" else (56, 189, 248)
                neg_col = (59, 130, 246) if kind == "spin" else (248, 113, 113)
                m_pos = extract_isosurface(grid, iso, pos_col, opacity=opacity, smoothness=smoothness)
                neg_grid = VolumeGrid(
                    grid.section_id, grid.kind, grid.label,
                    grid.origin_ang, grid.voxel_vecs_ang, -grid.data,
                )
                m_neg = extract_isosurface(neg_grid, iso, neg_col, opacity=opacity, smoothness=smoothness)
                for m in (m_pos, m_neg):
                    if m is not None:
                        meshes.append(m)
        elif kind == "dens":
            grid = self._data.volumes.get(parts[1])
            if grid is not None:
                m = extract_isosurface(grid, iso, (79, 209, 197), opacity=opacity, smoothness=smoothness)
                if m is not None:
                    meshes.append(m)
        elif kind == "mep":
            d_grid = self._data.volumes.get(parts[1])
            p_grid = self._data.volumes.get(parts[2])
            if d_grid is not None and p_grid is not None:
                m = extract_isosurface(
                    d_grid, iso, (220, 220, 220),
                    color_grid=p_grid, opacity=opacity, smoothness=smoothness,
                )
                if m is not None:
                    meshes.append(m)

        self._mesh_cache[cache_key] = meshes
        return meshes

    def _rebuild_surface(self) -> None:
        if self._data is None:
            self.canvas.set_meshes([])
            return
        spec = str(self._surf_combo.currentData() or "none")
        if spec == "none":
            self.canvas.set_meshes([])
            return

        iso = self._iso_slider.value() / 1000.0
        opacity = self._op_slider.value() / 100.0
        smoothness = self._smooth_slider.value()
        meshes = self._build_meshes_for(spec, iso, opacity, smoothness)
        total_tris = sum(len(m.tris) for m in meshes)
        drag_meshes = (
            self._build_meshes_for(spec, iso, opacity, 20)
            if (total_tris > 4500 and smoothness > 25)
            else None
        )
        self.canvas.set_meshes(meshes, drag_meshes)

    def _on_mode_changed(self) -> None:
        idx = int(self._mode_combo.currentData() if self._mode_combo.currentData() is not None else -1)
        if idx < 0:
            self.stop_animation()
        self.canvas.set_vibration(idx, self._vec_chk.isChecked(), 0.45)

    def _on_anim_toggled(self, active: bool) -> None:
        if active:
            if int(self._mode_combo.currentData() or -1) < 0 and self._mode_combo.count() > 1:
                self._mode_combo.setCurrentIndex(1)
            self._timer.start()
        else:
            self._timer.stop()

    def _on_anim_tick(self) -> None:
        self.canvas.advance_phase(0.22)

    def _on_atom_picked(self, text: str) -> None:
        self._atom_box.setText(text or "Click any atom on the 3D canvas to inspect charges/Fukui.")

    def _save_snapshot(self) -> None:
        pm = self.canvas.grab()
        default_name = f"{self._data.calculation}_3d.png" if self._data else "qvf_3d.png"
        dst, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save 3D Snapshot", str(Path.cwd() / default_name), "PNG Images (*.png)"
        )
        if dst:
            pm.save(dst, "PNG")


__all__ = [
    "QvfCanvas3D",
    "QvfData",
    "QvfViewerWidget",
    "SurfaceMesh",
    "VolumeGrid",
    "extract_isosurface",
    "load_qvf_archive",
    "make_3d_viewer_icon",
]
