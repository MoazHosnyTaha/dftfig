"""Cube-file handling and quantum-mechanical electrostatic potential evaluation.

ORCA's %plots block writes molecular-orbital and electron-density cubes directly during
the property single point. It has no entry for the electrostatic potential, so the MEP is
built here in three steps:

  1. read the grid definition out of the electron-density cube,
  2. hand every grid point to orca_vpot, which evaluates V(r) from the SCF density,
  3. write the potentials back out as a cube sharing the density cube's grid,

so that a rendering program can paint the second onto an isosurface of the first.
"""
from __future__ import annotations

import os
import signal
import subprocess
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import molecules as _M
from .theme import ok, step, warn

BOHR_PER_ANGSTROM = 1.8897261254578281


@dataclass
class Cube:
    comment1: str
    comment2: str
    origin: np.ndarray           # (3,) in Bohr
    shape: tuple                 # (nx, ny, nz)
    axes: np.ndarray             # (3, 3) voxel vectors in Bohr
    atom_z: np.ndarray           # (natoms,)
    atom_q: np.ndarray           # (natoms,)
    atom_xyz: np.ndarray         # (natoms, 3) in Bohr
    data: np.ndarray             # (nx, ny, nz)

    @property
    def natoms(self) -> int:
        return len(self.atom_z)

    def grid_points(self) -> np.ndarray:
        """(N, 3) array of every grid point in Bohr, in cube storage order."""
        nx, ny, nz = self.shape
        i = np.arange(nx)[:, None, None]
        j = np.arange(ny)[None, :, None]
        k = np.arange(nz)[None, None, :]
        pts = (self.origin[None, None, None, :]
               + i[..., None] * self.axes[0]
               + j[..., None] * self.axes[1]
               + k[..., None] * self.axes[2])
        return pts.reshape(-1, 3)


def read_cube(path: str | Path) -> Cube:
    lines = Path(path).read_text().splitlines()
    c1, c2 = lines[0], lines[1]
    f = lines[2].split()
    natoms = int(f[0])
    origin = np.array([float(x) for x in f[1:4]])
    shape, axes = [], []
    for i in range(3):
        g = lines[3 + i].split()
        shape.append(int(g[0]))
        axes.append([float(x) for x in g[1:4]])
    az, aq, axyz = [], [], []
    for i in range(abs(natoms)):
        g = lines[6 + i].split()
        az.append(int(g[0])); aq.append(float(g[1]))
        axyz.append([float(x) for x in g[2:5]])
    # a negative atom count marks an orbital cube: one extra line (orbital count and index)
    skip = 1 if natoms < 0 else 0
    body = " ".join(lines[6 + abs(natoms) + skip:]).split()
    data = np.array(body, dtype=float).reshape(shape)
    return Cube(c1, c2, origin, tuple(shape), np.array(axes),
                np.array(az), np.array(aq), np.array(axyz), data)


def write_cube(cube: Cube, path: str | Path, comment2: str | None = None) -> Path:
    path = Path(path)
    out = [cube.comment1, comment2 if comment2 is not None else cube.comment2]
    out.append(f"{cube.natoms:5d} {cube.origin[0]:12.6f} {cube.origin[1]:12.6f} {cube.origin[2]:12.6f}")
    for i in range(3):
        out.append(f"{cube.shape[i]:5d} {cube.axes[i][0]:12.6f} {cube.axes[i][1]:12.6f} "
                   f"{cube.axes[i][2]:12.6f}")
    for z, q, p in zip(cube.atom_z, cube.atom_q, cube.atom_xyz):
        out.append(f"{int(z):5d} {q:12.6f} {p[0]:12.6f} {p[1]:12.6f} {p[2]:12.6f}")
    flat = cube.data.reshape(-1)
    chunk = []
    for i, v in enumerate(flat, 1):
        chunk.append(f"{v:13.5E}")
        if i % 6 == 0:
            out.append("".join(chunk)); chunk = []
    if chunk:
        out.append("".join(chunk))
    path.write_text("\n".join(out) + "\n")
    return path


def _esp_matches_density(dens_path: Path, esp_path: Path) -> tuple[bool, str]:
    """Validate that a cached esp.cube matches eldens.cube in mtime, grid, and geometry."""
    try:
        st_d, st_e = dens_path.stat(), esp_path.stat()
    except OSError as exc:
        return False, str(exc)
    if st_e.st_size <= 0:
        return False, "empty esp.cube"
    if st_e.st_mtime < st_d.st_mtime:
        return False, "esp.cube is older than eldens.cube"
    try:
        d = read_cube(dens_path)
        e = read_cube(esp_path)
    except Exception as exc:
        return False, f"unreadable cube ({exc})"
    if d.shape != e.shape:
        return False, f"grid shape mismatch ({e.shape} vs {d.shape})"
    if not np.allclose(d.origin, e.origin, atol=1e-4):
        return False, "grid origin mismatch"
    if not np.allclose(d.axes, e.axes, atol=1e-4):
        return False, "grid axes mismatch"
    if d.atom_z != e.atom_z or not np.allclose(d.atom_xyz, e.atom_xyz, atol=1e-3):
        return False, "molecular geometry mismatch"
    return True, ""


def _run_tracked_vpot(cmd: list[str], cwd: Path, timeout_s: float) -> tuple[int, str, str]:
    """Run ``orca_vpot`` inside runner's process-group tracker so stop_all() kills it cleanly (L8)."""
    from . import runner

    proc = subprocess.Popen(
        cmd,
        cwd=str(cwd),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        start_new_session=(os.name == "posix"),
    )
    runner._register(proc)
    try:
        out, err = proc.communicate(timeout=timeout_s)
        return int(proc.returncode or 0), out or "", err or ""
    except subprocess.TimeoutExpired:
        try:
            runner._kill_tree(proc, signal.SIGKILL)
        except Exception:
            pass
        try:
            out, err = proc.communicate(timeout=2.0)
        except Exception:
            out, err = "", ""
        return 124, out or "", (err or "") + f"\norca_vpot timed out after {timeout_s:.0f} s"
    except BaseException:
        if proc.poll() is None:
            try:
                runner._kill_tree(proc, signal.SIGTERM)
                try:
                    proc.wait(timeout=2.0)
                except subprocess.TimeoutExpired:
                    runner._kill_tree(proc, signal.SIGKILL)
            except Exception:
                pass
        raise
    finally:
        runner._unregister(proc)


def esp_cube(cfg: dict, name: str, solvent: str) -> Path | None:
    """Evaluate V(r) on the density-cube grid with orca_vpot and write esp.cube."""
    work = Path(cfg["execution"]["work_dir"]) / name / solvent
    dens = work / "eldens.cube"
    base = f"{name}_{solvent}_sp"
    gbw = work / f"{base}.gbw"
    target = work / "esp.cube"

    if not dens.exists():
        warn(f"{name}/{solvent}: {dens.name} missing - cannot build the MEP")
        return None
    if target.exists() and cfg["execution"]["resume"]:
        matches, reason = _esp_matches_density(dens, target)
        if matches:
            ok(f"{name}/{solvent}: reusing {target.name}")
            return target
        warn(f"{name}/{solvent}: cached {target.name} is stale ({reason}) - recomputing")
    if not gbw.exists():
        warn(f"{name}/{solvent}: {gbw.name} missing - cannot build the MEP")
        return None

    cube = read_cube(dens)
    pts = cube.grid_points()
    step(f"{name}/{solvent}: evaluating the electrostatic potential at {len(pts):,} grid points")

    gridfile = work / "vpot_grid.xyz"
    potfile = work / "vpot.out"
    drv = work / "vpot_driver.inp"
    orca = Path(cfg["execution"]["orca_path"])
    nproc = int(cfg["cubes"]["esp_nprocs"]) or 1
    timeout_s = max(60.0, float(cfg.get("execution", {}).get("timeout_min", 480)) * 60.0)
    vpot = orca.parent / "orca_vpot"
    vpot_mpi = orca.parent / "orca_vpot_mpi"

    def _run_serial() -> tuple[int, str, str]:
        return _run_tracked_vpot(
            [str(vpot), gbw.name, f"{base}.scfp", gridfile.name, potfile.name],
            work,
            timeout_s,
        )

    try:
        with open(gridfile, "w") as fh:
            fh.write(f"{len(pts)}\n")
            np.savetxt(fh, pts, fmt="%.8f")
        potfile.unlink(missing_ok=True)

        if nproc > 1 and vpot_mpi.exists():
            # The MPI build re-reads the SHARK basis scratch (<base>.SHARKINP.tmp), and ORCA
            # deletes that file when a job terminates normally - so this path fails for any
            # calculation that actually finished. It is kept because it works when the scratch
            # survives, but a failure here is expected rather than exceptional.
            drv.write_text(f"{nproc}\n{gbw.name}\n{base}.scfp\n{gridfile.name}\n"
                           f"{potfile.name}\n")
            _rc, stdout, stderr = _run_tracked_vpot([str(vpot), drv.name], work, timeout_s)
            drv.unlink(missing_ok=True)
            if not potfile.exists():
                warn(f"{name}/{solvent}: the parallel orca_vpot could not run - it needs "
                     f"{base}.SHARKINP.tmp, which ORCA removes when a job ends normally. "
                     f"Evaluating the potential serially instead.")
                _rc, stdout, stderr = _run_serial()
        else:
            _rc, stdout, stderr = _run_serial()

        if not potfile.exists():
            detail = (stdout or stderr or "").strip()[-300:]
            warn(f"{name}/{solvent}: orca_vpot failed - {detail}")
            return None

        vals = np.loadtxt(potfile, skiprows=1, usecols=3)
        if vals.size != pts.shape[0]:
            warn(f"{name}/{solvent}: orca_vpot returned {vals.size} values for "
                 f"{pts.shape[0]} points - MEP skipped")
            return None

        esp = Cube(cube.comment1, "Electrostatic potential (a.u.) on the electron-density grid",
                   cube.origin, cube.shape, cube.axes, cube.atom_z, cube.atom_q, cube.atom_xyz,
                   vals.reshape(cube.shape))
        write_cube(esp, target)
        ok(f"{name}/{solvent}: {target.name}  "
           f"(V range {vals.min():+.4f} to {vals.max():+.4f} a.u.)")
        return target
    finally:
        # L8: always remove multi-hundred-MB scratch grid/driver/pot files even on failure/interrupt.
        gridfile.unlink(missing_ok=True)
        drv.unlink(missing_ok=True)
        potfile.unlink(missing_ok=True)


def surface_esp_stats(cfg: dict, name: str, solvent: str) -> dict:
    """Min/max/mean of V(r) restricted to the molecular surface, for honest colour scaling."""
    work = Path(cfg["execution"]["work_dir"]) / name / solvent
    d, e = work / "eldens.cube", work / "esp.cube"
    if not (d.exists() and e.exists()):
        return {}
    dens, esp = read_cube(d), read_cube(e)
    if dens.data.shape != esp.data.shape:
        warn(f"{name}/{solvent}: eldens.cube ({dens.data.shape}) and esp.cube ({esp.data.shape}) "
             "have different grid shapes - skipping surface ESP stats")
        return {}
    iso = float(cfg["render"]["density_isovalue"])
    band = (dens.data > iso * 0.8) & (dens.data < iso * 1.25)
    if not band.any():
        return {}
    v = esp.data[band]
    # The raw extremes can sit on a single grid point; the 2nd/98th percentiles are the
    # honest colour limits and are what the figure scales to.
    lo, hi = np.percentile(v, [2.0, 98.0])
    return {"v_min": float(v.min()), "v_max": float(v.max()),
            "v_lo": float(lo), "v_hi": float(hi),
            "v_mean": float(v.mean()), "n_surface_points": int(band.sum())}


def generate_all(cfg: dict) -> dict:
    """Produce the ESP cube for every molecule in the figure solvent."""
    out = {}
    if not cfg["cubes"]["enabled"] or not cfg["cubes"]["esp"]:
        return out
    solvent = cfg["figures"]["reference_solvent"]
    for name in _M.names(cfg):
        p = esp_cube(cfg, name, solvent)
        if p:
            out[name] = p
    return out
