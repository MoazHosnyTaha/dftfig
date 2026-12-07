"""Reader for the ORCA ``.hess`` file: frequencies, normal modes and IR intensities.

The file is written by every ORCA frequency job and holds the harmonic analysis in plain
text blocks (``$vibrational_frequencies``, ``$normal_modes``, ``$ir_spectrum``,
``$atoms``).  Reading it needs no ORCA executable.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

BOHR_TO_ANGSTROM = 0.529177210903


@dataclass
class Vibrations:
    symbols: list
    masses: np.ndarray          # (natoms,) amu
    coords_bohr: np.ndarray     # (natoms, 3)
    frequencies: np.ndarray     # (3N,) cm-1, imaginary modes negative, translations/rotations ~0
    modes: np.ndarray           # (3N, natoms, 3) Cartesian displacement per mode
    intensities: np.ndarray     # (3N,) km/mol
    dipole_derivative_rows: int = 0

    @property
    def vibrational(self) -> np.ndarray:
        """Indices of the genuine vibrations: everything that is not an exact zero."""
        return np.where(np.abs(self.frequencies) > 1e-6)[0]


def _blocks(text: str) -> dict:
    out, key = {}, None
    for line in text.splitlines():
        if line.startswith("$"):
            key = line.strip()
            out[key] = []
        elif key is not None and not line.startswith("#"):
            out[key].append(line)
    return out


def read(path: str | Path) -> Vibrations:
    b = _blocks(Path(path).read_text())
    for need in ("$atoms", "$vibrational_frequencies", "$normal_modes"):
        if need not in b:
            raise ValueError(f"{path}: no {need} block; was this a frequency job?")
    at = b["$atoms"]
    n = int(at[0])
    symbols, masses, xyz = [], [], []
    for ln in at[1:1 + n]:
        p = ln.split()
        symbols.append(p[0])
        masses.append(float(p[1]))
        xyz.append([float(x) for x in p[2:5]])
    nm = 3 * n
    fr = b["$vibrational_frequencies"]
    freqs = np.array([float(ln.split()[1]) for ln in fr[1:1 + int(fr[0])]])
    # normal modes: "rows cols", then column blocks, each a header line of column indices
    # followed by `rows` lines "row value value ..."
    nmb = b["$normal_modes"]
    rows, cols = (int(x) for x in nmb[0].split()[:2])
    mat = np.zeros((rows, cols))
    i = 1
    while i < len(nmb):
        head = nmb[i].split()
        if not head:
            i += 1
            continue
        c0 = [int(x) for x in head]
        for r in range(rows):
            p = nmb[i + 1 + r].split()
            mat[int(p[0]), c0[0]:c0[0] + len(p) - 1] = [float(x) for x in p[1:]]
        i += rows + 1
    modes = mat.T.reshape(cols, n, 3)
    inten = np.zeros(len(freqs))
    ir = b.get("$ir_spectrum")
    if ir:
        for k, ln in enumerate(ir[1:1 + int(ir[0])]):
            p = ln.split()
            if len(p) >= 3 and k < len(inten):
                inten[k] = float(p[2])
    if len(freqs) != nm or rows != nm:
        raise ValueError(f"{path}: {len(freqs)} frequencies for {n} atoms")
    return Vibrations(symbols, np.array(masses), np.array(xyz), freqs, modes, inten)
