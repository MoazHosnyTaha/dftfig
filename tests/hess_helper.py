"""A tiny ORCA .hess writer shared by the vibration tests."""
import numpy as np

SYMS = ["O", "H", "H"]
XYZ = [(0.0, 0.0, 0.1173), (0.0, 0.7572, -0.4692), (0.0, -0.7572, -0.4692)]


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
