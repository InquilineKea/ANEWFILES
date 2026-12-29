"""Exact 2D Ising thermodynamics on the infinite kagome and triangular lattices.

Kac-Ward determinant: for a planar periodic lattice with bond weight v = tanh(J/T),
  ln Z / cell = n ln 2 + b ln cosh(J/T) + 1/2 * mean_k ln det(1 - v A(k)),
with A(k) the matrix of non-backtracking steps between directed bonds, each carrying
exp(i * turning angle / 2) and the Bloch phase of the step. No fitted or remembered numbers:
the known results (Tc, residual entropies) come out as checks.

Writes analysis/exact_ising.json, the reference curve the lattice page plots against.
"""
import json
import math
from pathlib import Path

import numpy as np

A1, A2 = np.array([1.0, 0.0]), np.array([0.5, math.sqrt(3) / 2])
LATT = {
    # sites per cell, then bonds (site a, site b, cell offset of b)
    "kagome": ([np.zeros(2), A1 / 2, A2 / 2],
               [(0, 1, (0, 0)), (1, 2, (0, 0)), (2, 0, (0, 0)), (0, 1, (-1, 0)), (0, 2, (0, -1)), (1, 2, (1, -1))]),
    "triangular": ([np.zeros(2)], [(0, 0, (1, 0)), (0, 0, (0, 1)), (0, 0, (-1, 1))]),
}


def directed(name):
    sites, bonds = LATT[name]
    out = []
    for a, b, (m, n) in bonds:
        d = sites[b] + m * A1 + n * A2 - sites[a]
        out += [(a, b, m, n, d), (b, a, -m, -n, -d)]
    return len(sites), len(bonds), out


def kw(name, nk=96):
    """Kac-Ward step matrices on a shifted nk x nk grid."""
    ns, nb, E = directed(name)
    g = 2 * math.pi * (np.arange(nk) + .5) / nk
    K1, K2 = np.meshgrid(g, g, indexing="ij")
    A = np.zeros((nk * nk, len(E), len(E)), complex)
    for i, (a, b, m, n, d) in enumerate(E):
        for j, (c, e, m2, n2, d2) in enumerate(E):
            if c != b or np.allclose(d2, -d):
                continue
            turn = math.atan2(d[0] * d2[1] - d[1] * d2[0], d @ d2)
            A[:, i, j] = np.exp(1j * turn / 2) * np.exp(1j * (K1 * m + K2 * n)).ravel()
    return ns, nb, A


def lnz(lat, T, J):
    """ln Z per site."""
    ns, nb, A = lat
    K = J / T
    s, ld = np.linalg.slogdet(np.eye(A.shape[1]) - math.tanh(K) * A)
    return (ns * math.log(2) + nb * (abs(K) + math.log1p(math.exp(-2 * abs(K))) - math.log(2)) + .5 * ld.mean()) / ns


def energy(lat, T, J, h=1e-4):
    """Internal energy per site, E = -d lnZ / d beta."""
    b = 1 / T
    return -(lnz(lat, 1 / (b + h), J) - lnz(lat, 1 / (b - h), J)) / (2 * h)


if __name__ == "__main__":
    out, checks = {}, {}
    for name in LATT:
        lat = kw(name)
        # ferromagnetic Tc: gap of 1 - v A closes at k = 0 (periodic uniform mode)
        ns, nb, E = directed(name)
        A0 = np.zeros((len(E), len(E)), complex)
        for i, (a, b, m, n, d) in enumerate(E):
            for j, (c, e, m2, n2, d2) in enumerate(E):
                if c == b and not np.allclose(d2, -d):
                    A0[i, j] = np.exp(.5j * math.atan2(d[0] * d2[1] - d[1] * d2[0], d @ d2))
        lam = np.linalg.eigvals(A0)
        lam = max(x.real for x in lam if abs(x.imag) < 1e-6)
        Tc = 1 / math.atanh(1 / lam)
        # residual entropy: S = lnZ + E/T as T -> 0
        T = .22  # already at the residual value; round-off sets in below ~0.18
        S0 = lnz(lat, T, -1) + energy(lat, T, -1) / T
        checks[name] = {"Tc_ferro": Tc, "S0_antiferro": S0, "E0_antiferro": energy(lat, T, -1)}
        Ts = np.round(np.concatenate([np.arange(.2, 1, .05), np.arange(1, 5.01, .1)]), 3)
        out[name] = {"T": Ts.tolist(), "afm": [round(energy(lat, t, -1), 5) for t in Ts], "fm": [round(energy(lat, t, 1), 5) for t in Ts]}
        print(name, checks[name])
    print("textbook: kagome Tc = 4/ln(3+2*sqrt3) =", 4 / math.log(3 + 2 * math.sqrt(3)), "; triangular Tc = 4/ln3 =", 4 / math.log(3))
    print("textbook: residual entropy kagome 0.50183, triangular 0.32307")
    Path(__file__).with_name("exact_ising.json").write_text(json.dumps({"checks": checks, "curves": out}))
