"""Referee for the lattice page's neutron map, Hall conductivity and electron feedback.

  neutron map   direct sum over spins
  Hall, F(m)    two-spin Bloch matrices built from bond vectors and solved by LAPACK on a different mesh
  feedback      exact enumeration of all spin states of a small sample, electron energy included

Usage: NODE_PATH=$(npm root -g) python analysis/check_lattice_physics.py   (needs scipy, node and playwright; under a minute)
"""
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit

bad = 0


def report(name, value, limit):
    global bad
    bad += not value < limit
    print(f"{'pass' if value < limit else 'FAIL'}  {name:66s} {value:.2e}  (limit {limit:.0e})")


f = os.path.join(tempfile.mkdtemp(), "o.json")
subprocess.run(["node", str(Path(__file__).parent / "lattice_physics_driver.cjs"), f], check=True)
D = json.load(open(f))

for c in D["sq"]:
    q = np.linspace(-c["qm"], c["qm"], 81)
    A = np.exp(1j * np.outer(q, c["X"])) @ (np.array(c["s"])[:, None] * np.exp(1j * np.outer(c["Y"], q)))
    report(f"neutron map, {len(c['s'])} sites", abs(abs(A.T) ** 2 / len(c["s"]) - np.array(c["S"]).reshape(81, 81)).max(), 1e-4)

S3 = np.sqrt(3)
for c in D["hall"]:
    P, nk, nz, kT = c["P"], 60, 34, .02
    a1, a2, r = np.array([1, 0]), np.array([.5, S3 / 2]), .5 * (1 + P["breath"])
    pos = np.array([[0, 0], [r, 0], [r / 2, r * S3 / 2]])
    k = np.stack(np.meshgrid(*[2 * np.pi * (np.arange(n) + .5) / n for n in (nk, nk, nz)], indexing="ij"), -1).reshape(-1, 3)
    B = 2 * np.pi * np.linalg.inv(np.array([a1, a2])).T
    K = k[:, :1] / (2 * np.pi) * B[0] + k[:, 1:2] / (2 * np.pi) * B[1]
    H, dH = np.zeros((len(k), 3, 3), complex), np.zeros((2, len(k), 3, 3), complex)
    # up triangle A→B→C→A runs along +d, down triangle along the opposite directions; both carry flux Φ in the same sense
    for i, j in ((0, 1), (1, 2), (2, 0)):
        d = pos[j] - pos[i]
        for t, v in ((P["t"] * (1 - P["breath"]), d), (P["t"] * (1 + P["breath"]), -d * (1 - r) / r)):
            x = -t * np.exp(1j * np.radians(P["flux"]) / 3) * np.exp(-1j * K @ v)
            for M, w in ((H, x), (dH[0], -1j * v[0] * x), (dH[1], -1j * v[1] * x)):
                M[:, j, i] += w
                M[:, i, j] += w.conj()
    cz = 2 * np.cos(k[:, 2])
    H[:, 0, 0] = P["mA"] + (P["tz"] + P["dz"]) * cz
    H[:, 1, 1] = H[:, 2, 2] = (P["tz"] - P["dz"] / 2) * cz
    e, u = np.linalg.eigh(H)
    vx, vy = (np.einsum("kia,kij,kjb->kab", u.conj(), x, u, optimize=True) for x in dH)
    gap = e[:, :, None] - e[:, None, :] + 1e9 * np.eye(3)
    om = -2 * np.imag(vx * vy.transpose(0, 2, 1) / gap ** 2).sum(2) * abs(np.linalg.det(B)) / (2 * np.pi)   # weight: C = mean over k
    m = np.linspace(0, 1, 21)
    C, F = [], []
    for x in m:
        s = P["dex"] * x / 2
        N = lambda mu: (expit((mu - e + s) / kT) + expit((mu - e - s) / kT)).sum() / len(k) - c["N"]
        mu = brentq(N, -20, 20)
        C.append((om * (expit((mu - e + s) / kT) - expit((mu - e - s) / kT))).sum() / len(k))
        F.append(mu * c["N"] - kT * (np.logaddexp(0, (mu - e + s) / kT) + np.logaddexp(0, (mu - e - s) / kT)).sum() / len(k))
    page = np.array(c["C"])[::5]
    sg = np.sign(np.dot(page, C))
    report(f"layer-averaged Chern number against m, flux {P['flux']}° gap {P['gapSel']} (sign {sg:+.0f}, max {abs(page).max():.2f})", abs(page - sg * np.array(C)).max(), 1.5e-2)
    report("  electron free energy against m (t per cell)", abs(np.array(F) - F[0] - np.array(c["F"])[::5]).max(), 5e-3)

for c in D["mc"]:
    N = c["N"]
    s = 2 * ((np.arange(1 << N)[:, None] >> np.arange(N)) & 1) - 1
    E = -(s @ np.array(c["hf"])) + np.array(c["Eel"])[(s.sum(1) + N) // 2]
    for i, j, J in c["bonds"]:
        E -= J * s[:, i] * s[:, j]
    w = np.exp(-(E - E.min()) / c["T"])
    ex = [(abs(s.mean(1)) * w).sum() / w.sum(), (E * w).sum() / w.sum() / N]
    w0 = np.exp(-(E0 := E - np.array(c["Eel"])[(s.sum(1) + N) // 2] - E.min()) / c["T"])
    bl = np.array(c["bl"])
    z = (bl.mean(0) - ex) / (bl.std(0, ddof=1) / np.sqrt(len(bl)))
    print(f"      N={N} {c['rule']} feedback {c['gE']} on={c['on']}: |m| {bl[:, 0].mean():.4f} exact {ex[0]:.4f} (without electrons {(abs(s.mean(1)) * w0).sum() / w0.sum():.4f}); E {bl[:, 1].mean():.4f} exact {ex[1]:.4f}")
    report("  Monte Carlo with electron feedback, distance from exact in σ", abs(z).max(), 3.5)
print("all passed" if not bad else f"{bad} FAILED")
sys.exit(bool(bad))
