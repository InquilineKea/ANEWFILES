"""Referee for spins that can point in any direction on the lattice page.

  averages     energy, magnetization, handedness and loop phase of a five-spin bow-tie (or three stacked spins) by integrating over every
               direction of every spin on a quadrature grid, against the page's Monte Carlo
  thermometer  the temperature the page reads back from the torques
  neutron map  direct sum with the rule that neutrons see only moments across the momentum transfer

Usage: NODE_PATH=$(npm root -g) python analysis/check_free_spins.py   (numpy, node + playwright; about a minute)
"""
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

bad = 0


def report(name, value, limit):
    global bad
    bad += not value < limit
    print(f"{'pass' if value < limit else 'FAIL'}  {name:74s} {value:.2e}  (limit {limit:.0e})")


def sphere(nz, nf):
    """Gauss-Legendre in z on each half (rules jump at z = 0), even spacing round the axis."""
    x, w = np.polynomial.legendre.leggauss(nz)
    z, wz = np.r_[(x - 1) / 2, (x + 1) / 2], np.r_[w, w] / 4
    f = 2 * np.pi * (np.arange(nf) + .5) / nf
    Z, F = np.meshgrid(z, f, indexing="ij")
    r = np.sqrt(1 - Z ** 2)
    return np.stack([r * np.cos(F), r * np.sin(F), Z], -1).reshape(-1, 3), np.repeat(wz, nf) / nf


tmp = tempfile.mkdtemp()
out = [os.path.join(tmp, f"{i}.json") for i in range(6)]
run = lambda i: subprocess.Popen(["node", str(Path(__file__).parent / "free_spins_driver.cjs"), out[i], str(i)])
for k in (0, 3):                                    # three browsers at a time
    if any([p.wait() for p in [run(i) for i in range(k, k + 3)]]):
        sys.exit("page errors")

V, W = sphere(*(int(x) for x in os.environ.get("GRID", "9,26").split(",")))
n = len(V)
dots = np.clip(V @ V.T, -1, 1)
cross = np.cross(V[:, None], V[None])               # a × b for every pair
for f in out:
    D = json.load(open(f))
    P, T, N = D["P"], D["P"]["T"], D["N"]
    ax = np.array(D["ax"])
    # in-sheet axes: +30°, 150°, 270° by sublattice plus the triangle rotation
    a = np.radians(30 + 120 * np.array(D["SB"]) + P["mtwist"])
    want = np.c_[np.cos(a), np.sin(a), 0 * a] if P["axis"] == "tri" else np.tile([0, 0, 1.], (N, 1))
    if abs(ax - want).max() > 1e-6:
        report("favoured axes", 1, 0)
    H = P["h"] * (np.array([1, 0, 0]) if P["axis"] == "tri" else np.array([0, 0, 1]))
    one = [-(V @ H) - P["aniso"] * (V @ e) ** 2 for e in ax]
    pair = {}
    for i, j, J, t in D["bonds"]:
        k = J if t == 3 else J / (ax[i] @ ax[j])
        pair[min(i, j), max(i, j)] = pair.get((min(i, j), max(i, j)), 0) - k * dots
    gauge = {}
    for i, j, w, om0 in D["sh"]:
        x, y, om = D["v"][i], D["v"][j], om0 + P["gamma"] * np.arccos(dots)
        c, s = np.cos(om), np.sin(om)
        e = P["lam"] * w * ((c * x[0] - s * x[1] - y[0]) ** 2 + (s * x[0] + c * x[1] - y[1]) ** 2)
        gauge[min(i, j), max(i, j)] = gauge.get((min(i, j), max(i, j)), 0) + e      # symmetric in the two directions
    triples = [D["tri"][3 * q:3 * q + 3] for q in range(len(D["tri"]) // 3)] if N == 5 else [[0, 1, 2]]
    hub = 0 if N == 3 else [i for i in range(5) if sum(i in t for t in triples) == 2][0]
    # each triangle as a function of the shared spin: weight, and weight times every observable, one direction of that spin at a time
    parts = []
    for t in triples:
        i, j, k = hub, *[q for q in t if q != hub]
        sgn = 1 if (t.index(j) - t.index(i)) % 3 == 1 else -1
        get = lambda tab, p, q: tab.get((min(p, q), max(p, q)), np.zeros((n, n)))
        far, farG = one[j][:, None] + one[k][None] + get(pair, j, k), get(gauge, j, k)
        hyp = [(K, con) for vs, K, con, _ in D["hyp"] if D["hyperSpin"] and set(vs) == {i, j, k}]
        ui, uj, uk = (V @ ax[q] for q in (i, j, k))
        got = np.zeros((4, n))
        for h in range(n):
            E = far + get(pair, i, j)[h][:, None] + get(pair, i, k)[h][None] + (one[i][h] if N == 3 else 0)
            for K, con in hyp:
                E = E - K * ui[h] * uj[:, None] * uk[None]
                c = (ui[h] > 0) * 1 + (uj[:, None] > 0) + (uk[None] > 0)
                E = E + con * P["lamC"] * ((c == 0) | (c == 3))
            den = 1 + dots[h][:, None] + dots[h][None] + dots
            if D["el"]:
                E = E + np.interp(np.sqrt(np.maximum(0, 1 + 2 * den)) / 3, np.linspace(0, 1, 401), D["el"])
            w = np.exp(-(E + farG + get(gauge, i, j)[h][:, None] + get(gauge, i, k)[h][None]) / T) * W[:, None] * W[None]
            chi = sgn * (cross[h] @ V.T)
            got[:, h] = w.sum(), (w * E).sum(), (w * chi).sum(), (w * abs(np.arctan2(chi, den))).sum()
        parts.append(got)
    hubw = W * (np.exp(-one[hub] / T) if N == 5 else 1)
    if N == 5:
        a, b = parts
        Z = (hubw * a[0] * b[0]).sum()
        ex = [(hubw * (one[hub] * a[0] * b[0] + a[1] * b[0] + a[0] * b[1])).sum() / Z] + [(hubw * (a[q] * b[0] + a[0] * b[q])).sum() / Z / 2 for q in (2, 3)]
    else:
        a = parts[0]
        ex = [(hubw * a[1]).sum() / (hubw * a[0]).sum()]
    bl = np.array(D["bl"])[:, [0, 2, 3]][:, :len(ex)]
    mean, se = bl.mean(0), bl.std(0, ddof=1) / np.sqrt(len(bl))
    print(f"{D['n']} (N={N}, electrons {D['on']}): " + "; ".join(f"{q} {m:.4f} ± {s:.4f} exact {e:.4f}" for q, m, s, e in zip(("energy", "handedness", "loop phase"), mean, se, ex)))
    report("  largest distance from exact, in σ", max((abs(mean - ex) / (se + 1e-4))[:2]), 3.7)
    if len(ex) == 3:      # |phase| has a kink that the grid resolves slowly: exact values move by 0.3% from 6 x 18 to 9 x 26, toward the page
        report("  loop phase, relative", abs(mean[2] / ex[2] - 1), .01)
    if D["therm"]:
        report(f"  thermometer {D['therm']:.4f} against the set {T} (relative)", abs(D["therm"] / T - 1), .02)
    for c in D.get("sq", []):
        q = np.linspace(-c["qm"], c["qm"], 81)
        A = np.array([(np.exp(1j * np.outer(q, c["X"])) * np.array(s)) @ np.exp(1j * np.outer(c["Y"], q)) for s in c["S"]])   # [component, qx, qy]
        Q = np.stack(np.broadcast_arrays(q[:, None], q[None], np.zeros((1, 1))))
        r = np.sqrt((Q ** 2).sum(0))
        u = Q / np.where(r > 0, r, 1)
        I = (abs(A) ** 2).sum(0) - abs((u * A).sum(0)) ** 2
        I[40, 40] -= (abs(A[0, 40, 40]) ** 2 + abs(A[1, 40, 40]) ** 2) / 2
        report(f"  neutron map, {len(c['X'])} sites", abs(I.T / len(c["X"]) - np.array(c["map"]).reshape(81, 81)).max(), 1e-4)
print("all passed" if not bad else f"{bad} FAILED")
sys.exit(bool(bad))
