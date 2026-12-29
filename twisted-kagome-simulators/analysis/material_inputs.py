"""Where the lattice page's material numbers come from, and how far they reproduce the real crystals.

  couplings   published exchange converted to the page's units, compared with what the page applies bond by bond
  neutrons    spin waves from the Co3Sn2S2 exchange against the measured energies
  electrons   the page's four-orbital bands, Weyl nodes, C(kz), surface states and Hall signal against an
              eight-band model written separately from the paper
  ordering    large periodic Monte Carlo runs (stack_spins.c) for the temperatures quoted on the page

Usage: NODE_PATH=$(npm root -g) python analysis/material_inputs.py [--no-mc]   (numpy, scipy, node + playwright, gcc; about 75 s)

Sources: Co3Sn2S2 exchange arXiv 2102.07050; electron model arXiv 1904.08148 with the parameters of 2403.09535;
FeSn exchange 2103.12873; HoAgGe couplings and dipole strength 2507.04146, structure 2003.06483.
"""
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize
from scipy.special import expit

HERE, SQ3, TAU, KB = Path(__file__).parent, 3 ** .5, 2 * np.pi, .0861733
bad = 0


def report(name, value, limit):
    global bad
    bad += not value < limit
    print(f"{'pass' if value < limit else 'FAIL'}  {name:78s} {value:.2e}  (limit {limit:.0e})")


tmp = tempfile.mkdtemp()
RUNS = {  # J1 J2short J2long J3 Jd | straight-up, sideways .29 a, sideways .58 a | T from, to, steps, sweeps
    "Co3Sn2S2": ("ising 12 12 abc 0 -.193 -.193 0 1 0 .3861 .0568 1.9 2.4 11 1000", 5.54, 135, 175),
    "FeSn": ("ising 10 10 aa 1 .246 .246 0 0 -.459 0 0 3.9 4.9 11 1000", 20.7, 1060, 365),
    "FeSn, free spins": ("heis 9 10 aa 1 .246 .246 0 0 -.459 0 0 1.2 1.6 9 4000 -.0025 z", 20.7, 340, 365),
    "Co3Sn2S2, free spins": ("heis 9 12 abc 0 -.193 -.193 0 1 0 .3861 .0568 .5 .8 7 700 .0455 z", 5.54, 42, 175),
    "HoAgGe": ("ising 18 1 aa -1.183 .213 .115 -.102 -.179 0 0 0 1.1 .55 10 5500", 1., 9, 11.6)}
mc = {}
if "--no-mc" not in sys.argv:
    exe = os.path.join(tmp, "stack")
    subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, str(HERE / "stack_spins.c"), "-lm"], check=True)
    mc = {k: subprocess.Popen([exe, *v[0].split()], stdout=subprocess.PIPE, text=True) for k, v in RUNS.items()}
f = os.path.join(tmp, "o.json")
subprocess.run(["node", str(HERE / "material_inputs_driver.cjs"), f], check=True)
D = json.load(open(f))

# ---------------------------------------------------------------- 1. couplings
a, c = 5.37, 13.18
PUB = dict(J2=5.78, Jd=-29.94, Jc1=-11.56, Jc2=-1.70)   # S*J in meV, negative = ferromagnetic, each bond once
S = .37 / 2                                              # ordered moment .37 muB with g = 2
unit = -PUB["Jd"] * S
report(f"Co3Sn2S2 energy unit |S Jd| S = {unit:.3f} meV against the page", abs(unit - D["MATERIALS"]["cosns"]["eJ"]), .01)
want = {(2, 0): (PUB["J2"] / PUB["Jd"], 4), (5, 0): (1, 2), (3, 1): (PUB["Jc1"] / PUB["Jd"], 4), (3, 2): (PUB["Jc2"] / PUB["Jd"], 6)}
err = 0
for site in D["lat"]["cosns"]:
    got = {}
    for t, r, dl, J in (b for b in site if b[3]):
        got.setdefault((t, 0 if t != 3 else 1 if r < .4 else 2), []).append(J)
    for k, (J, n) in want.items():
        g = got.get(k, [])
        err = max(err, 9 * (len(g) != n), *(abs(x - J) for x in g), 0)
    err = max(err, 9 * (len(got) != len(want)))
report("  every bond around an inner site: number and strength", err, 3e-3)
# HoAgGe: easy axes 120 degrees apart, so -J1 S.S = +J1/2 s s. Dipoles summed along the stack, by shell.
al, A, C = np.radians(15.58), 7.08, 4.19
base, cen = np.array([[0, 0], [.5, 0], [.25, SQ3 / 4]]), np.array([.25, SQ3 / 12])
rot = np.array([[np.cos(al), -np.sin(al)], [np.sin(al), np.cos(al)]])
P = (cen + (base - cen) @ rot.T) / np.cos(al)
ax = [np.array([np.cos(t), np.sin(t)]) for t in np.radians([30, 150, 270])]
dip = {}
for q in range(3):
    for i in range(-3, 4):
        for j in range(-3, 4):
            cell = np.array([i + j / 2, j * SQ3 / 2])
            d, ideal = P[q] + cell - P[0], np.hypot(*(base[q] + cell))
            if .1 < ideal < 1.1:
                v = np.c_[np.tile(d, (121, 1)), np.arange(-60, 61) * C / A] * A
                r = np.linalg.norm(v, axis=1)
                e = (5.368 / r ** 3 * (ax[0] @ ax[q] - 3 * (v[:, :2] @ ax[0]) * (v[:, :2] @ ax[q]) / r ** 2)).sum()
                across = ideal > .9 and (i, j) in ((1, -1), (-1, 1))      # for sublattice 0 only one direction crosses a hexagon
                dip.setdefault((round(ideal, 2), round(np.hypot(*d), 2), across), []).append(e)
J1 = 2.
emp = {"J": -J1 / 2, "J2": .115 * J1 / 2, "J2b": .064 * J1 / 2, "J3": -.064 * J1, "Jd": -.064 * J1}   # third neighbours share a sublattice
keys = {"J": [k for k in dip if k[0] == .5], "J2": [min(k for k in dip if k[0] == .87)], "J2b": [max(k for k in dip if k[0] == .87)]}
keys["J3"], keys["Jd"] = [k for k in dip if k[0] == 1 and not k[2]], [k for k in dip if k[0] == 1 and k[2]]
for k in emp:
    v = emp[k] - np.mean([np.mean(dip[q]) for q in keys[k]])
    report(f"HoAgGe {k}: exchange {emp[k]:+.3f} and dipole make {v:+.3f} meV", abs(v - D["MATERIALS"]["hoagge"][k]), 2e-3)
cnt = [sorted((t, round(J, 3)) for t, r, dl, J in s) for s in D["lat"]["hoagge"]]
M = D["MATERIALS"]["hoagge"]
report("  bonds around an inner site: 4 J, 2 + 2 J2, 4 J3, 2 Jd", float(any(s != sorted([(0, M["J"])] * 2 + [(1, M["J"])] * 2 + [(2, M["J2"])] * 2 + [(2, M["J2b"])] * 2 + [(4, M["J3"])] * 4 + [(5, M["Jd"])] * 2) for s in cnt)), .5)
M = D["MATERIALS"]["fesn"]
report("FeSn ratios: J2/J1 and Jc/J1", max(abs(M["J2"] - 5.1 / 20.7), abs(M["Jp"] + 9.5 / 20.7)), 1e-3)
report("  one bond straight up from every site, at full strength", max(abs(len(q := [J for t, r, dl, J in s if t == 3]) - 1) + abs(q[0] - M["Jp"]) for s in D["lat"]["fesn"]), 1e-6)

# ---------------------------------------------------------------- 2. spin waves of Co3Sn2S2
cellv = np.array([[a, 0, 0], [a / 2, a * SQ3 / 2, 0], [a / 2, a / 2 / SQ3, c / 3]])
pos = np.array([[0, 0, 0], [.5, 0, 0], [0, .5, 0]]) @ cellv
bonds = []
for i in range(3):
    for j in range(3):
        for n in np.ndindex(7, 7, 3):
            d = pos[j] + (np.array(n) - [3, 3, 1]) @ cellv - pos[i]
            z, r = abs(d[2]), np.hypot(*d[:2]) / a
            J = 0
            if z < .1 and abs(r - SQ3 / 2) < .01:
                J = PUB["J2"]
            elif z < .1 and abs(r - 1) < .01:
                m = np.linalg.solve(cellv[:2, :2].T, (pos[i] + d / 2)[:2])
                J = 0 if any(np.allclose((m - t + .5) % 1 - .5, 0, atol=1e-3) for t in ([0, 0], [.5, 0], [0, .5])) else PUB["Jd"]
            elif .1 < z < 5:
                J = PUB["Jc1"] if abs(r - .2887) < .01 else PUB["Jc2"] if abs(r - .5774) < .01 else 0
            if J:
                bonds.append((i, j, d, J))
rec = TAU * np.linalg.inv(np.array([[a, 0, 0], [-a / 2, a * SQ3 / 2, 0], [0, 0, c]])).T


def magnon(h):
    q, H = np.array(h) @ rec, np.zeros((3, 3), complex)
    for i, j, d, J in bonds:
        H[i, i] -= J
        H[i, j] += J * np.exp(1j * q @ d)
    return np.linalg.eigvalsh(H)[0] + 2 * 1.36


print("spin waves, meV, calculated / measured:", "; ".join(f"{n} {magnon(q):.1f} / {m}" for n, q, m in (("gap", [0, 0, 0], 2.3), ("(.13 .13 0)", [.13, .13, 0], 32), ("(-.3 .3 0)", [-.3, .3, 0], 18), ("(0 0 .35)", [0, 0, .35], 17))))
report("  worst of the four, relative", max(abs(magnon(q) / m - 1) for q, m in (([0, 0, 0], 2.3), ([.13, .13, 0], 32), ([-.3, .3, 0], 18), ([0, 0, .35], 17))), .25)

# ---------------------------------------------------------------- 3. electrons, from the paper's formulas, both spins
AA = np.array([[a / SQ3, 0, c / 3], [-a / 2 / SQ3, a / 2, c / 3], [-a / 2 / SQ3, -a / 2, c / 3]])
SO, SOZ = -.1, -.1      # in t1. The paper leaves their relative sign unclear; this one matches the first-principles node energy
sz, sx, sy, s0 = np.diag([1, -1.]), np.array([[0, 1], [1, 0.]]), np.array([[0, -1j], [1j, 0]]), np.eye(2)


def H8(k, m=1., flips=True):
    h = np.zeros((len(k), 8, 8), complex)

    def add(i, j, M, f):
        h[:, 2 * i:2 * i + 2, 2 * j:2 * j + 2] += M * f[:, None, None]
        h[:, 2 * j:2 * j + 2, 2 * i:2 * i + 2] += M.conj().T * np.conj(f)[:, None, None]
    for (i, j, l), lam in zip(((0, 1, 2), (1, 2, 0), (2, 0, 1)), (np.cross(AA[1], AA[0]), np.cross(AA[2], AA[1]), np.cross(AA[0], AA[2]))):
        mid = (AA[i] + AA[j]) / 2
        cb, cd, cc = np.cos(k @ (AA[j] - AA[i]) / 2), np.cos(k @ (AA[l] - mid)), np.cos(k @ mid)
        lam = lam / np.linalg.norm(lam)
        add(i, j, -2 * s0, cb)
        add(i, j, -1.2 * s0 - 2j * SO * sz, cd)
        add(i, j, 2 * s0 - 2j * SOZ * (lam[2] * sz + flips * (lam[0] * sx + lam[1] * sy)), cc)
        add(i, 3, -3.6j * s0, np.sin(k @ AA[i] / 2) + 0j)
    for i in range(4):
        h[:, 2 * i:2 * i + 2, 2 * i:2 * i + 2] += -7.2 * (i == 3) * s0 - 1.2 * m * sz
    return h


Lp = np.array([AA[0] - AA[1], AA[0] - AA[2], AA[0]])        # the page's three cell vectors
toK = lambda f: np.linalg.solve(Lp, np.asarray(f, float).T).T
rp = np.array([[0, 0, 0], [.5, 0, 0], [0, .5, 0], [0, 0, -.5]])


def up4(f):   # spin-up block in the page's cell, periodic gauge
    f = np.atleast_2d(np.asarray(f, float))
    ph = np.exp(1j * f @ rp.T)
    return H8(toK(f), 0., False)[:, ::2, ::2] * ph[:, :, None] * ph.conj()[:, None, :]


ks, ev = np.array([x[0] for x in D["ev"]]), np.array([x[1] for x in D["ev"]])
report("Co3Sn2S2 bands of the page against the paper's model, 60 momenta (t)", abs(np.linalg.eigvalsh(up4(ks)) - ev).max(), 2e-4)
gap = lambda f, full: (lambda e: e[3] - e[2])(np.linalg.eigvalsh(H8(toK([f]), 1.))[0]) if full else (lambda e: e[2] - e[1])(np.linalg.eigvalsh(up4(f))[0])
g = TAU * np.stack(np.meshgrid(*[np.arange(30) / 30] * 3, indexing="ij"), -1).reshape(-1, 3)
e = np.linalg.eigvalsh(up4(g))
seeds = g[np.argsort(e[:, 2] - e[:, 1])[:400]]
own = []
for s in seeds:
    r = minimize(lambda x: gap(x, False), s, method="Nelder-Mead", options=dict(xatol=1e-8, fatol=1e-10, maxiter=400))
    if r.fun < 1e-6 and not any(np.abs(np.angle(np.exp(1j * (r.x - o)))).max() < 1e-3 for o in own):
        own.append(r.x)
page = [np.array([n["k1"], n["k2"], n["kz"]]) for n in D["nodes"]]
near = lambda x, L: min(np.abs(np.angle(np.exp(1j * (x - o)))).max() for o in L)
print(f"Weyl nodes: page {len(page)}, brute-force search {len(own)}; charges {[n['chi'] for n in D['nodes']]}; neutral {D['neutral']}, unresolved windows {D['flicker']}")
report("  same number, same places, charges cancel", 9 * (len(own) != len(page)) + abs(sum(n["chi"] for n in D["nodes"])) + max(near(x, own) for x in page), 1e-3)
NN = 60
g2 = TAU * np.stack(np.meshgrid(*[np.arange(NN) / NN] * 2, indexing="ij"), -1).reshape(-1, 2)
worst = n = 0
for kz, C, gp in zip(D["kz"], D["Cs"], D["gaps"]):
    if gp < .06:
        continue
    u = np.linalg.eigh(up4(np.c_[g2, np.full(len(g2), kz)]))[1][:, :, :2].reshape(NN, NN, 4, 2)
    ov = lambda s: np.linalg.det(u.conj().swapaxes(2, 3) @ np.roll(u, -1, s))
    x, y = ov(0), ov(1)
    ch = np.angle(x * np.roll(y, -1, 0) / np.roll(x, -1, 1) / y).sum() / TAU
    worst, n = max(worst, abs(abs(ch) - abs(C))), n + 1
report(f"  Chern number on {n} planes, against a 60 x 60 mesh", worst, 1e-6)
q4 = TAU * np.arange(4) / 4
worst = 0
for k2, kz, (l, r) in D["dos"]:
    Hs = up4(np.c_[q4, np.full(4, k2), np.full(4, kz)])
    H0, H1 = Hs.mean(0), (Hs * np.exp(-1j * q4)[:, None, None]).mean(0)
    worst = max(worst, 9 * (abs((Hs * np.exp(-2j * q4)[:, None, None]).mean(0)).max() > 1e-9))
    z = (D["E0"] + .05j) * np.eye(4)
    G = h = np.linalg.inv(z - H0)
    for _ in range(900):
        G, h = np.linalg.inv(z - H0 - H1 @ G @ H1.conj().T), np.linalg.inv(z - H0 - H1.conj().T @ h @ H1)
    s = [-np.trace(x).imag / np.pi for x in (G, h)]
    worst = max(worst, min(max(abs(s[0] - l), abs(s[1] - r)), max(abs(s[1] - l), abs(s[0] - r))))
report("  surface states against a 900-cell slab, 12 momenta", worst, 1e-3)


def hall(n, flips):
    f = (np.stack(np.meshgrid(*[np.arange(n) + .5] * 3, indexing="ij"), -1).reshape(-1, 3)) / n
    B, E, O = TAU * np.linalg.inv(AA).T, [], []
    for q in np.array_split(f @ B, len(f) // 4000 + 1):
        e, v = np.linalg.eigh(H8(q, 1., flips))
        vx, vy = (v.conj().swapaxes(1, 2) @ (H8(q + d, 1., flips) - H8(q - d, 1., flips)) @ v / 2e-4 for d in np.eye(3)[:2] * 1e-4)
        E.append(e)
        O.append(-2 * np.imag(vx * vy.swapaxes(1, 2) / ((e[:, :, None] - e[:, None, :] + 1e9 * np.eye(8)) ** 2 + 1e-10)).sum(2))
    E, O, kT = np.concatenate(E), np.concatenate(O), .02
    mu = brentq(lambda m: expit((m - E) / kT).sum() / len(E) - 3, -20, 20)
    return mu, (O * expit((mu - E) / kT)).sum() / len(E) / abs(np.linalg.det(AA)) * TAU * 3.874046e-5 * 1e8


mu, s4 = hall(44, False)
_, s8 = hall(44, True)
report(f"Hall signal: page {D['sig'][-1]:.0f}, same model solved separately {s4:.0f} (relative)", abs(abs(D["sig"][-1]) / abs(s4) - 1), .03)
print(f"      with the spin-flip term the page drops: {s8:.0f}. Measured 1130, first-principles up to 1100.")
x = min(own, key=lambda q: abs(q).sum())
r = minimize(lambda q: gap(q, True), x, method="Nelder-Mead", options=dict(xatol=1e-8, fatol=1e-10))
E4 = (np.linalg.eigvalsh(up4(x))[0, 1] - 1.2 - mu) * 150
print(f"      nodes {E4:.0f} meV above the Fermi level ({(D['E0'] - D['dex'] / 2 - D['mu']) * 150:.0f} on the page); first-principles 60. Gap left at the node with spin flips on: {r.fun * 150:.1e} meV")
report("  node energy on the page against this, meV", abs(E4 - (D["E0"] - D["dex"] / 2 - D["mu"]) * 150), 2.)

# ---------------------------------------------------------------- 4. ordering temperatures
for k, p in mc.items():
    rows = [q.split() for q in p.communicate()[0].splitlines() if not q.startswith("#")]
    T, cap = np.array([float(q[q.index("T") + 1]) for q in rows]), np.array([float(q[q.index("C") + 1]) for q in rows])
    u = RUNS[k][1] / KB
    T0 = T[cap.argmax()] * u
    print(f"{k}: heat capacity peaks at {T0:.0f} K (page says {RUNS[k][2]}, measured {RUNS[k][3]})")
    report("  against the page's figure, relative", abs(T0 / RUNS[k][2] - 1), .1)
M = D["MATERIALS"]
report("easy axis: Co3Sn2S2 1.36 S meV and FeSn 0.052 meV (into the sheet) in page units", max(abs(M["cosns"]["aniso"] - 1.36 * S / unit), abs(M["fesn"]["aniso"] + .052 / 20.7)), 1e-3)
print("all passed" if not bad else f"{bad} FAILED")
sys.exit(bool(bad))
