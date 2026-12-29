"""Referee for the magic-angle bench on the moiré page, by different methods from the page wherever one exists.

  bands   continuum matrix rebuilt here with numpy, solved by LAPACK: strain, voltage, hBN, 2 to 4 sheets, kagome
  strain  shift of the Dirac point of one stretched sheet, from its tight-binding bands, against the gauge field used
  layers  spectrum of 3 and 4 sheets against bilayers with tunnelling scaled by 2cos(pi k/(n+1))
  gate    the four-copy filling model by brute force over every split of the electrons
  topo    Chern numbers from the Kubo formula, instead of link variables
  kagome  the flat angle of the Dirac cones: page's atom-by-atom solver with relaxation against the continuum bench

Usage: python analysis/check_magic_bench.py   (needs scipy, and node on PATH; about half a minute)
"""
import itertools
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.special import j0

HERE, PI, S3 = Path(__file__).parent, np.pi, np.sqrt(3)
bad = []


def report(name, value, limit):
    ok = value < limit
    bad.extend([] if ok else [name])
    print(f"{'pass' if ok else 'FAIL'}  {name:70s} {value:.2e}  (limit {limit:.0e})", flush=True)


def rot(t):
    return np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])


def frame(q):
    e = rot(q["phi"]) @ np.diag([1, -q["pois"]]) @ rot(-q["phi"]) * q["eps"]
    E = [-(-e / 2) if l == 0 else -e / 2 for l in (0, 1)]
    M = [rot((-1, 1)[l] * q["th"] / 2) @ (np.eye(2) + E[l]) for l in (0, 1)]
    G = np.array([[2 * PI, -2 * PI / S3], [0, 4 * PI / S3]]) / q["a"]
    K = np.array([4 * PI / 3 / q["a"], 0])
    corner = [K, K - G[0] - G[1], K - G[0]]                              # the three equivalent zone corners
    p = [[np.linalg.inv(m).T @ c for c in corner] for m in M]
    g = [(p[0][j] - p[1][j]) - (p[0][0] - p[1][0]) for j in range(3)]    # momentum given up when tunnelling through corner j
    return M, E, p, g


def ham(q, k, L=None, vel=False):
    M, E, p, g = frame(q)
    cut = (L or q["L"]) * np.linalg.norm(g[1]) + 1e-9
    pw = [(l, i, j) for l in range(q["nL"]) for i in range(-9, 10) for j in range(-9, 10) if np.linalg.norm(i * g[1] + j * g[2]) < cut]
    at = {s: 2 * i for i, s in enumerate(pw)}
    H, V = np.zeros((2 * len(pw),) * 2, complex), np.zeros((2, 2 * len(pw), 2 * len(pw)), complex)
    pauli = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]])]
    for (l, i, j), a in at.items():
        e, m = E[l % 2], M[l % 2]
        A = q["ga"] * q["beta"] * S3 / (2 * q["a"]) * np.array([e[0, 0] - e[1, 1], -2 * e[0, 1]])
        x = m.T @ (k + i * g[1] + j * g[2] - p[l % 2][0]) - A
        mass = q["mb"] if l == 0 else q["mt"] if l == q["nL"] - 1 else 0
        H[a:a + 2, a:a + 2] = q["v"] * (x[0] * pauli[0] + x[1] * pauli[1]) + mass * np.diag([1, -1]) + (q["V"] * (l / (q["nL"] - 1) - .5) + q["scal"] * np.trace(e)) * np.eye(2)
        for c in range(2):
            V[c, a:a + 2, a:a + 2] = q["v"] * (m[c, 0] * pauli[0] + m[c, 1] * pauli[1])
        if l % 2 == 0:
            for s, (di, dj) in enumerate([(0, 0), (1, 0), (0, 1)]):
                f = np.exp(2j * PI * s / 3)
                t = np.array([[q["w0"], q["w1"] * f], [q["w1"] / f, q["w0"]]])
                for l2 in (l - 1, l + 1):
                    b = at.get((l2, i + di, j + dj))
                    if b is not None:
                        H[a:a + 2, b:b + 2], H[b:b + 2, a:a + 2] = t, t.conj().T
    return (H, V) if vel else H


def middle(H, n=3):
    e = np.linalg.eigvalsh(H)
    return e[len(e) // 2 - n:len(e) // 2 + n]


def bands(D):
    for c in D["bands"]:
        q = c["q"]
        report(f"energies, {q['nL']} sheets, a={q['a']}, stretch {q['eps']}, V {q['V']} (eV)", abs(np.concatenate([middle(ham(q, np.array(k))) for k in c["ks"]]) - c["ev"]).max(), 1e-9)
    for c in D["ft"]:
        tp, gam, ref, d = c["a"]
        v = 2 * PI * quad(lambda r: j0(4 * PI / 3 * r) * r * tp * np.exp(-gam * (np.hypot(r, d) - ref) / ref), 0, 30, limit=500, epsabs=1e-12)[0] / (S3 / 2)
        report(f"kagome tunnelling from the hopping law, d={d} (relative)", abs(c["v"] / v - 1), 1e-3)
    for c in D["fl"]:
        H, U = 5, c["U"]
        v, u = (np.sort(x) for x in c["f"])
        n = len(v)
        cum = [np.interp(np.arange(H + 1) / H * n, np.arange(n + 1), np.r_[0, np.cumsum(x)] / n) for x in (v, u)]
        kin = np.r_[cum[0] - cum[0][-1], cum[1][1:]]                       # filling -1 .. 1
        E = np.full(8 * H + 1, np.inf)
        for s in itertools.product(range(2 * H + 1), repeat=4):
            x = np.array(s) / H - 1
            E[sum(s)] = min(E[sum(s)], kin[list(s)].sum() + U * (x.sum() ** 2 - (x ** 2).sum()) / 2)
        report(f"filling model against every split of the electrons, U={U} (eV)", abs(E - c["E"]).max(), 1e-12)
    c = D["rho"]
    pw, nG, rng, err = np.array(c["pw"]), c["nG"], np.random.default_rng(1), 0
    psi = (np.array(c["vr"]) + 1j * np.array(c["vi"])).reshape(-1, len(pw), 2)
    for a, b, l in rng.integers(0, [nG, nG, 2], (30, 3)):
        on = pw[:, 0] == l
        f = np.exp(2j * PI * (pw[on, 1] * a + pw[on, 2] * b) / nG)
        err = max(err, abs((abs(np.einsum("p,bps->bs", f, psi[:, on])) ** 2).sum() - c["rho"][l][a * nG + b]))
    report("electron density by direct sum", err / np.max(c["rho"]), 1e-6)


def strain():
    a1, a2 = np.array([1, 0.]), np.array([.5, S3 / 2])
    for kind, beta, ga in (("graphene", 3.14, 1), ("kagome", 3., 2 / 3)):
        if kind == "graphene":
            n, bonds = 2, [(0, 1, np.array(d)) for d in ((0, 1 / S3), (-.5, -.5 / S3), (.5, -.5 / S3))]
        else:
            n, t = 3, [np.zeros(2), a1 / 2, a2 / 2]
            bonds = [(i, j, s * (t[j] - t[i])) for i, j in ((0, 1), (1, 2), (2, 0)) for s in (1, -1)]
        worst = shift = 0
        for e in (np.diag([.001, -.0002]), np.array([[.0004, .0007], [.0007, -.0003]])):
            def H(k):
                h = np.zeros((n, n), complex)
                for i, j, d in bonds:
                    D = d + e @ d
                    h[i, j] -= np.exp(-beta * (np.linalg.norm(D) / np.linalg.norm(d) - 1) + 1j * k @ D)
                return np.linalg.eigvalsh(h + h.conj().T)
            K0 = np.linalg.inv(np.eye(2) + e).T @ [4 * PI / 3, 0]
            r = minimize(lambda k: np.diff(H(k)[:2])[0], K0, method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-13, maxiter=4000))
            A = ga * beta * S3 / 2 * np.array([e[0, 0] - e[1, 1], -2 * e[0, 1]])
            worst = max(worst, np.linalg.norm(r.x - K0 - A) / np.linalg.norm(A))
            shift = max(shift, abs(H(r.x)[0] - H(np.zeros(2) + r.x)[0]), abs(H(r.x)[0] - (0 if n == 2 else -1 + 1.5 * np.trace(e))))
        report(f"stretched {kind}: Dirac point moves as the gauge field says (relative)", worst, 1e-2)
        report(f"stretched {kind}: energy of the Dirac point (t)", shift, 1e-5)


def layers():
    q = dict(a=2.46, v=2.1354 * 2.46, w0=.08, w1=.0975, th=np.radians(1.6), eps=0, phi=0, pois=.16, beta=3.14, ga=1, scal=0, mb=0, mt=0, V=0, L=3.1)
    for n in (3, 4):
        f = [2 * np.cos(PI * k / (n + 1)) for k in range(1, n // 2 + 1)]
        _, _, p, _ = frame(q)
        k = p[0][0] + np.array([.011, .017])
        want = [np.linalg.eigvalsh(ham({**q, "nL": 2, "w0": q["w0"] * x, "w1": q["w1"] * x}, k)) for x in f]
        got = np.linalg.eigvalsh(ham({**q, "nL": n}, k))
        near = max(abs(got - e).min() for e in np.concatenate(want))
        report(f"{n} sheets contain bilayers {', '.join(f'{x:.3f}' for x in f)} times as strong (eV)", near, 1e-9)


def topo(D):
    for c in D["chern"]:
        q, nk = c["q"], 24
        _, _, _, g = frame(q)
        O = np.zeros(2)
        for i in range(nk):
            for j in range(nk):
                u, v = (i + .5) / nk - .5, (j + .5) / nk - .5
                p = frame(q)[2]
                H, V = ham(q, p[0][0] - (g[1] + g[2]) / 3 + u * g[1] + v * g[2], vel=True)
                e, x = np.linalg.eigh(H)
                n = len(e) // 2
                vx, vy = (x.conj().T @ w @ x for w in V)
                for s, b in enumerate((n - 1, n)):
                    d = (e - e[b]) ** 2
                    d[b] = np.inf
                    O[s] += -2 * np.imag(vx[b] * vy[:, b] / d).sum()       # Ω = ∇×i⟨u|∇u⟩
        C = O * abs(g[1][0] * g[2][1] - g[1][1] * g[2][0]) / nk ** 2 / (2 * PI)
        print(f"      hBN {q['mb']}, {q['mt']}: page {np.round(c['r']['C'], 3)}, Kubo {np.round(C, 3)}")
        report("Chern numbers of the two flat bands", abs(C - c["r"]["C"]).max(), .1)


def kagome(D):
    for c in D["lat"]:
        print(f"      atom by atom, relaxed: {c['deg']:.2f}°  Dirac group {c['W']:.4f} t wide")
    con = min(D["con"], key=lambda c: c["W"])
    lat = min(D["lat"], key=lambda c: c["W"])
    print(f"      continuum: narrowest at {con['deg']:.1f}°, {con['W']:.4f} t; atoms: narrowest allowed angle {lat['deg']:.2f}°")
    report("kagome flat angle: atoms against continuum (degrees)", abs(con["deg"] - lat["deg"]), 1.)
    report("  narrowing from 7.3° to the flat angle, atom by atom (ratio)", lat["W"] / D["lat"][0]["W"], .2)


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "all"
    if part == "all":
        ps = [subprocess.Popen([sys.executable, __file__, x]) for x in ("bands", "topo", "kagome")]
        sys.exit(any([p.wait() for p in ps]))
    f = os.path.join(tempfile.mkdtemp(), "o.json")
    subprocess.run(["node", str(HERE / "magic_bench_driver.cjs"), f, part], check=True)
    D = json.load(open(f))
    print(f"--- {part}")
    if part == "bands":
        bands(D), strain(), layers()
    else:
        dict(topo=topo, kagome=kagome)[part](D)
    print("all passed" if not bad else f"{len(bad)} FAILED")
    sys.exit(bool(bad))
