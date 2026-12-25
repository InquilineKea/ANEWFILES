"""Referee for the charge density wave solve on the moiré page.

The page folds momenta by hand and solves one enlarged cell. Here the electrons of all 36 momenta sit in one density matrix that
knows nothing of enlarged cells, so any pattern the 6x6 momentum grid can hold is allowed. Form factors are rebuilt from the numpy continuum model.

  hbn    1.08 deg on hBN, one electron per three cells: energy, gap and size of the wave; density in real space
  zero   1.16 deg at neutrality: valley-mixed state against whole copies
  noise  as hbn, from random starts: does anything beat the page's winner?

Usage: python analysis/check_charge_wave.py   (needs numpy, scipy, and node on PATH; about a minute)
"""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

import check_magic_bench as B

NK, N, DIE, GATE, KT = 6, 36, 10., 200., .3


class Pair:
    """Flat pair on the grid: energies (meV) and <u_k| exp(-iqr) |u_k+q> between all states, both valleys."""

    def __init__(s, q):
        _, _, p, g = B.frame(q)
        g1, g2 = g[1], g[2]
        gam, cut, R = p[0][0] - (g1 + g2) / 3, q["L"] * np.linalg.norm(g1) + 1e-9, 9
        D = 2 * R + 1
        pw = [(l, i, j) for l in range(2) for i in range(-9, 10) for j in range(-9, 10) if np.linalg.norm(i * g1 + j * g2) < cut]
        s.u, e = np.zeros((N, 2, 2, D, D, 2), complex), np.zeros((N, 2))
        s.k = [(i, j) for i in range(NK) for j in range(NK)]
        for a, (i, j) in enumerate(s.k):
            x, y = min(((x, y) for x in (0, -1) for y in (0, -1)), key=lambda t: round(np.linalg.norm((i / NK + t[0]) * g1 + (j / NK + t[1]) * g2), 9))
            w, v = np.linalg.eigh(B.ham(q, gam + (i / NK + x) * g1 + (j / NK + y) * g2))
            n = len(w) // 2
            e[a] = w[n - 1:n + 1] * 1e3
            for t, (l, b, c) in enumerate(pw):
                s.u[a, :, l, b + x + R, c + y + R] = v[2 * t:2 * t + 2, n - 1:n + 1].T
        e -= e.mean()
        neg = [((-i) % NK) * NK + (-j) % NK for i, j in s.k]
        s.e = np.stack([e, e[neg]]).reshape(2, 2 * N)
        s.A, s.g, r = (2 * np.pi) ** 2 / abs(g1[0] * g2[1] - g1[1] * g2[0]), (g1, g2), 6 * NK
        s.Q = [(x, y) for x in range(-r, r + 1) for y in range(-r, r + 1) if np.linalg.norm((x * g1 + y * g2) / NK) < 2.05 * np.linalg.norm(g1) + 1e-9]
        s.F = np.zeros((2, len(s.Q), 2 * N, 2 * N), np.complex64)
        for b, (x, y) in enumerate(s.Q):
            for a, (i, j) in enumerate(s.k):
                (gx, i2), (gy, j2) = divmod(i + x, NK), divmod(j + y, NK)
                L = s.u[a][:, :, max(0, -gx):D - max(0, gx), max(0, -gy):D - max(0, gy)]
                M = s.u[i2 * NK + j2][:, :, max(0, gx):D - max(0, -gx), max(0, gy):D - max(0, -gy)]
                s.F[0, b, 2 * a:2 * a + 2, 2 * (i2 * NK + j2):2 * (i2 * NK + j2) + 2] = np.tensordot(L.conj(), M, ((1, 2, 3, 4),) * 2)
        flip, flop = [2 * n + b for n in neg for b in (0, 1)], [s.Q.index((-x, -y)) for x, y in s.Q]
        s.F[1] = s.F[0][flop][:, flip][:, :, flip].conj()                                    # other valley by time reversal
        k = np.array([np.linalg.norm((x * g1 + y * g2) / NK) for x, y in s.Q])
        c, s.zero = 2 * np.pi * 14399.6 / DIE, int(k.argmin())
        s.V = c * np.tanh(k * GATE) / np.maximum(k, 1e-12)
        s.VF, rc = s.V.copy(), np.sqrt(4 * np.pi / s.A / N)
        s.VF[s.zero] = np.trapezoid(c * np.tanh((t := np.linspace(0, rc, 20001)) * GATE), t) * 2 / rc ** 2  # average over the disc of one mesh point


def solve(m, nu, start, mixed, steps=200):
    """start: one Hermitian field per species. Species are the four copies, or the two spins if the valleys may mix."""
    val, d = ([[0, 1]] * 2, 4 * N) if mixed else ([[0], [1], [0], [1]], 2 * N)
    h0 = [np.concatenate([m.e[v] for v in s]) for s in val]
    if mixed:
        F = np.zeros((len(m.Q), d, d), np.complex64)
        F[:, :d // 2, :d // 2], F[:, d // 2:, d // 2:] = m.F
        F = [F, F]
    else:
        F = [m.F[s[0]] for s in val]
    area, half = m.A * N, np.eye(d) / 2

    def fermi(X):
        ev = [np.linalg.eigh(np.diag(h) + x) for h, x in zip(h0, X)]
        w = np.concatenate([e for e, _ in ev])
        lo, hi = w.min() - 9, w.max() + 9
        for _ in range(60):
            mu = (lo + hi) / 2
            lo, hi = (mu, hi) if (1 / (1 + np.exp(np.clip((w - mu) / KT, -99, 99)))).sum() < round((4 + nu) * N) else (lo, mu)
        f = [1 / (1 + np.exp(np.clip((e - mu) / KT, -99, 99))) for e, _ in ev]
        x = np.clip(np.concatenate(f), 1e-13, 1 - 1e-13)
        w.sort()
        n = round((4 + nu) * N)
        return [(v * g) @ v.conj().T for g, (_, v) in zip(f, ev)], -KT * (x * np.log(x) + (1 - x) * np.log(1 - x)).sum(), w[n] - w[n - 1]

    def field(P):
        out, rho = [], np.zeros(len(m.Q), complex)
        for p, f in zip(P, F):
            rho += np.einsum("qij,ji->q", f, (p - half).astype(np.complex64), optimize=True)
        w = m.V / area * rho[::-1]                                                          # -q sits at the mirrored place in the list
        w[m.zero] = 0
        for p, f in zip(P, F):
            D = (p - half).astype(np.complex64)
            if abs(p - np.diag(np.diag(p))).max() < 1e-9 and np.ptp(np.diag(p).real) < 1e-9:
                X = -(D[0, 0].real) * ex(f)                                                 # a full or empty copy
            else:
                X = -np.einsum("q,qij->ij", m.VF / area, np.matmul(np.matmul(f, D), f.conj().transpose(0, 2, 1)))
            out.append(X + np.tensordot(w, f, 1))
        return out, rho

    memo = {}

    def ex(f):
        if id(f) not in memo:
            memo[id(f)] = np.einsum("q,qij->ij", m.VF / area, np.matmul(f, f.conj().transpose(0, 2, 1)))
        return memo[id(f)]

    def energy(P, X, S):
        return (sum((h * np.diag(p).real).sum() + np.vdot(x, p - half).real / 2 for h, p, x in zip(h0, P, X)) - S) / N

    P, S, _ = fermi(start)
    X, rho = field(P)
    calm, E = 0, energy(P, X, S)
    for it in range(steps):
        Pn, Sn, gap = fermi(X)
        Xn, rn = field(Pn)
        dP, dX = [a - b for a, b in zip(Pn, P)], [a - b for a, b in zip(Xn, X)]
        a = sum((h * np.diag(p).real).sum() + np.vdot(x, p).real for h, p, x in zip(h0, dP, X)) - (Sn - S)
        c = sum(np.vdot(x, p).real for x, p in zip(dX, dP)) / 2
        t = 1. if c <= 0 or c <= -a / 2 else min(1., max(.05, -a / 2 / c))
        P, X, S, rho = [p + t * q for p, q in zip(P, dP)], [x + t * y for x, y in zip(X, dX)], S + t * (Sn - S), rho + t * (rn - rho)
        old, E = E, energy(P, X, S)
        calm = calm + 1 if abs(E - old) < 1e-5 else 0
        if calm > 4:
            break
    wave = max(abs(r) / N for r, (x, y) in zip(rho, m.Q) if x % NK or y % NK)
    return dict(E=E, gap=gap, wave=wave, it=it + 1, P=P)


def push(m, steps, amp):
    """copy one a third full, the rest empty, with a field that ties k to k + each step"""
    X = [np.zeros((2 * N, 2 * N), complex) for _ in range(4)]
    X[0] -= 20 * (1 / 3) * -np.eye(2 * N)
    for x in X[1:]:
        x += 20 * np.eye(2 * N)
    for sx, sy in steps:
        for a, (i, j) in enumerate(m.k):
            b = ((i + sx) % NK) * NK + (j + sy) % NK
            X[0][2 * a:2 * a + 2, 2 * b:2 * b + 2] += amp * np.eye(2)
    return X


def page(which):
    f = os.path.join(tempfile.mkdtemp(), "o.json")
    subprocess.run(["node", str(B.HERE / "magic_bench_driver.cjs"), f, "wave", which], check=True)
    d = json.load(open(f))["wave"]
    return d, {c["id"]: {**c["r"], "wave": c["w"]} for c in d["c"]}


def compare(name, a, b, gap=True):
    print(f"      {name}: page {b['E']:.4f} meV, wave {b['wave']:.4f}, gap {b['gap']:.2f}; here {a['E']:.4f}, {a['wave']:.4f}, {a['gap']:.2f} ({a['it']} steps)")
    B.report(f"{name}: energy per cell (meV)", abs(a["E"] - b["E"]), 5e-3)
    B.report(f"{name}: size of the wave (electrons per cell)", abs(a["wave"] - b["wave"]), 5e-3)
    if gap:
        B.report(f"{name}: gap (meV)", abs(a["gap"] - b["gap"]), .1)


def hbn():
    d, pg = page("hbn")
    m = Pair(d["q"])
    a = solve(m, d["nu"], push(m, [(2, 2), (4, 4)], 8), False)
    compare("tripled wave", a, pg["tri"])
    compare("whole copies", solve(m, d["nu"], push(m, [], 0), False), pg["copies"], gap=False)
    # density from the wave functions on a real-space grid, then the harmonics the page keeps, |q| < 2.05 |g|
    n = 6 * 20
    c = np.arange(n) / 20
    pw = np.exp(2j * np.pi * np.outer(np.arange(-9, 10), c))
    neg = [((-i) % NK) * NK + (-j) % NK for i, j in m.k]
    rho = np.zeros((n, n))
    psi = np.zeros((2 * N, 4, n * n), complex)
    for b, (i, j) in enumerate(m.k):
        u = np.einsum("blxys,xi,yj->blsij", m.u[b], pw, pw, optimize=True)
        psi[2 * b:2 * b + 2] = (u * np.exp(2j * np.pi * (i * c[:, None] + j * c) / NK)).reshape(2, 4, -1)
    back = psi.reshape(N, 2, 4, -1)[neg].conj().reshape(psi.shape)
    for s, p in enumerate(a["P"]):
        x = back if s % 2 else psi
        w, v = np.linalg.eigh(p)                                                            # occupied orbitals
        for o in np.where(w > 1e-9)[0]:
            rho += w[o] / N * (abs(np.tensordot(v[:, o], x, 1)) ** 2).sum(0).reshape(n, n)
    f = np.fft.fft2(rho) / n ** 2
    keep = np.zeros_like(f)
    for x, y in m.Q:
        keep[x % n, y % n] = f[x % n, y % n]
    want = np.fft.ifft2(keep).real * n ** 2
    full, want, got = (np.sort(z) for z in (rho[::20, ::20].ravel(), want[::20, ::20].ravel(), np.array(d["aa"])))
    print(f"      density at the AA spots, emptiest and fullest: page {got[0]:.3f}, {got[-1]:.3f}; wave functions {want[0]:.3f}, {want[-1]:.3f}; with every harmonic {full[0]:.3f}, {full[-1]:.3f}")
    B.report("density at all AA spots, same harmonics (electrons per cell area)", abs(got - want).max(), 2e-2)
    B.report("electrons on the real-space grid (per cell)", abs(rho.mean() - (4 + d["nu"])), 1e-6)
    B.report("electrons in all cells add up (per cell)", abs(np.mean(d["cells"]) - (4 + d["nu"])), 1e-9)


def zero():
    d, pg = page("zero")
    m = Pair(d["q"])
    n = 2 * N
    w = np.kron(np.eye(N), [[0, -1j], [1j, 0]]) * 8
    Z = np.zeros((n, n))
    X = np.block([[Z, w], [w.conj().T, Z]])
    a = solve(m, 0, [X, X], True, 60)
    compare("valleys mixed", a, pg["ivc0"])
    X = [np.eye(n) * 20 * s for s in (-1, -1, 1, 1)]
    compare("whole copies", solve(m, 0, X, False), pg["copies"])


def noise(seed):
    d, pg = page("hbn")
    m, r = Pair(d["q"]), np.random.default_rng(seed)
    X = push(m, [], 0)
    z = r.normal(size=(2 * N, 2 * N)) + 1j * r.normal(size=(2 * N, 2 * N))
    X[0] = X[0] + (z + z.conj().T) * 2
    a = solve(m, d["nu"], X, False, 260)
    top = sorted(((abs(np.einsum("ij,ji->", m.F[0][b], a["P"][0])) / N, q) for b, q in enumerate(m.Q) if q[0] % NK or q[1] % NK), reverse=True)[0]
    print(f"      random start {seed}: {a['E']:.4f} meV after {a['it']} steps, wave {a['wave']:.3f} at ({top[1][0] % NK}/6, {top[1][1] % NK}/6); page's winner {pg['tri']['E']:.4f}")
    B.report(f"random start {seed} does not beat the page's winner by more than (meV)", max(0, pg["tri"]["E"] - a["E"]), 5e-3)


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "all"
    if part == "all":
        ps = [subprocess.Popen([sys.executable, __file__, x]) for x in ("hbn", "zero", "noise")]
        sys.exit(any([p.wait() for p in ps]))
    {"hbn": hbn, "zero": zero, "noise": lambda: [noise(s) for s in range(1, 4)]}[part]()
    print(f"--- {part}: " + ("all passed" if not B.bad else f"{len(B.bad)} FAILED"))
    sys.exit(bool(B.bad))
