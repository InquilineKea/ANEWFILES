"""Referee for the moiré page's test of the charge density wave against the fractional Chern insulator.

The page lists every two-electron collision and runs its own Lanczos. Here the same energy is built from density waves,
H = sum e n + 1/2 sum V (rho rho^+ - self), with ARPACK for the levels and an entanglement matrix that is not split by momentum.

  small  12 cells, 4 electrons: against operators on all 4096 states of the band; mean field must lie above
  band   band seen by one added electron, against the mean-field solve with the flat bands empty
  real   21 cells, 1.08 deg on hBN: page against this script
  flat   same with no corrugation and no band width, where the Chern insulator should win

Usage: python analysis/check_fractional_rival.py [small|band|real|flat ...]   (needs numpy, scipy, and node on PATH; about a minute)
"""
import itertools
import json
import os
import subprocess
import sys
import tempfile

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

import check_magic_bench as B

GR = dict(a=2.46, v=2.1354 * 2.46, w0=.82 * .0975, w1=.0975, th=np.radians(1.08), eps=0, phi=0, pois=.16, beta=3.14, ga=1, scal=0, nL=2, mb=.015, mt=0, V=0, L=3.1)
PATCH = {12: ((4, 2), (2, 4)), 21: ((5, 1), (4, 5)), 36: ((6, 0), (0, 6))}                     # spanned by these moiré translations
DIE, GATE = 10., 200.


class Band:
    """Lower flat band of one valley on a patch of N cells, momenta (x g1 + y g2) / N."""

    def __init__(s, q, N, keep=1.):
        s.N, (a, b), (c, d) = N, *PATCH[N]
        s.k = sorted({((d * m - b * n) % N, (a * n - c * m) % N) for m in range(N) for n in range(N)})
        s.ix = {k: i for i, k in enumerate(s.k)}
        assert len(s.k) == N
        _, _, p, g = B.frame(q)
        g1, g2 = g[1], g[2]
        gam, cut, R = p[0][0] - (g1 + g2) / 3, q["L"] * np.linalg.norm(g1) + 1e-9, 10
        D = 2 * R + 1
        size = lambda x, y: np.linalg.norm(x * g1 + y * g2)
        pw = [(l, i, j) for l in range(2) for i in range(-9, 10) for j in range(-9, 10) if size(i, j) < cut]
        u, e = np.zeros((N, 2, 2, D, D, 2), complex), np.zeros((N, 2))
        for t, (i, j) in enumerate(s.k):
            x, y = min(((x, y) for x in (0, -1) for y in (0, -1)), key=lambda z: round(size(i / N + z[0], j / N + z[1]), 9))
            w, v = np.linalg.eigh(B.ham(q, gam + (i / N + x) * g1 + (j / N + y) * g2))
            n = len(w) // 2
            e[t] = w[n - 1:n + 1] * 1e3
            for z, (l, b1, b2) in enumerate(pw):
                u[t, :, l, b1 + x + R, b2 + y + R] = v[2 * z:2 * z + 2, n - 1:n + 1].T
        s.Q = [(x + N * i, y + N * j) for x, y in s.k for i in range(-3, 4) for j in range(-3, 4) if size(x / N + i, y / N + j) < 2.05 * size(1, 0) + 1e-9]
        s.q = np.array([size(x / N, y / N) for x, y in s.Q])
        area = (2 * np.pi) ** 2 / abs(g1[0] * g2[1] - g1[1] * g2[0]) * N
        s.V = 2 * np.pi * 14399.6 / DIE * np.tanh(s.q * GATE) / np.maximum(s.q, 1e-12) / area * (s.q > 1e-9)
        s.minus = [s.Q.index((-x, -y)) for x, y in s.Q]
        s.to, M = np.zeros((len(s.Q), N), int), np.zeros((len(s.Q), N, 2, 2), complex)
        for b, (x, y) in enumerate(s.Q):
            for t, (i, j) in enumerate(s.k):
                (gx, i2), (gy, j2) = divmod(i + x, N), divmod(j + y, N)
                s.to[b, t] = t2 = s.ix[i2, j2]
                P = u[t][:, :, max(0, -gx):D - max(0, gx), max(0, -gy):D - max(0, gy)]
                M[b, t] = np.tensordot(P.conj(), u[t2][:, :, max(0, gx):D - max(0, -gx), max(0, gy):D - max(0, -gy)], ((1, 2, 3, 4),) * 2)
        # all four copies empty, charge counted from half filling: exchange -(P - 1/2) and the missing charge of all four
        h = np.array([np.diag(x) for x in e - e.mean()]).astype(complex) + .5 * np.einsum("q,qkij,qklj->kil", s.V, M, M.conj())
        for b, (x, y) in enumerate(s.Q):
            if x % N == 0 and y % N == 0:
                h -= s.V[b] * 2 * np.trace(M[s.minus[b]], axis1=1, axis2=2).sum() * M[b]
        s.two, v = np.linalg.eigh(h)
        s.lam = np.einsum("ki,qkij,qkj->qk", v[:, :, 0].conj(), M, v[s.to][:, :, :, 0])
        s.W, s.e = np.ptp(s.two[:, 0]), s.two[:, 0].mean() + keep * (s.two[:, 0] - s.two[:, 0].mean())

    def states(s, Ne):
        occ = np.array(list(itertools.combinations(range(s.N), Ne)))
        k = np.array(s.k)[occ].sum(1) % s.N
        lab = np.array([s.ix[tuple(x)] for x in k])
        s.occ = [occ[lab == K] for K in range(s.N)]
        s.b = [(1 << o).sum(1) for o in s.occ]
        s.order = [np.argsort(b) for b in s.b]

    def waves(s, K):
        """all rho_q |state> stacked: one row per (q, state after)"""
        r, c, x, pos, at = [], [], [], [], 0
        occ, b0 = s.occ[K], s.b[K]
        for b in range(len(s.Q)):
            o = np.empty(s.N, int)
            o[s.to[b]] = np.arange(s.N)                                                        # electron j goes to o[j]
            q = s.Q[s.minus[b]]
            K2 = s.ix[(s.k[K][0] + q[0]) % s.N, (s.k[K][1] + q[1]) % s.N]
            for p in range(occ.shape[1]):
                j, rest = occ[:, p], b0 - (1 << occ[:, p])
                i = o[j]
                ok = (rest >> i & 1) == 0
                jj, ii, rr = j[ok], i[ok], rest[ok]
                sign = 1 - 2 * ((np.bitwise_count(rr & (1 << jj) - 1) + np.bitwise_count(rr & (1 << ii) - 1)) % 2).astype(float)
                new = rr + (1 << ii)
                r.append(at + s.order[K2][np.searchsorted(s.b[K2], new, sorter=s.order[K2])])
                c.append(np.where(ok)[0])
                x.append(sign * s.lam[b, ii])
            pos.append((at, at + len(s.b[K2])))
            at += len(s.b[K2])
        return sp.csr_matrix((np.concatenate(x), (np.concatenate(r), np.concatenate(c))), shape=(at, len(b0))), pos

    def solve(s, K, n=2):
        R, pos = s.waves(K)
        w = np.concatenate([np.full(b - a, v / 2) for (a, b), v in zip(pos, s.V)])
        own = np.zeros(s.N)                                                                    # an electron does not repel itself
        for b in range(len(s.Q)):
            own[s.to[b]] += s.V[b] / 2 * abs(s.lam[b]) ** 2
        H = R.conj().T.tocsr() @ sp.diags(w).dot(R).tocsr() + sp.diags((s.e - own)[s.occ[K]].sum(1))
        E, v = eigsh(H.tocsr(), n, which="SA", tol=1e-10, ncv=min(60, len(s.b[K]) - 1))
        o = np.argsort(E)
        v = v[:, o[0]]
        y = abs(R @ v) ** 2
        return E[o], v, np.array([y[a:b].sum() for a, b in pos])

    def mean_field(s, Ne, starts=8):
        """best single determinant in the band, any pattern"""
        L, rg, best = np.zeros((len(s.Q), s.N, s.N), complex), np.random.default_rng(1), 1e9
        for b in range(len(s.Q)):
            L[b, np.arange(s.N), s.to[b]] = s.lam[b]
        h = np.diag(s.e)

        def field(P):
            r = np.einsum("qij,ji->q", L, P)
            return np.einsum("q,qij->ij", s.V * r[s.minus], L) - np.einsum("q,qij->ij", s.V, L @ P @ L.conj().transpose(0, 2, 1))

        def fill(X):
            v = np.linalg.eigh(X)[1][:, :Ne]
            return v @ v.conj().T

        for _ in range(starts):
            z = rg.normal(size=(s.N, s.N)) + 1j * rg.normal(size=(s.N, s.N))
            P = fill(z + z.conj().T)
            X, E = field(P), 1e9
            for _ in range(400):
                Pn = fill(h + X)
                Xn = field(Pn)
                a, c = np.vdot(h + X, Pn - P).real, np.vdot(Xn - X, Pn - P).real / 2
                t = 1. if c <= 0 or c <= -a / 2 else max(.02, -a / 2 / c)
                P, X, old = P + t * (Pn - P), X + t * (Xn - X), E
                E = np.vdot(h, P).real + np.vdot(X, P).real / 2
                if abs(E - old) < 1e-9:
                    break
            best = min(best, E)
        return best


def small():
    s = Band(GR, 12)
    s.states(4)
    E = np.sort(np.concatenate([s.solve(K, 3)[0] for K in range(12)]))
    Z, a, one = sp.diags([1., -1.]), sp.csr_matrix([[0, 1.], [0, 0]]), sp.identity(2)
    c = []
    for i in range(12):
        m = sp.identity(1)
        for j in range(12):
            m = sp.kron(a if j == i else Z if j < i else one, m, format="csr")
        c.append(m)
    n = [x.T @ x for x in c]
    H = sum(e * x for e, x in zip(s.e, n)).astype(complex)
    for b in np.where(s.V > 0)[0]:
        R = sum(s.lam[b, k] * (c[k].T @ c[s.to[b, k]]) for k in range(12))
        H = H + s.V[b] / 2 * (R @ R.conj().T - sum(abs(s.lam[b, k]) ** 2 * n[k] for k in range(12)))
    f = np.where(np.isclose(sum(n).diagonal(), 4))[0]
    w = np.linalg.eigvalsh(H.tocsr()[f][:, f].toarray())
    B.report("small: ten lowest levels against operators on every state (meV)", abs(w[:10] - E[:10]).max(), 1e-7)
    hf = s.mean_field(4)
    print(f"      mean field lies {hf - w[0]:.3f} meV above the exact energy")
    B.report("small: mean field below the exact energy by (meV)", max(0, w[0] - hf), 1e-9)


def band():
    import check_charge_wave as W
    m, s = W.Pair(GR), Band(GR, 36)
    n = 2 * W.N
    D, a = -np.eye(n, dtype=complex) / 2, m.A * W.N                                            # P - 1/2 with P = 0
    X = -np.einsum("q,qij->ij", m.VF / a, np.matmul(np.matmul(m.F[0], D), m.F[0].conj().transpose(0, 2, 1)))
    rho = 2 * sum(np.einsum("qij,ji->q", f, D) for f in m.F)
    w = m.V / a * rho[::-1]
    w[m.zero] = 0
    H = np.diag(m.e[0]) + X + np.tensordot(w, m.F[0], 1)
    got = np.array([np.linalg.eigvalsh(H[2 * m.k.index((x // 6, y // 6)):][:2, 2 * m.k.index((x // 6, y // 6)):][:, :2]) for x, y in s.k])
    d = got - s.two                                                                            # the q = 0 rule differs by one constant
    B.report("band: shape against the mean-field solve with empty flat bands (meV)", np.ptp(d), 1e-3)


def page(which):
    f = os.path.join(tempfile.mkdtemp(), "o.json")
    subprocess.run(["node", str(B.HERE / "magic_bench_driver.cjs"), f, "rival", which], check=True)
    return json.load(open(f))["rival"]


def rival(which):
    d = page(which)
    s = Band(d["q"], 21, d["keep"])
    s.states(7)
    B.report(f"{which}: band width (meV)", abs(s.W - d["W"]), 1e-6)
    low = sorted(((e, tuple(x["k"])) for x in d["secs"] for e in x["E"]))
    gs = [k for _, k in low[:3]]
    ask = gs + [k for k in dict.fromkeys(k for _, k in low[3:]) if k not in gs][:2]
    out = {k: s.solve(s.ix[k]) for k in ask}
    B.report(f"{which}: two lowest levels at {len(ask)} momenta (meV)", max(abs(np.array(x["E"]) - out[tuple(x["k"])][0]).max() for x in d["secs"] if tuple(x["k"]) in out), 1e-4)
    trip, rest = list(itertools.combinations(range(21), 3)), {}
    at = {sum(1 << i for i in t): n for n, t in enumerate(trip)}
    rho = np.zeros((1330, 1330), complex)
    for k in gs:
        K, v = s.ix[k], out[k][1]
        r, c, x = [], [], []
        for t in itertools.combinations(range(7), 3):
            keep = (1 << s.occ[K][:, list(t)]).sum(1)
            c += [at[z] for z in keep]
            r += [rest.setdefault(z, len(rest)) for z in s.b[K] - keep]
            x.append(v * (-1) ** (sum(t) - 3))
        m = sp.csr_matrix((np.concatenate(x), (r, c)), shape=(5985, 1330))
        rho += (m.T @ m.conj()).toarray() / 105
    xi = -np.log(np.sort(np.linalg.eigvalsh(rho))[::-1][:800])
    B.report(f"{which}: 700 lowest entanglement levels", abs(xi[:700] - np.array(d["xi"][:700])).max(), 1e-3)
    S = sum(out[k][2] for k in gs) / 3
    B.report(f"{which}: charge ripple at the wave's spacing", abs(max(S[b] for b in range(len(s.Q)) if (s.Q[b][0] % 21, s.Q[b][1] % 21) in ((7, 7), (14, 14))) / 21 - d["SK"]), 1e-4)
    dens = {}
    for k in gs:                                                                               # occupation of each orbital
        for p in range(7):
            np.add.at(dens.setdefault("n", np.zeros(21)), s.occ[s.ix[k]][:, p], abs(out[k][1]) ** 2 / 3)
    own = np.array([(abs(s.lam[b]) ** 2 * dens["n"][s.to[b]]).sum() for b in range(len(s.Q))])
    pair = {tuple(p[:2]): p[2] for p in d["pair"]}
    B.report(f"{which}: where the other electrons sit, every harmonic", max(abs((S[b] - own[b]) / 147 - pair[q]) for b, q in enumerate(s.Q)), 1e-4)
    B.report(f"{which}: other electrons, all 21 cells added", abs(sum(d["cells"]) / 21 - 6), 1e-9)   # its 21 x 21 cells hold the patch 21 times
    steps = xi[105] - xi[104], xi[637] - xi[636]
    hf = s.mean_field(7)
    print(f"      three ground states within {low[2][0] - low[0][0]:.3f}, next {low[3][0] - low[2][0]:.3f} meV up; step at 105 {steps[0]:.2f}, at 637 {steps[1]:.2f}; page says {d['state']}; mean field {hf - low[0][0]:.2f} meV too high")
    B.report(f"{which}: verdict differs from the entanglement step", float(d["state"] != ("wave" if steps[0] > steps[1] else "fci")), .5)


if __name__ == "__main__":
    for part in sys.argv[1:] or ["small", "band", "real", "flat"]:
        rival(part) if part in ("real", "flat") else globals()[part]()
    print("ALL PASS" if not B.bad else "FAILED: " + "; ".join(B.bad))
    sys.exit(bool(B.bad))
