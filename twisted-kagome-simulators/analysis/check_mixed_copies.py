"""Referee for the moiré page's test with electrons free to share all four copies (two spins, two valleys).

The page starts its search inside one spin and lists every two-electron collision. Here the energy is built from density waves of the total
charge, and a large fine on S-S+ in each valley pushes every state with more spin out of the way, so the lowest level left has the wanted spin.

  spin   one valley, 15 cells: every level of 5 aligned electrons must come back when one or two spins are turned
  real   page against this script, 1.08 deg on hBN, eps = 10
  weak   the same at eps = 40, where copies nearly tie

Usage: python analysis/check_mixed_copies.py [spin|real|weak ...]   (needs numpy, scipy, and node on PATH; one to two minutes a part)
"""
import itertools
import json
import math
import os
import subprocess
import sys
import tempfile

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

import check_fractional_rival as R
import check_magic_bench as B

R.PATCH[15] = ((5, 1), (0, 3))
N = 15


class Copies:
    def __init__(s, q, die):
        R.DIE = die
        b = s.b = R.Band(q, N)
        s.neg = np.array([b.ix[(-x) % N, (-y) % N] for x, y in b.k])
        s.lam = [b.lam, b.lam[b.minus][:, s.neg].conj()]                                       # other valley by time reversal
        s.e = [b.e, b.e[s.neg]]
        s.memo = {}

    def basis(s, sh, K):
        """states as one integer, 15 bits per copy, sorted"""
        if (sh, K) not in s.memo:
            code, mom = np.zeros(1, np.int64), np.zeros((1, 2), int)
            for c, n in enumerate(sh):
                occ = np.array(list(itertools.combinations(range(N), n)), int).reshape(math.comb(N, n), n)
                b, p = (1 << occ).sum(1).astype(np.int64) << N * c, np.array(s.b.k)[occ].sum(1).reshape(-1, 2)
                code, mom = (code[:, None] + b).ravel(), (mom[:, None] + p).reshape(-1, 2) % N
            s.memo[sh, K] = np.sort(code[(mom == s.b.k[K]).all(1)])
        return s.memo[sh, K]

    @staticmethod
    def hop(code, j, i):
        """c+_i c_j on orbitals numbered through all copies: which states survive, the result and its sign"""
        ok = np.where((code >> j & 1 == 1) & ((code >> i & 1 == 0) | (i == j)))[0]
        a = code[ok] ^ (1 << j)
        sign = 1 - 2 * ((np.bitwise_count(a & (1 << j) - 1).astype(int) + np.bitwise_count(a & (1 << i) - 1)) % 2)
        return ok, a | (1 << i), sign

    def rho(s, sh, K, b):
        q = s.b.Q[s.b.minus[b]]
        st, K2 = s.basis(sh, K), s.b.ix[(s.b.k[K][0] + q[0]) % N, (s.b.k[K][1] + q[1]) % N]
        to, r, c, x = s.basis(sh, K2), [], [], []
        for f, n in enumerate(sh):
            for i in range(N if n else 0):
                ok, new, sign = s.hop(st, N * f + int(s.b.to[b, i]), N * f + i)
                r.append(np.searchsorted(to, new)), c.append(ok), x.append(sign * s.lam[f // 2][b, i])
        return sp.csr_matrix((np.concatenate(x), (np.concatenate(r), np.concatenate(c))), shape=(len(to), len(st)))

    def H(s, sh, K, fine=0.):
        st = s.basis(sh, K)
        H = sp.csr_matrix((len(st),) * 2, dtype=complex)
        for f in range(4):
            own = np.zeros(N)
            for b in range(len(s.b.Q)):
                own[s.b.to[b]] += s.b.V[b] / 2 * abs(s.lam[f // 2][b]) ** 2                    # an electron does not repel itself
            for i in range(N):
                H += sp.diags((st >> N * f + i & 1) * (s.e[f // 2][i] - own[i]))
        group = {}
        for b in np.where(s.b.V > 0)[0]:
            group.setdefault(tuple(s.b.to[b]), []).append(b)
        for g in group.values():
            W = sp.vstack([np.sqrt(s.b.V[b] / 2) * s.rho(sh, K, b) for b in g]).tocsr()
            H = H + W.conj().T.tocsr() @ W
        for v in (0, 1):
            if fine and sh[2 * v] and sh[2 * v + 1]:                                           # S+ turns a down spin up
                up = tuple(n + (f == 2 * v) - (f == 2 * v + 1) for f, n in enumerate(sh))
                to, r, c, x = s.basis(up, K), [], [], []
                for i in range(N):
                    ok, new, sign = s.hop(st, N * (2 * v + 1) + i, N * 2 * v + i)
                    r.append(np.searchsorted(to, new)), c.append(ok), x.append(sign)
                P = sp.csr_matrix((np.concatenate(x), (np.concatenate(r), np.concatenate(c))), shape=(len(to), len(st)))
                H = H + fine * (P.T @ P)
        return H.tocsr()

    def low(s, sh, K, fine=0., n=1):
        E, v = eigsh(s.H(sh, K, fine), n, which="SA", tol=1e-9, ncv=48)
        o = np.argsort(E)
        return E[o], v[:, o[0]]

    def ripple(s, sh, K, v):
        at = [b for b, (x, y) in sorted(enumerate(s.b.Q), key=lambda z: z[1]) if (x % N, y % N) == (5, 5)]
        b = next(b for b in at if s.b.q[b] < min(s.b.q[at]) + 1e-9)                            # three are equally short, and this patch tells them apart
        return (abs(s.rho(sh, K, b) @ v) ** 2).sum() / N


def spin():
    s, worst = Copies(R.GR, 10.), 0
    for K in range(0, N, 4):
        a = np.linalg.eigvalsh(s.H((5, 0, 0, 0), K).toarray())
        for sh in ((4, 1, 0, 0), (3, 2, 0, 0)):
            w = np.linalg.eigvalsh(s.H(sh, K).toarray())
            near = np.clip(np.searchsorted(w, a), 1, len(w) - 1)
            worst = max(worst, np.minimum(abs(w[near] - a), abs(w[near - 1] - a)).max())
    B.report("spin: all aligned levels return with 1 and 2 spins turned (meV)", worst, 1e-8)


def against(which):
    die = dict(real=10., weak=40.)[which]
    f = os.path.join(tempfile.mkdtemp(), "o.json")
    subprocess.run(["node", str(B.HERE / "magic_bench_driver.cjs"), f, "mix", str(die)], check=True)
    d = json.load(open(f))["mix"]
    s = Copies(d["q"], die)
    e0 = min(s.low((5, 0, 0, 0), K)[0][0] for K in range(N))
    cost, rip = 0, 0
    for i, row in enumerate(d["mix"]["t"]):
        for j, t in enumerate(row):
            E, v = s.low(tuple(t["sh"]), s.b.ix[tuple(t["k"])], fine=60.)
            r = s.ripple(tuple(t["sh"]), s.b.ix[tuple(t["k"])], v)
            print(f"      {i} in the other valley, {j} turned: page {t['e']:.5f}, here {E[0] - e0:.5f} meV; ripple {t['rip']:.4f}, {r:.4f}", flush=True)
            cost, rip = max(cost, abs(E[0] - e0 - t["e"])), max(rip, abs(r - t["rip"]))
    B.report(f"{which}: cost of every way to share (meV)", cost, 1e-3)
    B.report(f"{which}: charge ripple of the cheapest states", rip, 1e-3)
    # the page's momentum for each tile is the best one: solve the small sectors at every momentum
    miss = 0
    for i, j in ((0, 1), (1, 0), (0, 2)):
        t = d["mix"]["t"][i][j]
        miss = max(miss, t["e"] - min(s.low(tuple(t["sh"]), K, fine=60.)[0][0] - e0 for K in range(N)))
    B.report(f"{which}: anything cheaper at another momentum (meV)", max(0, miss), 1e-3)


if __name__ == "__main__":
    for part in sys.argv[1:] or ["spin", "real", "weak"]:
        spin() if part == "spin" else against(part)
    print("ALL PASS" if not B.bad else "FAILED: " + "; ".join(B.bad))
    sys.exit(bool(B.bad))
