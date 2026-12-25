"""Referee for the moiré page's physics, using different methods from the page wherever one exists.

  bands   matrix rebuilt here from the atom positions, solved by LAPACK
  relax   the elastic + stacking energy written down directly and minimised by scipy, instead of the page's force iteration
  chern   Kubo formula for the total, and a much finer mesh to test which numbers are marked uncertain
  scf     plain mixing from another start, instead of Anderson mixing; plus Mielke's exact result
  arpes   projection of the folded state at k = K - G, instead of solving at K
  stm     direct lattice sum
  AA      eigenstate with most weight at the twist centre, instead of overlap with a reference orbital

Usage: python analysis/check_moire_physics.py [a|b|c]   (needs scipy, and node on PATH; about a minute)
"""
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE, TAU, S3 = Path(__file__).parent, 2 * np.pi, np.sqrt(3)
bad = []


def report(name, value, limit):
    ok = value < limit
    bad.extend([] if ok else [name])
    print(f"{'pass' if ok else 'FAIL'}  {name:62s} {value:.2e}  (limit {limit:.0e})")


CACHE = {}


def bonds(p, g, s):
    """Every hopping i -> j as (i, j, displacement, amplitude), found from the atom positions alone."""
    key = json.dumps([p, s])
    if key in CACHE:
        return CACHE[key]
    R, R0 = np.c_[g["X"], g["Y"], g["Z"]], np.c_[g["X0"], g["Y0"]]
    L, Q = np.array(g["L"]), np.array(g["Q"])
    same = L[:, None] == L[None]
    acw = same & ((Q[:, None] + 1) % 3 == Q[None])  # i → j runs anticlockwise
    r, out = .5 * (1 + p["breath"]), []
    for u in range(-3, 4):
        for v in range(-3, 4):
            T = u * np.array(g["S1"]) + v * np.array(g["S2"])
            d = R[None] - R[:, None] + np.r_[T, 0]          # d[i, j] = r_j - r_i
            d0 = np.hypot(*np.moveaxis(R0[None] - R0[:, None] + T, 2, 0))
            D = np.linalg.norm(d, axis=2)
            for len0, hop in {r: 1 - p["breath"], 1 - r: 1 + p["breath"]}.items():  # one entry when the two lengths agree
                i, j = np.nonzero(acw & (abs(d0 - len0) < 1e-6))
                out.append((i, j, d[i, j], -p["t"] * hop * np.exp(-3 * (D[i, j] / len0 - 1)) * (np.exp(1j * np.radians(p["flux"]) / 3) + 1j * s * p["lso"])))
            rho2 = d[..., 0] ** 2 + d[..., 1] ** 2
            r3 = p["d"] * (1 + np.log(1e4) / p["gamma"])
            i, j = np.nonzero((L[:, None] == 0) & (L[None] == 1) & (rho2 < min(4, r3 ** 2 - p["d"] ** 2)))
            out.append((i, j, d[i, j], p["tp"] * np.exp(-p["gamma"] * (D[i, j] - p["d"]) / p["d"]) + 0j))
    CACHE[key] = [np.concatenate(x) for x in zip(*out)]
    return CACHE[key]


def ham(p, g, k, s, grad=False):
    n = g["n"]
    i, j, d, a = bonds(p, g, s)
    ph = a * np.exp(-1j * (k[0] * d[:, 0] + k[1] * d[:, 1]))

    def fill(x):
        M = (np.bincount(j * n + i, x.real, n * n) + 1j * np.bincount(j * n + i, x.imag, n * n)).reshape(n, n)
        return M + M.conj().T
    H = fill(ph) + np.diag(np.where(np.array(g["L"]) == 1, .5, -.5) * p["V"])
    return (H, [fill(-1j * d[:, c] * ph) for c in (0, 1)]) if grad else H


def recip(g):
    return TAU * np.linalg.inv(np.array([g["S1"], g["S2"]])).T


def mesh(g, nk):
    B = recip(g)
    return [(i * B[0] + j * B[1]) / nk for i in range(nk) for j in range(nk)]


def check_relax(c):
    p, g = c["p"], c["g"]
    rot = lambda v, a: np.array([np.cos(a) * v[0] - np.sin(a) * v[1], np.sin(a) * v[0] + np.cos(a) * v[1]])
    G = np.array([[TAU, -TAU / S3], [0, 2 * TAU / S3]])
    G = np.vstack([G, -G.sum(0)])
    dG = np.array([rot(v, -g["th"] / 2) - rot(v, g["th"] / 2) for v in G])
    phase = G @ np.array([p["sx"], p["sy"]])
    n, B = 30, recip(g)
    ij = np.array([(i, j) for i in range(n) for j in range(n)]) / n
    X = ij @ np.array([g["S1"], g["S2"]])
    qs = np.array([a * B[0] + b * B[1] for a in range(-9, 10) for b in range(-9, 10) if a > 0 or (a == 0 and b > 0)])
    qs = qs[np.hypot(*qs.T) < 7.01 * np.hypot(*B[0])]      # more harmonics than the page, cut by a circle
    C, S = np.cos(X @ qs.T), np.sin(X @ qs.T)
    V0, lam, mu = p["vs"] / 4.5, p["lam"], 1.

    def energy(z):  # per area: two layers at ±u/2, strain energy + stacking energy
        a = z.reshape(4, -1) * 1e-2
        q2, qa, qb = (qs ** 2).sum(1), qs[:, 0] * a[0] + qs[:, 1] * a[2], qs[:, 0] * a[1] + qs[:, 1] * a[3]
        el = lambda ux, uy, dv: ((lam + mu) * dv ** 2 + mu * q2 * (ux ** 2 + uy ** 2)).sum() / 4   # ⟨cos²⟩ = 1/2, energy ½(...)
        E = 2 * .25 * (el(a[0], a[2], qa) + el(a[1], a[3], qb))
        u = np.c_[C @ a[0] + S @ a[1], C @ a[2] + S @ a[3]]
        arg = X @ dG.T + phase + u @ G.T
        E += V0 * np.cos(arg).sum(1).mean()
        f = -V0 * np.sin(arg) @ G / len(X)
        gr = np.array([f[:, 0] @ C, f[:, 0] @ S, f[:, 1] @ C, f[:, 1] @ S])
        k = 2 * .25 * .5
        gr += k * np.array([(lam + mu) * qa * qs[:, 0] + mu * q2 * a[0], (lam + mu) * qb * qs[:, 0] + mu * q2 * a[1],
                            (lam + mu) * qa * qs[:, 1] + mu * q2 * a[2], (lam + mu) * qb * qs[:, 1] + mu * q2 * a[3]])
        return E * 1e6, gr.ravel() * 1e4

    r = minimize(energy, np.zeros(4 * len(qs)), jac=True, method="L-BFGS-B", options=dict(maxiter=5000, ftol=1e-16, gtol=1e-9))
    a = r.x.reshape(4, -1) * 1e-2
    P0 = np.c_[g["X0"], g["Y0"]]
    c_, s_ = np.cos(P0 @ qs.T), np.sin(P0 @ qs.T)
    u = np.c_[c_ @ a[0] + s_ @ a[1], c_ @ a[2] + s_ @ a[3]]
    page = (np.c_[g["X"], g["Y"]] - P0) * np.where(np.array(g["L"]) == 1, 2, -2)[:, None]
    return abs(u - page).max(), abs(page).max()


def links(p, g, groups, nk):
    """Link-variable Chern numbers on a much finer mesh than the page uses, to test its reliability mark."""
    B, n, pos = recip(g), g["n"], np.c_[g["X"], g["Y"]]
    v = {(i, j): np.linalg.eigh(ham(p, g, (i * B[0] + j * B[1]) / nk, 1))[1] for i in range(nk) for j in range(nk)}
    get = lambda i, j: v[i % nk, j % nk] * np.exp(-1j * pos @ ((i // nk) * B[0] + (j // nk) * B[1]))[:, None]
    C = np.zeros(len(groups))
    for i in range(nk):
        for j in range(nk):
            c = [get(i, j), get(i + 1, j), get(i + 1, j + 1), get(i, j + 1)]
            for q, (a, b) in enumerate(groups):
                z = 1
                for x, y in zip(c, c[1:] + c[:1]):
                    z = z * np.linalg.det(x[:, a:b + 1].conj().T @ y[:, a:b + 1])
                C[q] -= np.angle(z) / TAU
    return C


def kubo(p, g, groups, nk):
    F = np.zeros(len(groups))
    area = abs(np.linalg.det(recip(g)))
    for k in mesh(g, nk):
        H, dH = ham(p, g, k + 1e-3, 1, grad=True)
        e, v = np.linalg.eigh(H)
        vx, vy = (v.conj().T @ x @ v for x in dH)
        for i, (a, b) in enumerate(groups):
            inn = np.arange(a, b + 1)
            out = np.setdiff1d(np.arange(len(e)), inn)
            F[i] += (-2 * np.imag(vx[np.ix_(inn, out)] * vy[np.ix_(out, inn)].T) / (e[inn][:, None] - e[out][None]) ** 2).sum()
    return F * area / nk ** 2 / TAU


def scf(p, g, U, nu, nd, Ne, steps=400, kT=.005):
    H0 = [(ham(p, g, k, 1), ham(p, g, k, -1)) for k in mesh(g, 3)]
    for it in range(steps):
        sol = [[np.linalg.eigh(h[s] + np.diag(U * (nd, nu)[s])) for s in (0, 1)] for h in H0]
        ev = np.concatenate([x[0] for q in sol for x in q])
        lo, hi = ev.min() - 1, ev.max() + 1
        for _ in range(80):
            mu = (lo + hi) / 2
            lo, hi = (mu, hi) if (1 / (1 + np.exp(np.clip((ev - mu) / kT, -500, 500)))).sum() / 9 < Ne else (lo, mu)
        new, E = [0, 0], 0
        for q in sol:
            for s in (0, 1):
                f = 1 / (1 + np.exp(np.clip((q[s][0] - mu) / kT, -500, 500)))
                new[s] = new[s] + (abs(q[s][1]) ** 2 @ f) / 9
                ff = f[(f > 1e-14) & (f < 1 - 1e-14)]
                E += ((q[s][0] * f).sum() + kT * (ff * np.log(ff) + (1 - ff) * np.log(1 - ff)).sum()) / 9
        E -= U * (nu * nd).sum()
        err = max(abs(new[0] - nu).max(), abs(new[1] - nd).max())
        if err < 1e-8:
            break
        nu, nd = .6 * nu + .4 * new[0], .6 * nd + .4 * new[1]
    return nu, nd, E, it


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "all"
    if part == "all":  # independent parts side by side
        ps = [subprocess.Popen([sys.executable, __file__, x]) for x in "abc"]
        sys.exit(any([q.wait() for q in ps]))
    if len(sys.argv) > 2:
        D = json.load(open(sys.argv[2]))
    else:
        f = os.path.join(tempfile.mkdtemp(), "o.json")
        subprocess.run(["node", str(HERE / "moire_page_driver.cjs"), f, part], check=True)
        D = json.load(open(f))
    print(f"--- part {part}")
    if D["bands"]:
        report("band energies, 12 parameter sets (t)", max(abs(np.linalg.eigvalsh(ham(c["p"], c["g"], c["k"], c["s"])) - c["ev"]).max() for c in D["bands"]), 1e-9)
    for c in D["relax"]:
        e, size = check_relax(c)
        report(f"relaxed positions, m={c['p']['m']} pull={c['p']['vs']} (largest shift {size:.3f} a)", e, 1e-5)
    for c in D["chern"] if part in "bc" else []:
        rows, groups = c["r"], [r["g"] for r in c["r"]]
        if (c["p"]["m"] == 2) != (part == "c"):
            continue
        page, ok = np.array([r["C"] for r in rows]), np.array([r["worst"] < .5 for r in rows])
        fine = links(c["p"], c["g"], groups, 40)
        label = f"m={c['p']['m']} relax={c['p']['relax']}"
        print("      page  ", " ".join(f"{x:+.0f}{'' if o else '?'}" for x, o in zip(page, ok)), "\n      40×40 ", " ".join(f"{x:+.0f}" for x in fine))
        report(f"Chern numbers not marked uncertain ({ok.sum()} of {len(ok)}), {label}", abs(fine - page)[ok].max(), 1e-6)
        whole = [[groups[0][0], groups[-1][1]]]
        report(f"  sum of all groups against the Kubo formula, {label}", abs(kubo(c["p"], c["g"], whole, 16)[0] - page.sum()), .02)
    for c in D["scf"]:
        g, nu, nd = c["g"], np.array(c["nu"]), np.array(c["nd"])
        a, b, E, it = scf(c["p"], g, c["U"], nu, nd, 10 * g["N"], steps=1)
        report(f"mean field is a fixed point, U={c['U']} {c['seed']} tp={c['p']['tp']} (M={c['M']:.3f})", max(abs(a - nu).max(), abs(b - nd).max()), 1e-5)
        q = 10 * g["N"] / g["n"] / 2
        s = np.where((np.array(g["L"]) == 1) & (c["seed"] == "afm"), -1, 1)
        a, b, E, it = scf(c["p"], g, c["U"], q + .13 * s, q - .13 * s, 10 * g["N"])
        report(f"  same energy by plain mixing from a strong start ({it} steps)", abs(E - c["E"]), 1e-4)
        a, b, E, it = scf(c["p"], g, c["U"], q + .05 * s, q - .05 * s, 10 * g["N"])   # may settle in a higher solution, never a lower one
        where = "same solution" if abs(E - c["E"]) < 1e-4 else f"stuck {E - c['E']:.3f} t higher"
        report(f"  a weak start finds nothing lower ({where})", max(c["E"] - E, 0), 1e-4)
        if c["p"]["tp"] == 0:
            report("  Mielke: |moment| = one per kagome cell", abs(c["Mabs"] - 2 * g["N"]), 1e-4)
    for c in D["arpes"]:
        g, K = c["g"], np.array(c["K"])
        G = np.array([3, -2]) @ recip(g)
        e, v = np.linalg.eigh(ham(c["p"], g, K - G, 1))
        amp = np.where(np.array(g["L"]) == 1, 1, c["att"]) * np.exp(-1j * np.c_[g["X"], g["Y"]] @ G)
        w = abs(amp @ v) ** 2
        cum = lambda e, w: np.array([w[e < x].sum() for x in np.linspace(-4.5, 3, 40)])
        report(f"ARPES weights, m={c['p']['m']} tp={c['p']['tp']}", abs(cum(e, w) - cum(np.array(c["ev"]), np.array(c["w"]))).max(), 1e-4)
    for c in D["ring"]:  # at each momentum, the eigenstate with most weight near the twist centre
        g = c["g"]
        S, P, E, W = np.array([g["S1"], g["S2"]]), np.c_[g["X"], g["Y"]], [], []
        near = np.min([np.hypot(*(P + np.array([u, v]) @ S).T) for u in range(-2, 3) for v in range(-2, 3)], axis=0) < 1.05
        for k in c["ks"]:
            e, v = np.linalg.eigh(ham(c["p"], g, k, 1))
            w = (abs(v[near]) ** 2).sum(0)
            E.append(e[w.argmax()])
            W.append(w.max())
        print(f"      AA state, tp={c['p']['tp']}: page {c['r']['w']:.2e} t wide, {100 * c['r']['on']:.1f}% inside; here {np.ptp(E):.2e} t, {100 * min(W):.1f}% at worst")
        report("AA state followed through crossings: width", abs(np.ptp(E) - c["r"]["w"]), 1e-7)
    for c in D["stm"]:
        g, nx, psi = c["g"], c["nx"], np.array(c["ur"]) + 1j * np.array(c["ui"])
        img = np.zeros(nx * nx)
        S = np.array([g["S1"], g["S2"]])
        for a in range(nx):
            for b in range(nx):
                r, t = np.array([a, b]) @ S / nx, 0
                for u in range(-2, 3):
                    for v in range(-2, 3):
                        P = np.c_[g["X"], g["Y"]] + np.array([u, v]) @ S
                        d = np.sqrt(((P - r) ** 2).sum(1) + (g["zmax"] / 2 + c["tip"] - np.array(g["Z"])) ** 2)
                        t = t + (psi * np.exp(1j * P @ c["k"] - c["kap"] * d)).sum()
                img[a * nx + b] = abs(t) ** 2
        report("STM image, relative to its brightest point", abs(img - c["img"]).max() / img.max(), 2e-2)
    print("all passed" if not bad else f"{len(bad)} FAILED")
    sys.exit(bool(bad))
