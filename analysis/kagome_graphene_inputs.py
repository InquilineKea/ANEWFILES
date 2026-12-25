"""Turns published kagome-graphene numbers (Wu et al., arXiv 2108.07641) into the moiré page's inputs, and tests the step.

The sheet has six p_z orbitals per cell: carbon triangles (1.424 Å bonds) joined by 1.353 Å links. Its flat band lives on the
links, which form a kagome lattice, so the page uses one orbital per link.

  python kagome_graphene_inputs.py            check the inputs against the six-orbital model and the published DFT bands (~20 s)
  python kagome_graphene_inputs.py --shear    shear stiffness from GFN1-xTB (needs tblite and ase; a few minutes)
"""
import sys

import numpy as np

S3, A, LINK = np.sqrt(3), 5.20, 1.353
RING, JOIN, V_PI, V_SIGMA = -6., -3., 3., .5  # eV
D0, C0, DECAY = 3.20, 1.35, .184 * A          # Å
T, TP, GAMMA, D_AB = 1.5, .497, 6.0, 3.07     # what the page uses; T in eV, TP in units of T
CELL = np.array([[A, 0], [A / 2, A * S3 / 2]])
SITE = np.array([[0, 0], [A / 2, 0], [A / 4, A * S3 / 4]])
UP, HEX = np.array([A / 4, A * S3 / 12]), np.array([.75 * A, S3 / 4 * A])
AXIS = (UP - SITE) / np.linalg.norm(UP - SITE, axis=1)[:, None]


def rot(v, q):
    return v @ np.array([[np.cos(q), np.sin(q)], [-np.sin(q), np.cos(q)]])


def bands(m, z, six, frac, sign=-1):
    """Rigid twisted bilayer (m = 0: AA stacking). six: full model; otherwise one orbital per link with the page's law."""
    N = 3 * m * m + 3 * m + 1
    th = np.arccos((3 * m * m + 3 * m + .5) / N) if m else 0.
    s1 = rot(m * CELL[0] + (m + 1) * CELL[1], -th / 2) if m else CELL[0]
    S = np.array([s1, rot(s1, np.pi / 3)])
    pts = []
    for q in (-th / 2, th / 2):
        o = np.array([rot(i * CELL[0] + j * CELL[1] - HEX, q) for i in range(-20, 21) for j in range(-20, 21)])
        f = o @ np.linalg.inv(S) + 1e-9
        o = o[((f >= 0) & (f < 1)).all(1)]
        assert len(o) == N
        ends = (LINK / 2, -LINK / 2) if six else (0,)
        pts.append(np.array([c + rot(SITE[s] + e * AXIS[s], q) for c in o for s in range(3) for e in ends]))
    n, P, R = len(pts[0]), np.vstack(pts), []
    for R0 in [i * S[0] + j * S[1] for i in range(-4, 5) for j in range(-4, 5)]:
        M = np.zeros((2 * n, 2 * n))
        for l in range(2):
            d = np.linalg.norm(pts[l][None] + R0 - pts[l][:, None], axis=2)
            hop = np.where(abs(d - LINK) < .02, JOIN, np.where(abs(d - 1.428) < .02, RING, 0)) if six else np.where(abs(d - A / 2) < .02, -T, 0)
            M[l * n:(l + 1) * n, l * n:(l + 1) * n] = hop
        for R1, tr in ((R0, False), (-R0, True)):
            d = np.sqrt(((pts[1][None] + R1 - pts[0][:, None]) ** 2).sum(2) + z * z)
            if six:
                c2 = (z / d) ** 2
                v = -(V_PI * np.exp(-(d - C0) / DECAY) * (1 - c2) + sign * V_SIGMA * np.exp(-(d - D0) / DECAY) * c2)
            else:
                v = T * TP * np.exp(-GAMMA * (d - D_AB) / D_AB)
            v = np.where(d < 11.5, v, 0)
            if tr:
                M[n:, :n] = v.T
            else:
                M[:n, n:] = v
        R.append((R0, M))
    B, out = 2 * np.pi * np.linalg.inv(S).T, []
    for k in np.array(frac) @ B:
        H = sum(M * np.exp(1j * ((P[None] + R0 - P[:, None]) @ k)) for R0, M in R)
        assert abs(H - H.conj().T).max() < 1e-9
        out.append(np.linalg.eigvalsh(H))
    E = np.array(out)
    return E, N


def main():
    K, M, G = (2 / 3, 1 / 3), (.5, 0), (0, 0)
    bad = 0

    def show(name, value, lo, hi):
        nonlocal bad
        ok = lo <= value <= hi
        bad += not ok
        print(f"{'pass' if ok else 'FAIL'}  {name:78s} {value:7.3f}   accepted {lo}–{hi}")
    far, _ = bands(0, 40., True, [G, K, M])
    mono = far[:, ::2] - far[:, 4:5]
    show("one sheet, Dirac point above the flat band (paper's fitted curve: 3.5 eV)", mono[1, 3], 3.4, 3.6)
    show("one sheet, first band above it at M (paper's fitted curve: 2.5 eV)", mono[2, 3], 2.4, 2.6)
    for sign, name in ((-1, "opposite signs"), (1, "same sign, as printed")):
        e, _ = bands(0, D0, True, [G, K, M], sign)
        split = e[1:, 5] - e[1:, 4]
        if sign < 0:
            show("AA splitting of the flat band at K, eV (published DFT 0.87)", split[0], .77, .97)
            show("  at M (published DFT 0.83)", split[1], .73, .93)
        else:
            print(f"      with the {name}: {split[0]:.3f} at K and {split[1]:.3f} at M, which DFT rules out")
    mesh = [G, M, K, (.21, .1)]
    for m, z in ((1, 3.07), (1, 3.20), (2, 3.07), (3, 3.07)):
        six, N = bands(m, z, True, mesh[:3] if m == 3 else mesh)
        one, _ = bands(m, z, False, mesh[:3] if m == 3 else mesh)
        a, b = six[:, 4 * N:6 * N], -one[:, ::-1][:, :2 * N]      # flat group; the page's energies are upside down
        show(f"m={m}, {z:.2f} Å: page model against six orbitals, rms meV ({np.ptp(a):.2f} eV wide{', not in the fit' if m == 3 else ''})", 1e3 * np.std(a - b), 0, 20)
    print("all passed" if not bad else f"{bad} FAILED")
    sys.exit(bool(bad))


def shear(kind, n, a0):
    from ase import Atoms
    from ase.optimize import BFGS
    from tblite.ase import TBLite
    pts = [[0, 0], [0, a0 / S3]] if kind == "graphene" else [s * a0 / A + e * u for s, u in zip(SITE, AXIS) for e in (LINK / 2, -LINK / 2)]

    def energy(a, e=0.):
        x = Atoms("C" * len(pts), [[*np.array(p) * a / a0, 10] for p in pts], cell=[[a, 0, 0], [a / 2, a * S3 / 2, 0], [0, 0, 20]], pbc=True).repeat((n, n, 1))
        x.set_cell(x.cell @ np.diag([1 + e, 1 / (1 + e), 1]), scale_atoms=True)
        x.calc = TBLite(method="GFN1-xTB", verbosity=0)
        BFGS(x, logfile=None).run(fmax=.005, steps=60)
        return x.get_potential_energy() / n / n
    g = a0 * np.array([.985, .995, 1.005, 1.015])
    c = np.polyfit(g, [energy(x) for x in g], 2)
    a = -c[1] / 2 / c[0]
    area, es = a * a * S3 / 2, np.array([-.012, 0, .012])
    bulk, mu = c[0] * a * a / 2 / area, np.polyfit(np.log1p(es), [energy(a, e) for e in es], 2)[0] / 2 / area
    print(f"{kind}, {n}×{n} cells: a = {a:.3f} Å, shear {mu:.2f} eV/Å² = {16.0218 * mu:.1f} N/m, λ/μ = {bulk / mu - 1:.2f}")


if __name__ == "__main__":
    if "--shear" in sys.argv:
        shear("graphene", 7, 2.46)   # control: about 145 N/m in DFT. Sizes divisible by 3 hit the Dirac point and fail
        shear("kagome graphene", 4, A)
        shear("kagome graphene", 5, A)
    else:
        main()
