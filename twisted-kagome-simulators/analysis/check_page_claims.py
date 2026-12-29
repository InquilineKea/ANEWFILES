"""Do the first model's physics claims survive the current page model (3D distance law, sixfold twist centre)?

Narrowest top-manifold band per setting: width over a k sample, and its AA weight at Gamma relative to an even spread.
Usage: python analysis/check_page_claims.py   (numpy only; about 20 s) -> analysis/page_claims.json
"""
import json
import os
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np  # noqa: E402

from kagome_core import MoireParams, SQ3, TAU, _rot, moire_build, moire_hk


def run(nk=4, **kw):
    p = MoireParams.page(**kw)
    sc = moire_build(p)
    N, n = 3 * p.m ** 2 + 3 * p.m + 1, 6 * (3 * p.m ** 2 + 3 * p.m + 1)
    S1, S2 = sc.S1, sc.S2
    B = TAU * np.linalg.inv(np.array([S1, S2])).T
    ks = [(i * B[0] + j * B[1]) / nk for i in range(nk) for j in range(nk)] + [(2 * B[0] + B[1]) / 3]
    ev = np.array([np.linalg.eigvalsh(moire_hk(sc, k)) for k in ks])
    w = ev.max(0) - ev.min(0)
    b = n - 2 * N + int(np.argmin(w[n - 2 * N:]))
    e, v = np.linalg.eigh(moire_hk(sc, [0., 0.]))
    th = np.arccos((3 * p.m ** 2 + 3 * p.m + .5) / N)
    g = np.array([[TAU, -TAU / SQ3], [0, 2 * TAU / SQ3]])
    g = np.vstack([g, -g.sum(0)])
    f = sum(np.cos(sc.xy @ (_rot(q, -th / 2) - _rot(q, th / 2))) for q in g)
    aa = f > 1.5
    # near-degenerate partners share weight, so average over them
    sel = np.abs(e - e[b]) < 1e-6
    rho = (np.abs(v[:, sel]) ** 2).mean(1)
    return dict(theta=float(np.degrees(th)), LM=float(np.linalg.norm(S1)), manifold=float(ev[:, n - 2 * N:].max() - ev[:, n - 2 * N:].min()),
                narrowest=float(w[b]), energy=float(e[b]), AA=float(rho[aa].sum() / aa.mean()))


def _case(kw):
    return run(**({"m": 3} | kw))


if __name__ == "__main__":
    cases = {f"m={m}": dict(m=m) for m in (1, 2, 3, 4, 5)}
    cases |= {"flux 60": dict(flux=60), "flux 167.5": dict(flux=167.5), "breath 0.17": dict(breath=.17), "corr 0.1": dict(corr=.1),
              "gamma 10": dict(gamma=10), "gamma 30": dict(gamma=30), "tp 0.1": dict(tp=.1), "tp -0.267": dict(tp=-.267), "d 0.82": dict(d=.82)}
    order = sorted(cases, key=lambda c: -cases[c].get("m", 3))
    with Pool(min(4, os.cpu_count() or 1)) as pool:
        out = dict(zip(order, pool.starmap(_case, [(cases[c],) for c in order], chunksize=1)))
    out = {c: out[c] for c in cases}
    for k, r in out.items():
        print(f"{k:12s} θ {r['theta']:5.2f}  manifold {r['manifold']:.3f}  narrowest {r['narrowest']:.1e} at E={r['energy']:.3f}  AA ×{r['AA']:.1f}")
    L, W = zip(*[(out[f"m={m}"]["LM"], out[f"m={m}"]["narrowest"]) for m in (1, 2, 3, 4, 5)])
    s = np.polyfit(L, np.log(W), 1)
    out["slope_per_a"] = float(s[0])
    print("ln(width) vs L_M: slope %.2f per a, max residual %.2f" % (s[0], np.abs(np.polyval(s, L) - np.log(W)).max()))
    Path(__file__).with_name("page_claims.json").write_text(json.dumps(out, indent=1))
