"""Does the flattest band stay on AA patches when the layers buckle (extra spacing at AA)? It does not, reliably.

Usage: python analysis/check_buckling.py   (numpy only; a few seconds)
"""
from multiprocessing import Pool

from check_page_claims import _case

CASES = [dict(m=m, corr=x) for m in (3, 4) for x in (0, .01, .02, .03, .04, .05, .06, .08, .1, .15)]

if __name__ == "__main__":
    with Pool(4) as pool:
        for k, r in zip(CASES, pool.map(_case, CASES, chunksize=1)):
            print(f"m={k['m']} buckling {k['corr']:.2f} a: narrowest {r['narrowest']:.1e} t at E={r['energy']:.3f}, AA ×{r['AA']:.1f}, manifold {r['manifold']:.3f} t")
