# Claim checks

## Current page model

Both pages now use the published hopping form t⊥·exp(−γ(r−d)/d) in the 3D distance, twisted about a
hexagon centre (`MoireParams.page()`). `MoireParams()` still gives the first model, so the table
further down reproduces.

| Script | What it checks | Last result |
|---|---|---|
| `check_moire_page.py` | page's band solver vs numpy; sixfold symmetry of the twist centre | 1.7e-14 over 18 solves; C6 holds to 1e-14 for the hexagon centre, broken at 3e-3 to 7e-3 for a site centre |
| `check_page_claims.py` | first model's physics claims under the new model | see below |
| `check_buckling.py` | AA localisation when AA patches are spaced wider | not robust, see below |
| `check_surface_states.py` | Fermi arcs vs a 700-cell slab; net edge modes vs C(kz) | 4e-14; 50 of 50 planes |
| `check_monte_carlo.cjs` | page's Monte Carlo vs exact enumeration, all spin couplings on (10 sites) | within 0.5σ |
| `exact_ising.py` | exact Ising curves (Kac–Ward) drawn on the page | kagome Tc 2.1433, residual entropy 0.5018 |
| `validate_weyl_detector.py` | Weyl-node detector vs brute-force referee | 44/44 |

Under the new model:

- The narrowest band falls from 7.0e-4 t (21.8°) to 9.9e-9 t (6.0°), about exp(−1.6 L_M/a). The whole
  manifold does not collapse: it widens slightly, 0.335 to 0.408 t.
- At rigid spacing the narrowest band prefers AA (×3.5 to ×9.2), including at flux 60° and breathing 0.17.
- With 0.01–0.03 a of extra spacing at AA, the narrowest band is often no longer an AA state. The trend is
  not monotone, because the AA states sink through the manifold.
- The very flat band near flux 167.5° belonged to the first model. The narrowest there is now 5e-2 t.

Widths are maxima over a k sample, so they are lower bounds.

## First model

`kagome_core.py` is an independent numpy implementation of both pages' models. It agrees with
the moiré page's JavaScript solver to 2e-14 on eigenvalues across bias, flux, breathing, slide
and negative t⊥. `check_claims.py` re-tests the quantitative claims made about the pages and
writes `claims_report.json` (about 30 s; add `--quick` for a smaller run). Needs numpy only.

Results from the last run:

| ID | Claim | Verdict |
|---|---|---|
| M1 | m=3 defaults: manifold 0.425 t, 17 gapped pieces, narrowest 4.3e-4 t | partly holds: width reproduces; denser sampling gives 13 pieces and 4.7e-4 t. Piece counts depend on k sampling |
| M2 | Narrowest manifold states sit on AA patches | holds: ×6.8 over an even spread (the page's ×3.4 used a wider window holding 2 states) |
| M3 | Narrowest width falls ~exponentially with moiré period | holds: slope −1.11 per a of L_M. The page's 5-k values are lower bounds, 1.1–1.8× too small |
| M4 | Flux 60° delocalises the flat states and removes the AA preference | **fails**: AA ×4.4 survives. The earlier ×0.92 came from a stale-energy bug, since fixed |
| M5 | (new) AA preference survives breathing δ | holds (×5.5–6.8), but breathing keeps the monolayer flat band exactly flat, so it does not discriminate |
| W1 | Default Weyl block: 2 + 2 nodes at kz = ±2.556, ±0.586 | holds (brute-force 3D scan agrees) |
| W2 | The Chern-jump detector finds the nodes | partly held (37/40). Replaced: the page's detector now verifies gap convergence and Berry charge; 44/44 in `validate_weyl_detector.py` |
| S1, S2 | κ twist-lock and γ = 1 spin gauge are pure gauge | hold, exactly (analytic) |

M4 plus M5 shift the interpretation. AA confinement survives flux, which destroys the monolayer
flat band, so the narrow states are not just compact localised states selected by stacking.
Moiré-confined bound states in the AA potential fit better, together with the exponential
width-vs-L_M trend.
