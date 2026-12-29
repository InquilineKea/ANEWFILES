# Claim checks

## Current page model

Both pages now use the published hopping form t⊥·exp(−γ(r−d)/d) in the 3D distance, twisted about a
hexagon centre (`MoireParams.page()`). `MoireParams()` still gives the first model, so the table
further down reproduces.

| Script | What it checks | Last result |
|---|---|---|
| `check_moire_physics.py` | moiré page: bands, relaxation, Chern numbers, mean field, ARPES and STM, each against a separate method | bands 2e-14 t over 12 solves; relaxed positions to 1e-5 a; Chern numbers equal a 40×40 mesh and the Kubo total; Mielke's moment to 5e-9; mean-field energy 3e-12 from a different start |
| `check_magic_bench.py` | moiré page's magic-angle bench: strain, extra sheets, hBN, gating, kagome Dirac cones, each against a separate method | energies 5e-15 eV; Dirac shift under stretch to 0.2% of tight binding; 3 and 4 sheets match the √2 and golden-ratio rule; Chern ±1 equals Kubo; gating equals brute force |
| `check_charge_wave.py` | moiré page's charge density wave solve, against one density matrix of all 36 momenta that allows any pattern | energies to 3e-5 meV, wave to 1e-5 electrons, density at the AA spots to 1e-4; random starts reach the same √3 × √3 wave and never beat it |
| `check_fractional_rival.py` | moiré page's exact test of the wave against the fractional Chern insulator, rebuilt from density waves with ARPACK, plus operators on all 4096 states of a small patch | ten lowest levels of the small patch to 1e-12 meV; 21 cells: levels to 4e-10 meV, entanglement levels to 1e-9, both verdicts the same; band equals the mean-field solve with empty flat bands to 3e-6 meV |
| `check_mixed_copies.py` | moiré page's test with electrons free to share two spins and two valleys, rebuilt from total-charge waves with a fine on extra spin | all nine shares at ε = 10 and 40: costs to 1e-7 meV, charge ripple to 3e-5; aligned levels return when spins are turned, to 1e-12 meV |
| `check_band_in_field.py` | flat band in a magnetic field (Landau-level basis), dressed as on the page | free levels to 1e-10, exact identity for the overlaps to 1e-6 eV, state counts P±1, zero-field limit to 0.1 meV |
| `check_charge_background.py` | dressed flat band when the background charge is counted from a half-full pair, two separate sheets or empty bands, rebuilt from full density matrices; the page's verdict for each | energies to 1e-6 meV, overlaps to 1e-6, verdicts as in the table below |
| `check_parker_settings.py` | the exact solve at the settings of Parker et al. (arXiv 2112.13837), on patches where the wave fits and where it cannot; their top band in a field | widths within 3% of their Fig. 3, holes against electrons to 1e-6 meV, state counts P-1 |
| `check_twisted_mote2.py` | twisted MoTe₂ without a field: exact solve of the first hole band, five published parameter sets, patches where the tripled wave fits and where it cannot; compiles `exact_solve.cpp` | operators on every state 4e-13 meV; three published absolute energies to the accuracy of the plot; full band −1.0000. At filling 1/3 the winner depends on the patch, at 2/3 it does not, see below |
| `kagome_graphene_inputs.py` | converts published kagome-graphene numbers into the moiré page's inputs; tests that step against the paper's six-orbital model and DFT bands. `--shear` recomputes the stiffness | AA splitting 0.85 eV vs 0.83–0.87 in DFT; 9 meV rms at an angle left out of the fit; graphene control 136 N/m vs about 145 |
| `check_lattice_physics.py` | lattice page: neutron map, Hall conductivity against magnetization, Monte Carlo with electron feedback | map 6e-14; layer Chern number within 0.003; Monte Carlo within 0.5σ of exact enumeration (N = 15) |
| `material_inputs.py` | lattice page: converts published Co₃Sn₂S₂, HoAgGe and FeSn couplings to page units and checks them bond by bond; spin waves against neutron data; the four-orbital Co₃Sn₂S₂ electrons against a separate eight-band model; ordering temperatures from large runs (`stack_spins.c`) | bands 8e-6 t; 6 of 6 Weyl nodes; C(kz) on 49 of 49 planes; surface 3e-5 against a 900-cell slab; Hall signal within 2%. Ordering at 135, 9 and 1060 K against 175, 11.6 and 365 K measured |
| `check_free_spins.py` | lattice page: spins that point in any direction, against integration over every direction of every spin (3 and 5 spins, each coupling type in turn); temperature read back from torques; vector neutron map | energy and handedness within 3.7σ, loop phase within 1%; thermometer within 2%; map 1e-14 |
| `check_page_claims.py` | first model's physics claims under the new model | see below |
| `check_buckling.py` | AA localisation when AA patches are spaced wider | not robust, see below |
| `check_surface_states.py` | Fermi arcs vs a 700-cell slab; net edge modes vs C(kz) | 4e-14; 50 of 50 planes |
| `check_monte_carlo.cjs` | page's Monte Carlo vs exact enumeration, all spin couplings on (10 sites) | within 1.3σ |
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


Sign convention: the moiré page uses C = ∫Ω/2π with Ω = ∇×i⟨u|∇u⟩. The lattice page's C(kz) strip, node charges and Hall
signal share the opposite overall sign (that of Fukui, Hatsugai and Suzuki 2005). Only relative signs carry meaning there.

Correction: an earlier moiré page said relaxation destroys the flat band on AA. That came from ranking bands by energy, which
loses a state wherever it crosses another. Followed by its shape, the AA state survives with the old inputs (2e-6 t wide) and the new.

## Lattice page: what the materials do and do not reproduce

- Nothing was tuned to the ordering temperatures. Large periodic samples order at:

  | | free spins | locked spins | measured |
  |---|---|---|---|
  | Co₃Sn₂S₂ | 42 K | 135 K | 175 K |
  | FeSn | 340 K | 1060 K | 365 K |
  | HoAgGe | no √3×√3 order down to 6 K with a pull of 30 meV | 9 K | 11.6 K |

- The free-spin figures use classical arrows of length S. Counting S(S+1) instead of S² would raise them by up to 2 times
  (FeSn, S = 1) and 6 times (Co₃Sn₂S₂, S = 0.185), so the FeSn agreement is partly luck.
- FeSn's 340 K comes from samples of 648 to 10,800 spins: heat capacity peaks at 1.35 to 1.40 units, Binder curves cross
  near 1.42. Runs of a few hundred sweeps scatter by 10%.
- HoAgGe stays locked on the page. Its √3×√3 order comes back at a pull of about 120 meV, and no measured value was found.
- Tin and sulfur are drawn at their crystal sites (Co₃Sn₂S₂: R-3m, S at z = 0.283, arXiv 2102.07050) but carry no spin. With the
  sheets twisted by 7° some interlayer tin ends up 2.2 Å from cobalt instead of 2.69 Å, so that twist is not a realistic structure.
- Triangle phases (half the solid angle of three spins) are shown but do not act on the electrons, so the page has no
  topological Hall effect.
- The Co₃Sn₂S₂ spin waves miss two of the four measured energies by about 20%. Those couplings are the published fit.
- The electron paper leaves the relative sign of its two spin–orbit terms unclear. Opposite signs in the page's convention
  put the Weyl nodes 62 meV above the Fermi level (first-principles: 60); the other choice gives 22.
- The page drops the spin-flip part of that coupling, which changes the Hall signal by under 1%.
- The Hall signal comes out near 810 Ω⁻¹cm⁻¹ against 1130 measured.
- HoAgGe has two published coupling sets that disagree strongly. The page uses the empirical one plus dipoles (9 K). The
  first-principles set starts ordering at roughly twice the measured 11.6 K.

## Magic-angle bench: what it does and does not reproduce

- Graphene, with Koshino et al.'s tunnelling (80 / 98 meV), is flattest at 1.08°. Nothing was tuned to get that.
- Kagome graphene has a second kind of flat band. The top flat band narrows steadily with twist, but the Dirac cones at −t
  have a graphene-like magic angle. The bench puts it at 5.2°. The atom-by-atom solver with relaxation gives group widths of
  0.299, 0.150, 0.057, 0.010 and 0.020 t at 7.34, 6.01, 5.09, 4.41 and 3.89°, so the flattest allowed angle is 4.41°. Read
  the bench as good to about a degree for kagome.
- Gaps from gating are mean field, about 20 meV at the graphene magic angle with ε = 10. Transport gaps are far smaller.
- Not modelled: superconductivity, and relaxation under strain. The squeeze law (e per 0.41 Å) comes from the usual two-centre graphene hopping form.

## Charge density wave: what the solve finds

Hartree–Fock in the two flat bands with all four spin and valley copies, gates 20 nm away, ε = 10, densities counted from half
filling. Energies are per moiré cell, against the best state without a wave.

| setting | result |
|---|---|
| 1.08° on hBN (15 meV), ν = −3⅔ | √3 × √3 wave wins by 0.76 meV on 6×6 momenta, 0.61 on 12×12; gap 8.9 and 9.2 meV; 0.78 electrons in one cell of three, 0.11 in the others |
| the same at ε = 20, 40 | wins by 0.31, 0.10 meV |
| the same stretched 0.1, 0.2, 0.3% | wins by 0.28, 0.09, 0.01 meV: a tie at 0.3% |
| the same without hBN | wins by 0.25 to 0.33 meV; the gap shows only on 12×12 |
| 1.16°, ν = 0 | no wave. Valley-mixed order wins by 1.1 meV on 6×6, 0.94 on 12×12, with a gap of 29 meV and even charge |
| 1.08°, ν = −2 | no wave; every wave put in by hand melts |

Limits: mean field overrates order and cannot describe fractional Chern insulators, the main rival at thirds on hBN (tested exactly
in the next section). Only waves of
2, 3 and 4 cells are tried. Remote bands are frozen. A gap from a momentum grid is an upper limit.

## The wave against the fractional Chern insulator

Exact diagonalisation of the lower flat band of one copy, a third full (ν = −3⅔), on hBN. The band includes the charge background of the
Hartree–Fock solve. Both states have three ground states, so the verdict comes from the particle entanglement spectrum with three electrons
kept: a clear step after 3·C(N/3, 3) levels means the wave, after the count of patterns with at most one electron in any three
neighbouring orbitals the Chern insulator (105 and 637 on 21 cells, 252 and 1710 on 27). "Step" is in units of the entanglement level.
Real settings are 1.08°, ε = 10, hBN 15 meV, w0/w1 = 0.82. Everything in this table counts the background charge from a half-full flat pair.
The border moves a lot with that choice: see the last section.

| setting | step, wave | step, Chern | gap (meV) | verdict |
|---|---|---|---|---|
| real, 18 / 21 / 27 cells | 3.3 / 3.7 / 4.1 | 0.02 / 0.00 / 0.00 | 2.4 / 3.1 / 3.3 | wave; ripple at its spacing 0.41 / 0.49 / 0.65 |
| ε = 5, 20, 40 | 2.2, 5.0, 5.6 | ≤ 0.02 | 3.0, 2.1, 1.0 | wave |
| 1.0°, 1.2° | 3.6, 6.1 | 0.00 | 2.5, 3.2 | wave |
| hBN 5, 30 meV | 1.2, 5.4 | 0.00 | 0.5, 4.5 | wave, weakly at 5 meV (the two bands come within 1.1 meV) |
| stretched 0.2% | 0.01 | 0.01 | 0.3 | neither is clear |
| band width removed | 4.3 | 0.00 | 3.7 | wave |
| w0/w1 = 0.4, 0.35, width removed | 2.6, 1.9 | 0.0, 0.4 | 0.4, 0.02 | wave |
| w0/w1 = 0.3, 0.25, width removed | 0.3, 0.1 | 1.3, 1.7 | 0.3, 0.4 | Chern insulator |
| w0 = 0, width removed | 0.01 | 2.5 | 0.8 | Chern insulator |
| the same on 27 cells | not run | not run | 0.8 | Chern insulator: all three ground states share one momentum, which a tripled wave cannot do |
| w0 = 0, 5, 10, 15% of the width (16.4 meV) | 0.1, 0.4, 1.6 | 1.6, 1.0, 0.1 | 0.5, 0.2, 0.1 | border near 2 meV |
| w0 = 0, full width | 1.6 | 0.00 | 1.0 | wave, but only if the electrons are held in one spin and valley: see the next section |

Limits: one spin and one valley only (freed in the next section). The upper flat band is left out; on 18 cells with both
bands kept, the wave's three states stay lowest, 1.6 meV below the zero-momentum sector (the other sectors were not run). 21 cells is
small, and the 18-cell patch cannot show the Chern insulator even at w0 = 0. No magnetic field: experiments see waves at zero field and
fractional states from about 5 T (Xie et al., arXiv 2107.10854).

## Electrons free to mix spins and valleys

Exact diagonalisation with N/3 electrons shared in every way between the four copies (two spins, two valleys), lower flat band of each.
Repulsion keeps the number in each copy and the spin of each valley fixed, so every share is solved separately. Numbers are the lowest energy
with one electron moved to the other valley / with one or more spins turned, in meV above the state with all electrons in one copy.
Negative means that mixing wins. Real settings are 1.08°, ε = 10, hBN 15 meV, w0/w1 = 0.82.

| setting | cells | other valley | spins turned | verdict |
|---|---|---|---|---|
| real | 12 / 15 / 18 / 21 | 0.38 / 0.39 / 0.32 / 0.55 | 0.54 / 0.53 / 0.36 / 0.63 | stay together |
| ε = 5, 20 | 15 | 1.17, 0.10 | 2.04, 0.12 | stay together |
| ε = 40 | 12 / 15 / 21 | 0.02 / 0.02 / 0.02 | 0.04 / 0.03 / 0.04 | too close; on 12 cells all four copies filled alike lies 0.04 below |
| 1.0°, 1.2° | 15 | 0.43, 0.46 | 0.59, 0.70 | stay together |
| hBN 30 meV | 15 | 0.16 | 0.19 | stay together |
| stretched 0.2% | 12 / 15 / 18 | −0.03 / −0.08 / 0.14 | 0.69 / 0.36 / not run | open |
| w0/w1 = 0.75, 0.7, 0.65, 0.6, 0.5 | 15 | 0.16, 0.02, −0.07, −0.14, −0.15 | 0.27, 0.12, 0.02, −0.16, −0.27 | changes near 0.7 on this patch |
| w0/w1 = 0.4 | 12 / 15 / 18 / 21 | 0.17 / −0.08 / −0.22 / 0.20 | −0.28 / −0.22 / −0.75 / 0.16 | open: the patches disagree |
| w0 = 0, full width | 12 / 15 / 18 | 0.01 / 0.03 / −0.12 | −0.28 / −0.18 / −0.38 | mixes on small patches |
| w0 = 0, width removed (Chern insulator) | 15 / 21 | 0.73 / 1.06 | 0.20 / 0.24 | stay together |

On 15 cells at real settings the charge ripple at the wave's spacing is 0.31 to 0.33 for every share, so the wave does not depend on how
spins and valleys are arranged. Rearranging the charge costs 2.5 meV, about five times more than moving an electron between copies.

Limits: on 12, 15 and 18 cells every share that matters was solved, on 21 at w0/w1 = 0.82 and 0.4 only one
electron moved, any number of spins turned in one valley, and 4 + 3 electrons in the two valleys with aligned spins (1.07 and 0.44 above).
Shares that turn spins and use both valleys at once are untested there. Mixed states with more moved
can be lower than the numbers above (at w0/w1 = 0.4 the best share on 15 cells gains 0.42, on 12 cells 0.52). Only 12 and 21 cells have the
three-fold symmetry of the lattice. The upper flat band is left out, and no state that mixes the valleys coherently beyond fixed numbers in
each is excluded or singled out: such a state lies in the sectors with electrons in both valleys.

## Would a magnetic field help the fractional Chern insulator?

Cheap check only: how the lower flat band changes in a field, not a many-electron solve in a field. Real settings, 12 × 12 mesh. The trace
number is 1 for an ideal band; ripple is the band's own density at the first moiré harmonic. The two directions of the field
are the two valleys. Reproduce with `check_band_in_field.py 12x1`, `6x2`, `4x3`, `3x4`.

| field | rms width (meV), valley A / B | trace, A / B | ripple, A / B |
|---|---|---|---|
| 0 | 3.7 | 1.56 | 0.42 |
| 4.7 T | 1.3 / 10.3 | 1.35 / 2.27 | 0.43 / 0.38 |
| 7.0 T | 0.8 / 11.8 | 1.30 / 2.56 | 0.43 / 0.36 |
| 9.3 T | 0.5 / 12.7 | 1.25 / 2.80 | 0.43 / 0.35 |

Calibration by exact solve without a field (21 cells, 7 electrons, same band definition, band made perfectly flat):

| w0/w1 | 0.82 | 0.7 | 0.6 | 0.5 | 0.4 | 0.3 | 0.2 |
|---|---|---|---|---|---|---|---|
| trace | 1.56 | 1.36 | 1.24 | 1.15 | 1.09 | 1.05 | 1.02 |
| wave step / Chern step | 6.1 / 0.0 | 4.6 / 0.0 | 3.7 / 0.0 | 2.8 / 0.0 | 2.0 / 0.4 | 0.2 / 1.5 | 0.0 / 2.1 |

So the field flattens the band in one valley, but its geometry reaches only what w0/w1 of about 0.6 to 0.7 gives at zero field, where the
wave wins even when the band is flat for the minority carriers. That argues against a switch near 5 T at w0/w1 = 0.82, but it is not the only way to match
the band, and the way Parker et al. match it says otherwise (last section). Treat the question as open. Starting from weaker AA tunnelling the trace
number at 4.7 T is 1.14 (w0/w1 = 0.6), 1.09 (0.5) and 1.05 (0.4) in valley A, with rms widths of 2.4 to 2.7 meV.

With the background counted from two separate sheets (next section) the outcome is the same but closer. Trace number of the lower band before / after
dressing at w0/w1 = 0.82, 12 × 12 mesh: 1.56 / 3.31 without a field, 1.35 / 3.02 at 4.7 T in valley A (rms width 0.6 meV after dressing, and a clean gap of
4.9 meV above it). At zero field w0/w1 = 0.7 already gives 1.36 / 2.52, and there the wave still wins, by 0.7 meV with a perfectly flat band.
The trace number needs a fine mesh: 4 × 4 points gave 0.97 / 1.53 at 7 T, 8 × 8 gave 1.23 / 2.45.

Limits: one electron at a time, so this is a forecast. The trace number is a proxy calibrated at zero field. The lower band is defined before
dressing; at zero field and w0/w1 = 0.82 the dressed band overlaps with it by 82%, and its trace number is 2.64 instead of 1.56
(2.36 at 4.7 T in valley A). The Chern insulator's density shifts with the field and the wave's does not, which is not included.

## What is the background charge counted from?

The flat band is dressed by electrons the model does not follow one by one. How strongly depends on which state counts as "no extra charge", and the
literature uses several. Five choices, same exact solve (21 cells, 7 electrons, one copy), real settings except w0/w1:

| counted from | band width at 0.82 (meV) | winner at 0.82 | Chern insulator wins, full width | Chern insulator wins, band made flat |
|---|---|---|---|---|
| half-full flat pair (used above) | 32 | wave, gap 3.1 | nowhere down to w0 = 0 | w0/w1 ≤ 0.3 |
| coupled sheets at neutrality, without hBN | 30 | wave, gap 3.2 | nowhere down to 0 | ≤ 0.4, weakly |
| the same, with hBN | 50 | wave, gap 3.3 | nowhere down to 0 | ≤ 0.3 |
| two separate sheets | 14 | wave, gap 2.2 | ≤ 0.5; unclear at 0.6 | ≤ 0.6; unclear at 0.65 |
| empty flat bands (undressed) | 4 | wave, gap 3.7 | ≤ 0.4; unclear at 0.5 | ≤ 0.3 |

So the wave at realistic AA tunnelling does not depend on the choice, but the border does. The earlier statement that the Chern insulator needs a band squeezed
to about 2 meV holds only when counting from the half-full pair or from the neutral coupled sheets.

How firm the two-sheet result is, at w0/w1 = 0.5 and 0.82, full width:

| change | at 0.5 | at 0.82 |
|---|---|---|
| 24 cells | Chern insulator, gap 1.1 | wave, gap 1.7 |
| plane waves to 4.1 instead of 3.1 | Chern insulator, 1.3 | wave, 2.4 |
| ε = 5 | Chern insulator, 1.4 | wave, 2.0 |
| ε = 20 | wave, 0.2 | not run |
| hBN 5 meV | Chern insulator, weakly (0.15) | unclear, 0.01 |
| hBN 30 meV | wave, 0.4 | wave, 3.5 |
| 1.0° / 1.2° | Chern insulator, 0.8 / wave, 1.3 | wave, 1.4 / 3.0 |
| free spins and valleys, 12 cells | stay together, by 0.21 | stay together, by 0.51 |
| free spins and valleys, 15 cells | stay together, by 0.40 | stay together, by 0.32 |

Limits: the background is not updated when the electrons rearrange, and the states of the coupled bands are kept fixed. At 0.82 the upper flat band overlaps
the lower one in energy for every choice but the last, and it is left out. The repulsion in the background is cut at 4 moiré wavevectors.

## Our settings against Parker et al.

Parker et al., arXiv 2112.13837, study the same competition with DMRG on a cylinder. Section, figure and equation numbers are theirs.

| | here | Parker et al. |
|---|---|---|
| twist angle | 1.08° | 1.06° |
| AB tunnelling w1 | 97.5 meV | 110 meV |
| AA/AB ratio | 0.82 | varied from 0 to 0.8; 0.5 to 0.8 called realistic (Sec. II A) |
| hBN mass, one sheet | 15 meV | 30 meV |
| ε, gate distance | 10, 200 Å | 10, 250 Å |
| background counted from | half-full flat pair | the same, "infinite temperature" (App. C, option c) |
| filling | one electron per three cells above empty flat bands | 3 + 2/3, the mirror image |
| which width is scaled | the one seen by the minority carriers | the one seen above three full flat bands (their λ) |
| many-electron method | exact, 21 cells | DMRG, endless cylinder 8 cells around |
| in a field | one-electron band only | one-electron band only; the winner is looked up at zero field (Fig. 7) |

Velocity is not given in their text; 2.8 eV hopping was assumed, which reproduces their widths: 22.0, 22.5, 23.9, 26.8, 31.9 and 39.8 meV at ratios 0 to 0.75,
against 22.4, 22.7, 24.0, 26.8, 32 and 40 read off Fig. 3. In a field, at ratio 0.7: 15.7, 9.1 and 5.7 meV at flux 1/12, 1/6 and 1/4, against about 15, 8 and 4.7 (Fig. 6).
Their trace violation is 2π (trace number - 1): 2.66 here with a fine step at ratio 0.7, 2.8 there.

**No field.** At the full width both find no Chern insulator at 1.06° for any ratio. With the width scaled down the borders differ, and most of that is the shape of the patch.
The tripled wave does not fit on 8 cells around, because 8 is not a multiple of 3. On our patches, winner with entanglement steps (wave / Chern):

| ratio, λ | 21 cells, wave fits | 21 cells, wave blocked | their DMRG |
|---|---|---|---|
| 0.45, 0.25 | Chern, 0.1 / 1.5 | Chern, 0.1 / 3.2 | Chern |
| 0.6, 0 | wave, 1.6 / 0.0 | unclear | Chern |
| 0.6, 0.25 | wave, 2.9 / 0.0 | Chern, 0.0 / 2.3 | Chern |
| 0.6, 0.5 | wave, 4.0 / 0.0 | unclear | Chern |
| 0.75, 0 | wave, 3.2 / 0.0 | unclear | wave |

At 0.6 and 0.25 another size agrees: on 24 cells the wave wins where it fits (2.9 / 0.0), and on a 3 × 8 patch it is gone (0.0 / 0.8, just short of the 0.8 asked for).
Both states can live on a patch where the wave fits, so that contest is the fair one. Even so, blocking the wave does not give their Chern insulator at λ = 0.5.

**Larger twist.** They find a Chern insulator without a field near 1.17° (Fig. 8). Here, full width, ratios 0.5 and 0.6: wave at 1.17° and 1.20° where it fits
(steps 1.1 to 1.5), unclear where it is blocked. Not reproduced.

**In a field.** Their recipe finds the zero-field ratio with the same trace number, scales λ to the same width, and looks up the winner. With our solver as the lookup table:

| field | patch | 0.5 | 0.6 | 0.7 | 0.8 |
|---|---|---|---|---|---|
| 4.5 T (flux 1/6) | fits | wave | wave | wave | wave |
| 4.5 T | blocked | Chern | Chern | Chern | Chern |
| 5.4 T (1/5) | fits | wave | wave | wave, gap 0.1 | Chern, weakly |
| 6.8 T (1/4) | fits | Chern, gap 0.1 | Chern | Chern | Chern, weakly |

So this recipe puts the switch between about 5 and 7 T on the fair patch, and below 4.5 T on the blocked one. Their own border runs between flux 0.03 and 0.13, about 1 to 3.5 T (Fig. 7e).

**Why the earlier forecast here said no.** The two ends of the band cannot be matched at once. In a field one leftover level per group stays apart from the rest. As the
minority carriers see it, it lies above the average in the real field and at or below it in the zero-field stand-ins that give a Chern insulator (meV):

| | 0.6, 5.4 T | 0.8, 5.4 T | 0.5, 6.8 T | 0.6, 6.8 T | 0.7, 6.8 T | 0.8, 6.8 T |
|---|---|---|---|---|---|---|
| in the field | +2.9 | +1.6 | +2.2 | +1.9 | +1.5 | +1.1 |
| zone centre of the stand-in | +0.1 | -4.1 | 0.0 | -1.1 | -2.9 | -5.1 |
| recipe's winner | wave | Chern | Chern | Chern | Chern | Chern |

Match the minority carriers' band instead and the wave wins: for ratio 0.6 at 5.4 T (stand-in 0.45, width x 0.42) with steps 3.0 / 0.0 and a gap of 2.2 meV. With a band perfectly
flat for them the wave wins from 0.45 to 0.61 and 0.36 is unclear. Neither stand-in is right, so only a many-electron solve in the field can decide.

## Twisted MoTe₂: which zero-field results survive a change of patch?
`check_twisted_mote2.py`. Holes in the first band of one valley, continuum model of Wu et al., bare Coulomb repulsion unless noted, 21 cells, nothing filled underneath
(so none of the background-charge choices above arise). "Fits" and "blocked" are two compact patches of equal size; only the first can hold the √3 × √3 wave.
Winner by entanglement count as before (step > 0.8 and twice the other).

**Does the solver reproduce published numbers?**

| | here | published |
|---|---|---|
| lowest energy, 12 cells, 2.5°, ε = 5, gate 50 Å, 1 / 2 / 3 bands (meV) | −71.75 / −73.77 / −74.24 | −71.7 / −73.7 / −74.2 (arXiv 2309.16548, Fig. 2, read off the plot) |
| gap, 27 cells, 1.8°, ε = 10, filling 1/3 | 1.99 meV | about 2 (2304.12261, Fig. 8) |
| gap, 27 cells, 2.0°, ε = 10, filling 2/3 | 2.01 | about 2.2 (Fig. 8) |
| fourth level above the lowest, 27 cells, 2.5°, filling 2/3 / 1/3 | 1.25 / 1.37, the latter a wave | about 1.25 / 1.4, wave (Fig. 7b) |
| valleys, 15 cells, ε = 10 | aligned at 2°; at 3.5° aligned at 2/3 (3.2 meV), not at 1/3 | the same |

**Map** (`twisted_mote2_map.json`). 240 solves: five parameter sets, 2.0 to 3.9°, ε = 5 and 10, both fillings, both patches.
- Filling 1/3: 11 of the 60 settings change winner, always wave where it fits and Chern insulator where it is blocked, never the reverse. Four of the five sets have such a window.
- Filling 2/3: none of 60. Some borderline settings pass the count on one patch only, but the wave never wins.

**At 3.7° with the set fitted at that angle** (Jia et al., arXiv 2311.04958), ε = 10, filling 1/3:

| | wave fits | wave blocked |
|---|---|---|
| 21 cells: gap, steps wave / Chern | 0.62 meV, 1.5 / 0.0 | 2.07 meV, 0.1 / 2.0 |
| 24 cells | 0.75 meV, 1.4 / 0.0 | 1.88 meV, 0.0 / 1.7 |
| total Chern number of the three states | 0.0000 | −1.0000 (−1/3 each) |
| second band, at most 1 / 2 holes in it | wave, gap 0.96 / 1.02 | gap 2.04 / 1.92, count unclear |
| energy per hole, image energy removed | 0 | +0.17 meV |

The energy comparison is trusted because the same correction brings the two patches within 0.01 to 0.02 meV where both hold the Chern insulator (2.0, 3.0 and 3.5° in three sets); flipped
settings differ by 0.17 to 0.68. It is not a clean test close to the border: at 3.7° and ε = 5 both count as Chern insulators and still differ by 0.09. Where the wave fits, both states can live, so that contest is the fair one: the wave wins. As the angle grows it takes over near 3.6° on the fair patch, while the
blocked one still passes as a Chern insulator at 3.9° (unclear at 4.2°). At ε = 5 the border moves to between 3.7 and 3.9°, and one hole allowed into the second band already removes the
Chern insulator at 3.7° on the fair patch (step 1.6 to 0.04) but not on the blocked one (1.2, gap 4.2 meV).

**Filling 2/3 at 3.7°.** Total Chern number −2 (−2/3 each) on both patches. How safe it is depends on the parameter set (smallest gap over boundary twists, wave fits):

| set, ε | wang, 5 | jia, 10 | r39, 5 | reddy, 5 |
|---|---|---|---|---|
| gap (meV) | 7.1 | 2.2 | 1.0 | 0.5 |

At ε = 10 the reddy, r39 and r45 sets give no Chern insulator at this angle.

**What is new here, and what is not.** That a patch must be able to hold the wave is known: Reddy et al. call it essential and choose 27 cells for it; He, Simon and Parameswaran (arXiv 2505.06354) choose cylinders 6 cells around. Aguilar-Méndez and
Wagner (arXiv 2610.22479) find the wave at 1/3 once further bands are mixed in, on 12 cells where it fits. Not found in the papers read: the same-size comparison, the change of the Chern number, its
size in degrees and in energy, and that 2/3 is immune.

**Limits.** Patches of 21 and 24 cells; one band except where stated, and at most two holes in the second. Two-band runs use three momenta only. The valley is held
aligned in the map; at 3.7° (Jia et al., ε = 10) turning one hole costs 1.3 meV at 1/3 where the wave fits, 2.6 where it is blocked (21 cells) and 7.4 at 2/3 (15 cells), in one band. Published
two-band work finds the alignment at 1/3 much weaker, as does experiment. The wave's gap near its border is small (0.6 meV) and the border itself will move with size. No disorder, no strain, no displacement field.
