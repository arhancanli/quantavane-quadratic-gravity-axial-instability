# Growing axial modes of the second black hole of quadratic gravity

**Arhan Canli** (Quantavane, arhan@quantavane.com). Preprint, 24 December 2026, version 1.0: `paper/main.tex`, `paper/main.pdf`. Not peer reviewed.

## The question
Quadratic gravity adds terms quadratic in the curvature to general relativity. The theory contains the massless graviton and a second spin-2 field of mass m. Besides the Schwarzschild black holes it has other static, spherically symmetric black holes, on which the Ricci tensor is not zero. For each horizon radius r_h with m·r_h ≠ p\* = 0.876160… there is such a "second" black hole. Do small non-spherical perturbations of it grow?

## In words
The two fields have energies of opposite sign: if gravitons count as positive, waves of the massive field have negative energy. A black hole of positive mass binds the massive field, as a nucleus binds an electron. On a Schwarzschild black hole the two fields do not influence each other at linear order. On the second black hole the Ricci tensor couples them, and in general the bound wave sends gravitons to infinity. These carry positive energy away, so the negative energy of the bound wave becomes more negative: the wave grows. The horizon competes with this. For large angular momentum ℓ the centrifugal barrier keeps the wave away from the horizon much better than from the region where it radiates, and the growth wins.

## What was known before
- **Q. Lai, Y.-S. Piao, J. Zhang** ([2612.10236](https://arxiv.org/abs/2612.10236), December 2026) found growing *polar* modes with ℓ = 2 of the second black hole numerically, and explained them by this energy balance (their Section V.B, eq. (92)). **The mechanism is theirs.**
- **G. Antoniou, L. Gualtieri, P. Pani** ([2412.15037](https://arxiv.org/abs/2412.15037)) computed axial *quasinormal* modes of both families, found no growing one, and saw in this strong numerical evidence for stability under axial perturbations. They name the quasi-bound states as solutions that their work does not treat. The growing modes of this paper are quasi-bound states, so no number is in conflict; the conclusion on stability does not extend to them.
- **R. A. Konoplya, A. Spina, A. Zhidenko** ([2505.01128](https://arxiv.org/abs/2505.01128)) followed perturbations in time. For the second family they show ℓ = 2 at m·r_h = 1. There the axial levels that we computed decay, too.
- **A. Held, J. Zhang** ([2209.01867](https://arxiv.org/abs/2209.01867)): spherical modes of both families. **R. Brito, V. Cardoso, P. Pani** ([1304.6725](https://arxiv.org/abs/1304.6725)): massive spin-2 waves on Schwarzschild; our equations for the massive field are theirs.
- The black holes themselves: H. Lü, A. Perkins, C. N. Pope, K. S. Stelle ([1502.01028](https://arxiv.org/abs/1502.01028)); existence for every radius and the properties used here: [quantavane-quadratic-gravity-black-holes](https://github.com/arhancanli/quantavane-quadratic-gravity-black-holes), version 2.2.

## What the paper proves
Mode means: a solution of the linearised equations proportional to e^(-iωt), smooth at the future horizon and tending to zero at infinity.
1. **Theorem B.** Let the area radius increase outwards, let the Ricci tensor be nonzero and decay like e^(-mr), and let the mass M be positive. Then for every sufficiently large ℓ there are infinitely many growing axial modes of degree ℓ, with frequencies that tend to m. The hypotheses are proved for the black holes of version 2.2 with m·r_h < p\*, and for those with m·r_h > p\* close to p\*. For larger radii M > 0 is an assumption; numerically it holds up to m·r_h = 1.143.
2. **Theorem A.** For each fixed ℓ ≥ 2 there is no growing axial mode if m·r_h is close enough to p\*.
3. **Theorem C.** For ℓ = 1 there is no growing axial mode if m·r_h < p\*, or close to p\*.
4. **Theorem D.** No static axial perturbation that is regular at the horizon and decays, under a condition that holds for all ℓ ≥ 2 if m·r_h < p\* and close to p\*, and for all large ℓ on every hole.

The proofs use a computer only for algebraic identities (exact computer algebra, `identities.py` and `lagrangian.py`), and close to p\* they quote a computer-assisted description of the black holes (Theorems 21 and 25 of version 2.2).

## Numbers (floating point, no error bounds)
| m·r_h | ℓ | ω/m | time for a factor e, in r_h/c |
|---|---|---|---|
| 1.1 | 2 | 0.99890 + 2.63e-6 i | 3.5e5 |
| 0.8 | 3 | 0.98429 + 1.94e-7 i | 6.4e6 |
| 1.0 | 3 | 0.99568 + 7.5e-9 i | 1.3e8 |
| 0.8 | 4 | 0.99157 + 5.2e-11 i | 2.4e10 |
| 1.0 | 4 | 0.99760 + 1.6e-12 i | 6.3e11 |
| 0.8 | 5 | 0.99470 + 2.4e-14 i | 5.3e13 |
| 0.9 | 3 | 0.99003 - 1.7e-9 i | this level decays |

Each row is one level (the lowest of its series), not a statement on all levels with this m·r_h and ℓ.

## What it does not prove
- Nothing about growing modes with ℓ ≥ 2 if the mass is zero or negative, about polar modes, or about axial modes with ℓ = 1 far above p\*.
- The smallest ℓ from which Theorem B holds is not computed, and no lower bound of a rate is given.
- "Growing" is a statement about the classical linearised equations. Nothing is said about general initial data, the end state or the non-linear evolution.
- The massive field is a ghost. If the quadratic terms are only the beginning of a longer series, black holes with m·r_h of order one are outside its range, and nothing follows here for black holes in nature.

## Programs
Each program ends with one line `RESULT ALL CHECKS PASSED`, or with `RESULT CHECKS FAILED` and exit code 1. A control is a changed formula or case that has to be rejected.
- `programs/lagrangian.py` (exact, sympy): the Lagrangian (2) of the axial perturbations from the curvature tensor of the four-dimensional metric, for ℓ = 1, 2, 3 and arbitrary background functions, and the field equations (3).
- `programs/identities.py` (exact, sympy): the conserved current, the splitting into the two fields, the source by which they are coupled, Green's formula, the integral ℓ!/2, and other formulas.
- `programs/modes.c` (floating point): the table above, the balance of emission and horizon, and Schwarzschild as a control. Compile with `cc -O2 -o modes modes.c -lm`.

They check formulas and numbers. The estimates in the proofs are not checked by a program.

## Search for earlier work
What was searched on 24 December 2026, and what was not, is said at the end of Section 1.4 of the paper. The search was not complete. No statement on priority is made.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
