# Growing axial modes of the second black hole of quadratic gravity at every horizon radius

**Arhan Canli** (Quantavane, arhan@quantavane.com). Preprint, 25 December 2026, version 2.2: `paper/main.tex`, `paper/main.pdf`. Not peer reviewed.

## The question
Quadratic gravity adds terms quadratic in the curvature to general relativity. The theory contains the massless graviton and a second spin-2 field of mass m. Besides the Schwarzschild black holes it has other static, spherically symmetric black holes, on which the Ricci tensor is not zero. For each horizon radius r_h with m·r_h ≠ p\* = 0.876160… there is exactly one such "second" black hole, and for m·r_h = p\* there is none. (That there is one is proved by hand, that there is no other one with computer assistance; both proofs are in [another paper](https://github.com/arhancanli/quantavane-quadratic-gravity-black-holes), version 3.0.) Do small non-spherical perturbations of it grow?

**Answer of the paper:** yes, at every radius. Each of these black holes has an exponentially growing axial mode. Together with the theorem on the modes of Schwarzschild in the paper on the black holes this gives: a static, spherically symmetric, asymptotically flat black hole of the theory has no growing mode if and only if it is Schwarzschild with m·r_h ≥ p\*.

## Changes in version 2.2
The paper now says what the paper of S. N. Sajadi and S. H. Hendi on slow rotation contains (before, only its title was known to us), and it quotes [our paper on rotating black holes of this theory](https://github.com/arhancanli/quantavane-rotating-black-holes-quadratic-gravity), version 1.0. There it is proved, with the computer-assisted theorems on the static holes, that at least one radius with p\* < m·r_h < 1.205 exists at which a growing mode with ℓ = 1 appears: it is present just above and absent just below. At this radius the horizon can rotate, to first order, without any angular momentum. That there is only one such radius is not proved; numerically it is m·r_h = 0.977. All statements, proofs, tables, programs and numbers of this paper are unchanged.

## Changes in version 2.1
Version 2.0 assumed three properties of the black hole for m·r_h < 0.3 in Theorem E (the area radius increases outwards, the Ricci tensor decays like e^(-mr) up to a power of r, the mass is positive), and m·r_h ≥ 0.3 in the Corollary. Version 3.0 of the paper on the black holes proves that there is exactly one second black hole at every radius with m·r_h ≠ p\*. It is the one whose existence was proved there before, and for m·r_h < p\* it has the three properties. So Theorem E and the Corollary now hold at every radius without these assumptions. The other theorems, the tables, the programs and all numbers of statements are unchanged.

## Correction of version 1.0
Version 1.0 said that the growth is slow. That is true for the levels in its table, which are far from the hole, but not in general. In floating point, at m·r_h = 1.1, a mode with ℓ = 2 grows by a factor e in 95 r_h/c and a mode with ℓ = 1 in 4 r_h/c. It was corrected in version 2.0. Section 1.6 of the paper lists all changes. Theorems A to D are unchanged.

## In words
There are two mechanisms.

**Bound waves that radiate.** The two fields have energies of opposite sign: if gravitons count as positive, waves of the massive field have negative energy. A black hole of positive mass binds the massive field, as a nucleus binds an electron. On a Schwarzschild black hole the two fields do not influence each other at linear order. On the second black hole the Ricci tensor couples them, and in general the bound wave sends gravitons to infinity. These carry positive energy away, so the negative energy of the bound wave becomes more negative: the wave grows. The horizon competes with this. For large angular momentum ℓ the centrifugal barrier keeps the wave away from the horizon much better than from the region where it radiates, and the growth wins.

**The dipole.** For ℓ = 1 general relativity has only the slow rotation of the black hole. The massive field has a wave. On Schwarzschild it cannot grow, at any radius. On the second black hole with m·r_h > p\* the Ricci tensor near the horizon has the sign that binds this wave, and if it is strong enough, the wave grows with a real rate. The horizon turns relative to infinity faster and faster, while the total angular momentum is exactly zero.

For m·r_h < p\* and just above p\* it is the radiation that makes waves grow. For large radii, where the mass of the hole is negative, it is the dipole. In between both are at work.

## What was known before
- **Q. Lai, Y.-S. Piao, J. Zhang** ([2612.10236](https://arxiv.org/abs/2612.10236), December 2026) found growing *polar* modes with ℓ = 2 of the second black hole numerically, and explained them by this energy balance (their Section V.B, eq. (92)). **The mechanism is theirs.**
- **G. Antoniou, L. Gualtieri, P. Pani** ([2412.15037](https://arxiv.org/abs/2412.15037)) computed axial *quasinormal* modes with ℓ = 2 of both families, found no growing one, and saw in this strong numerical evidence for stability under axial perturbations. They name the quasi-bound states and the dipole as solutions that their work does not treat. The growing modes of this paper are of these two kinds, so no number is in conflict; the conclusion on stability does not extend to them.
- **R. A. Konoplya, A. Spina, A. Zhidenko** ([2505.01128](https://arxiv.org/abs/2505.01128)) followed perturbations in time; so does the thesis of **A. Spina** ([2610.31536](https://arxiv.org/abs/2610.31536)). For the second family they show ℓ = 2 at m·r_h = 1. There the axial levels that we computed decay, too. They also write that stability was confirmed within the range of radii where ℓ = 0 is stable (up to m·r_h = 1.14). This disagrees with our numbers for ℓ = 2 from m·r_h = 1.072 on. The radii that they computed for ℓ = 2 are not listed. The evolution that they show lasts 1000 r_h/c; close to 1.072 an evolution of this length can miss the growth, at 1.1 it should show it. We do not know where the difference comes from.
- **A. Held, J. Zhang** ([2209.01867](https://arxiv.org/abs/2209.01867)): spherical modes of both families. **R. Brito, V. Cardoso, P. Pani** ([1304.6725](https://arxiv.org/abs/1304.6725)): massive spin-2 waves on Schwarzschild; our equations for the massive field are theirs.
- **Y. Huang, D.-J. Liu, H. Zhang** ([2212.13357](https://arxiv.org/abs/2212.13357), JHEP 2023) report a further branch of black holes **numerically**, their solutions II. It is not treated here. According to our own **numerical** calculation the second derivative of f jumps at the light ring of these solutions (computed for m·r_h between 0.32 and 4), except at one radius near m·r_h = 0.67, where their branch crosses the known one. So, apart from this radius, they are not smooth vacuum solutions. The calculation is described in Section 1.3 of version 3.0 of the paper on the black holes.
- **S. N. Sajadi, S. H. Hendi** (Nucl. Phys. B 987 (2023) 116070) constructed an approximate slowly rotating solution of the theory, to first order in the rotation, with a series at the horizon and one at infinity joined by a continued fraction, and discussed mass, temperature, entropy, the photon sphere and the shadow, with an estimate of quasinormal frequencies from the last two. Growing modes of the massive field are not their subject.
- The black holes themselves: H. Lü, A. Perkins, C. N. Pope, K. S. Stelle ([1502.01028](https://arxiv.org/abs/1502.01028)); existence and uniqueness for every radius and the properties used here: [quantavane-quadratic-gravity-black-holes](https://github.com/arhancanli/quantavane-quadratic-gravity-black-holes), version 3.0.

## What the paper proves
Mode means: a solution of the linearised equations proportional to e^(-iωt), smooth at the future horizon and tending to zero at infinity.
1. **Theorem B.** Let the area radius increase outwards, let the Ricci tensor be nonzero and decay like e^(-mr), and let the mass M be positive. Then for every sufficiently large ℓ there are infinitely many growing axial modes of degree ℓ, with frequencies that tend to m. The hypotheses are proved in version 3.0 of [the paper on the black holes](https://github.com/arhancanli/quantavane-quadratic-gravity-black-holes) for the second black hole at every radius with m·r_h < p\*, and for those with m·r_h > p\* close to p\*. Numerically M > 0 holds up to m·r_h = 1.143.
2. **Theorem A.** For each fixed ℓ ≥ 2 there is no growing axial mode if m·r_h is close enough to p\*.
3. **Theorem C.** For ℓ = 1 there is no growing axial mode if m·r_h < p\*, or close to p\*.
4. **Theorem D.** No static axial perturbation that is regular at the horizon and decays, under a condition that holds for all ℓ ≥ 2 if m·r_h < p\* and close to p\*, and for all large ℓ on every hole.

5. **Theorem E** (added in 2.0; for every radius without further assumptions since 2.1). Every static, spherically symmetric, asymptotically flat black hole of the theory with nonzero Ricci tensor has a growing axial mode: for m·r_h < p\* those of Theorem B; for m·r_h > p\* the mass is positive and Theorem B applies, or there is a growing mode with ℓ = 1 and a real rate, or both. The latter exists for m·r_h ≥ 1.265. For m·r_h ≥ 4.8 its rate is at least a third of the surface gravity.
6. **Corollary** (added in 2.0; for every radius since 2.1). A static, spherically symmetric, asymptotically flat black hole of the theory has no growing mode if and only if it is Schwarzschild with m·r_h ≥ p\*.
7. **Theorem F** (added in 2.0). For the second black holes with m·r_h > p\*: r_h f'(r_h) > m²r_h², and a condition on r_h f'(r_h) and m·r_h under which the mass is positive.

What the computer does in this paper: algebraic identities and values of rational functions (exact arithmetic). Computer-assisted theorems of the paper on the black holes, version 3.0, are quoted in three places:
- *There is only one second black hole* (Theorem 25 for m·r_h ≥ 0.3, Theorem 36 for 0.2 ≤ m·r_h ≤ 0.3, Theorem 39 for m·r_h ≤ 0.2). Theorem E for an arbitrary black hole uses this. For the hole of Theorem 2 there, which exists at every radius, Theorem E needs no computer-assisted theorem and no uniqueness. For m²r_h² ≤ 16/27, in particular for m·r_h ≤ 0.769, the paper also gives an argument for every hole that uses only statements proved by hand.
- *There is none at m·r_h = p\** (Theorem 25), and uniqueness as above, in the Corollary.
- *The description of the holes close to p\** (Theorems 21 and 25), in what is said about radii close to p\*.

## Numbers (floating point, no error bounds)
Slow modes, far from the hole:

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

Fast modes, near the hole:

| m·r_h | ℓ | ω/m | time for a factor e, in r_h/c |
|---|---|---|---|
| 1.0 | 1 | 0.0464 i | 21.5 |
| 1.1 | 1 | 0.2264 i | 4.0 |
| 1.5 | 1 | 0.7844 i | 0.85 |
| 2 | 1 | 1.3529 i | 0.37 |
| 10 | 1 | 8.6504 i | 0.012 |
| 1.05 | 2 | 0.98152 - 0.00786 i | decays |
| 1.1 | 2 | 0.98378 + 0.00961 i | 95 |
| 1.2 | 2 | 0.98837 + 0.03836 i | 22 |

The mode with ℓ = 1 begins at m·r_h = 0.977 (numerically; that there is at least one radius between p\* and 1.205 at which it begins is proved in the paper on rotating black holes named above), the one with ℓ = 2 begins to grow at 1.072.

## What it does not prove
- Nothing about growing modes with ℓ ≥ 2 if the mass is zero or negative, and nothing about polar modes. The fast mode with ℓ = 2 is numerical.
- The smallest ℓ from which Theorem B holds is not computed. A lower bound of a rate is given only for ℓ = 1 and m·r_h ≥ 4.8.
- Uniqueness of the second black hole is not proved here. It is quoted from the paper on the black holes, which has not been peer reviewed either. Its programs work with rigorous error bounds; for m·r_h ≤ 0.2 each list of inequalities was checked by one program only.
- "Growing" is a statement about the classical linearised equations. Nothing is said about general initial data, the end state or the non-linear evolution.
- The massive field is a ghost. If the quadratic terms are only the beginning of a longer series, the second black holes are outside its range at every radius, because the curvature at their horizon is of the order m² or larger. So nothing follows here for black holes in nature.

## Programs
Each program ends with one line `RESULT ALL CHECKS PASSED`, or with `RESULT CHECKS FAILED` and exit code 1. A control is a changed formula or case that has to be rejected.
- `programs/lagrangian.py` (exact, sympy): the Lagrangian (2) of the axial perturbations from the curvature tensor of the four-dimensional metric, for ℓ = 1, 2, 3 and arbitrary background functions, and the field equations (3).
- `programs/identities.py` (exact, sympy): the conserved current, the splitting into the two fields, the source by which they are coupled, Green's formula, the integral ℓ!/2, and other formulas.
- `programs/every_radius.py` (exact, sympy): the formulas and rational numbers in the proofs of Theorems E and F (Section 8).
- `programs/modes.c` (floating point): the table of slow modes, the balance of emission and horizon, the fast mode with ℓ = 2, and Schwarzschild as a control. Compile with `cc -O2 -o modes modes.c -lm`.
- `programs/fast_modes.c` (floating point): the modes with ℓ = 1, and the fast mode with ℓ = 2 with other equations and another matching than `modes.c`. Compile with `cc -O2 -o fast_modes fast_modes.c -lm`.

They check formulas and numbers. The estimates in the proofs are not checked by a program.

## Search for earlier work
What was searched on 24 and 25 December 2026, and what was not, is said at the end of Section 1.4 of the paper. The search was not complete. No statement on priority is made.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
