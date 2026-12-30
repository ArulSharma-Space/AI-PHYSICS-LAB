# R03. First checks on the N-body and warp-metric tracks (E08, E09)

Date: 2026-12-30. These two experiments open the tracks that the 90-day plan develops in weeks 5 to 12.
Both are **reproductions of known results**. Nothing here is new.

## E08. The figure-eight choreography of three equal masses

**What it is.** Three equal masses (G = m = 1) chase each other along one figure-eight curve, each a third
of a period behind the next. Moore found it numerically [S-NB-16, citation unverified]. Chenciner and
Montgomery proved that it exists [S-NB-07, located].

**What we did** (`scripts/e08_figure_eight.py`):
1. Start from the widely quoted 8-digit initial conditions.
2. Remove the symmetries: centre of mass at rest at the origin, x1 and y1 held fixed. This removes
   scaling and rotation.
3. Solve the periodicity condition by Newton's method for (vx2, vy2, T).

**Results** (`experiments/E08_figure_eight/summary.json`):

| quantity | value |
|---|---|
| quoted guess, periodicity residual | 3.9e-8 |
| after one Newton step | 4.8e-13 |
| vx2, vy2 | -0.9324073681390599, -0.8647314618352135 (quoted: -0.93240737, -0.86473146) |
| period T | 6.325914009781168 (quoted 6.32591398; difference 3e-8) |
| energy E | -1.287141991988607; drift over one period 2.0e-12 |
| angular momentum | 0 (drift 2.6e-12) |
| choreography error, r_{i+1}(t) vs r_i(t + T/3) | 2.4e-12 (wrong order 1->3->2: 2.0, as it must be) |
| monodromy, finite differences h = 1e-5 / 1e-6 | all moduli within 9.6e-4 / 1.3e-4 of 1 |

**Labels.**
- Periodic orbit reproduced to about 1e-12: **EXPERIMENTALLY TESTED**.
- Existence: **KNOWN RESULT** (Chenciner-Montgomery).
- Linear stability: **INCOMPLETE**. Our finite-difference monodromy is only accurate to about 1e-4 in the
  moduli. The orbit has many trivial unit eigenvalues from its symmetries, so this cannot separate "on the
  unit circle" from "just off it". The roadmap (week 5) replaces finite differences by variational
  equations.

## E09. The Alcubierre metric: energy density, energy conditions, total energy

**What we did** (`scripts/e09_alcubierre_energy.py`, about 1.5 s). Full derivations are in
`proofs/alcubierre_energy.md`.

1. **Einstein tensor for an arbitrary shift profile.** We wrote the metric with F(t, x, y, z) an *undefined*
   function. Then every curvature component is a polynomial in F and its derivatives, and identities can be
   decided by plain expansion. sympy computed Christoffels, Ricci and G_ab, and contracted G with the
   Eulerian observer n = (1, vF, 0, 0). Result: G_nn + (v²/4)(F_y² + F_z²) expands to **exactly 0**.
   (A first attempt that put F = f(r_s) in from the start, with square roots and `simplify`, ran for
   minutes without finishing. Keeping F abstract made the whole computation take 0.2 s.)
2. **Independent route.** The 3+1 Hamiltonian constraint with unit lapse and flat slices,
   16πρ = K² - K_ijK^ij, gives the same expression. The difference is exactly 0.
3. **Alcubierre's closed form.** The chain rule with F = f(r_s) gives
   ρ = -(1/8π) v²(y²+z²)/(4r_s²) f'². The difference from the formula in Pfenning and Ford (Eq. 8) is
   exactly 0. Pointwise numerical agreement at 400 random points is 2e-16.
4. **Null energy condition.** For the tanh profile (R = 1, σ = 4, v = 1) we evaluated G_ab k^a k^b for null
   k = n + e at 400 random points in the wall. It was **negative** (NEC violated) at this fraction of points:

   | direction e | NEC violated at | most negative value |
   |---|---|---|
   | +x | 263/400 | -10.05 |
   | -x | 175/400 | -6.92 |
   | +y | 249/400 | -5.01 |
   | -y | 256/400 | -5.10 |
   | +z | 247/400 | -4.61 |
   | random | 230/400 | -8.82 |

   This *samples* the theorem that generic warp drives violate the NEC (Santiago-Schuster-Visser 2022)
   for one profile. It is not a proof.
5. **Total Eulerian energy.** E = -(v²/12)∫ f'² r² dr. We computed it with two independent quadratures:
   adaptive quadrature on pieces around the wall, and composite Simpson on 2×10⁶ points. They agree to
   ≤ 1e-12 relative. Values for v = c (multiply by c²/G to get kilograms):

   | R (m) | σ (1/m) | σR | E (geometric, m) | E (kg) | E (solar masses) | E / (-R²σ/36) |
   |---|---|---|---|---|---|---|
   | 100 | 1 | 100 | -277.787 | -3.74e29 | -0.188 | 1.0000322 |
   | 100 | 10 | 1000 | -2777.78 | -3.74e30 | -1.88 | 1.0000003 |
   | 100 | 100 | 10⁴ | -27777.8 | -3.74e31 | -18.8 | 1.0000000 |
   | 10 | 5 | 50 | -13.8907 | -1.87e28 | -0.0094 | 1.000129 |
   | 1 | 1 | 1 | -0.0570 | -7.68e25 | -3.9e-5 | 2.05 (thin-wall formula not valid) |

   The two-term formula σR²/3 + (π²-6)/(36σ) for ∫ f'² r² dr matches every case with σR ≥ 50 to the
   quadrature tolerance.

**An error we made and caught.** The first version of step 5 called the adaptive integrator once on
[0, R + 60/σ] with a breakpoint at R. For σ = 100 m⁻¹ it returned **half** the correct value with a reported
error of 0. The wall is only 0.01 m wide, and the integrator's first samples on [0, R] all missed it. The
second, independent quadrature exposed this, and we fixed it by splitting the interval around the wall. Wrong
value: **INCORRECT** (never reported as a result). Corrected value: in the table above.

**Labels.**
- Steps 1 to 3 and the integral formulas: **PROVED** (hand derivation, plus computer algebra returning
  exactly 0), and **KNOWN RESULT**.
- Step 4: **EXPERIMENTALLY TESTED** (sampling; the general statement is a known theorem).
- Step 5 numbers: **EXPERIMENTALLY TESTED** (two methods).
- The tanh-wall two-term asymptotics: **PROVED**. Elementary; novelty not claimed and not checked.

## What these two experiments set up

- **N-body (weeks 5 to 8):**
  - A variational-equation monodromy to settle figure-eight stability numerically to 1e-10.
  - Šuvakov-Dmitrašinović orbits.
  - The elliptic restricted problem for Arnold diffusion numerics in the style of Capiński-Gidea-de la Llave,
    clearly labelled as numerics.
  - An audit of the 2026 central-configuration preprints.
- **Warp (weeks 9 to 12):**
  - The F-abstract approach used here extends to any shift-only metric: Natário, Van Den Broeck-type
    pockets, and the shift part of the Fuchs et al. shell.
  - The next step is a full Hawking-Ellis type classification of T_ab, which tests all observers, not just
    sampled ones.
  - After that, an independent (non-MATLAB) reproduction of the Fuchs et al. energy-condition check.
