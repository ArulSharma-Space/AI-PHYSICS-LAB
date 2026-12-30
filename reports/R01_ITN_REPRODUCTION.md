# R01. Interplanetary Transport Network: reproduction from scratch (E01 to E07)

Date: 2026-12-30. Everything in this report reproduces **known** results. The point is to build, from first
principles, a toolchain whose numbers can be trusted. It was checked against NASA/JPL data where JPL serves
the system (Earth-Moon, Sun-Earth) and against the papers where it does not (Sun-Jupiter). Code:
`cr3bp/` and `scripts/`. Raw outputs: `experiments/`. Claims and labels: `claims/claims.yaml`.

## 0. Conventions

Circular restricted three-body problem (CR3BP), rotating frame, JPL's normalisation:

- mass ratio μ = m2/(m1+m2);
- primaries at (-μ, 0, 0) and (1-μ, 0, 0);
- Ω = (x²+y²)/2 + (1-μ)/r1 + μ/r2;
- Jacobi constant C = 2Ω - |v|².

Koon-Lo-Marsden-Ross (KLMR) and Wilczak-Zgliczyński add the constant μ(1-μ)/2 to Ω, so **their C equals our C
plus μ(1-μ)**. For the Sun-Jupiter μ = 0.0009537 this shift is 0.00095279. We always quote Sun-Jupiter
energies in their convention, because that is how the papers state them, and convert inside the code.

Integrator: DOP853 (scipy), rtol = atol = 1e-12 unless stated. Periodic orbits are symmetric with respect to
the xz-plane. They are found by Newton's method on the half-period crossing conditions, with the variational
equations giving exact derivatives. Families are continued by pseudo-arclength.

## 1. Lagrange points (E01, E02; proofs in `proofs/collinear_points.md`)

**Proved by hand.**
- There are exactly three collinear equilibria, and no equilibrium off the plane.
- The off-axis equilibria are exactly L4 and L5, with C(L4) = C(L5) = 3 - μ + μ².
- At every collinear point c2 > 1, so each is a saddle × centre × centre for every μ ∈ (0, 1/2].
- Routh's value is μ_R = (1 - √69/9)/2 = 0.0385208965045514.
- The algebraic identities used in these proofs were re-checked symbolically with sympy (E02: all True).

**Certified numbers.** For all 8 systems (7 JPL systems plus Sun-Jupiter), each collinear point is enclosed
in an interval of width 2e-35. The check is a sign change of Ω_x proved with 50-digit interval arithmetic
(mpmath.iv), plus the monotonicity argument from the proof. The Jacobi constant is enclosed alongside. Earth-Moon:

| point | x (certified, first 22 digits) | C (certified, 21 digits) |
|---|---|---|
| L1 | 0.8369151257723571545441 | 3.18834111774923994828 |
| L2 | 1.1556821654448841220053 | 3.17216046096852738317 |
| L3 | -1.005062645810277842962 | 3.01214715068050430165 |
| L4, L5 | (1/2 - μ, ±√3/2) | 2.98799705112103276280 (= 3 - μ + μ²) |

Our double-precision positions agree with JPL's to ≤ 4.2e-15 for Earth-Moon and ≤ 1.3e-12 for all systems.
The largest difference, Sun-Earth L1/L2, means JPL's listed values there carry about 12 correct digits
(see `experiments/E01_lagrange_points/table.md`).

**Numerical scan.** Over 2000 mass ratios (10⁻⁹ to 1/2):
- no collinear point fails to be saddle × centre × centre;
- L4 is stable for exactly the 948 ratios below μ_R and unstable for the other 1052;
- the closed-form eigenvalues match numerical ones to 8.5e-8 relative. That worst case is L3 at μ = 1e-9,
  where λ = 5e-5 is tiny and the ±λ pair is nearly degenerate; the absolute difference is 4e-12.

**Labels:** PROVED (hand) and KNOWN RESULT (Szebehely; Gascheau-Routh). The certified enclosures are PROVED
(computer-assisted), assuming mpmath's interval arithmetic is correctly implemented.

## 2. Hill's regions (E03)

The five energy cases (no neck open; L1 open; L1 and L2 open; L3 open too; no forbidden region) are drawn for
Earth-Moon at C = C1 + 0.02, (C1+C2)/2, (C2+C3)/2, (C3+C4)/2 and C4 - 0.01
(`experiments/E03_hill_regions/hill_regions_earth_moon.png`). This is an illustration of a KNOWN RESULT
(Conley).

## 3. Planar Lyapunov families vs JPL (E04)

We start from the linearisation at each collinear point and continue by pseudo-arclength. Then we compare
with 200 JPL orbits per family, sampled evenly. There are two comparisons:

- **A (JPL's orbit in our code).** Integrate JPL's initial state for JPL's period and measure the closure
  error, the Jacobi constant and our stability index.
- **B (our family through JPL's orbit).** Take our nearest family member, correct it to JPL's Jacobi
  constant, and compare initial state, period and stability. A JPL orbit counts as "in range" only if
  its C lies inside the energy range our continuation reached. A correction is accepted only if it stays
  near our family: it may move no more than 3 times the distance to JPL's orbit. This is an internal test
  that does not use JPL's answer.

JPL lists some orbits at the *other* crossing of y = 0, so B compares against both crossings. The first
run did not, and showed spurious differences of 1e-2 (PHY-X04). That first run also had no range test.
One JPL orbit just outside our L1 range then "matched" only to 1.3e-10. With the range test, the worst
L1 case is 1.7e-12.

| family | our orbits | B in range: converged | B: period rel. diff. (max) | B: x0 diff. (max) | stability ν rel. diff. (max) |
|---|---|---|---|---|---|
| Earth-Moon L1 | 185 | 198 / 198 | 1.7e-12 | 8.1e-13 | 3.3e-7 |
| Earth-Moon L2, orbits staying outside the Moon (148 of 200) | 225 | 197 / 199 (both L2 rows) | 2.0e-12 | 3.3e-13 | 2.3e-5 |
| Earth-Moon L2, orbits passing inside the Moon's radius (52 of 200) | (same) | (same) | 5.6e-12 | 1.5e-13 | 3.3e-4 (A: 2.3e-3) |
| Earth-Moon L3 | 106 | 199 / 199 | 2.7e-12 | 4.5e-12 | 1.7e-9 |
| Sun-Earth L1 | 309 | 195 / 200 | 1.3e-11 | 5.9e-12 | 1.0e-4 (A: 4.5e-4) |
| Sun-Earth L2 | 261 | 143 / 193 | 1.6e-11 | 1.8e-12 | 4.9e-6 |

Comparison A agrees as well: the Jacobi constant matches to ≤ 4.9e-15 in every family. Sun-Earth Lyapunov
orbits are very unstable (JPL's ν runs from 71 to 1025), which is why their stability indices agree only
to 1e-4. The relative error in ν grows with ν.

**Sun-Earth L2 is only partly covered (INCOMPLETE).**
- Our continuation stalled at C = 2.998804: the step size fell below its minimum. There the orbit
  passes 10,640 km from the Earth's centre. JPL's family continues to C = 2.998447, and 7 of the 200
  sampled JPL orbits lie beyond our range.
- For C < 2.99975, a further 50 JPL orbits are larger orbits that pass close to the Earth. For these,
  our member-to-JPL correction left the family (47 cases) or did not converge (3), so they are not
  compared.
- All 143 accepted comparisons have C ≥ 2.99975.
- Regularisation (roadmap week 1) should fix both problems.

**One open issue (UNVERIFIED, claim PHY-C07).** The large L2 Lyapunov orbits pass 820 to 880 km from the
Moon's centre, inside its 1737 km radius. For them the stability index is extremely sensitive: changing the
integrator or its tolerance (DOP853 from 1e-10 to 1e-14, Radau) moves it by about 1%. We therefore do
**not** claim agreement or disagreement with JPL for these orbits. Settling it needs a regularised
integrator (roadmap, week 1). The periods are unaffected (5.6e-12).

**Label:** EXPERIMENTALLY TESTED (reproduction of JPL's KNOWN RESULT data), except PHY-C07.

## 4. Halo families from our own bifurcations (E05)

The halo families branch off the planar Lyapunov family where a vertical Floquet multiplier passes
through +1. We detect that as a sign change of trace(vertical 2×2 block of the monodromy) - 2, locate the
bifurcation by the secant method, switch branch by a small out-of-plane step, and continue.

**L1 northern.** Bifurcation at C = 3.1743519541, T = 2.7429940694. JPL's member with the smallest
out-of-plane amplitude (z0 = 9.9e-4) has C = 3.1743435, which differs by 8.4e-6, as expected for that
amplitude. We continued 97 orbits, down to C = 2.948. Comparison B on the 61 JPL orbits inside that
range: period ≤ 5.1e-12 relative, initial state ≤ 3.0e-12, stability ≤ 1.8e-10 relative. All 240
sampled JPL orbits close to ≤ 1.0e-10 in our integrator.

**L2 southern.** Bifurcation at C = 3.1521189031, T = 3.4155308932. JPL's smallest-amplitude member
(z0 = -1.0e-4) differs by 4.7e-8 in C and 8.7e-8 in T. We continued 3,001 orbits. Along the family the
Jacobi constant first falls to C = 3.01518, then rises again as the orbits stretch into NRHOs, down to
period T = 0.71740 at C = 3.15887; the period falls monotonically. That covers JPL's whole family except
its first orbit (C = 3.0151777, just below our minimum).

JPL lists every one of these orbits at its apolune crossing, half a period from ours. Comparison B
therefore corrects our nearest member at our crossing (fixing C, or the period where C is stationary),
moves it half a period, and compares at JPL's crossing. On 238 of the 239 sampled JPL orbits in range:

| quantity | max difference | median |
|---|---|---|
| x0 at JPL's crossing | 1.7e-12 | 1.1e-13 |
| z0 at JPL's crossing | 1.0e-11 | 1.2e-13 |
| vy0 at JPL's crossing | 1.4e-10 | 1.3e-13 |
| period (relative) | 4.3e-11 | 2.1e-13 |
| stability index (relative) | 2.0e-5 | 3.6e-11 |

One JPL orbit (index 1406, C = 3.14637) did not converge: the residual stalled at 4.6e-12. Comparison A
(JPL's states in our integrator) gives closure ≤ 2.9e-10 and stability ≤ 2.3e-5 relative.

**Near the Moon, where you measure matters.** JPL's orbits with C > 3.08 pass close to the Moon and are
linearly stable (JPL's ν = 1.000000 to 1.000015). Anything computed *at the perilune* is ill-conditioned
there. A full-period integration started at perilune closes only to 4.1e-5. The monodromy started at
perilune has its trivial eigenvalue pair at 1 split so badly that the computed ν reaches 1136. The
`stability` and `closure` columns of `family.csv` are computed at our (perilune) crossing, so for C > 3.08
they should not be used. The same orbits seen from the apolune give ν = 1.00002, as JPL does.

**Three mistakes caught on the way** (recorded as INCORRECT intermediate results, now fixed):
1. *Branch jumping.* One L1-halo continuation step converged to the trivial solution τ → 0. The
   periodicity residual vanishes identically at τ = 0, because y = ẋ = ż = 0 at the start. The step
   produced a "member" with period 4e-19. All correctors now reject a solution whose half-period
   collapses, and a corrector step that leaves the predictor by more than half a step length. A unit test
   covers the guard.
2. *North/south mirror.* JPL names a halo family after the sign of z at its crossing *far* from the Moon.
   Our continuation parameter sits at the crossing x0 = xL - amplitude. For L1 that is the far crossing;
   for L2 it is the Moon-side one. The first L2 run therefore produced the *northern* family. It is the
   exact mirror image (z → -z, a symmetry of the CR3BP): identical C, T and stability, opposite z0.
   Comparison B exposed it, with every z0 off by exactly twice its value. Fixed in the script, and the
   final L2 run uses the corrected sign.
3. *Comparing at the wrong crossing (PHY-X05).* The first L2 comparison integrated JPL's apolune state
   half a period to our perilune crossing and compared there. Near the Moon this showed vy0 differences up
   to 3.4e-6 and stability indices off by a factor of up to 44. The orbits were fine; the comparison was
   ill-conditioned. Correcting at the apolune instead failed for 24 orbits (the residual at the perilune
   stalls at 1e-11 to 1e-10). The final method corrects at our crossing and compares at JPL's.

## 5. The Gateway-type orbit: the 9:2 synodic-resonant NRHO (E05)

The 9:2 resonance fixes the period in *days*: 9 orbits in 2 synodic months,
T = (2/9) × 29.530589 d = 6.5624 d. Which member of the family this selects depends on the dimensional
units of the CR3BP:

| units | T in CR3BP units | perilune radius | apolune radius | C | stability ν |
|---|---|---|---|---|---|
| JPL: l* = 389,703.26 km, t* = 382,981.29 s | 1.4804569 | 2,936.1 km | 71,407 km | 3.0488708 | 1.2564 |
| l* = 384,400 km, t* = √(l*³/G(M_E+M_M)) = 375,190 s | 1.5111994 | 3,249.3 km | 71,222 km | 3.0464938 | 1.3230 |

Checks:
- **Against JPL's own data**, which is independent of our continuation. Integrating JPL's L2S orbits
  nearest in period gives perilune radii 2,930.7 km (T = 1.479980) and 2,955.8 km (T = 1.482196).
  Interpolating at our period gives 2,936.1 km, which matches ours.
- **Against the literature.** Davis et al. (AAS 17-269, 2017) [S-ITN-26] state that the CR3BP NRHO with
  perilune radius about 3,233 km is the 9:2 orbit. In the second set of units we get 3,249.3 km,
  within 0.5% of their figure. The remaining difference is plausibly their exact constants, which
  the part of the paper we read did not state. In JPL's units the same resonance picks an orbit 300 km
  lower.

So the often-quoted "3,200 km perilune" and JPL's data are consistent once the units are matched. This
is an elementary observation about dimensionalisation, not a new result. It is worth knowing when
comparing numbers across papers.

The monodromy of the 9:2 orbit (JPL units) has eigenvalues -2.017 and -0.496 (a reciprocal pair with
negative real part), a pair on the unit circle at angle ±45.1°, and the trivial pair near 1. The orbit is
mildly unstable, ν = 1.25642. Interpolating JPL's two nearest orbits (ν = 1.25535 and 1.26029) to our
period gives 1.25641. We computed the monodromy from both crossings. The two values of ν agree to 1e-8,
but the trivial pair splits by 4.7e-4 from the perilune and by 4.1e-5 from the apolune, a sign of the
conditioning problem above. The perilune lies above the lunar north pole (z = +0.0075) and the apolune
far below the south pole (z = -0.180), as expected for the southern family.

**Labels:**
- NRHO in our model: EXPERIMENTALLY TESTED.
- Gateway's choice of this orbit class: KNOWN RESULT (literature).
- The unit-dependence remark: elementary, not claimed new.

## 6. Conley's transit criterion, tested globally (E07, Sun-Jupiter)

**Statement tested.** Take the plane x = 1 - μ below Jupiter (section U2). A point in the Jupiter region
with the right energy lies inside the first cut Γ of the L1 Lyapunov orbit's unstable tube **if and only
if** its backward orbit came through the L1 neck from the Sun region. Sources: Conley 1968, McGehee 1969,
KLMR 2000.

**Test.**
1. Compute Γ from 1200 tube trajectories.
2. Draw 2000 random states on U2 near Γ, with fixed energy and the tube's crossing direction.
3. Integrate each backwards until it leaves through the L1 neck, leaves through the L2 neck, recrosses
   x = 1 - μ, or collides.
4. Compare "inside Γ" (polygon test) with "came through L1".

| energy (KLMR convention) | Γ a clean closed curve on U2? | inside Γ | came through L1 | agreement |
|---|---|---|---|---|
| C = 3.037 | yes (closest approach to Jupiter 0.00104) | 448 | 448 | **2000 / 2000** |
| C = 3.03 | **no** | 809 | 811 | 1996 / 2000 |

At C = 3.03 the test is degenerate. 291 of 1176 tube trajectories pass Jupiter on the *other* side
(0 < y < 0.0023, within 1e-5 of Jupiter at the closest), and 24 never cut the section. So Γ is not a closed
curve inside U2, and the polygon's closing chord near Jupiter is meaningless. All four disagreements lie in
that near-collision region. The script now detects and reports this situation instead of silently giving a
number. The clean test is the one at C = 3.037.

**Label:** EXPERIMENTALLY TESTED. This is a numerical test of a KNOWN RESULT, not a proof.

## 7. L1-to-L2 heteroclinic connections (E06, Sun-Jupiter)

Method (KLMR Section III):
- 800 trajectories each on the L1 unstable tube and the L2 stable tube, initial offset 1e-6 along the
  Floquet eigenvector;
- cuts on x = 1 - μ, split into U3 (y > 0) and U2 (y < 0), up to the third cut;
- polyline intersections, refined by Newton's method in the two tube phases;
- the connecting orbit validated by integrating forward to the L2 orbit and backward to the L1 orbit.

**C = 3.03** (the energy of the Wilczak-Zgliczyński computer-assisted proof). One connection refined and
validated:
- (first, first) cut on U3 at y = 0.0022251, ẏ = -0.71849;
- forward distance to the L2 orbit falls to 1.5e-5, and backward distance to the L1 orbit to 3.5e-5,
  within 3 periods, starting from 1e-6 offsets;
- Jacobi drift 7.9e-12.

This connection passes within 0.0023 of Jupiter, about 24 Jupiter radii. 150 other polyline crossings did
**not** refine. Most are artefacts of polyline segments that jump across the near-collision region (visible
as long straight segments in `heteroclinic.png`). Their status is INCOMPLETE, not "no connection".
Existence of connections at this energy is a theorem (Wilczak-Zgliczyński); our numerics agree with it and
add nothing to it.

**C = 3.037** (KLMR's heteroclinic figure). E06 refined three points with cut mismatch ≤ 5.1e-12. They
are **not three connections**. Integrating each point both ways (E06b) shows that all three lie on **one**
heteroclinic orbit, which crosses x = 1 - μ three times inside the Jupiter region. In time order:

| crossing | section | y | ẏ | E06 label (cut index within each half) | index along the whole line (L1 tube, L2 tube) |
|---|---|---|---|---|---|
| 1 | U2 (y < 0, below Jupiter) | -0.024858 | 0.044420 | (1, 2) | (1, 3) |
| 2 | U3 (y > 0, above Jupiter) | 0.042237 | -0.013448 | (1, 1) | (2, 2) |
| 3 | U2 (y < 0, below Jupiter) | -0.022587 | -0.060530 | (2, 1) | (3, 1) |

The crossings found by integration agree with the refined points to 6 digits. KLMR count cuts along the
whole line x = 1 - μ, and in that count the second crossing is the (2, 2) intersection: their heteroclinic
point near y ≈ 0.042 (Fig. 22). E06 counted cuts separately in each half, which is why it gave this point
the label (1, 1). Validation of the orbit: backward distance to the L1 orbit 1.9e-7, forward distance to
the L2 orbit 1.1e-5, Jacobi drift 4.7e-12. The orbit is drawn in
`experiments/E06_heteroclinic_C3.037/heteroclinic.png`. It leaves the L1 Lyapunov orbit, passes below
Jupiter, swings round above it, passes below it again, and settles onto the L2 Lyapunov orbit. The first
write-up called these "three connections"; that overcount is recorded as PHY-X06. 218 further polyline
crossings did not refine (INCOMPLETE), for the same reasons as at C = 3.03. Run time 48 minutes; most of
it went into failed refinements.

At C = 3.03 the single connection is the first crossing of the L1 tube and the third of the L2 tube
(E06b).

**Labels:** EXPERIMENTALLY TESTED for the validated connections; KNOWN RESULT for existence. The refinement
method is the main weakness of this first version and is rebuilt in roadmap week 2.

## 8. What this report does not show

- No new orbit, connection or theorem.
- The stability indices of L2 Lyapunov orbits that pass inside the Moon are not settled (PHY-C07).
- E06 found only part of the connections that must exist. The refinement needs the improvements listed
  in the roadmap.
- All Sun-Jupiter work uses the circular model with KLMR's μ = 0.0009537, not ephemerides.
