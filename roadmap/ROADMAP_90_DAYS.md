# 90-day research roadmap (31 Dec 2026 to 30 Mar 2027)

This is the plan for Claude's own research sessions in this lab: **one session a day for 90 days**, from
Thursday 31 Dec 2026 to Tuesday 30 Mar 2027. (The first version of this plan had one session a week; it
was changed to daily on 30 Dec 2026 at Arul's request.) Each session takes the first unticked day below
and does it fully: code, run, check, write up, update the claim register. When a step finishes early, the
session starts the next one. When a step is too large, the session splits it and records the remainder
here. The dates are targets: the order matters more than the date.

The 90 days form 13 blocks of 7 days (the last has 6). Each block ends with a write-up and a review, and
has a "done when" test.

## Standing rules (every session)

1. **Labels.** Every statement gets exactly one of the labels PROVED, FORMALLY VERIFIED, EXPERIMENTALLY
   TESTED, KNOWN RESULT, POTENTIALLY NEW, CONJECTURE, UNVERIFIED, INCORRECT, INCOMPLETE, defined in
   `claims/claims.yaml`.
2. **No new-result claims without proof.** POTENTIALLY NEW additionally needs a documented literature
   search. A numerical observation is never called a theorem.
3. **Two methods for every number.** Use two integrators, two quadratures, or an independent formula.
   Compare with NASA/JPL data wherever JPL serves the system.
4. **Keep the record.** Never edit a frozen report or an old experiment's output. Corrections go in new
   files, and our own mistakes are recorded as INCORRECT with the fix (see R01 and R03 for examples).
5. **Reproducibility.** Each experiment gets a script, a fixed seed, an `environment.txt` and a
   `command.txt`. Long runs are split into resumable chunks, because the sandbox can restart.
6. **Write-up after each session.** Update `claims/claims.yaml`, `research_state.md`, `CHANGELOG.md` and
   `contribution_log/`, then commit and push to `main` (from 30 Dec 2026 the daily results go straight to
   `main`, so that outside reviewers always see the latest state).
7. **Daily update.** After each session, post Arul a short update (under 80 words): what was done, what it
   showed, and its label. Mark the day in the `done` column below (✓, or "split" with where the rest went).

## Phase 1: Interplanetary Transport Network, deeper (days 1 to 28)

### Block 1: conditioning and regularisation (31 Dec to 6 Jan)

| day | date | step | done |
|---|---|---|---|
| 1 | Thu 31 Dec | Far-crossing test for PHY-C07: recompute the stability index of the 52 Earth-Moon L2 Lyapunov orbits that pass inside the Moon's radius from their crossing far from the Moon (from JPL's states and from ours) and compare with JPL. | |
| 2 | Fri 1 Jan | Levi-Civita regularisation of the planar CR3BP near each primary (`cr3bp/regularize.py`). Tests: Jacobi constant conserved, agreement with the plain integrator away from the primaries, a near-collision test orbit. | |
| 3 | Sat 2 Jan | Recompute those 52 stability indices with the regularised integrator (third method) and settle PHY-C07. | |
| 4 | Sun 3 Jan | Sun-Earth L2 Lyapunov family past its stall at C = 2.998804 (PHY-C22): find the cause (step-size guard or ill-conditioning), continue the family, compare with the rest of JPL's range. | |
| 5 | Mon 4 Jan | Stability of the whole L2 S halo family recomputed from the apolune crossing (chunks of about 500 orbits). Compare with JPL along the family and list where the stability changes. | |
| 6 | Tue 5 Jan | Re-integrate the E06 connections that pass close to Jupiter with the regularised integrator. Re-examine the degenerate cut at C = 3.03. | |
| 7 | Wed 6 Jan | Write-up (report R04), claims, block review. | |

**Done when:** ν for the inside-Moon orbits agrees between the far-crossing, regularised and plain computations to 1e-8, or the disagreement is explained; Sun-Earth L2 covers JPL's whole range.

### Block 2: heteroclinic connections, done properly (7 to 13 Jan)

| day | date | step | done |
|---|---|---|---|
| 8 | Thu 7 Jan | Subdivision refinement of curve intersections on a Poincaré section, replacing Newton-in-phase. Tested on synthetic curves with known crossings. | |
| 9 | Fri 8 Jan | Drop polyline segments that jump across the near-collision region. Add the section y = 0 next to x = 1 - μ. | |
| 10 | Sat 9 Jan | Validation harness: forward and backward approach to the periodic orbits for every candidate. | |
| 11 | Sun 10 Jan | All low-order L1 → L2 and L2 → L1 connections at C = 3.037 (KLMR convention), in resumable chunks. | |
| 12 | Mon 11 Jan | The same at C = 3.03, plus homoclinic connections (L1 → L1, L2 → L2) at both energies. | |
| 13 | Tue 12 Jan | Compare the table with KLMR Fig. 22 and with the statements of the Wilczak-Zgliczyński theorems. | |
| 14 | Wed 13 Jan | Write-up (report R05), claims, block review. | |

**Done when:** every connection is validated by forward and backward approach to the orbits (distance < 1e-6 within 4 periods); the table is compared with KLMR and Wilczak-Zgliczyński.

### Block 3: itineraries (14 to 20 Jan)

| day | date | step | done |
|---|---|---|---|
| 15 | Thu 14 Jan | Region labelling along integrated orbits (interior S, Jupiter J and exterior X regions), with tests. | |
| 16 | Fri 15 Jan | Read KLMR Section IV and write down the tube-chaining construction we will follow. | |
| 17 | Sat 16 Jan | Intersections of tube cuts on successive sections. | |
| 18 | Sun 17 Jan | An orbit with the itinerary (X; J, S, J, X), validated by region labelling. | |
| 19 | Mon 18 Jan | An Oterma-like resonance transition in the planar CR3BP, compared qualitatively with the literature. | |
| 20 | Tue 19 Jan | Robustness: a second itinerary, perturbed initial conditions, a second integrator. | |
| 21 | Wed 20 Jan | Write-up, claims, block review. | |

**Done when:** the orbit follows the prescribed region sequence for at least 3 transitions, checked by region labelling.

### Block 4: spatial problem and a lunar transfer (21 to 27 Jan)

| day | date | step | done |
|---|---|---|---|
| 22 | Thu 21 Jan | Stable and unstable manifolds of Earth-Moon L1 and L2 halo orbits, checked against monodromy eigenvectors and Jacobi drift. | |
| 23 | Fri 22 Jan | Sun-Earth L2 manifolds and a common section with the Earth-Moon system (patched model, as in KLMR 2001). | |
| 24 | Sat 23 Jan | Patched tube transfer: the intersection and the Δv at the patch point. | |
| 25 | Sun 24 Jan | A Hohmann-type reference Δv for comparison. Every number labelled. | |
| 26 | Mon 25 Jan | Stretch: a validated (interval) Taylor integrator for the planar CR3BP, with tests. | |
| 27 | Tue 26 Jan | Stretch: an interval-Newton (Krawczyk) enclosure of one small planar Lyapunov orbit. | |
| 28 | Wed 27 Jan | Phase 1 report, claims, block review. | |

**Done when:** transfer reproduced qualitatively, all numbers labelled; the stretch goal is labelled PROVED (computer-assisted) only if every step is validated.

## Phase 2: N-body problem and Arnold diffusion (days 29 to 56)

### Block 5: variational monodromy and choreographies (28 Jan to 3 Feb)

| day | date | step | done |
|---|---|---|---|
| 29 | Thu 28 Jan | Variational equations of the planar three-body problem, tested against finite differences. | |
| 30 | Fri 29 Jan | Figure-eight monodromy, with the trivial multipliers (symmetries and first integrals) identified and removed. | |
| 31 | Sat 30 Jan | The non-trivial multipliers resolved; settle PHY-C15 or explain the disagreement; compare with the literature. | |
| 32 | Sun 31 Jan | Šuvakov-Dmitrašinović orbits (for example butterfly I, moth I) from their published initial conditions: periods reproduced. | |
| 33 | Mon 1 Feb | Their stability, compared with any published values. | |
| 34 | Tue 2 Feb | A second, high-precision integrator for all the numbers of this block. | |
| 35 | Wed 3 Feb | Write-up, claims, block review. | |

**Done when:** non-trivial Floquet multipliers of the figure-eight resolved to 1e-10, so the INCOMPLETE stability claim becomes TESTED, or the disagreement is explained.

### Block 6: elliptic restricted problem (4 to 10 Feb)

| day | date | step | done |
|---|---|---|---|
| 36 | Thu 4 Feb | Planar elliptic RTBP (Sun-Jupiter, e = 0.048) in pulsating coordinates. Check that e = 0 reproduces the CR3BP. | |
| 37 | Fri 5 Feb | L1 Lyapunov orbits continued into the elliptic problem, and the normally hyperbolic invariant manifold (NHIM) they form. | |
| 38 | Sat 6 Feb | Inner dynamics on the NHIM. | |
| 39 | Sun 7 Feb | Stable and unstable manifolds of the NHIM and the homoclinic channels, following Capiński-Gidea-de la Llave. | |
| 40 | Mon 8 Feb | Cross-check with a second choice of section. | |
| 41 | Tue 9 Feb | Compare with the published figures and values. | |
| 42 | Wed 10 Feb | Write-up, claims, block review. | |

**Done when:** NHIM and channels computed, every object cross-checked by two methods.

### Block 7: scattering map and pseudo-orbits (11 to 17 Feb)

| day | date | step | done |
|---|---|---|---|
| 43 | Thu 11 Feb | The scattering map on one channel. | |
| 44 | Fri 12 Feb | Inner and outer dynamics compared; where the scattering map raises the energy. | |
| 45 | Sat 13 Feb | Pseudo-orbits alternating the inner and scattering maps that gain more energy than the inner map allows. | |
| 46 | Sun 14 Feb | Numerical shadowing of these pseudo-orbits, with error estimates. | |
| 47 | Mon 15 Feb | Robustness: tolerance sweep, second integrator. | |
| 48 | Tue 16 Feb | Literature comparison, stating clearly that this is numerical evidence, not a proof. | |
| 49 | Wed 17 Feb | Write-up, claims, block review. | |

**Done when:** numerical evidence of drift with error estimates, labelled EXPERIMENTALLY TESTED and explicitly not a proof.

### Block 8: central configurations audit (18 to 24 Feb)

| day | date | step | done |
|---|---|---|---|
| 50 | Thu 18 Feb | Locate and read Tomar (arXiv 2610.13100) and its Lean artefact. Write down exactly what is claimed. | |
| 51 | Fri 19 Feb | Try to compile the artefact locally (time-boxed). Record what compiles and which axioms it uses. | |
| 52 | Sat 20 Feb | Polynomial equations for planar 4-body central configurations, tested on cases with counts known from the literature. | |
| 53 | Sun 21 Feb | Counts for random masses in the Hampton-Moeckel setting, by two solvers. | |
| 54 | Mon 22 Feb | 5-body counts for random masses: lower bounds from many-start Newton with deflation, labelled as lower bounds. | |
| 55 | Tue 23 Feb | All counts compared with the published bounds. | |
| 56 | Wed 24 Feb | Phase 2 report, claims, block review. | |

**Done when:** a precise statement of what the Lean file proves, compiled locally if available; our counts are within the published bounds.

## Phase 3: warp metrics and energy conditions (days 57 to 84)

### Block 9: energy conditions for all observers (25 Feb to 3 Mar)

| day | date | step | done |
|---|---|---|---|
| 57 | Thu 25 Feb | T_ab of the Alcubierre metric in an orthonormal frame, and its Hawking-Ellis type. | |
| 58 | Fri 26 Feb | NEC, WEC, SEC and DEC over all observers from the eigenvalues, on a grid, compared with E09's sampling. | |
| 59 | Sat 27 Feb | The same for the Natário metric. | |
| 60 | Sun 28 Feb | The analytic NEC-violation argument for a generic shift (Santiago-Schuster-Visser), written out and checked by computer algebra. | |
| 61 | Mon 1 Mar | Analytic, algebraic and sampled results reconciled. | |
| 62 | Tue 2 Mar | Edge cases: thin walls and other shift profiles. | |
| 63 | Wed 3 Mar | Write-up, claims, block review. | |

**Done when:** the algebraic classification agrees with sampling; the analytic argument is written out and checked by computer algebra.

### Block 10: lowering the energy (4 to 10 Mar)

| day | date | step | done |
|---|---|---|---|
| 64 | Thu 4 Mar | Van Den Broeck's energy reduction, reproduced. | |
| 65 | Fri 5 Mar | The Natário energy. | |
| 66 | Sat 6 Mar | The Bolívar-Vasilev-Abellán bound (preprint): precise statement and implementation. | |
| 67 | Sun 7 Mar | The bound tested on several wall profiles. | |
| 68 | Mon 8 Mar | Profiles optimised to approach the bound. | |
| 69 | Tue 9 Mar | Any apparent counterexample gets a second independent check and a literature search before any label beyond UNVERIFIED. | |
| 70 | Wed 10 Mar | Write-up, claims, block review. | |

**Done when:** the bound holds for all profiles, or a counterexample is reported as POTENTIALLY NEW only after a second independent check and a literature search.

### Block 11: positive-energy subluminal shell (11 to 17 Mar)

| day | date | step | done |
|---|---|---|---|
| 71 | Thu 11 Mar | Read Fuchs et al. (CQG 2024) in detail and extract the construction. | |
| 72 | Fri 12 Mar | The metric built in Python/sympy (independent of their MATLAB code). | |
| 73 | Sat 13 Mar | T_ab on a grid that resolves the shell boundary. | |
| 74 | Sun 14 Mar | Energy conditions over all observers on that grid. | |
| 75 | Mon 15 Mar | Grid refinement near the boundary. | |
| 76 | Tue 16 Mar | Each of the paper's energy-condition claims reproduced, or reported with the location and size of any violation. | |
| 77 | Wed 17 Mar | Write-up, claims, block review. | |

**Done when:** every energy-condition claim of the paper reproduced, or reported with the location and size of any violation.

### Block 12: boundary cost and acceleration (18 to 24 Mar)

| day | date | step | done |
|---|---|---|---|
| 78 | Thu 18 Mar | Le (2026 preprint): the boundary-cost claim stated precisely. | |
| 79 | Fri 19 Mar | The claim tested on the reproduced shell. | |
| 80 | Sat 20 Mar | ADM mass of the shell (Schuster-Santiago-Visser). | |
| 81 | Sun 21 Mar | The momentum-exchange argument for accelerating shells. | |
| 82 | Mon 22 Mar | Cross-checks by a second method. | |
| 83 | Tue 23 Mar | Every claim labelled: reproduced, refuted, or UNVERIFIED with reasons. | |
| 84 | Wed 24 Mar | Phase 3 report, claims, block review. | |

**Done when:** claims reproduced, refuted, or left UNVERIFIED with reasons.

## Consolidation (days 85 to 90)

### Block 13: consolidation (25 to 30 Mar)

| day | date | step | done |
|---|---|---|---|
| 85 | Thu 25 Mar | Full re-run of `check.sh` and of the long experiments, in chunks. | |
| 86 | Fri 26 Mar | Full report of the 90 days. | |
| 87 | Sat 27 Mar | Claim-register audit, and an honest list of anything that might be POTENTIALLY NEW, each with its literature search. | |
| 88 | Sun 28 Mar | Literature register and open questions updated. | |
| 89 | Mon 29 Mar | A proposal for the next 90 days. | |
| 90 | Tue 30 Mar | Final summary. Stop the daily schedule. | |

**Done when:** the report, the audited register and the next proposal are pushed, and the daily schedule is stopped.

## Explicitly out of scope

- Claims of new physics, propulsion designs, or "solutions" of open problems.
- Superluminal positive-energy constructions. They are excluded unless a source we can verify supports
  them, and the 2022 generic NEC theorem says they cannot be generic.
