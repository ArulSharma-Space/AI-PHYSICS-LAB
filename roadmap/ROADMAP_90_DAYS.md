# 90-day research roadmap (30 Dec 2026 to 31 Mar 2027)

This is the plan for Claude's own research sessions in this lab: one session a week, 13 weeks, every
Wednesday. Each session takes the first unfinished item below and does it fully: code, run, check, write
up, update the claim register. When an item finishes early, the session starts the next one. When an
item is too large, the session splits it and records the remainder here.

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
   `contribution_log/`, then push to the working branch and update the pull request.

## Phase 1: Interplanetary Transport Network, deeper (weeks 1 to 4)

| week | date | task | done when |
|---|---|---|---|
| 1 | 6 Jan | **Regularisation.** First the cheap test suggested by PHY-X05: compute ν of the L2 Lyapunov orbits that pass inside the Moon's radius from their crossing far from the Moon (claim PHY-C07, now UNVERIFIED). Then add Levi-Civita regularisation near each primary, use it to continue the Sun-Earth L2 Lyapunov family past its stall at C = 2.998804 (PHY-C22), recompute the stability column of the L2 S halo family from the apolune, and re-integrate the E06 connections that pass close to Jupiter. | ν for those orbits agrees between the far-crossing, regularised and plain computations to 1e-8, or the disagreement is explained; Sun-Earth L2 covers JPL's whole range. |
| 2 | 13 Jan | **Heteroclinic connections, done properly.** Replace Newton-in-phase by subdivision refinement. Drop polyline segments that jump across the near-collision region. Use the section y = 0 as well as x = 1 - μ. Find *all* low-order L1-to-L2 and L2-to-L1 connections at C = 3.037 and 3.03 (KLMR convention), and homoclinic ones. | Every connection is validated by forward and backward approach to the orbits (distance < 1e-6 within 4 periods). The table is compared with KLMR Fig. 22 and the Wilczak-Zgliczyński theorem statements. |
| 3 | 20 Jan | **Itineraries.** Build an Oterma-like orbit with a prescribed itinerary (for example (X; J, S, J, X)) by chaining tube cuts, as in KLMR Section IV. Reproduce the qualitative resonance-transition picture. | The orbit follows the prescribed region sequence for at least 3 transitions; checked by region-labelling along the integrated orbit. |
| 4 | 27 Jan | **Spatial problem and a lunar transfer.** Halo-orbit manifolds in Earth-Moon. A patched Sun-Earth / Earth-Moon tube transfer in the style of KLMR 2001. Delta-v compared with a Hohmann-type reference. *Stretch:* an interval-Newton (Krawczyk) enclosure of one planar Lyapunov orbit with a validated Taylor integrator. | Transfer reproduced qualitatively, with all numbers labelled. The stretch goal is labelled PROVED (computer-assisted) only if every step is validated. |

## Phase 2: N-body problem and Arnold diffusion (weeks 5 to 8)

| week | date | task | done when |
|---|---|---|---|
| 5 | 3 Feb | **Variational monodromy.** Compute the figure-eight monodromy from variational equations instead of finite differences. Reproduce two or three Šuvakov-Dmitrašinović orbits (for example butterfly I, moth I) from their published initial conditions. | Non-trivial Floquet multipliers of the figure-eight resolved to 1e-10, so the INCOMPLETE stability claim becomes TESTED, or the disagreement is explained. |
| 6 | 10 Feb | **Elliptic restricted problem, set-up.** Planar elliptic RTBP (Sun-Jupiter, e = 0.048). The normally hyperbolic invariant manifold (NHIM) built from L1 Lyapunov orbits; inner dynamics; homoclinic channels; following Capiński-Gidea-de la Llave. | NHIM and channels computed. All objects cross-checked by two methods (for example two section choices). |
| 7 | 17 Feb | **Scattering map and pseudo-orbits.** Compute the scattering map. Build pseudo-orbits that increase energy beyond what the inner map allows. Shadow them numerically. | Numerical evidence of drift with error estimates, labelled EXPERIMENTALLY TESTED, explicitly *not* a proof (the source makes the same distinction). |
| 8 | 24 Feb | **Central configurations audit.** Try to obtain and check the Lean artefact of Tomar (arXiv 2610.13100). Independently count planar central configurations for random 4-body masses (Hampton-Moeckel range) and 5-body masses with polynomial-system solving. | A precise statement of what the Lean file proves, compiled locally if available. Our counts are within the published bounds. |

## Phase 3: Warp metrics and energy conditions (weeks 9 to 12)

| week | date | task | done when |
|---|---|---|---|
| 9 | 3 Mar | **All-observer energy conditions.** Hawking-Ellis type classification of T_ab for Alcubierre and Natário. NEC, WEC, SEC and DEC checked over *all* observers via eigenvalues, extending E09's sampling. An analytic NEC-violation argument for a generic shift, following Santiago-Schuster-Visser. | The algebraic classification agrees with sampling. The analytic argument is written out and checked by computer algebra. |
| 10 | 10 Mar | **Lowering the energy.** Reproduce Van Den Broeck's energy reduction and the Natário energy. Test the Bolívar-Vasilev-Abellán sharp bound (preprint) on several wall profiles, including ones designed to approach it. | Bound respected by all profiles, or a counterexample reported as POTENTIALLY NEW only after a second independent check and a literature search. |
| 11 | 17 Mar | **Positive-energy subluminal shell.** Independent (Python/sympy, non-MATLAB) reproduction of Fuchs et al. (CQG 2024): build the metric from their construction, compute T_ab, and check all energy conditions on a grid that resolves the shell boundary. | Every energy-condition claim of the paper either reproduced or reported with the location and size of any violation. |
| 12 | 24 Mar | **Boundary cost and acceleration.** Test Le's (2026 preprint) boundary-cost claim on the reproduced shell. ADM mass of the shell (Schuster-Santiago-Visser). The momentum-exchange argument for accelerating shells. | Claims reproduced, refuted, or left UNVERIFIED with reasons. |

## Week 13 (31 Mar): consolidation

- Full report of the 13 weeks.
- Updated claim register and an honest list of anything that might be POTENTIALLY NEW, each with its
  literature search.
- A proposal for the next 90 days.
- Stop the weekly schedule.

## Explicitly out of scope

- Claims of new physics, propulsion designs, or "solutions" of open problems.
- Superluminal positive-energy constructions. They are excluded unless a source we can verify supports
  them, and the 2022 generic NEC theorem says they cannot be generic.
