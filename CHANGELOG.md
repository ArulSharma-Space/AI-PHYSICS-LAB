# Changelog

## 2027-01-02 (v0.2.7, roadmap day 10)
- `cr3bp/transfer2.py`: two-impulse Earth-Moon transfer solver for the benchmark problem (tangential burns,
  167 km Earth orbit to 100 km Moon orbit): Newton's method at fixed flight time and Sun phase, continuation in
  the flight time with a tangent predictor, minimisation over the flight time, first solutions from a
  periselene condition, patched conics in the same units. 4 unit tests (`tests/test_transfer2.py`).
- E18 (`scripts/e18_two_impulse_hohmann.py`, 11 min): the fastest (Hohmann-like) transfers. Without the Sun
  3946.918 m/s in 4.575 days (counter-clockwise arrival) and 3951.996 m/s (clockwise), 11.65 and 6.57 m/s below
  patched conics (PHY-C39); patched conics recovered as the Moon's mass goes to zero (PHY-C40); with the Sun
  3944.821 m/s at the best Sun phase (PHY-C41); five published values reproduced to 0.022 m/s in l/t units,
  which very probably settles the velocity unit of open question OQ-07 (PHY-C42); independent rechecks
  (PHY-C38). Figure `hohmann_like_transfers.png`.
- Claim register 72 -> 77 entries; `verify_results.py` 80 -> 85 checks; 31 -> 35 unit tests.

## 2027-01-02 (v0.2.6, roadmap day 9)
- `cr3bp/bcr4bp.py`: the planar bicircular restricted four-body problem (Sun, Earth, Moon) with the benchmark
  constants: equations of motion, state-transition matrix, the benchmark's departure and arrival conditions
  (Oshima et al. 2019, eqs. 10-14), both velocity units (OQ-07), and an independent non-rotating formulation
  for testing. 10 unit tests (`tests/test_bcr4bp.py`).
- E17 (`scripts/e17_bcr4bp_validation.py`, 18 s): the model against the CR3BP with the Sun removed (1.2e-9),
  the non-rotating formulation (6.8e-10 on trajectories outside the Earth and Moon), the energy balance
  (5.9e-12, converging with the tolerance), 40-digit derivatives and the exact tidal field (PHY-C36); how much
  the Sun changes the Jacobi energy (median 0.040 in 100 days, PHY-C37).
- Found by E17 and fixed before publishing: the explicit time derivative of the potential lost up to 1e-10
  (relative) to cancellation; rewritten.
- Claim register 70 -> 72 entries; `verify_results.py` 78 -> 80 checks; 21 -> 31 unit tests.

## 2027-01-02 (v0.2.5, roadmap day 8: block 2 starts)
- `literature/EARTH_MOON_TRANSFER_BENCHMARKS.md`: the four Earth-Moon transfer benchmarks (Topputo 2013,
  Oshima-Topputo-Yanao 2019, Belbruno-Miller 1993, Koon et al. 2001): model, constants, orbits, cost, best
  published Delta-v and flight time. Oshima 2019 and Koon 2001 OPENED; Topputo 2013 and Belbruno-Miller 1993
  only LOCATED (paywalled). The two-impulse record to beat in this model: 3753.2 m/s in 182.9 days.
- E16 (`scripts/e16_transfer_benchmark_checks.py`, 1 s): our own checks of the quoted numbers (PHY-C32..C35):
  the Hohmann reference (ours 7.5-9.6 m/s above the quoted 3954 m/s, unexplained), Koon et al.'s energy
  statement (matches two-body apogee raising, not the Jacobi threshold), the bicircular constants
  (consistent; but two velocity units 0.128 % apart are in use), and the quoted savings.
- Sources 89 -> 93 (S-ITN-34..37; S-ITN-14, 15, 29, 30 regraded). Open question OQ-07.
- Claim register 66 -> 70 entries; `verify_results.py` 74 -> 78 checks.

## 2027-01-02 (v0.2.4, roadmap day 7: end of block 1)
- E15 (`scripts/e15_sun_earth_L2_past_stall.py`, 5 min): the Sun-Earth L2 Lyapunov family continued past
  E04's stall, from its crossing far from the Earth, with the regularised integrator and rewritten
  periodicity equations. It now runs from C = 2.99976 down to C = 2.998375 and passes through all 332 JPL
  orbits with C < 2.99975, including the 57 that E04 could not reach (PHY-C29). The stall was numerical
  (PHY-C30). JPL's family ends 464 km above the Earth's radius (PHY-C31). Figure `family_past_stall.png`.
- E15b (`scripts/e15b_closest_approach_audit.py`, 11 s): PHY-X13, our own error. E04's closest approaches
  for the Sun-Earth L2 orbits were up to 54% too large (coarse sampling). No claim used them; nothing else
  changes (checked for all 800 orbits of E04's four comparison sets).
- PHY-C22 completed (no INCOMPLETE part left). Report R05 (block 1 write-up).
- Claim register 62 -> 66 entries; `verify_results.py` 67 -> 74 checks.

## 2027-01-02 (v0.2.3, roadmap day 6)
- E14 (`scripts/e14_regularized_stability.py`): the 52 near-Moon L2 Lyapunov stability indices with the
  regularised integrator alone, starting from JPL's data: they agree with E12's two DOP853 computations to
  9.0e-10, so three methods agree to 1.4e-9 (PHY-C27). At the near-Moon crossing a one-unit change in the
  last digit of the state moves the index by up to 5.7e-4, with any integrator (PHY-C28). PHY-C07 is settled
  (EXPERIMENTALLY TESTED); open question OQ-01 answered; PHY-C25 stays a CONJECTURE, with more evidence.
- Claim register 60 -> 62 entries; `verify_results.py` 64 -> 67 checks.

## 2027-01-02 (v0.2.2, roadmap day 5)
- `cr3bp/regularize.py`: Levi-Civita regularisation of the planar CR3BP at either primary, in canonical form
  with the Poincare time transformation; the physical time and the Jacobi constant are carried along, so the
  physical state-transition matrix at fixed time comes out too. All derivatives by sympy, not by hand.
- E13 (`scripts/e13_regularization_tests.py`) and `tests/test_regularize.py`: agreement with the plain
  integrator away from the primaries, near-collision passes from 390 km down to 0.39 m from the Moon's
  centre (the plain integrator loses the Jacobi constant completely there), an exact collision (PHY-C26).
- Sources S-ITN-31..33 (Levi-Civita 1920, Stiefel-Scheifele 1971, Szebehely 1967; UNVERIFIED, from memory).
- Claim register 59 -> 60 entries; `verify_results.py` 59 -> 64 checks; 21 unit tests.

## 2027-01-02 (v0.2.1, roadmap day 4)
- E12 (`scripts/e12_far_crossing_stability.py`): the stability index of the 200 sampled Earth-Moon L2
  Lyapunov orbits computed from the crossing far from the Moon. For the 52 that pass inside the Moon's
  radius it is reproducible to 1.9e-9 (PHY-C23), and JPL's listed values differ from it by up to 2.4e-4,
  less the farther the orbit stays from the Moon (PHY-C24; figure `deviation_vs_distance.png`). Possible
  cause recorded as a CONJECTURE (PHY-C25). PHY-C07 explained but kept UNVERIFIED until the third method
  (roadmap day 6).
- PHY-X12: the closest-approach range of those orbits was misstated as 820-880 km in R01 and PHY-C07; the
  data say 824-1721 km. PHY-C07 corrected; R01 left unchanged.
- Claim register 55 -> 59 entries; `verify_results.py` 55 -> 59 checks.

## 2027-01-02 (v0.2.0)
- `problems/`: worked solutions of ten graduate questions posed by the maintainer on 2026-12-30 (Q1-Q10:
  KAM tori, Nekhoroshev, Hill regions, manifold tubes and ballistic capture, Alcubierre energy and energy
  conditions, quantum inequalities, Pfenning-Ford energy, Van Den Broeck, Bobrick-Martire shells, Lentz
  solitons), with numerical and symbolic checks (E10, `scripts/e10_problem_checks.py`). All KNOWN RESULT.
- `problems/ERRATA_FIRST_ANSWERS.md`: an independent check of the first chat answers to those questions
  found ten problems, five of them errors of reasoning or attribution (PHY-X07..X11).
- **Theorem T01** (`papers/T01_alcubierre_energy_bound/`, E11): a sharp, shape-independent lower bound on
  the Eulerian energy of Alcubierre-class warp bubbles, with proofs, a documented literature search, a
  verification table and a one-page summary. Labelled POTENTIALLY NEW, pending expert review
  (PHY-T01..T05); one numerical remark EXPERIMENTALLY TESTED (PHY-T06).
- `reports/R04_CANDIDATE_THEOREMS.md`: where new results are realistic, and the four targets chosen on
  2026-12-31 (cheaper Earth-Moon transfers, cheap asteroid retrieval, proofs about the Gateway orbit, the
  combination).
- Roadmap version 3: days 8-56 now follow the four targets; Arnold diffusion and warp metrics compressed to
  days 57-84; deferred steps listed. Days 1 and 2 (31 Dec, 1 Jan) were missed because the scheduled sessions
  did not run; their steps moved to days 4 and 5.
- Claim register 33 -> 55 entries; literature register 66 -> 86 sources (several updated after opening the
  papers); `verify_results.py` 36 -> 55 checks; `check.sh --rerun-fast` also re-runs E10 and E11.

## 2026-12-30 (v0.1.0)
- Repository created (private at first, like AI-MATH-LAB). Layout, status labels and claim register follow
  AI-MATH-LAB.
- `cr3bp/`: CR3BP library written from scratch (equations of motion, variational equations, Lagrange points,
  certified interval enclosures, symmetric periodic orbits, pseudo-arclength continuation, halo branch
  switching, invariant-manifold tubes and Poincaré cuts).
- NASA/JPL periodic-orbit data downloaded with hashes (`data/jpl/`).
- Experiments E01-E09 (ITN reproduction E01-E07; first N-body check E08; first warp-metric check E09) with
  reports R01-R03, hand proofs in `proofs/`, 15 unit tests and an automatic stored-results checker
  (`check.sh`).
- Literature register with 66 graded sources (`literature/sources.yaml`) and review (R02).
- 90-day research roadmap (`roadmap/ROADMAP_90_DAYS.md`), changed the same day from 13 weekly sessions to
  90 daily sessions (31 Dec 2026 to 30 Mar 2027), one step per day.
- `REVIEW_GUIDE.md` and a GitHub issue template for corrections by outside reviewers.
- Sun-Earth L1/L2 Lyapunov families compared with JPL (the near-Earth end of L2 still INCOMPLETE).
- Six mistakes found and fixed the same day, kept on record as INCORRECT (PHY-X01..X06): continuation
  branch jump, mirrored L2 halo family, a quadrature that missed a thin wall, comparing against only one
  y = 0 crossing, comparing near-Moon halo orbits at the ill-conditioned perilune, and counting one
  heteroclinic orbit as three connections (E06b).
