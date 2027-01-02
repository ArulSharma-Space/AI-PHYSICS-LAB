# 90-day research roadmap (31 Dec 2026 to 30 Mar 2027)

This is the plan for Claude's own research sessions in this lab: **one session a day for 90 days**, from
Thursday 31 Dec 2026 to Tuesday 30 Mar 2027. (Version 1 had one session a week; version 2, 30 Dec 2026, made it
daily at Arul's request. **Version 3, 2 Jan 2027**, adds the four "new for the planet" targets Arul chose on
31 Dec 2026: cheaper Earth–Moon transfers, cheap asteroid retrieval, proofs about the Gateway orbit, and the
combination. The reasons and the literature behind them are in `reports/R04_CANDIDATE_THEOREMS.md`. Version 2
is in the git history; steps it had that no longer fit are listed under "Deferred" at the end.) Each session takes the first unticked day below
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

## Phase 1: problem set, conditioning, and cheaper Earth–Moon transfers (days 1 to 21)

### Block 1: problem set Q1–Q10, then conditioning and regularisation (31 Dec to 6 Jan)

| day | date | step | done |
|---|---|---|---|
| 1 | Thu 31 Dec | Far-crossing test for PHY-C07 (version 2's day 1). | missed: the scheduled session did not run; moved to day 4 |
| 2 | Fri 1 Jan | Levi-Civita regularisation (version 2's day 2). | missed: the scheduled session did not run; moved to day 5 |
| 3 | Sat 2 Jan | Worked solutions Q1–Q10 with checks (E10) and an errata of the first answers; theorem T01 with a review packet (E11); candidate-theorem scan (R04); roadmap version 3. | ✓ |
| 4 | Sun 3 Jan | Far-crossing test for PHY-C07: recompute the stability index of the 52 Earth-Moon L2 Lyapunov orbits that pass inside the Moon's radius from their crossing far from the Moon (from JPL's states and from ours) and compare with JPL. | ✓ (done 2 Jan, a day early at Arul's request): E12; reproducible to 1.9e-9 from the far crossing, JPL differs by up to 2.4e-4 (PHY-C23..C25); PHY-X12 |
| 5 | Mon 4 Jan | Levi-Civita regularisation of the planar CR3BP near each primary (`cr3bp/regularize.py`). Tests: Jacobi constant conserved, agreement with the plain integrator away from the primaries, a near-collision test orbit. | ✓ (done 2 Jan): `cr3bp/regularize.py`, E13, 6 unit tests; PHY-C26 |
| 6 | Tue 5 Jan | Recompute the 52 stability indices with the regularised integrator (third method) and settle PHY-C07. | ✓ (done 2 Jan): E14; three methods agree to 1.4e-9; PHY-C07 settled (PHY-C27, C28) |
| 7 | Wed 6 Jan | Sun-Earth L2 Lyapunov family past its stall at C = 2.998804 (PHY-C22); block write-up (report R05), claims, review. | ✓ (done 2 Jan): E15; all 332 JPL orbits past the old stall matched (PHY-C29, C31); stall explained (PHY-C30); R05; own error PHY-X13 (E15b) |

**Done when:** PHY-C07 settled (three methods agree to 1e-8, or the disagreement is explained); the Sun-Earth L2 stall explained.

### Block 2: cheaper Earth–Moon transfers I, the model and the benchmark (7 Jan to 13 Jan)

| day | date | step | done |
|---|---|---|---|
| 8 | Thu 7 Jan | Open Topputo 2013, Oshima–Topputo–Yanao 2019, Belbruno–Miller 1993 and Koon et al. 2001. For each, write down the model, constants, departure and arrival orbits, cost function and best published Δv and flight time. Grade them in `sources.yaml`. | ✓ (done 2 Jan): `literature/EARTH_MOON_TRANSFER_BENCHMARKS.md`; Oshima 2019 and Koon 2001 OPENED, Topputo 2013 and Belbruno–Miller LOCATED (paywalled); record to beat 3753.2 m/s, 182.9 days; E16 checks (PHY-C32..C35); OQ-07 |
| 9 | Fri 8 Jan | Bicircular restricted four-body problem (Sun–Earth–Moon) in `cr3bp/bcr4bp.py`, with the constants of the benchmark paper. Tests: it reduces to the CR3BP when the Sun's mass goes to zero; drift of the energy-like quantity. | ✓ (done 2 Jan): `cr3bp/bcr4bp.py`, 10 unit tests, E17; PHY-C36 (validation), PHY-C37 (the Sun changes C by a median 0.040 in 100 days) |
| 10 | Sat 9 Jan | Two-impulse transfer solver: from a circular low Earth orbit to a circular low lunar orbit, as in the benchmark. Test: a Hohmann-like transfer against patched conics. | ✓ (done 2 Jan): `cr3bp/transfer2.py`, 4 unit tests, E18; 3946.92 m/s without the Sun and 3944.82 m/s with it, 11.7 m/s below patched conics; five published values reproduced to 0.022 m/s (PHY-C38..C42) |
| 11 | Sun 10 Jan | Reproduce 3 to 5 published benchmark transfers (Δv and flight time) to the stated precision; explain any difference. |  |
| 12 | Mon 11 Jan | Second integrator and tolerance sweep for every reproduced transfer (two methods per number). |  |
| 13 | Tue 12 Jan | A ballistic-capture transfer of the Belbruno–Miller kind, reproduced qualitatively, with its Δv in our model. |  |
| 14 | Wed 13 Jan | Write-up (report R06: the Earth–Moon benchmark), claims, block review. |  |

**Done when:** published transfers reproduced by two methods, or the differences explained.

### Block 3: cheaper Earth–Moon transfers II, the search (14 Jan to 20 Jan)

| day | date | step | done |
|---|---|---|---|
| 15 | Thu 14 Jan | Search design: grid over the Sun's phase at departure, flight time and departure direction; cost Δv1 + Δv2; resumable chunks seeded from the benchmark. |  |
| 16 | Fri 15 Jan | Search chunk 1: flight times under 30 days. |  |
| 17 | Sat 16 Jan | Search chunk 2: flight times of 30 to 150 days. |  |
| 18 | Sun 17 Jan | Local optimisation (multiple shooting) from the best candidates; our Pareto front of Δv against flight time. |  |
| 19 | Mon 18 Jan | Point-by-point comparison with the published fronts. Any point below them gets a second integrator, an independent re-convergence and a check that the constraints match the paper's. |  |
| 20 | Tue 19 Jan | Literature check (papers since 2019) for any candidate improvement, then labels: KNOWN RESULT (reproduced), EXPERIMENTALLY TESTED, or POTENTIALLY NEW. |  |
| 21 | Wed 20 Jan | Write-up (report R07), claims, block review; a review packet if anything is POTENTIALLY NEW. |  |

**Done when:** our front compared with the published fronts under the same model and constraints; every claimed improvement checked twice and searched.

## Phase 2: cheap asteroid retrieval and proofs about the Gateway orbit (days 22 to 56)

### Block 4: cheap asteroid retrieval I, reproduce the 2013 census (21 Jan to 27 Jan)

| day | date | step | done |
|---|---|---|---|
| 22 | Thu 21 Jan | Read García Yárnoz–Sánchez–McInnes 2013 and its follow-ups (2016, 2018, 2021); record whether a later census exists. Grades in `sources.yaml`. |  |
| 23 | Fri 22 Jan | Sun-Earth L1 and L2 planar and vertical Lyapunov and halo orbits with the 2013 paper's mass ratio; stable manifolds propagated to the ±π/8 section. |  |
| 24 | Sat 23 Jan | Multi-revolution Lambert solver, tested on known cases, plus a second independent solver. |  |
| 25 | Sun 24 Jan | The 2013 pipeline on the 2012 catalogue subset: prefilter, two-impulse lower bound, Lambert arc plus manifold insertion. |  |
| 26 | Mon 25 Jan | Reproduce their 12 easily retrievable objects (Δv within the stated tolerance), in resumable chunks; explain differences. |  |
| 27 | Tue 26 Jan | Sensitivity to the section angle, manifold tolerance and departure window. |  |
| 28 | Wed 27 Jan | Write-up (report R08), claims, block review. |  |

**Done when:** the 12 published objects reproduced, or the differences explained.

### Block 5: cheap asteroid retrieval II, the 2026 catalogue (28 Jan to 3 Feb)

| day | date | step | done |
|---|---|---|---|
| 29 | Thu 28 Jan | Download the current JPL small-body orbits of near-Earth asteroids (about 43,500 on 30 Dec 2026) with a manifest; apply the prefilter. |  |
| 30 | Fri 29 Jan | Pipeline on the prefiltered set, chunk 1. |  |
| 31 | Sat 30 Jan | Chunk 2. |  |
| 32 | Sun 31 Jan | Chunk 3 and merge: every candidate under 500 m/s. |  |
| 33 | Mon 1 Feb | Independent check of every candidate (second Lambert solver, second integrator); flag orbits with large uncertainty (JPL condition code). |  |
| 34 | Tue 2 Feb | Literature check for each newly found object (retrieval studies that name it); labels. |  |
| 35 | Wed 3 Feb | Write-up (report R09: 2026 census) with the data table, claims; a review packet if anything is POTENTIALLY NEW. |  |

**Done when:** a checked, labelled list of retrievable objects from the 2026 catalogue.

### Block 6: proofs about the Gateway orbit I, existence (4 Feb to 10 Feb)

| day | date | step | done |
|---|---|---|---|
| 36 | Thu 4 Feb | Read Walawska–Wilczak 2019 in full: exactly what is proved for the Earth-Moon L2 halo family, and whether the 9:2 NRHO lies in the proven range. Record the gap precisely; if nothing is left, say so and move the block to T-B. |  |
| 37 | Fri 5 Feb | Validated (interval) Taylor integrator for the spatial CR3BP, or the CAPD library if it installs (time-boxed), tested on known enclosures. |  |
| 38 | Sat 6 Feb | Validated Poincaré map to the section y = 0 with an enclosure of the return time. |  |
| 39 | Sun 7 Feb | Interval Newton (Krawczyk) proof for a symmetric Earth-Moon L1 Lyapunov orbit, as a test against published results. |  |
| 40 | Mon 8 Feb | The same for the 9:2 NRHO at JPL's Jacobi constant. |  |
| 41 | Tue 9 Feb | Audit of the proof chain (every step validated, rounding) and a re-run with a second interval library. |  |
| 42 | Wed 10 Feb | Write-up (report R10), claims (PROVED, computer-assisted, only if every step is validated), block review. |  |

**Done when:** existence of the 9:2 NRHO proved with every step validated, or shown to be already covered by published theorems.

### Block 7: Gateway orbit II (stability) and theorem T-B (start) (11 Feb to 17 Feb)

| day | date | step | done |
|---|---|---|---|
| 43 | Thu 11 Feb | Interval enclosure of the 9:2 NRHO's monodromy matrix (validated variational equations). |  |
| 44 | Fri 12 Feb | Enclosures of its eigenvalues and stability index. |  |
| 45 | Sat 13 Feb | Literature check for computer-assisted stability results on NRHOs; labels; a review packet if POTENTIALLY NEW. |  |
| 46 | Sun 14 Feb | T-B setup: Earth-Moon planar L1 and L2 Lyapunov orbits at a chosen C and a numerical heteroclinic candidate (the E06 method with the Earth-Moon mass ratio). |  |
| 47 | Mon 15 Feb | T-B: validated enclosures of the two orbits and of their local manifolds (cone conditions). |  |
| 48 | Tue 16 Feb | T-B: covering relations along the numerical connection (the Wilczak–Zgliczyński method). |  |
| 49 | Wed 17 Feb | Write-up, claims, block review. |  |

**Done when:** NRHO stability enclosed, or the obstruction recorded; T-B enclosures done.

### Block 8: theorem T-B (finish) and feedback on T01 (18 Feb to 24 Feb)

| day | date | step | done |
|---|---|---|---|
| 50 | Thu 18 Feb | T-B: validated transversality, in chunks. |  |
| 51 | Fri 19 Feb | T-B: assemble the proof; a second independent run. |  |
| 52 | Sat 20 Feb | T-B: literature check (computer-assisted Earth-Moon connections since 2012); novelty label. |  |
| 53 | Sun 21 Feb | T-B review packet if proved; otherwise record exactly which step failed. |  |
| 54 | Mon 22 Feb | T01: fold in reviewer feedback (GitHub issues and any replies the maintainer forwards); corrections recorded. |  |
| 55 | Tue 23 Feb | T01 Remark 7: prove the thin-wall asymptotics with an error bound, or leave it EXPERIMENTALLY TESTED. |  |
| 56 | Wed 24 Feb | Report R11 on the four new targets so far; claims audit. |  |

**Done when:** T-B proved or its failure documented; T01 updated after review.

## Phase 3: N-body problem and Arnold diffusion (days 57 to 70)

### Block 9: N-body problem and Arnold diffusion I (25 Feb to 3 Mar)

| day | date | step | done |
|---|---|---|---|
| 57 | Thu 25 Feb | Variational equations of the planar three-body problem; figure-eight monodromy with the trivial multipliers removed; settle PHY-C15. |  |
| 58 | Fri 26 Feb | Šuvakov–Dmitrašinović orbits from their published initial conditions: periods and stability against published values. |  |
| 59 | Sat 27 Feb | Planar elliptic restricted problem (Sun-Jupiter, e = 0.048) in pulsating coordinates; e = 0 reproduces the CR3BP. |  |
| 60 | Sun 28 Feb | L1 Lyapunov orbits continued into the elliptic problem: the normally hyperbolic invariant manifold (NHIM). |  |
| 61 | Mon 1 Mar | Stable and unstable manifolds of the NHIM and the homoclinic channels, following Capiński–Gidea–de la Llave. |  |
| 62 | Tue 2 Mar | Cross-check with a second section; comparison with published figures. |  |
| 63 | Wed 3 Mar | Write-up, claims, block review. |  |

**Done when:** PHY-C15 settled; NHIM and channels computed and cross-checked.

### Block 10: Arnold diffusion II (4 Mar to 10 Mar)

| day | date | step | done |
|---|---|---|---|
| 64 | Thu 4 Mar | The scattering map on one channel. |  |
| 65 | Fri 5 Mar | Inner against outer dynamics: where the scattering map raises the energy. |  |
| 66 | Sat 6 Mar | Pseudo-orbits that gain more energy than the inner map allows. |  |
| 67 | Sun 7 Mar | Numerical shadowing of these pseudo-orbits, with error estimates. |  |
| 68 | Mon 8 Mar | Robustness: tolerance sweep, second integrator. |  |
| 69 | Tue 9 Mar | Literature comparison, stating clearly that this is numerical evidence, not a proof. |  |
| 70 | Wed 10 Mar | Write-up (report R12), claims, block review. |  |

**Done when:** numerical evidence of drift with error estimates, labelled EXPERIMENTALLY TESTED and explicitly not a proof.

## Phase 4: warp metrics and energy conditions (days 71 to 84)

### Block 11: warp metrics I, energy conditions and lowering the energy (11 Mar to 17 Mar)

| day | date | step | done |
|---|---|---|---|
| 71 | Thu 11 Mar | T_ab of the Alcubierre and Natário metrics in orthonormal frames, Hawking–Ellis types, and NEC, WEC, SEC, DEC over all observers on a grid. |  |
| 72 | Fri 12 Mar | The Santiago–Schuster–Visser NEC argument written out and checked by computer algebra. |  |
| 73 | Sat 13 Mar | The Bolívar–Vasilev–Abellán bound (preprint): statement, implementation, tests on profiles. |  |
| 74 | Sun 14 Mar | Theorem candidate T-C: the negative part of ρ for gradient shifts with a passenger ball, minimised numerically over families; how it scales with R and Δ. |  |
| 75 | Mon 15 Mar | T-C: attempt a proof of a lower bound; label honestly (PROVED, CONJECTURE or INCOMPLETE). |  |
| 76 | Tue 16 Mar | Van Den Broeck's region-II energy recomputed with his profile of B (completes Q8). |  |
| 77 | Wed 17 Mar | Write-up (report R13), claims, block review. |  |

**Done when:** energy conditions classified and checked; T-C either proved, stated as a conjecture with evidence, or recorded as incomplete.

### Block 12: warp metrics II, positive-energy subluminal shells (18 Mar to 24 Mar)

| day | date | step | done |
|---|---|---|---|
| 78 | Thu 18 Mar | Fuchs et al. 2024: extract the construction. |  |
| 79 | Fri 19 Mar | Build the metric in sympy, independently of their Warp Factory code. |  |
| 80 | Sat 20 Mar | T_ab on a grid that resolves the shell boundary; energy conditions over all observers. |  |
| 81 | Sun 21 Mar | Grid refinement near the boundary; each of the paper's energy-condition claims reproduced, or reported with the location and size of any violation. |  |
| 82 | Mon 22 Mar | Le (2026 preprint): the boundary-cost claim tested on the reproduced shell. |  |
| 83 | Tue 23 Mar | ADM mass of the shell (Schuster–Santiago–Visser) and the momentum-exchange argument for accelerating shells. |  |
| 84 | Wed 24 Mar | Write-up (report R14), claims, block review. |  |

**Done when:** every claim reproduced, refuted, or left UNVERIFIED with reasons.

## Consolidation (days 85 to 90)

### Block 13: consolidation (25 Mar to 30 Mar)

| day | date | step | done |
|---|---|---|---|
| 85 | Thu 25 Mar | Full re-run of `check.sh` and of the long experiments, in chunks; claim-register audit. |  |
| 86 | Fri 26 Mar | Every review packet (T01 and any new ones) brought up to date. |  |
| 87 | Sat 27 Mar | Report R15 on the four new targets: what is new, what is known, what failed. |  |
| 88 | Sun 28 Mar | Report R16 on the core work (ITN, N-body, warp metrics); literature register and open questions updated. |  |
| 89 | Mon 29 Mar | README and review guide updated; a proposal for the next 90 days. |  |
| 90 | Tue 30 Mar | Final summary. Stop the daily schedule. |  |

**Done when:** reports, audited register and next proposal pushed, and the daily schedule stopped.

## Deferred (in version 2, not in these 90 days)

- Sun-Jupiter heteroclinic connections done properly (subdivision refinement, all low-order connections at two
  energies, comparison with KLMR Fig. 22): version 2's block 2.
- Itineraries and resonance transitions (KLMR tube chaining, an Oterma-like orbit): version 2's block 3.
- Stability of the whole L2 S halo family from the apolune crossing; re-integration of E06 near Jupiter.
- The central-configurations audit (Tomar's Lean artefact, 4- and 5-body counts): version 2's block 8.

## Explicitly out of scope

- Claims of new physics, propulsion designs, or "solutions" of open problems.
- Superluminal positive-energy constructions. They are excluded unless a source we can verify supports
  them, and the 2022 generic NEC theorem says they cannot be generic.
