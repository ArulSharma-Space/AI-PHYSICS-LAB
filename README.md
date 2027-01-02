# AI-PHYSICS-LAB

**An audit-and-reproduction lab for celestial mechanics (the Interplanetary Transport Network, the N-body
problem) and for energy conditions of warp-drive metrics.**

> **Scope.** Nothing here claims to solve an open problem. The repository records what was computed or
> proved, how, and how well it agrees with independent data (NASA/JPL) and the literature. Every claim
> carries exactly one status label, and every computational claim points to a reproducible experiment
> folder. **One result is labelled POTENTIALLY NEW** (theorem T01, section 1a): it is proved here and was
> not found in a documented literature search, but no expert has reviewed it yet.

Maintainer: Arul Sharma (student). Code and documents in this first version were written by an AI
assistant (Claude, Anthropic); see `contribution_log/`. Nothing here has yet had an independent human
review.

Companion repository: [AI-MATH-LAB](https://github.com/ArulSharma-Space/AI-MATH-LAB) (Boolean circuit
complexity). Same conventions.

---

## 1a. New in v0.2.0 (2027-01-02)

| ID | Statement | Status | Evidence |
|---|---|---|---|
| PHY-T01..T05 | **Theorem T01.** For the Alcubierre warp metric with a passenger ball of radius R1 and the warp field inside radius R2, *every* bubble shape (round or not) has Eulerian energy below -(v²/8) J(R1, R2), and this is sharp. So \|E\| > (v²/6) R1³/(R2² - R1²): the Pfenning-Ford energy (about 10^62 kg for 100 m) cannot be lowered by reshaping the bubble. Flat passenger regions need proportionally less; without a bound on the warp region the infimum is 0, but only logarithmically | **POTENTIALLY NEW** (proved; pending expert review) | [`papers/T01_alcubierre_energy_bound/`](papers/T01_alcubierre_energy_bound/) ([5-minute summary](papers/T01_alcubierre_energy_bound/ONE_PAGE_SUMMARY.md)), E11 |
| PHY-T06 | Thin walls: the best round bubble is within a relative (δ²/4) ln(1/δ) of the optimum | EXPERIMENTALLY TESTED | E11 |
| PHY-P01..P10 | Worked solutions of ten graduate questions (KAM tori, Nekhoroshev, Hill regions, manifold tubes, Alcubierre, quantum inequalities, Pfenning-Ford, Van Den Broeck, Bobrick-Martire shells, Lentz solitons) with numerical checks | KNOWN RESULT / EXPERIMENTALLY TESTED | [`problems/`](problems/), E10 |
| PHY-X07..X11 | Five errors in the first (chat) answers to those questions, found by an independent check | INCORRECT (kept on record) | [`problems/ERRATA_FIRST_ANSWERS.md`](problems/ERRATA_FIRST_ANSWERS.md) |

### 1b. Daily sessions since v0.2.0

| ID | Statement | Status | Evidence |
|---|---|---|---|
| PHY-C23 | Earth-Moon L2 Lyapunov orbits that pass inside the Moon's radius: computed from the orbit's crossing *far* from the Moon, the stability index is reproducible to 1.9e-9 (JPL's and our own initial data, three tolerances, two formulas) | EXPERIMENTALLY TESTED | E12 |
| PHY-C24 | JPL's listed stability index for those orbits differs from that value by up to 2.4e-4, and the difference shrinks steadily with the closest approach to the Moon (≤ 1.3e-8 beyond 12,000 km) | EXPERIMENTALLY TESTED | E12 ([figure](experiments/E12_far_crossing_stability/deviation_vs_distance.png)) |
| PHY-C25 | Likely cause: those values were computed at the near-Moon crossing, where the monodromy matrix has entries up to 1e9 | CONJECTURE | E12 |
| PHY-C27 | Third method (the regularised integrator alone) agrees: all three methods give the same stability index to 1.4e-9 for every one of the 52 orbits. PHY-C07 settled | EXPERIMENTALLY TESTED | E14 |
| PHY-C28 | Why the listed crossing fails: there, changing the starting state by one unit in its last digit moves the index by up to 5.7e-4 | EXPERIMENTALLY TESTED | E14 |
| PHY-C26 | A Levi-Civita (regularised) integrator: matches the plain one away from the primaries, and stays accurate through passes as close as 0.39 m to the Moon's centre, where the plain integrator fails | EXPERIMENTALLY TESTED | E13, `tests/test_regularize.py` |
| PHY-C29 | The Sun-Earth L2 Lyapunov family continued past its old stall, down to orbits that graze the Earth: it passes through all 332 of JPL's orbits in that range (period to 4.3e-11, stability index to 2.6e-8) | EXPERIMENTALLY TESTED | E15 ([figure](experiments/E15_sun_earth_L2_past_stall/family_past_stall.png)) |
| PHY-C30 | Why the old continuation stalled: near the Earth both periodicity equations mostly measure *when* the orbit crosses the axis. Rewriting one of them (same solutions) improves the conditioning about 200-fold | EXPERIMENTALLY TESTED | E15 |
| PHY-C31 | JPL's family ends with an orbit that passes 464 km above the Earth's radius; ours reaches the radius at C = 2.998383 | EXPERIMENTALLY TESTED | E15 |
| PHY-X12 | Our first write-up gave the closest approaches of those orbits as 820-880 km; the data say 824-1721 km | INCORRECT (kept on record) | `claims/claims.yaml` |
| PHY-X13 | E04's closest approaches for the Sun-Earth L2 orbits were sampled too coarsely and are up to 54% too large; no claim used them | INCORRECT (kept on record) | E15b |
| PHY-C32..C35 | Earth-Moon transfer benchmarks (day 8): our patched-conic Hohmann value is 8-10 m/s above the quoted 3954 m/s; Koon et al.'s "3150 m/s, plus 50 m/s" matches two-body apogee raising; the model constants check out, but two velocity units differing by 5 m/s are in use; Belbruno and Miller's "18 %" most likely refers to the insertion burn (CONJECTURE) | EXPERIMENTALLY TESTED / CONJECTURE | E16, [`literature/EARTH_MOON_TRANSFER_BENCHMARKS.md`](literature/EARTH_MOON_TRANSFER_BENCHMARKS.md) |
| PHY-C36, C37 | The Sun-Earth-Moon (bicircular) model of the benchmark, in `cr3bp/bcr4bp.py` (day 9): without the Sun it gives the three-body flow to 1.2e-9; it agrees with an independent non-rotating formulation to 6.8e-10; its energy balance holds to 5.9e-12. The Sun changes the three-body Jacobi energy by a median 0.040 in 100 days on free trajectories | EXPERIMENTALLY TESTED | E17, `tests/test_bcr4bp.py` |
| PHY-C38..C42 | Two-impulse Earth-Moon transfers (day 10): a solver for the benchmark problem, checked against a second formulation and a second integrator; the fastest (Hohmann-like) transfers cost 3946.92 m/s without the Sun and 3944.82 m/s with it, 11.7 m/s below patched conics, which they approach as the Moon's mass goes to zero; five published values reproduced to 0.022 m/s, which shows the benchmark's m/s use the unit l/t | EXPERIMENTALLY TESTED | E18 ([figure](experiments/E18_two_impulse_hohmann/hohmann_like_transfers.png)) |

Block 1 of the roadmap (days 4-7: orbits that pass close to the Moon or the Earth) is written up in
[`reports/R05_BLOCK1_NEAR_PRIMARY_ORBITS.md`](reports/R05_BLOCK1_NEAR_PRIMARY_ORBITS.md).

Four new targets for the rest of the 90 days (cheaper Earth-Moon transfers, an updated census of easily
retrievable asteroids, proofs about the Gateway orbit, and two more theorem candidates) are described in
[`reports/R04_CANDIDATE_THEOREMS.md`](reports/R04_CANDIDATE_THEOREMS.md) and scheduled in the roadmap.

## 1. Main results (v0.1.0, 2026-12-30)

| ID | Statement | Status | Evidence |
|---|---|---|---|
| PHY-C01, C03, C04 | Equilibria of the CR3BP. Collinear points are saddle × centre × centre for all μ (c2 > 1). Routh's μ_R = (1 - √69/9)/2 | PROVED (hand), KNOWN | `proofs/collinear_points.md`, E02 |
| PHY-C02 | L1, L2, L3 of 8 systems enclosed to width 2e-35 with their Jacobi constants. Agrees with JPL to ≤ 1.3e-12 | PROVED (computer-assisted, interval arithmetic) | E01 |
| PHY-C06 | Our Earth-Moon Lyapunov families (L1, L2, L3) pass through JPL's orbits: period ≤ 5.6e-12 relative over 594 orbits | EXPERIMENTALLY TESTED | E04 |
| PHY-C22 | The same for Sun-Earth L1 and L2: period ≤ 1.6e-11. The near-Earth end of L2 was completed on 2 Jan (PHY-C29, section 1b) | EXPERIMENTALLY TESTED | E04, E15 |
| PHY-C08, C09 | Halo families from our own bifurcations (L1 north, L2 south, the latter through the NRHO part) match JPL: period ≤ 5.1e-12 (L1) and 4.3e-11 (L2) relative | EXPERIMENTALLY TESTED | E05 |
| PHY-C10 | The 9:2 NRHO (the Gateway orbit class): perilune 2,936 km in JPL's units, 3,249 km in 384,400 km units vs 3,233 km published. The difference is the choice of units | EXPERIMENTALLY TESTED | E05, R01 §5 |
| PHY-C11 | Conley's transit criterion: 2000/2000 random Sun-Jupiter states behave as the theorem says (C = 3.037) | EXPERIMENTALLY TESTED (of a KNOWN theorem) | E07 |
| PHY-C12, C13 | L1 → L2 heteroclinic connections in Sun-Jupiter: KLMR's published connection (their (2,2) point at y = 0.0422) and one at the energy of the Wilczak-Zgliczyński proof, both validated by integration | EXPERIMENTALLY TESTED (existence KNOWN) | E06, E06b |
| PHY-C07 | Stability index of L2 Lyapunov orbits passing inside the Moon: our listed-crossing values disagree with JPL's by up to 2.3e-3 | EXPERIMENTALLY TESTED (settled 2 Jan: see PHY-C23..C28, section 1b) | E04, E12, E14 |
| PHY-C14, C15 | Figure-eight three-body choreography reproduced to 1e-12. Its stability not yet resolved | EXPERIMENTALLY TESTED / INCOMPLETE | E08 |
| PHY-C16, C17 | Alcubierre metric: ρ = -(v²/32π)(F_y² + F_z²) for any shift profile F. Alcubierre's formula follows | PROVED (hand + computer algebra), KNOWN | E09, `proofs/alcubierre_energy.md` |
| PHY-C18 | Null energy condition violated at sampled points (tanh wall) | EXPERIMENTALLY TESTED (general theorem KNOWN) | E09 |
| PHY-C19, C20, C21 | Total Eulerian energy: Pfenning-Ford formulas, tanh-wall asymptotics, kg table | PROVED / EXPERIMENTALLY TESTED | E09 |
| PHY-L01..L05 | Literature claims we track: positive-energy subluminal shells, 5-body central configurations, warp-energy bounds | UNVERIFIED (to audit) | roadmap |
| PHY-X01..X06 | Six mistakes in our own first runs and write-ups, found and fixed the same day | INCORRECT (kept on record) | `claims/claims.yaml` |

Full register: `claims/claims.yaml` (62 entries).

### Status labels

PROVED · FORMALLY VERIFIED · EXPERIMENTALLY TESTED · KNOWN RESULT · POTENTIALLY NEW · CONJECTURE ·
UNVERIFIED · INCORRECT · INCOMPLETE. Definitions are at the top of `claims/claims.yaml`.

"Computer-assisted PROVED" means interval arithmetic (mpmath.iv, 50 digits) combined with a hand proof
that reduces the claim to the checked inequalities. It is not formalised in a proof assistant.

**Reviewing or correcting this work:** see [`REVIEW_GUIDE.md`](REVIEW_GUIDE.md). Corrections are welcome
through GitHub issues (template "Correction").

## 2. Reports

| report | content |
|---|---|
| `reports/R01_ITN_REPRODUCTION.md` | Lagrange points, Hill's regions, Lyapunov and halo families vs JPL, the 9:2 NRHO, the transit test, heteroclinic connections |
| `reports/R02_LITERATURE_REVIEW.md` | ITN, Arnold diffusion and N-body, warp energy conditions, lowering warp energy, positive-energy subluminal shells (66 graded sources at the time; 93 in `literature/sources.yaml` now) |
| `reports/R03_NBODY_AND_WARP_FIRST_CHECKS.md` | figure-eight choreography; Alcubierre energy density, NEC, total energy |
| `reports/R04_CANDIDATE_THEOREMS.md` | where new results are realistic: theorem candidates T-A (done, T01), T-B, T-C, and the four new targets |
| `reports/R05_BLOCK1_NEAR_PRIMARY_ORBITS.md` | roadmap block 1: stability of orbits that pass inside the Moon, the regularised integrator, the Sun-Earth L2 family past its stall, and what went wrong on the way |
| `problems/` | worked solutions Q1-Q10 and the errata of the first answers |
| `papers/T01_alcubierre_energy_bound/` | review packet: one-page summary, paper with proofs, literature search, verification |
| `roadmap/ROADMAP_90_DAYS.md` | 90 daily research sessions, 31 Dec 2026 to 30 Mar 2027 (version 3, with the four new targets) |
| `open_questions/OPEN_QUESTIONS.md` | what we have not settled, and what the roadmap works on |

## 3. Repository layout

```
├── README.md, REVIEW_GUIDE.md, CHANGELOG.md, CITATION.cff, research_state.md, requirements.txt, check.sh
├── cr3bp/            library: core (EOM, STM, Lagrange points), certified (interval enclosures),
│                     periodic (correction, continuation, bifurcations), manifolds (tubes, Poincaré cuts),
│                     regularize (Levi-Civita), bcr4bp (Sun-Earth-Moon bicircular model),
│                     transfer2 (two-impulse Earth-Moon transfers)
├── scripts/          one driver per experiment (e01..e18), fetch_jpl.py, verify_results.py, common.py
├── experiments/      one folder per run: outputs, stdout, command.txt, environment.txt
├── data/jpl/         NASA/JPL periodic-orbit data as downloaded, with MANIFEST.json (URLs, SHA-256)
├── proofs/           hand proofs (collinear points; Alcubierre energy)
├── reports/          R01-R05
├── problems/         worked solutions Q1-Q10, errata of the first answers
├── papers/           review packets for POTENTIALLY NEW results (T01)
├── claims/           claims.yaml (the register)
├── literature/       sources.yaml (graded: OPENED / LOCATED / UNVERIFIED); EARTH_MOON_TRANSFER_BENCHMARKS.md
├── roadmap/, open_questions/, contribution_log/
└── tests/            unit tests (pytest)
```

## 4. Reproducing

```bash
pip install -r requirements.txt          # Python 3.13; versions as used
./check.sh                                # unit tests + checks of stored outputs against the claims (~5 s)
./check.sh --rerun-fast                   # also re-runs E01, E02, E03, E08, E09, E10, E11 (a few minutes)
python3 -I scripts/e04_lyapunov_families.py L1      # each long experiment: see experiments/*/command.txt
```

Long runs: E04 1 to 2 min per family; E05 L2 S about 25 min; E06 20 to 60 min per energy; E07 about 1 min.
Every experiment folder records the exact command and package versions. Sun-Jupiter energies are given in
the convention of Koon-Lo-Marsden-Ross, C_theirs = C_ours + μ(1-μ). The scripts take *their* value.

## 5. Provenance and honesty notes

- NASA/JPL data in `data/jpl/` are JPL's, unmodified, with hashes. The Sun-Jupiter system is not served by
  JPL, so E06 and E07 are compared with published papers.
- Sources are graded by how far they were actually read. "OPENED" means read through an automated
  fetch-and-summary tool, not line by line.
- Our own mistakes stay in the register as INCORRECT with the fix (PHY-X01..X11; X07..X11 are errors in
  the first chat answers to Q1-Q10).
- License: not chosen yet. Until one is added, all rights are reserved by the maintainer.
