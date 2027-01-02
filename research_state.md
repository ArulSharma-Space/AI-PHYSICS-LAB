# Research state (read this first at the start of every session)

Last updated: 2027-01-02.

## Where things stand
- **ITN track:** E01-E07 done (R01). Lagrange points certified; Earth-Moon Lyapunov (L1/L2/L3) and halo
  (L1 N, L2 S) families reproduce JPL to ~1e-11 in period; Sun-Earth Lyapunov L1 and L2 done (L2 completed
  on 2 Jan, E15: see below); 9:2 NRHO found and reconciled with the literature
  (units); Conley transit test 2000/2000 at C = 3.037; one validated L1->L2 connection at C = 3.03; at
  C = 3.037 KLMR's published connection (one orbit crossing the section three times; PHY-C13, PHY-X06).
- **Lesson worth keeping (PHY-X05):** for orbits that pass close to a primary, compute the monodromy and
  compare states at the crossing FAR from that primary; at the near crossing both are ill-conditioned.
- **N-body track:** figure-eight reproduced (E08); stability INCOMPLETE.
- **Warp track:** Alcubierre energy density, NEC sampling, total-energy formulas and table (E09, R03).
- **PHY-C07 (2 Jan, E12):** from the crossing far from the Moon, the stability index of the 52 near-Moon L2
  Lyapunov orbits is reproducible to 1.9e-9 (JPL's and our initial data, three tolerances, eigenvalues vs
  trace); JPL's listed values differ by up to 2.4e-4, shrinking with the closest approach (PHY-C23, C24);
  likely cause JPL computing at the near-Moon crossing (PHY-C25, CONJECTURE). The reversing-symmetry formula
  is NOT a good third method here (7e-7): its half-period matrix ends at the near crossing. PHY-C07 itself
  was settled on day 6 (E14): the regularised integrator alone agrees to 9.0e-10, three methods to 1.4e-9
  (PHY-C27); at the near-Moon crossing a one-ulp change of the state moves the index by up to 5.7e-4
  (PHY-C28). Corrected PHY-X12 (distance range).
- **Regularisation (2 Jan, E13):** `cr3bp/regularize.py` (Levi-Civita at either primary; physical STM at
  fixed time). Validated: agrees with the plain integrator away from the primaries, accurate through
  pericentres down to 0.39 m, through an exact collision (PHY-C26).
- **Sun-Earth L2 past the stall (2 Jan, E15, day 7):** continued from the far crossing with the regularised
  integrator AND rewritten periodicity equations G = (y, vx - (ax/vy) y): passes all 332 JPL orbits with
  C < 2.99975 (period 4.3e-11, index 2.6e-8; PHY-C29). The stall was numerical: at the fast near-Earth
  crossing y(tau) and vx(tau) both measure the arrival time (singular values 2.29e5 / 1.58e-2; with G
  2.24e3 / 1.62; PHY-C30). JPL's family ends 464 km above the Earth's radius (PHY-C31). Own error PHY-X13:
  E04's closest approaches for Sun-Earth L2 were sampled too coarsely (E15b). Block 1 report: R05.
- **Earth-Moon transfer benchmarks (2 Jan, day 8):** `literature/EARTH_MOON_TRANSFER_BENCHMARKS.md`. Model:
  planar bicircular four-body problem, 167 km circular Earth orbit to 100 km circular Moon orbit, two
  tangential burns. Record to beat: 3753.2 m/s in 182.9 days (Oshima 2019). Constants (PHY-C34): mu =
  0.0121506683 (NOT JPL's), m_s = 328900.541, a_s = 388.811143, omega_s = -0.925195985, l = 384,405 km,
  t = 4.34811305 d; velocity unit l/t or sqrt(GM/l) differ by 5 m/s per transfer (OQ-07; Topputo 2013
  Table 3 not seen, paywalled). Our Hohmann check is 8-10 m/s above the quoted 3954 m/s (PHY-C32).
- **Bicircular model (2 Jan, day 9):** `cr3bp/bcr4bp.py` (equations, STM, the benchmark's departure and
  arrival conditions, both velocity units), 10 unit tests, E17. Validated against the CR3BP (Sun-less limit,
  1.2e-9), an independent non-rotating formulation (6.8e-10), the energy balance (5.9e-12), 40-digit
  derivatives and the exact tidal field (PHY-C36). The Sun changes C by a median 0.040 in 100 days on free
  trajectories (PHY-C37). Its C = ours + mu(1-mu), and its mu is not JPL's.
- **Two-impulse solver (2 Jan, day 10, started early at Arul's "Go"):** `cr3bp/transfer2.py`, 4 unit tests, E18.
  Fastest (Hohmann-like) transfers: 3946.918 m/s (4.575 d) without the Sun, 3944.821 m/s (4.602 d, Sun at
  95.57 deg) with it; 11.65 m/s below patched conics, which they approach as mu -> 0 (PHY-C39..C41). Five
  published values reproduced to 0.022 m/s in l/t units (PHY-C42), so OQ-07 is very probably l/t. The
  'Hohmann' 3954 m/s is still unexplained.
- **Problem set (2 Jan):** worked solutions Q1-Q10 in `problems/` (E10) and an errata of the first chat
  answers (PHY-X07..X11).
- **Theorem T01 (2 Jan): POTENTIALLY NEW, pending expert review.** Shape-independent lower bound on the
  Eulerian energy of Alcubierre-class bubbles; review packet `papers/T01_alcubierre_energy_bound/` (E11).
  Arul plans to send it to professors; act on any GitHub issue or forwarded reply first (roadmap day 54).
- **Four new targets (chosen 31 Dec):** cheaper Earth-Moon transfers (days 8-21), cheap asteroid retrieval
  (days 22-35), proofs about the Gateway orbit (days 36-45), theorem T-B (days 46-53); see
  `reports/R04_CANDIDATE_THEOREMS.md`. Caution: Walawska-Wilczak 2019 may already cover the NRHO's existence.
- **Open for us:** OQ-01..06 and RQ-01..11 in `open_questions/OPEN_QUESTIONS.md`.

## Next task
Day 11 of the daily roadmap (`roadmap/ROADMAP_90_DAYS.md`, version 3): reproduce 3 to 5 published benchmark
transfers. E18 already reproduces the five published fast (4-5 day) values (PHY-C42), so day 11 should take
the longer published transfers instead, for example Oshima et al. 2019's samples without a lunar gravity assist
(70.0 days, 3908.0 m/s; 80.1 days, 3856.4 m/s) or with one (82.7 days, 3769.4 m/s). These need multiple
shooting and a search over the Sun's phase, or a reason why not; also try once more to explain the 3954 m/s
"Hohmann" value. Days 4-10 were done on 2 Jan (4-7 and 10 early at Arul's request). Days 1 and 2 were missed.
Then follow the roadmap one day at a time.

## Practical notes for the next session
- Commit and push to `main` directly (since 30 Dec 2026; the first version came in through PR #1).
- Outside reviewers (people and other AI tools) report corrections as GitHub issues; see `REVIEW_GUIDE.md`.
  Check open issues at the start of each session and record confirmed corrections as INCORRECT entries.
- Run scripts as `python3 -I scripts/<name>.py`; each script adds its own folder to `sys.path`.
- The L2 S halo continuation takes ~25 min (`--reuse-family` reloads `family.csv`); E06 takes 20-60 min per
  energy. Split long runs: the sandbox can restart.
- KLMR / Wilczak-Zgliczynski energies are in THEIR convention: C_theirs = C_ours + mu(1 - mu).
- JPL lists orbits at either y = 0 crossing; halo north/south refers to the crossing far from the Moon.
- arXiv PDFs may not download directly; abstract pages and ar5iv HTML can be fetched.
- Quick experiments E10 (16 s) and E11 (under 5 s) are re-run by `./check.sh --rerun-fast`; E12 takes 2 min
  (`python3 -I scripts/e12_far_crossing_stability.py`).
- A forward/backward "mirror" test from a symmetric state (y = vx = 0) is worthless: the two runs are
  mirror images bit for bit whatever the error (found while writing E13). Use Jacobi, tolerance changes,
  round trips through the pericentre.
- Near a primary, the Jacobi constant of a double-precision state is only defined to ~ulp(2 Omega)
  (3.7e-9 at 1e-9 from the Moon): judge conservation against that.
- Newton from the far crossing: the residual is evaluated at the near-Moon crossing and cannot go below
  ~1e-11 (noise); stop on the step size instead (E12 `correct_C`).
- For Planck-scale walls, write R2^2 - R1^2 as Delta (2 R1 + Delta) and use high precision (E11 lesson).
- Periodicity equations at a FAST crossing (near a primary) measure mostly the arrival time: check the
  singular values of the Jacobian, and use G = (y, vx - (ax/vy) y) or an event-defined section (E15).
- Never take a closest approach from equally spaced samples: refine around each sampled minimum (E15b).
- E15 takes 5 min; `--plot-only` redraws its figure from the stored outputs.
