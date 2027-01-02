# Research state (read this first at the start of every session)

Last updated: 2027-01-02.

## Where things stand
- **ITN track:** E01-E07 done (R01). Lagrange points certified; Earth-Moon Lyapunov (L1/L2/L3) and halo
  (L1 N, L2 S) families reproduce JPL to ~1e-11 in period; Sun-Earth Lyapunov L1 done, L2 INCOMPLETE near
  the Earth (continuation stalls at C = 2.998804); 9:2 NRHO found and reconciled with the literature
  (units); Conley transit test 2000/2000 at C = 3.037; one validated L1->L2 connection at C = 3.03; at
  C = 3.037 KLMR's published connection (one orbit crossing the section three times; PHY-C13, PHY-X06).
- **Lesson worth keeping (PHY-X05):** for orbits that pass close to a primary, compute the monodromy and
  compare states at the crossing FAR from that primary; at the near crossing both are ill-conditioned.
- **N-body track:** figure-eight reproduced (E08); stability INCOMPLETE.
- **Warp track:** Alcubierre energy density, NEC sampling, total-energy formulas and table (E09, R03).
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
Day 4 of the daily roadmap (`roadmap/ROADMAP_90_DAYS.md`, version 3, Sun 3 Jan 2027): far-crossing
stability test for PHY-C07. Days 1 and 2 were missed (the scheduled sessions did not run) and day 3 was the
problem set and T01. Then follow the roadmap one day at a time.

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
- Quick experiments E10 (16 s) and E11 (under 5 s) are re-run by `./check.sh --rerun-fast`.
- For Planck-scale walls, write R2^2 - R1^2 as Delta (2 R1 + Delta) and use high precision (E11 lesson).
