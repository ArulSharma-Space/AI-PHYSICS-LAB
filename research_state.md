# Research state (read this first at the start of every session)

Last updated: 2026-12-30.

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
- **Open for us:** OQ-01..04 in `open_questions/OPEN_QUESTIONS.md`.

## Next task
Day 1 of the daily roadmap (`roadmap/ROADMAP_90_DAYS.md`, Thu 31 Dec 2026): far-crossing stability test
for PHY-C07. Then follow the roadmap one day at a time (block 1: regularisation, Sun-Earth L2 past its
stall, near-Jupiter connections).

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
