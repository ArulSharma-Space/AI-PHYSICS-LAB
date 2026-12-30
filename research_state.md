# Research state (read this first at the start of every session)

Last updated: 2026-12-30.

## Where things stand
- **ITN track:** E01-E07 done (R01). Lagrange points certified; Lyapunov (L1/L2/L3) and halo (L1 N, L2 S)
  families reproduce JPL to ~1e-11 in period; 9:2 NRHO found and reconciled with the literature (units);
  Conley transit test 2000/2000 at C = 3.037; one validated L1->L2 connection at C = 3.03; C = 3.037
  connections: see claim PHY-C13.
- **N-body track:** figure-eight reproduced (E08); stability INCOMPLETE.
- **Warp track:** Alcubierre energy density, NEC sampling, total-energy formulas and table (E09, R03).
- **Open for us:** OQ-01..04 in `open_questions/OPEN_QUESTIONS.md`.

## Next task
Roadmap week 1 (`roadmap/ROADMAP_90_DAYS.md`): Levi-Civita regularisation; settle PHY-C07; re-integrate
near-Jupiter connections.

## Practical notes for the next session
- Run scripts as `python3 -I scripts/<name>.py`; each script adds its own folder to `sys.path`.
- The L2 S halo continuation takes ~25 min (`--reuse-family` reloads `family.csv`); E06 takes 20-60 min per
  energy. Split long runs: the sandbox can restart.
- KLMR / Wilczak-Zgliczynski energies are in THEIR convention: C_theirs = C_ours + mu(1 - mu).
- JPL lists orbits at either y = 0 crossing; halo north/south refers to the crossing far from the Moon.
- arXiv PDFs may not download directly; abstract pages and ar5iv HTML can be fetched.
