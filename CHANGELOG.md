# Changelog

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
