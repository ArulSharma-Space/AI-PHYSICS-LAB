# Open questions (as of 2026-12-30)

Two kinds of questions live here: questions about **our own results** (what we have not settled), and
**research questions** from the literature that the roadmap works on. None of them is claimed to be new;
the research questions are open *for us* (not resolved by anything we have checked), not necessarily open
in the literature.

## About our own results

| ID | question | status | plan |
|---|---|---|---|
| OQ-01 | What is the stability index of Earth-Moon L2 Lyapunov orbits whose paths pass inside the Moon's radius? Our value moves by ~1% between integrators (PHY-C07). | UNVERIFIED | Levi-Civita regularisation; roadmap week 1 |
| OQ-02 | Which of the 150 unrefined cut crossings at C = 3.03 (Sun-Jupiter) are real connections? | INCOMPLETE | subdivision refinement, drop jump segments, second section; week 2 |
| OQ-03 | Are all non-trivial Floquet multipliers of the figure-eight on the unit circle, to 1e-10? | INCOMPLETE | variational equations; week 5 |
| OQ-04 | Can one planar Lyapunov orbit be enclosed rigorously (interval Newton + validated integration) with our own code? | not started | week 4 stretch |

## Research questions the roadmap works on (all KNOWN to be studied in the literature)

| ID | question | relevant sources |
|---|---|---|
| RQ-01 | How are all low-order L1/L2 connections at a given energy organised, and how does that change with energy, in the planar and spatial problems? | S-ITN-03, S-ITN-06, S-ITN-08, S-ITN-25 |
| RQ-02 | In the planar elliptic RTBP with real Sun-Jupiter parameters, how large is the energy drift that scattering-map pseudo-orbits produce, and how reliable is its shadowing numerically? | S-NB-05, S-NB-06 |
| RQ-03 | Exactly what do the 2026 five-body central-configuration preprints prove, and which parts are machine-checked? | S-NB-13, S-NB-14, S-NB-15 |
| RQ-04 | Does the Fuchs et al. (2024) shell satisfy every energy condition for *all* observers, including at the boundary of the matter shell, when recomputed independently? | S-WP-10, S-WP-11, S-WP-22 |
| RQ-05 | How close can explicit Natario-type profiles get to the Bolivar-Vasilev-Abellan lower bound? | S-WP-04, S-WP-24 |
| RQ-06 | What does accelerating a positive-energy shell cost (momentum radiation, boundary terms)? | S-WP-23, S-WP-17 |
