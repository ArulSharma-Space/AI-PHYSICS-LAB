# Open questions (as of 2027-01-02)

Two kinds of questions live here: questions about **our own results** (what we have not settled), and
**research questions** from the literature that the roadmap works on. None of them is claimed to be new;
the research questions are open *for us* (not resolved by anything we have checked), not necessarily open
in the literature.

## About our own results

| ID | question | status | plan |
|---|---|---|---|
| OQ-01 | What is the stability index of Earth-Moon L2 Lyapunov orbits whose paths pass inside the Moon's radius? Our value moves by ~1% between integrators (PHY-C07). **2 Jan:** computed from the crossing far from the Moon it is reproducible to 1.9e-9, and JPL's values differ from that by up to 2.4e-4 (PHY-C23, C24; E12). **Answered 2 Jan (day 6):** three methods agree to 1.4e-9 (PHY-C27); the near-Moon crossing cannot give the index in double precision (PHY-C28). | ANSWERED | E12, E14 |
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

## Added 2027-01-02 (from the problem set and the four new targets)

| ID | question | status | plan |
|---|---|---|---|
| OQ-05 | Is theorem T01 (shape-independent Alcubierre energy bound) already in the literature, perhaps in the mathematics of anisotropic capacities? | POTENTIALLY NEW, pending review | expert review; `papers/T01_alcubierre_energy_bound/` |
| OQ-06 | Prove Remark 7 of T01 (round optimum within (δ²/4) ln(1/δ) of the infimum) with an error bound. | EXPERIMENTALLY TESTED | roadmap day 55 |
| OQ-07 | Which constants and which velocity unit does Topputo 2013 (Table 3) use? The constants tabulated by later papers give mu = 0.0121506683, but l/t and sqrt(G(m_E + m_M)/l) differ by 0.128 %, 5 m/s on a transfer (PHY-C34). Also: how was the quoted Hohmann value of 3954 m/s computed? Our patched conics give 3961.5-3963.6 m/s (PHY-C32). | partly answered (2 Jan, day 10): E18 reproduces Topputo 2013's quoted fast transfer (3944.8 m/s, 4.6 days) and de Almeida Junior et al.'s four values only with l/t; the other unit is 5.0 m/s too high (PHY-C42). So the benchmark's m/s values very probably use l/t. Still open: Table 3 itself, and the 3954 m/s (patched conics with the model's constants: 3958.57 m/s) | open Topputo 2013 itself (paywalled) |
| RQ-07 | Theorem candidate T-B: a computer-assisted proof of an L1-L2 heteroclinic connection in the Earth-Moon planar CR3BP. | not started | roadmap days 46-53 (S-ITN-08, S-ITN-09, S-ITN-10, S-ITN-16) |
| RQ-08 | Theorem candidate T-C: a positive lower bound on the negative part of ρ for gradient (Lentz-type) shifts with a passenger ball. | not started | roadmap days 74-75 (S-WP-09, S-WP-25) |
| RQ-09 | Under the same model and constraints as the published benchmarks, are there two-impulse Earth-Moon transfers with lower total Δv? | not started | roadmap days 8-21 (S-ITN-29, S-ITN-30) |
| RQ-10 | Which near-Earth asteroids in the 2026 catalogue can be brought to Sun-Earth L1/L2 orbits for under 500 m/s? | not started | roadmap days 22-35 (S-ITN-28) |
| RQ-11 | Is the 9:2 NRHO inside the range proved by Walawska-Wilczak 2019, and can its stability be enclosed rigorously? | not started | roadmap days 36-45 (S-ITN-27) |
