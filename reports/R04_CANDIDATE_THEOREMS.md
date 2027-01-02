# R04. Where could this lab prove something new? Candidate theorems and the four new targets

**Date:** 2 January 2027. **Status of this report:** a plan with a literature scan, not a result. Each candidate
carries what is already published, what would be new, and how hard it is.

**Why this report.** On 30 December 2026 the maintainer asked whether new theorems with proofs could come out of
the ten questions Q1–Q10 ("something new research papers for planet ... with theorems and proves"), and on
31 December chose to pursue all four "new for the planet" targets offered on a decision card (cheap asteroid
retrieval, cheaper Earth–Moon transfers, proofs about the Gateway orbit, and the combination). This report records
the scan behind those choices. The daily plan that implements them is `roadmap/ROADMAP_90_DAYS.md` (version 3).

**Rule.** Nothing here is called new until it is proved (or, for computations, checked by two independent
methods) *and* a documented literature search has found no prior statement. Then the label is POTENTIALLY NEW,
pending expert review.

## A. Theorem candidates that grew out of Q1–Q10

| id | statement (short) | already published | what would be new | difficulty | state |
|---|---|---|---|---|---|
| **T-A = T01** | sharp lower bound on the Eulerian energy of Alcubierre-class bubbles of *any* shape | energy formula (Alcubierre 1994, Pfenning–Ford 1997); best *round* profile and flattening scaling (Bobrick–Martire 2021); sharp bound for the *Natário* class (Bolívar–Vasilev–Abellán 2026) | a bound for all shapes, the exact infimum, the zero infimum without confinement | elementary | **done**: proved, review packet in `papers/T01_alcubierre_energy_bound/`, POTENTIALLY NEW |
| T-B | computer-assisted proof of an $L_1\leftrightarrow L_2$ heteroclinic connection in the **Earth–Moon** planar CR3BP at a stated Jacobi constant | the same for **Sun–Jupiter**: Wilczak–Zgliczyński 2003 and 2005 (S-ITN-08, S-ITN-09), Capiński 2012 (S-ITN-10); numerical Earth–Moon connections: Canalias–Masdemont 2006 (S-ITN-16); structure of connection sets: Barcelona–Haro–Mondelo 2026 (S-ITN-25, preprint) | the first computer-assisted proof for Earth–Moon, where the mass ratio is 13 times larger and the connections pass close to the Moon | weeks: needs a validated integrator and covering relations | planned, roadmap days 46–53 |
| T-C | a positive lower bound on the **negative part** $\int\rho_-$ for gradient (Lentz-type) shifts with a given passenger ball and support ball | $\int\rho=0$ for such shifts and NEC violation (Santiago–Schuster–Visser 2022); negative Eulerian energy in Lentz's own soliton (Celmaster–Rubin 2025, preprint) | a quantitative bound (is $\int\rho_-\gtrsim v^2R^2/\Delta$, or can it be much smaller?) | open; a proof idea exists (divergence identity plus capacity) but no proof | planned, roadmap days 74–75 |

Not pursued: explicit Nekhoroshev constants for a real asteroid (Q2). Effective-stability results with explicit
constants already exist for Trojans (Giorgilli–Skokos 1997 and later work; S-NB-23), and improving them needs
normal-form software we do not have.

## B. The four targets chosen on 31 December

| target | benchmark and prior work | what would be new | type of result | roadmap |
|---|---|---|---|---|
| **Cheaper Earth–Moon transfers** | two-impulse transfers in the Sun–Earth–Moon four-body model: Topputo 2013 (S-ITN-29); lower-cost long transfers: Oshima, Topputo and Yanao 2019 (S-ITN-30); ballistic capture: Belbruno–Miller 1993 (S-ITN-14), Koon et al. 2001 (S-ITN-15) | a transfer with lower total $\Delta v$ than the published Pareto front **under the same model and constraints** | computational (EXPERIMENTALLY TESTED; POTENTIALLY NEW only after two independent checks and a literature search) | days 8–21 |
| **Cheap asteroid retrieval** | García Yárnoz, Sánchez and McInnes 2013 (S-ITN-28): 12 "easily retrievable objects" below 500 m/s from the 2012 catalogue; follow-ups 2016, 2018, 2021 to be checked | an updated census from the 2026 catalogue (about 43,500 near-Earth asteroids, against roughly 9,000 in 2012) | computational catalogue | days 22–35 |
| **Proofs about the Gateway orbit** | Walawska–Wilczak 2019 (S-ITN-27) proved wide halo families in the Earth–Moon CR3BP, including the $L_2$ family up to $\dot y=20.5$, and their bifurcations | existence of the 9:2 NRHO if it lies outside their proven range, and a computer-assisted enclosure of its stability (we found no published one) | computer-assisted proof | days 36–45 |
| **Combination** | the above | the asteroid census as the main computational track, the Gateway proofs as the side track | both | all of the above |

**Caution on the Gateway target.** Existence of the 9:2 NRHO may already follow from Walawska–Wilczak's
Theorem 22. Day 36 settles this before any proof work, so the new part may be only the stability enclosure, or
nothing.

## C. Sources added for this report

S-ITN-27 to S-ITN-30 and S-NB-17 to S-NB-23 in `literature/sources.yaml`, with grades. Entries marked "from memory"
have not been opened and must be checked before they are relied on.
