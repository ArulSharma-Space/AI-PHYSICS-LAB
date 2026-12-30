# R02. Literature review: the five physics topics of this lab

Date: 2026-12-30. Register of every source with its grade: `literature/sources.yaml` (66 entries; IDs below).

**How to read this review.** A source marked *(opened)* was actually read, at least its abstract and the
parts cited, through an automated fetch-and-summary tool. *(located)* means we only saw a bibliographic
record (title, authors, venue, identifier). For those we describe at most what the title and the
well-known summary say, and we **do not** report their detailed claims. Statements in **bold** at the end of
each topic say where the field stands, as far as this review can support it. "Proved" in this review means
proved in the cited work, not re-checked by us, unless an experiment ID (E01 to E09) is given.

---

## 1. Interplanetary Transport Network (ITN) and the circular restricted three-body problem

**Model.** Two primaries on circular orbits, a massless third body, rotating frame. One integral, the Jacobi
constant C. The Hill's regions {2Ω ≥ C} decide where motion is possible. As C decreases, necks open at L1,
then L2, then L3, until the forbidden region is gone (Conley's five cases; reproduced in E03). Standard
references: Szebehely's book [S-ITN-18, located]; the four-volume Gómez-Jorba-Masdemont-Simó work
[S-ITN-19, located]; the Koon-Lo-Marsden-Ross book [S-ITN-04, located; free PDF].

**Local theory near L1 and L2 (1968-1969).** Conley [S-ITN-01, located] classified orbits passing near a
collinear point at energies slightly above its value into transit and non-transit orbits. McGehee
[S-ITN-02, located, second-hand] proved the existence of homoclinic orbits to the Lyapunov orbits. Together
these give the "tube" picture: the stable and unstable manifolds of a Lyapunov orbit are 2-dimensional
cylinders in the 3-dimensional energy surface. They separate transit orbits (inside) from non-transit
orbits (outside). We test the global form of this statement numerically in E07.

**Global theory and the name "ITN" (2000-2006).** Koon, Lo, Marsden and Ross [S-ITN-03, opened] computed
heteroclinic connections between L1 and L2 Lyapunov orbits in the Sun-Jupiter problem (μ = 0.0009537) by
intersecting tube cuts on Poincaré sections, and used symbolic dynamics to explain the resonance transitions
of Jupiter-family comets such as Oterma. Conventions in that paper: Ω includes μ(1-μ)/2, so their C equals
ours plus μ(1-μ); the heteroclinic figure uses C = 3.037 and the Oterma-like chain uses C = 3.03. Gómez et al.
[S-ITN-06, located] extended this to the spatial problem. Ross's popular article [S-ITN-05, located]
introduced the name "Interplanetary Transport Network". Todorović, Wu and Rosengren [S-ITN-11, located]
describe large-scale "arches of chaos" in the Solar System built from such manifolds.

**Rigorous results.**
- Llibre, Martínez and Simó (1985) [S-ITN-07, located]: transversality of the invariant manifolds of the L2
  Lyapunov family for small μ (perturbative; volume from memory).
- Wilczak and Zgliczyński [S-ITN-08, opened; S-ITN-09, located]: a **computer-assisted proof** in exactly
  KLMR's setting (μ = 0.0009537, C = 3.03) that heteroclinic connections between the L1 and L2 Lyapunov
  orbits exist in both directions, plus homoclinic orbits and symbolic dynamics on four symbols.
  Transversality is *not* proved there; they use covering relations.
- Capiński [S-ITN-10, opened]: a computer-assisted proof of a Lyapunov family at L2 and of a
  **transversal** intersection of its manifolds near the Oterma energy.
- Liu and Salomão (preprint, Nov 2026) [S-ITN-24, opened]: for small μ, finite energy foliations
  (pseudoholomorphic curves) up to slightly above the L2 energy, and infinitely many homoclinics to both
  Lyapunov orbits. Not yet refereed.

**Periodic orbits and missions.** Richardson [S-ITN-13, located] gave the third-order analytic halo
approximation, and Howell [S-ITN-12, located] the numerical halo families. Genesis used libration-point
design [S-ITN-17, located]. Belbruno and Miller [S-ITN-14, located] rescued Hiten with a weak-stability-
boundary lunar transfer. KLMR [S-ITN-15, located] explained such low-energy lunar transfers with
patched three-body tubes. Parker and Anderson's book [S-ITN-20, located] covers low-energy lunar design.
Near-rectilinear halo orbits (NRHOs) were studied in Zimovan's thesis [S-ITN-21, located]. Davis et al.
[S-ITN-26, opened] call the CR3BP NRHO with perilune radius about 3233 km the 9:2 synodic-resonant orbit,
the orbit class planned for NASA's lunar Gateway. We reproduce it in E05 and find that the dimensional
units matter: see R01, Section 5. Recent preprints map connections between libration-point centre
manifolds systematically [S-ITN-25, opened].

**Data.** NASA/JPL's Three-Body Periodic Orbits API [S-ITN-22, opened, used] serves families for seven
systems. It does **not** serve Sun-Jupiter, so our Sun-Jupiter work (E06, E07) is compared with papers,
not with JPL data. The API page gives no formula for its "stability" field. The index
ν = (|λmax| + 1/|λmax|)/2 reproduces it (E04).

**Where things stand.**
- **The planar tube picture is established mathematics. The key existence statements are proved, partly
  by computer-assisted proofs, at specific parameter values.**
- **The spatial problem, general parameters, and the global organisation of all connections are still
  mostly numerical.**
- **Mission practice relies on numerics plus ephemeris refinement, not on proofs.**

---

## 2. Arnold diffusion and the N-body problem

**Arnold diffusion.** Arnold (1964) [S-NB-01, located] built a nearly-integrable example where actions drift
by O(1) along chains of whiskered tori. Geometric mechanisms based on normally hyperbolic invariant manifolds
and scattering maps were developed by Delshams, de la Llave and Seara [S-NB-02, located]. Genericity results
are due to Bernard, Kaloshin and Zhang (arbitrary degrees of freedom, *Acta Math.* 2016) [S-NB-03, located]
and Kaloshin and Zhang (2.5 degrees of freedom, 2020) [S-NB-04, located].

**Celestial mechanics.** Capiński, Gidea and de la Llave [S-NB-05, opened] give a diffusion mechanism in the
planar *elliptic* restricted three-body problem (Sun-Jupiter mass ratio) and check its key conditions
numerically. They say explicitly that this is **not** a computer-assisted proof: round-off and truncation
errors are not bounded. Delshams, Kaloshin, de la Rosa and Seara [S-NB-06, located] prove a global
instability result for the restricted planar elliptic problem (*CMP* 2019) in a perturbative regime, as the
title indicates. We have not read which regime.

**Periodic orbits of the full problem.** The figure-eight choreography was found numerically by Moore
[S-NB-16, unverified citation] and proved to exist by Chenciner and Montgomery [S-NB-07, located]. We
reproduce it in E08. Large numerical catalogues followed: Šuvakov and Dmitrašinović [S-NB-10, located];
Li and Liao [S-NB-11, located].

**Singularities.** Non-collision singularities were proved for 5 bodies in space by Xia [S-NB-08, located
second-hand] and for 4 bodies in the plane by Xue [S-NB-09, located].

**Central configurations (Smale's 6th problem).** Finiteness for 4 bodies is due to Hampton and Moeckel
[S-NB-12, located]. For 5 bodies in the plane, Albouy and Kaloshin [S-NB-13, located] proved it for generic
masses (outside a codimension-2 set). Two very recent preprints claim the remaining cases:
- Tomar (Oct 2026) [S-NB-14, opened]: all positive masses, using exact computer algebra, interval
  arithmetic and a Lean proof of the main theorem. Which parts are actually inside Lean could not be read.
- A second related submission [S-NB-15, title only].

Both are **unrefereed**. Auditing the Lean artefact is in our roadmap.

**Where things stand.**
- **Arnold diffusion is proved generically in the abstract settings above.**
- **For actual celestial models the evidence is either perturbative-rigorous (small parameters) or
  numerical without error control.**
- **A computer-assisted proof of diffusion in the Sun-Jupiter elliptic problem at the real parameters is,
  as far as the sources we opened say, not available.**
- **The 5-body central-configuration question may have been closed in late 2026, pending refereeing.**

---

## 3. Energy conditions for warp-drive metrics

**The metric and its energy.** Alcubierre (1994) [S-WP-01, located] wrote the metric
ds² = -dt² + (dx - v f(r_s) dt)² + dy² + dz². The Eulerian energy density is
ρ = -(1/8π) v² (y²+z²)/(4 r_s²) f'(r_s)², which is negative wherever the wall has slope off the axis.
Pfenning and Ford [S-WP-02, opened] give this formula (their Eq. 8) and the total energy
E = -(1/12) v² ∫ r² f'² dr (Eq. 26). We re-derive both by hand and by computer algebra (E09,
`proofs/alcubierre_energy.md`).

**Which conditions fail.** Lobo and Visser [S-WP-05, located] discuss fundamental limitations.
Santiago, Schuster and Visser (*PRD* 105, 064038, 2022) [S-WP-09, opened] state that **generic warp drives
violate the null energy condition**, and hence also the weak, strong and dominant energy conditions. They
say earlier positive-energy claims checked only Eulerian observers. Schuster, Santiago and Visser
[S-WP-17, located] study the ADM mass of warp spacetimes. Curiel's primer [S-WP-14, located] is a general
reference on what each energy condition means. Barzegar, Buchert and Vigneron (preprint, Feb 2026)
[S-WP-21, opened] propose a classification (S-, R- and T-warp classes) with new no-go theorems, and argue
that several "physical warp drive" claims must be reassessed.

**Causality and stability.** Everett [S-WP-15, located] and Krasnikov [S-WP-16, located] discuss causal
problems of superluminal travel. Finazzi, Liberati and Barceló [S-WP-12, located] find semiclassical
instability of dynamical superluminal warp drives. Clough, Dietrich and Khan [S-WP-18, located] simulate
the gravitational waves from a collapsing warp bubble.

**Where things stand.** **For the classical Alcubierre and Natário metrics, energy-condition violation is a
theorem-level statement.** **For "generic" warp drives in the sense of SSV, NEC violation is a published
theorem (2022).** **Whether some non-generic construction evades it is exactly what Sections 4 and 5 are
about.**

---

## 4. Lowering the energy requirement

- Pfenning and Ford [S-WP-02, opened] combine quantum inequalities with the metric. They bound the wall
  thickness by about 10² v Planck lengths (Eq. 23), which makes |E| for a 100 m bubble about
  6.2×10⁶⁵ v grams, "roughly ten orders of magnitude greater than the total mass of the entire visible
  universe".
- Van Den Broeck [S-WP-03, located] reduced the requirement dramatically by a "pocket" geometry: small
  outside, large inside.
- Natário [S-WP-04, located] built a zero-expansion warp drive, showing that expansion and contraction of
  space are not essential.
- Bolívar, Vasilev and Abellán (preprint, Sept 2026) [S-WP-24, opened] state a **sharp lower bound** on the
  Lobo-Visser Eulerian negative-energy integral for divergence-free (Natário-type) shifts. In the thin wall
  it scales like v² R⁴/Δ³ with constant 1/4.
- Rodal (preprint, Dec 2025) [S-WP-20, opened] uses an irrotational shift with predominantly positive
  invariant energy density. The abstract is explicit that NEC/WEC are still violated: the violation is
  reduced in magnitude, not removed.
- White's NASA technical report [S-WP-19, located] is the source of popular "much less energy" claims. It is
  not a peer-reviewed paper, and we treat its numbers as **UNVERIFIED**.

Our own small contribution here is a check, not a discovery. For Alcubierre's tanh wall we compute
E = -v²[σR²/36 + (π²-6)/(432σ)] + (exponentially small). The piecewise-linear wall with Pfenning and Ford's
Δ ≈ 2/σ gives -v²σR²/24 at leading order. Same order of magnitude, different O(1) factor. Wall shape matters
at the factor-of-1.5 level (E09; `proofs/alcubierre_energy.md`).

**Where things stand.**
- **Energy can be reduced by large factors through geometry (Van Den Broeck) and is bounded below in
  specific classes (Bolívar et al., preprint).**
- **No source we opened claims a superluminal construction that satisfies the NEC and survives the 2022
  generic theorem.**

---

## 5. Positive-energy, sub-light ("physical") warp shells

- Lentz (2021) [S-WP-06, located] and Fell and Heisenberg (2021) [S-WP-08, located] are the best-known
  claims of positive-energy, even superluminal, solitons. These are the claims that the 2022 SSV paper
  answers. We did not open either paper, so we report no details.
- Bobrick and Martire (2021) [S-WP-07, located], "Introducing physical warp drives", is the starting point
  of the subluminal programme. We did not open it.
- Fuchs, Helmerich, Bobrick, Sellers, Melcher and Martire (*CQG* 41, 095013, 2024) [S-WP-10, opened]:
  a **subluminal, constant-velocity** solution, a regular matter shell plus an Alcubierre-like shift, for
  which all energy conditions are claimed to hold. The check is **numerical**, made with the Warp Factory
  toolkit [S-WP-11, located].
- A. T. Le (preprints, May and June 2026) [S-WP-22, S-WP-23, opened]:
  - For subluminal positive-energy shells, energy-condition failures concentrate at the source-vacuum
    boundary, and a 600-configuration scan found no admissible shell.
  - Accelerating a confined positive-energy shell requires radiating momentum (null dust). DEC-satisfying
    shells exist for compactness 2m/R < 24/25.
- Barzegar, Buchert and Vigneron [S-WP-21, opened] question how "warp-like" these solutions really are.

**Where things stand.**
- **The positive-energy subluminal shell of Fuchs et al. is a refereed numerical claim that has not, to our
  knowledge, been independently reproduced in an open, non-MATLAB code.**
- **Its boundary behaviour has since been questioned in preprints (Le 2026).**
- **The acceleration problem is open: a constant-velocity shell is not a drive.**

These three points define the warp part of our 90-day plan (weeks 9 to 12).

---

## What this review does *not* establish

- No paper marked *located* was read, so details attributed to them are limited to titles and widely known
  summaries.
- Volume or page numbers marked "from memory" in `sources.yaml` were not checked.
- We did not search for every 2025-2026 preprint. The preprints listed were found by targeted searches on
  2026-12-30.
- Nothing in this review is a new result.
