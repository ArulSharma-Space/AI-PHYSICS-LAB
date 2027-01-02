# Errata: the first answers to Q1–Q10

On 2026-12-30 the maintainer posed ten questions (Q1–Q10) in the project chat, and an AI assistant (Claude)
answered them there within minutes. This file records an independent check of those first answers, done
afterwards in this lab. The first answers themselves are not reproduced here; each problem file quotes the
claims it corrects. The corrected solutions are `Q01_…md` to `Q10_…md` in this folder.

Labels follow the lab's standing rules: **INCORRECT** (a wrong statement or an invalid step), **UNVERIFIED**
(no source found), **misattribution** (a correct statement credited to the wrong work).

| id | question | label | the claim | the correction |
|---|---|---|---|---|
| E-01 | Q9 | INCORRECT (reasoning) | "Matter obeying the NEC has a timelike total ADM 4-momentum (positive-mass theorem)." | The positive energy theorem (Schoen–Yau 1979, Witten 1981) assumes the *dominant* energy condition. The NEC allows $\rho<0$, so the step is unsupported. |
| E-02 | Q9 | INCORRECT (reasoning) | "For $v\ge c$ the shell's matter would have a spacelike 4-velocity, and for any such stress-energy some null $k$ gives $T_{kk}<0$." | Type I matter always has a timelike rest frame, and the NEC is $\rho+p_i\ge0$; "superluminal matter" is not a property of $T_{\mu\nu}$. The valid arguments are Olum 1998, Visser–Bassett–Liberati 2000 and Gao–Wald 2000 (Q9, Part 2). Bobrick and Martire themselves say a general proof is still missing. |
| E-03 | Q9 | misattribution | Bobrick and Martire "add a shift that is constant in the flat interior and changes only inside the matter shell". | Their spherically symmetric positive-energy drive (Sec. 3.1, Eq. 5) has a diagonal metric and no shift; the lapse does the work. The shell with a shift is Fuchs et al. 2024. |
| E-04 | Q10 | INCORRECT | "Imposing the hyperbolic equation on φ is what lets the Hessian keep σ₂ ≥ 0 across the soliton." | $2\sigma_2(D^2\phi)$ is a total divergence, so $\int\rho=0$ for any decaying gradient shift, and $\rho\ge0$ everywhere forces $\rho\equiv0$ (Santiago–Schuster–Visser 2022, Eq. 7.14; checked in E10). |
| E-05 | Q10 | misattribution | Fell and Heisenberg (2021) showed that boosted observers see negative energy in Lentz's solution. | Not verified; Fell and Heisenberg proposed their own drive. NEC violation for this class: Santiago–Schuster–Visser 2022. Negative Eulerian energy in Lentz's own solution: Celmaster–Rubin 2025. |
| E-06 | Q10 | UNVERIFIED | Lentz's total energy is "about $10^{-1}$ solar masses or more". | No source found. Celmaster–Rubin 2025 report that the total diverges for Lentz's potential. |
| E-07 | Q6 | imprecise | The estimate $\Delta r\approx0.1\,\ell_P$ "matches Pfenning and Ford, who found $\Delta r\lesssim10^2\ell_P$". | They agree only as "Planck scale": the numbers differ by about $10^3$. With the Alcubierre prefactor $1/(32\pi)$ the estimate is $\sqrt{3/\pi}\,\ell_P\approx0.98\,\ell_P$. |
| E-08 | Q8 | imprecise, incomplete | Region IV costs "$10^{30}$ kg, about half a solar mass"; total "a few solar masses". | With the question's formula it is $1.35\times10^{30}$ kg $=0.68\,M_\odot$. Van Den Broeck's own region-IV value is $6.3\times10^{29}$ kg $=0.31\,M_\odot$ (E11 reproduces it). The largest term, the positive energy of region II ($\approx+4.9\times10^{30}$ kg), was left out. |
| E-09 | Q4 | imprecise | The pair of monodromy eigenvalues on the unit circle "gives the family of halo and Lissajous orbits". | Lissajous orbits are quasi-periodic motions in those centre directions, but the halo family *bifurcates* where that pair reaches $+1$. In the spatial problem the transit separatrices are the manifolds of the whole centre manifold (Gómez et al. 2004), not of one orbit. |
| E-10 | Q1 | overstatement | "This is why the planar circular restricted three-body problem is confined." | Confinement holds where KAM tori exist: near-integrable regimes, small $\mu$, between tori. It is not a global property of the planar problem. |

## Checked and confirmed

- **Q2:** the numbers ($T/T_0\approx24$, drift bound $\approx0.32$) and both referee caveats (quasi-convex
  exponents; the degeneracy of the Kepler problem). Checked in E10.
- **Q3:** the Hill-region inequality and the connectivity of the realms for $C_{L_2}<C<C_{L_1}$, checked by
  counting connected components on a grid in E10.
- **Q5:** the 3+1 derivation of the Alcubierre energy density, and the NEC argument through
  $3\rho+\operatorname{tr}S$. The step the answer left unproved, that $3\rho+\operatorname{tr}S<0$ somewhere in the
  wall, holds at 471 of 600 sampled wall points for the tanh profile (E10).
- **Q7:** $1.35\times10^{64}$ kg and about $10^{11}$ observable universes with the formula as posed.
- **Q4, Q6, Q8, Q9, Q10:** apart from the rows above, the derivations are correct.

## How this was checked

Each correction is supported by a computation in `scripts/e10_problem_checks.py` (run
`python3 -I scripts/e10_problem_checks.py`, about 16 s) or by a source listed in `literature/sources.yaml` with
its grade (OPENED, LOCATED or UNVERIFIED). A reviewer who finds an error in this file is asked to open an issue
using the "Correction" template.
