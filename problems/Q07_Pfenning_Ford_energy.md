# Q7. How much negative energy does an Alcubierre bubble need?

**Status: KNOWN RESULT** (Pfenning–Ford 1997). The arithmetic is checked in
`experiments/E10_problem_checks/summary.json`, key `Q7`. The last section connects this to our
**POTENTIALLY NEW** theorem T01 (`papers/T01_alcubierre_energy_bound/`), which shows the estimate cannot be
beaten by reshaping the bubble.

## Question (as posed, 2026-12-30)

For a standard Alcubierre bubble of macroscopic radius $R$ and wall thickness $\Delta$, the total negative
energy required scales approximately as $E \approx -\frac{c^4}{G} v_s^2 \frac{R^2}{\Delta}$.

1. Calculate the order-of-magnitude total negative mass-energy $|E|/c^2$ (in kilograms) required for a bubble
   with $R = 100$ m, $v_s = c$, and a microscopic wall thickness $\Delta = 10^{-33}$ m (near the Planck scale).
2. Compare this value to the total mass of the observable universe ($\sim 10^{53}$ kg).

## Answer in brief

1. $|E|/c^2 \approx 1.3\times10^{64}$ kg with the formula as posed. Pfenning and Ford's exact prefactor is
   $1/12$, which gives $1.1\times10^{63}$ kg.
2. That is about $10^{10}$ to $10^{11}$ times the mass of the observable universe, all of it negative.

## Solution

**Units.** For $E$ to come out in joules, $v_s$ in the formula must mean $v_s/c$. So for $v_s=c$ that factor is
1, and

$$\frac{|E|}{c^2} = \frac{c^2}{G}\,\frac{R^2}{\Delta}.$$

**Numbers** (CODATA 2018: $c^2/G = 1.346591\times10^{27}$ kg/m):

| case | $\lvert E\rvert/c^2$ | in units of $10^{53}$ kg |
|---|---|---|
| formula as posed, $R=100$ m, $\Delta = 10^{-33}$ m | $1.347\times10^{64}$ kg | $1.35\times10^{11}$ |
| Pfenning–Ford exact, $\frac{1}{12}\frac{c^2}{G}\left(\frac{R^2}{\Delta}+\frac{\Delta}{12}\right)$, same $R,\Delta$ | $1.122\times10^{63}$ kg | $1.12\times10^{10}$ |
| Pfenning–Ford exact with their quantum-inequality wall, $\Delta = 10^2\,\ell_P$ | $6.94\times10^{62}$ kg | $6.9\times10^{9}$ |
| Pfenning–Ford's own figure (their Eq. 29) | $6.2\times10^{62}$ kg ("$6.2\times10^{65}$ g") | $6\times10^{9}$ |

Pfenning and Ford write that this is "roughly ten orders of magnitude greater than the total mass of the
entire visible universe" (S-WP-02). Our third row differs from their figure by about 10%, which is within the
rounding of $\Delta\approx10^2\ell_P$.

**Where the formula comes from** (Q5 and `proofs/alcubierre_energy.md`). For a spherical shape function,
$E=\int\rho\,d^3x = -\frac{v^2}{12}\int_0^\infty f'(r)^2r^2\,dr$. For a wall in which $f$ falls linearly from 1
to 0 between $R-\Delta/2$ and $R+\Delta/2$, this is exactly $-\frac{v^2}{12}\left(\frac{R^2}{\Delta}+\frac{\Delta}{12}\right)$
(Pfenning–Ford Eq. 28). The factor $R^2/\Delta$ is the killer: quantum inequalities force $\Delta$ to be tiny
(Q6), and the energy grows like $1/\Delta$.

## Can a cleverer bubble shape do better? (link to theorem T01)

Pfenning and Ford used one particular profile. Bobrick and Martire (2021, Appendix A.3) found the best
*spherically symmetric* profile. In `papers/T01_alcubierre_energy_bound/` we prove a bound for **every** shape
function, round or not, in the Alcubierre class (shift along the direction of motion):

> If the passenger region contains a ball of radius $R_1$ and the warp field vanishes outside the concentric
> ball of radius $R_2$, then $|E| > \frac{v^2}{6}\,\frac{R_1^3}{R_2^2-R_1^2}$, and the best possible value is
> $\frac{v^2}{8}J(R_1,R_2)$ with an explicit integral $J$.

For a thin wall, $R_2 = R_1+\Delta$ with $\Delta\ll R_1$, the bound is
$\frac{v^2}{12}\frac{R_1^2}{\Delta}\left(1+O(\Delta/R_1)\right)$, which is Pfenning and Ford's number. So no
reshaping of the bubble between the same two spheres lowers the $10^{62}$ kg figure by more than a factor
$1+O(\Delta/R)$, about $1 + 10^{-35}$ here. Label: **POTENTIALLY NEW, pending expert review**; see the packet
for the literature search.

## The first answer (project chat, 2026-12-30): verdict

Correct ($1.35\times10^{64}$ kg, about $10^{11}$ universes). It rightly pointed out the units issue. It did not
mention the exact $1/12$ prefactor, which lowers the number by a factor of 12 without changing the conclusion.

## Sources

S-WP-02 (Pfenning–Ford 1997), S-WP-07 (Bobrick–Martire 2021), S-WP-05 (Lobo–Visser 2004).
