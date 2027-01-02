# Q6. Quantum inequalities and the thickness of a warp-bubble wall

**Status: KNOWN RESULT** (Ford–Roman 1997; Pfenning–Ford 1997). The order-of-magnitude estimate below is
ours; the numbers are in `experiments/E10_problem_checks/summary.json`, key `Q6`.

## Question (as posed, 2026-12-30)

Even if localized negative energy densities are permitted by quantum field theory (e.g., the Casimir effect),
they are constrained by Ford–Roman quantum inequalities of the form
$\int \rho (\tau )g(\tau )d\tau \ge -\frac{C\hbar }{c^{3}\tau _{0}^{4}}$, where $\tau_0$ is the characteristic
sampling timescale of the negative energy pulse and $C$ is a dimensionless constant of order $10^{-2}$.
Estimate the maximum allowable wall thickness $\Delta r \sim c\tau_0$ of a superluminal warp bubble if the
required negative energy density scales as $\rho \sim -\frac{c^4}{G(\Delta r)^2}$.

## Answer in brief

$\Delta r \lesssim \sqrt{C}\,\ell_P \approx 0.1\,\ell_P \approx 1.6\times10^{-36}$ m, where
$\ell_P = \sqrt{\hbar G/c^3} = 1.616\times10^{-35}$ m. If one keeps the factor $1/(32\pi)$ that the Alcubierre
metric actually puts in front of $c^4/(G\Delta r^2)$, the estimate becomes $\Delta r\lesssim\sqrt{3/\pi}\,\ell_P
\approx 0.98\,\ell_P$. Pfenning and Ford's careful version of this argument gives $\Delta r\lesssim 10^2\,\ell_P$.
All three say the same thing physically: the wall must be about a Planck length thick, where classical
general relativity is no longer trustworthy.

## Solution

Take the sampling time equal to the light-crossing time of the wall, $\tau_0 = \Delta r/c$, so that
$c^3\tau_0^4 = \Delta r^4/c$ and the quantum inequality allows at most

$$|\rho| \lesssim \frac{C\hbar c}{\Delta r^4}$$

(for a negative energy density that stays roughly constant over the sampling time, the weighted average of
$\rho$ is $\rho$ itself). The metric needs $|\rho| \sim c^4/(G\Delta r^2)$. Requiring "needed $\le$ allowed":

$$\frac{c^4}{G\,\Delta r^2}\le\frac{C\hbar c}{\Delta r^4}\quad\Longrightarrow\quad \Delta r^2\le C\,\frac{\hbar G}{c^3} = C\,\ell_P^2\quad\Longrightarrow\quad \Delta r\le\sqrt C\,\ell_P .$$

| input or result | value |
|---|---|
| Planck length $\ell_P$ (CODATA 2018) | $1.61626\times10^{-35}$ m |
| Ford–Roman constant for a massless scalar field, $C = 3/(32\pi^2)$ | 0.0094989 (Ford–Roman 1997, Eq. 1) |
| $\sqrt C$ | 0.09746 |
| **$\Delta r_{\max}$ as posed, $\sqrt C\,\ell_P$** | **$1.575\times10^{-36}$ m** |
| with the Alcubierre prefactor, $\sqrt{32\pi C}\,\ell_P=\sqrt{3/\pi}\,\ell_P$ | $1.579\times10^{-35}$ m |
| Pfenning–Ford, $\Delta \lesssim 10^2\,v\,\ell_P$ (their Eq. 23) | $1.6\times10^{-33}$ m for $v = c$ |

**Where the prefactor comes from.** For the Alcubierre metric (Q5), $\rho = -\frac{v^2}{32\pi}(f_y^2+f_z^2)$ in
units $G=c=1$. In a wall of thickness $\Delta r$ the gradient of $f$ is about $1/\Delta r$, so
$\rho\sim -c^4/(32\pi G\,\Delta r^2)$ for $v=c$. Using this in the inequality gives
$\Delta r^2\le 32\pi C\,\ell_P^2 = (3/\pi)\,\ell_P^2$. The 100-fold larger bound of Pfenning and Ford comes
from their more careful choice of observer and sampling time. The conclusion does not depend on these
factors.

**Caveats a referee would raise.**

1. The quantum inequality is proved in flat spacetime. In curved spacetime it is expected to hold only when
   the sampling time is short compared with the local radii of curvature. In the wall the curvature radius is
   itself about $\Delta r$, so taking $\tau_0 = \Delta r/c$ sits at the edge of validity. Pfenning and Ford
   discuss this and choose the sampling time accordingly.
2. The constant $C$ depends on the quantum field (the value above is for a massless scalar field) and on the
   sampling function $g$.
3. The estimate limits the *wall*, not the bubble's radius. A thin wall makes the total energy
   $\propto R^2/\Delta$ enormous (Q7), which is the real problem.

## The first answer (project chat, 2026-12-30): verdict

The derivation and the number $\approx 10^{-36}$ m are right. It said this "matches Pfenning and Ford
(1997), who found $\Delta r \lesssim 10^2\ell_P$". That is true only in the sense "Planck scale": the two
numbers differ by a factor of about 1000 (errata E-07).

## Sources

S-WP-02 (Pfenning–Ford 1997), S-WP-28 (Ford–Roman 1997, the flat-spacetime quantum inequality), S-WP-13
(Ford–Roman 1996, the same idea for wormholes).
