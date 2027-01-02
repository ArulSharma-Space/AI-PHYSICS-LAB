# Q8. The Van Den Broeck "pocket" metric

**Status: KNOWN RESULT** (Van Den Broeck 1999). Our checks are in
`experiments/E10_problem_checks/summary.json` (key `Q8`) and `experiments/E11_warp_energy_bound/summary.json`
(key `vdb_region_IV`), where we recompute Van Den Broeck's own region-IV energy.

## Question (as posed, 2026-12-30)

Chris Van Den Broeck modified the Alcubierre metric by multiplying the spatial part by a conformal factor
$B^2(r_s)$: $ds^{2}=-dt^{2}+B^{2}(r_{s})\left[(dx-v_{s}(t)f(r_{s})dt)^{2}+dy^{2}+dz^{2}\right]$, where
$B(r_s) \gg 1$ inside the bubble and $B(r_s) = 1$ outside. Show conceptually and geometrically how choosing a
microscopic outer neck radius $R_{out} \sim 10^{-15}$ m while expanding the inner spatial volume via
$B \sim 10^{17}$ reduces the total negative energy requirement to a few solar masses while keeping the
interior large enough for a spacecraft.

## Answer in brief

The Alcubierre energy is set by the *outer* wall, $|E|\propto R_{out}^2/\Delta$. Van Den Broeck makes that wall
microscopic and then uses $B$ to make the inside large: proper lengths inside are $B$ times coordinate lengths.
With $B = 10^{17}$ and an inner coordinate radius of $10^{-15}$ m the pocket has a proper radius of 100 m. The
Alcubierre wall then costs $\sim10^{29}$ to $10^{30}$ kg instead of $\sim10^{63}$ kg, a reduction of about
$10^{34}$. The region where $B$ changes costs more, and Van Den Broeck's total is "a few solar masses", still
partly negative, still with Planck-scale walls.

## Solution

**Geometry.** Van Den Broeck (published version, CQG 16, 3973) uses four regions, with
$\tilde R<\tilde R+\tilde\Delta<R<R+\Delta$:

| region | range | $B$ | $f$ | what happens |
|---|---|---|---|---|
| I, the pocket | $r_s<\tilde R$ | $1+\alpha$ (large) | 1 | flat space, scaled up by $1+\alpha$; the ship is here |
| II, the $B$-wall | $\tilde R\le r_s<\tilde R+\tilde\Delta$ | falls from $1+\alpha$ to 1 | 1 | a static, conformally flat region |
| III | $\tilde R+\tilde\Delta\le r_s<R$ | 1 | 1 | flat space, moving with the bubble |
| IV, the Alcubierre wall | $R\le r_s<R+\Delta$ | 1 | falls from 1 to 0 | the usual warp wall |

- *Inner size.* The proper radius of the pocket is $\int_0^{\tilde R}B\,dr=(1+\alpha)\tilde R$. With
  $\alpha\approx10^{17}$ and $\tilde R = 10^{-15}$ m this is 100 m. E10 reproduces this.
- *Outer size.* Seen from outside, the bubble is a sphere of coordinate (and proper) radius about
  $R \sim 10^{-15}$ m, the size of a proton. It is a "bottle" with a microscopic neck and a large room inside.

**Energy of region IV** (the Alcubierre wall). Here $B=1$, so Q5 and Q7 apply unchanged: $|E_{IV}|\approx
\frac{v^2}{12}\frac{c^2}{G}\frac{R^2}{\Delta}$. Van Den Broeck takes $R = 3\times10^{-15}$ m and the
quantum-inequality wall $\Delta\approx10^2\ell_P$:

| case | $\lvert E_{IV}\rvert/c^2$ |
|---|---|
| question's formula (no 1/12), $R_{out}=10^{-15}$ m, $\Delta=10^{-33}$ m | $1.35\times10^{30}$ kg $=0.68\,M_\odot$ |
| with the exact 1/12, same inputs | $1.12\times10^{29}$ kg $=0.056\,M_\odot$ |
| **Van Den Broeck's inputs, $R = 3\times10^{-15}$ m, $\Delta = 10^2\ell_P$, 1/12** (E11) | **$6.25\times10^{29}$ kg $= 0.31\,M_\odot$** |
| Van Den Broeck's stated value (as read from the published paper) | $\approx 6.3\times10^{29}\,v_s$ kg |

Compared with Q7 ($R = 100$ m), the factor $R^2$ drops by $(100/10^{-15})^2 = 10^{34}$.

**Energy of region II** (the $B$-wall). With $f=1$ the shift is constant there, so in co-moving coordinates
the metric is static, $-dt^2+B^2\,\delta_{ij}dx^idx^j$. Its energy density is $\rho = {}^{(3)}\!R/(16\pi)$ with,
for a conformally flat 3-metric,

$${}^{(3)}\!R = \frac{2|\nabla B|^2}{B^4}-\frac{4\nabla^2B}{B^3}.$$

This has both signs inside the $B$-wall (E11 checks the formula symbolically). For his particular profile of
$B$, Van Den Broeck finds a positive part of about $+4.9\times10^{30}$ kg and a negative part of about
$-1.4\times10^{30}$ kg (as read from the published paper; we have not recomputed these, because they depend on
his profile of $B$). Together with region IV, that is where "a few solar masses" comes from.

**What a referee would add.**

1. The energy is still partly negative and of stellar size, and region IV still needs a Planck-scale wall, so
   the quantum-inequality problem of Q6 is untouched.
2. The neck is about $10^{-15}$ m across, so nothing macroscopic could get in or out.
3. For superluminal motion the bubble develops horizons, and semiclassical effects make it unstable (Finazzi,
   Liberati and Barceló 2009, S-WP-12).
4. The first arXiv version of the paper claimed a far smaller total with a much larger $\alpha$; the published
   version has $\alpha = 10^{17}$ and "a few solar masses". Quote the published version.

## The first answer (project chat, 2026-12-30): verdict

The picture (bottle with a small neck) and the $10^{34}$ reduction are right. Two corrections (errata E-08):
"$10^{30}$ kg, about half a solar mass" is $0.68\,M_\odot$ with the question's formula, and Van Den Broeck's own
region-IV value is $0.31\,M_\odot$. The answer also left out the positive energy in region II, which is the
largest term.

## Sources

S-WP-03 (Van Den Broeck 1999, published version opened), S-WP-02, S-WP-12.
