# Q3. Jacobi constant, zero-velocity surfaces and Hill's regions

**Status: KNOWN RESULT** (Hill 1878; Szebehely 1967, S-ITN-18; Conley 1968, S-ITN-01). The connectivity
statement is also checked numerically for the Earth–Moon system: `experiments/E10_problem_checks/summary.json`,
key `Q3` (EXPERIMENTALLY TESTED there, on a grid).

## Question (as posed, 2026-12-30)

In the Circular Restricted Three-Body Problem (CR3BP) in a synodic rotating frame, the Jacobi integral is
$C_{J}=2\Omega (x,y,z)-(\dot{x}^{2}+\dot{y}^{2}+\dot{z}^{2})$, where
$\Omega(x, y, z) = \frac{1}{2}(x^2 + y^2) + \frac{1-\mu}{r_1} + \frac{\mu}{r_2}$ is the effective
pseudo-potential.

1. Derive the equation for the Zero-Velocity Surfaces (Hill's regions) where the spacecraft's relative
   speed vanishes.
2. If the Jacobi constants at the collinear Lagrange points satisfy $C_{L_1} > C_{L_2} > C_{L_3}$,
   determine the allowed regions of motion for a spacecraft with $C_{L_2} < C_J < C_{L_1}$.

## Answer in brief

1. Zero-velocity surface: $x^2+y^2+\dfrac{2(1-\mu)}{r_1}+\dfrac{2\mu}{r_2} = C_J$. Motion is allowed
   exactly where $2\Omega \ge C_J$.
2. For $C_{L_2} < C_J < C_{L_1}$ the neck at $L_1$ is open and the neck at $L_2$ is closed. The region
   around the large primary and the region around the small primary form one connected allowed set. The
   exterior region is allowed but is a separate component, so a spacecraft inside can never leave.

## Solution

**Part 1.** Along any solution $C_J$ is constant (it is the Jacobi integral). Since
$v^2=\dot x^2+\dot y^2+\dot z^2\ge 0$, every point reached satisfies $2\Omega(x,y,z) = C_J + v^2 \ge C_J$.
Conversely, any point with $2\Omega \ge C_J$ is reached by some solution at that energy (take any
velocity of size $\sqrt{2\Omega - C_J}$). So the **Hill region** at level $C_J$ is
$\mathcal{H}(C_J) = \{(x,y,z): 2\Omega(x,y,z)\ge C_J\}$, the **forbidden region** is $2\Omega < C_J$, and
their common boundary, where $v=0$, is the **zero-velocity surface**

$$x^2+y^2+\frac{2(1-\mu)}{\sqrt{(x+\mu)^2+y^2+z^2}}+\frac{2\mu}{\sqrt{(x-1+\mu)^2+y^2+z^2}} = C_J .$$

**Part 2.** The topology of the superlevel sets $\{2\Omega\ge C\}$ can change only when $C$ passes a
critical value of $2\Omega$. The critical points of $\Omega$ are the five Lagrange points, with
$C_{L_1} > C_{L_2} > C_{L_3} > C_{L_4} = C_{L_5} = 3-\mu+\mu^2$ for $0<\mu<1/2$ (PHY-C01, PHY-C02). Near each
collinear point $\Omega$ is a saddle in the plane (one direction up, one down), so as $C$ drops below
$C_{L_i}$ a "neck" opens at $L_i$ joining two previously separate parts of the Hill region. Hence:

- $C_J > C_{L_1}$: three components. The realm around $m_1$, the realm around $m_2$, and the exterior
  realm are separate.
- $C_{L_2} < C_J < C_{L_1}$: the $L_1$ neck is open, so the $m_1$ and $m_2$ realms are joined. The $L_2$
  neck is closed, so the exterior realm is a separate component. **Two components.**
- $C_{L_3} < C_J < C_{L_2}$: the $L_2$ neck is open too, and everything is connected.

In three dimensions the zero-velocity "curves" are surfaces of revolution-like shape around the $x$-axis
near the necks, and the same components appear.

**Numerical check (Earth–Moon, $\mu = 0.012150585609624$, JPL value).** E10 evaluates $2\Omega$ on a
$2401\times2401$ grid of $[-1.6,1.6]^2$ (spacing 0.0013) and labels the connected components of the
allowed set. With $C_{L_1}=3.188341$, $C_{L_2}=3.172160$, $C_{L_3}=3.012147$:

| $C$ | components | Earth and Moon realms joined | exterior joined to Earth realm |
|---|---|---|---|
| $C_{L_1} + d/4 = 3.19239$ | 3 | no | no |
| $(C_{L_1}+C_{L_2})/2 = 3.18025$ | 2 | **yes** | **no** |
| $C_{L_2} - d/4 = 3.16812$ | 1 | yes | yes |

($d = C_{L_1}-C_{L_2}$.) This is a grid computation, not a proof, but it agrees with the theory in all three
cases.

**A caution about "can pass between them".** An open neck makes passage *possible*, not automatic. Only
the orbits inside the stable and unstable manifold tubes of the Lyapunov orbit in the neck pass through it
(Conley 1968; Q4; our E07 test, PHY-C11).

## The first answer (project chat, 2026-12-30): verdict

Correct.

## Sources

S-ITN-01 (Conley 1968), S-ITN-03 (Koon–Lo–Marsden–Ross 2000), S-ITN-18 (Szebehely 1967).
