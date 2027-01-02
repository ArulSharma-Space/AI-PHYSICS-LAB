# Q4. Monodromy eigenvalues, manifold tubes and heteroclinic capture

**Status: KNOWN RESULT** (Conley 1968; McGehee 1969; Koon–Lo–Marsden–Ross 2000; Gómez et al. 2004).
The eigenvalue structure is checked on a Sun–Earth $L_1$ Lyapunov orbit in
`experiments/E10_problem_checks/summary.json`, key `Q4`. The heteroclinic part is the subject of our
experiments E06, E06b and E07 (PHY-C11, C12, C13).

## Question (as posed, 2026-12-30)

A spacecraft is placed on an unstable Lyapunov periodic orbit around the Sun–Earth $L_{1}$ point.

1. Describe how the eigenvalues of the monodromy matrix $M$ (the state transition matrix integrated over
   one orbital period $T$) determine the existence of stable ($W^{s}$) and unstable ($W^{u}$) manifold
   tubes.
2. Explain how a heteroclinic connection between the unstable manifold of an $L_{2}$ orbit and the stable
   manifold of an $L_{1}$ orbit enables zero-$\Delta v$ (or near-zero-$\Delta v$) ballistic capture around
   a planet.

## Answer in brief

1. $M$ is symplectic, so its eigenvalues come in pairs $\lambda, 1/\lambda$, and $1$ is a double
   eigenvalue. For a Lyapunov orbit near $L_1$ the in-plane pair is real, $\lambda_u>1>\lambda_s=1/\lambda_u$:
   the orbit is hyperbolic inside its energy level. The stable manifold theorem then gives two-dimensional
   invariant cylinders $W^s$ and $W^u$ ("tubes") tangent to the eigendirections. In the planar problem they
   are separatrices of the three-dimensional energy surface.
2. If $W^u$ of an $L_2$ orbit and $W^s$ of an $L_1$ orbit at the same energy intersect in the planet's
   realm, the intersection is an orbit that moves from the $L_2$ orbit to the $L_1$ orbit with no burn.
   Orbits just inside both tubes pass through the planet region the same way, in finite time. The Jacobi
   constant does not change along them, so entering the planet region costs no $\Delta v$. Making the
   capture permanent needs a small burn, or an outside perturbation, that moves the energy out of the
   range where the necks are open.

## Solution

**Part 1.** Write the state in canonical coordinates $(q,p)$ with $p_x = \dot x - y$, $p_y = \dot y + x$,
$p_z=\dot z$. The flow of a Hamiltonian system is symplectic, so $M^{\mathsf T} J M = J$. Hence
$\det(M-\lambda I)=0$ implies $\det(M-\lambda^{-1}I)=0$: the characteristic polynomial is reciprocal. For a
periodic orbit of an autonomous system, $\lambda = 1$ has algebraic multiplicity at least 2. One
eigenvector is the flow direction $f(x_0)$, since $M f(x_0) = f(x_0)$. The second direction corresponds to
changing the energy.

- **Planar problem (4 dimensions).** The spectrum is $\{1, 1, \lambda, 1/\lambda\}$. For small Lyapunov
  orbits around $L_1$ or $L_2$, $\lambda \approx e^{\lambda_0 T}$, where $\pm\lambda_0$ is the real
  eigenvalue pair of the linearisation at the Lagrange point. So $\lambda$ is real and large.
- **Spatial problem (6 dimensions).** A third pair appears, the vertical one. For small Lyapunov orbits
  it lies on the unit circle, $e^{\pm i\vartheta}$, because the vertical frequency differs from the
  in-plane one.

*Numerical check (E10, JPL Sun–Earth value $\mu = 3.0542\times10^{-6}$, Lyapunov orbit with $x_0=0.989871$,
$T = 3.0116$):*

| quantity | value |
|---|---|
| $\lambda_u$ | 2051.05, compared with the linear estimate $e^{\lambda_0 T} = 2054.05$ |
| $\lvert\lambda_u\rvert\,\lvert\lambda_s\rvert$ | 1.00000000006 |
| the two eigenvalues nearest 1 | $1 \pm 6\times10^{-8} i$ (a double eigenvalue splits like the square root of the rounding error) |
| vertical pair | $0.97720 \pm 0.21233\,i$, modulus 1 |
| symplecticity, $\max\lvert M_p^{\mathsf T}JM_p - J\rvert$ | $3.6\times10^{-10}$ |

*From eigenvalues to tubes.* Let $v_u(x_0)$ be the eigenvector for $\lambda_u$, transported along the
orbit by $v_u(\varphi_t x_0) \propto D\varphi_t(x_0)v_u(x_0)$. The stable manifold theorem for hyperbolic
periodic orbits gives a local unstable manifold tangent to the bundle $\{x + s\,v_u(x)\}$. This is a
two-dimensional cylinder $S^1\times(-\epsilon,\epsilon)$, and the same holds for $W^s$. Globally, $W^u$ is
the union of forward orbits of the points $x \pm d\,v_u(x)$, with $d$ small (in practice $10^{-6}$ to
$10^{-8}$ in normalised units), and $W^s$ is obtained the same way backwards. Each has two branches, one
on each side of the orbit.

*Why tubes matter (planar case).* Inside a fixed energy level (dimension 3), the two-dimensional tubes
have codimension 1. Conley (1968, small $\mu$) and McGehee (1969) proved that in the neck region the orbits
inside the tubes are exactly the ones that pass through the neck ("transit orbits"). The orbits outside
bounce back ("non-transit orbits"). Koon, Lo, Marsden and Ross (2000) used this globally. Our E07
experiment confirmed the criterion on 2000 random Sun–Jupiter states (PHY-C11).

*Spatial case.* The tubes of a single Lyapunov orbit are two-dimensional inside a five-dimensional energy
level, so they separate nothing. The objects that separate transit from non-transit orbits are the stable
and unstable manifolds of the whole centre manifold of $L_1$ (a three-sphere at fixed energy, containing
the Lyapunov, halo and Lissajous orbits). These are four-dimensional "spherinders" $S^3\times\mathbb{R}$
(Gómez et al. 2004, S-ITN-06). As one moves along the planar Lyapunov family, the vertical pair travels
around the unit circle. Where it reaches $+1$, the halo family bifurcates (Howell 1984; our E05 locates this
bifurcation to $10^{-6}$ in $C$, PHY-C09).

**Part 2.** Take $C$ slightly below $C_{L_2}$, so both necks of the planet's realm are open (Q3). Let
$\gamma_1$ and $\gamma_2$ be the Lyapunov orbits in the $L_1$ and $L_2$ necks at this energy. Use the
Poincaré section $U_3 = \{x = 1-\mu,\ y>0\}$ through the planet (the notation of Koon–Lo–Marsden–Ross).
On it, the first crossings of the branch of $W^u(\gamma_2)$ that enters the planet's realm, and of the
branch of $W^s(\gamma_1)$ that leaves it, are closed curves $\Gamma^u$ and $\Gamma^s$ in the $(y,\dot y)$
plane ($\dot x$ is fixed by $C$).

- A point of $\Gamma^u\cap\Gamma^s$ lies on a **heteroclinic orbit**: as $t\to-\infty$ it approaches
  $\gamma_2$, and as $t\to+\infty$ it approaches $\gamma_1$. Our E06b experiment follows one such orbit at
  KLMR's energy. It crosses $x=1-\mu$ three times, and its $U_3$ crossing is KLMR's $(2,2)$ point at
  $y = 0.042237$ (PHY-C13, PHY-X06).
- A point inside both curves lies on a **transit orbit**. It comes in from the exterior through the $L_2$
  neck, passes through the planet's realm, and leaves through the $L_1$ neck, all in finite time.

**Ballistic capture.** An orbit that arrives inside the stable tube of $\gamma_2$, on the exterior side,
passes through the $L_2$ neck into the planet's realm. It needs no burn, because its Jacobi constant is
already right. It stays in the planet's realm, possibly for many revolutions, until it lands inside an
unstable tube and exits. That is **temporary capture at zero $\Delta v$**. The heteroclinic orbits are the
limiting case, and they take infinite time. Within the circular restricted problem the Jacobi constant is
exactly conserved, so a permanent capture needs a burn. A braking burn at periapsis lowers the speed and
raises $C$ above $C_{L_1}$, which closes both necks. In the real Sun–Earth–Moon system, the Sun's pull can
change the Earth–Moon Jacobi constant without a burn. This is the mechanism behind the ballistic lunar
capture of *Hiten* (Belbruno and Miller 1993, S-ITN-14) and the low-energy transfers of *GRAIL*. *Genesis*
used Sun–Earth $L_1$ halo manifolds and returned through the $L_2$ region (Howell, Barden and Lo 1997,
S-ITN-17; Parker and Anderson 2014, S-ITN-20). Chaining such connections across many three-body systems is
the Interplanetary Transport Network (Ross 2006, S-ITN-05).

"Zero $\Delta v$" means zero for the ideal transfer in the model. Real missions fly nearby transit orbits,
in finite time, and add small correction burns.

## The first answer (project chat, 2026-12-30): verdict

Correct, with one imprecision (`ERRATA_FIRST_ANSWERS.md`, E-09). It said the vertical pair on the unit
circle "gives the family of halo and Lissajous orbits". Lissajous orbits come from the centre directions,
but the halo family *bifurcates* where the vertical pair reaches $+1$. The remark that heteroclinic orbits
take infinite time is right.

## Sources

S-ITN-01, S-ITN-02, S-ITN-03, S-ITN-05, S-ITN-06, S-ITN-12, S-ITN-14, S-ITN-17, S-ITN-20.
