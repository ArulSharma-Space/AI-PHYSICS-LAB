# Q5. The Alcubierre metric: Eulerian energy density and energy conditions

**Status: KNOWN RESULT** (Alcubierre 1994; Pfenning–Ford 1997; general NEC violation: Santiago–Schuster–Visser
2022). The formula is **PROVED** here by computer algebra twice over (E09, claims PHY-C16 and PHY-C17). The
NEC part is checked numerically in E09 (PHY-C18) and in `experiments/E10_problem_checks/summary.json`,
key `Q5`.

## Question (as posed, 2026-12-30)

The Alcubierre warp drive line element is
$ds^{2}=-dt^{2}+\left(dx-v_{s}(t)f(r_{s})dt\right)^{2}+dy^{2}+dz^{2}$, where $v_s(t) = dx_s/dt$ is the bubble
velocity, $r_s = \sqrt{(x - x_s(t))^2 + y^2 + z^2}$, and $f(r_s)$ is a smooth top-hat shaping function
($f(0)=1$, $f(\infty)=0$).

1. Using the Einstein Field Equations $G_{\mu\nu} = 8\pi T_{\mu\nu}$ (in units $G=c=1$), show that the
   energy density measured by an Eulerian observer with 4-velocity $u^\mu = (1, v_s f, 0, 0)$ is
   $\rho =T_{\mu \nu }u^{\mu }u^{\nu }=-\frac{1}{8\pi }\frac{v_{s}^{2}(y^{2}+z^{2})}{4r_{s}^{2}}\left(\frac{df}{dr_{s}}\right)^{2}$.
2. Explain why this result directly violates both the Weak Energy Condition (WEC) and the Null Energy
   Condition (NEC).

## Answer in brief

1. In the 3+1 form the lapse is 1, the slices are flat and the shift is $\beta^x=-v_sf$. The Hamiltonian
   constraint then gives $16\pi\rho = K^2-K_{ij}K^{ij} = -\tfrac{1}{2}v_s^2(f_y^2+f_z^2)$, which is
   Alcubierre's formula by the chain rule.
2. WEC: the Eulerian observer is timelike and measures $\rho<0$ in the whole wall (off the axis). NEC: a
   negative $\rho$ alone does not prove it, but at many points of the wall $3\rho+\operatorname{tr}S<0$,
   which forces $T_{\mu\nu}k^\mu k^\nu<0$ for some null $k$. That every metric of this class violates the
   NEC is a theorem (Santiago–Schuster–Visser 2022).

## Solution

**Part 1 (3+1 route).** Compare with $ds^2=-\alpha^2dt^2+\gamma_{ij}(dx^i+\beta^idt)(dx^j+\beta^jdt)$:
$\alpha = 1$, $\gamma_{ij}=\delta_{ij}$, $\beta = (-v_sF, 0, 0)$, where $F(t,x,y,z) = f(r_s)$. The unit normal
to the slices $t=\text{const}$ is $n^\mu = (1/\alpha, -\beta^i/\alpha) = (1, v_sF, 0, 0)$. This is the
question's $u^\mu$, and one checks $g_{\mu\nu}n^\mu n^\nu=-1$. The extrinsic curvature of the flat slices
is $K_{ij} = \tfrac12(\partial_i\beta_j+\partial_j\beta_i)$ (up to an overall sign convention, which does not
matter below). The nonzero components are

$$K_{xx} = -v_s F_x,\qquad K_{xy}=K_{yx} = -\tfrac12 v_s F_y,\qquad K_{xz}=K_{zx}=-\tfrac12 v_s F_z .$$

The $nn$ component of the Einstein equations is the Hamiltonian constraint,
$16\pi\rho = {}^{(3)}\!R + K^2-K_{ij}K^{ij}$. The slices are flat, so ${}^{(3)}\!R=0$. With $K = K_{xx}$,

$$K^2-K_{ij}K^{ij} = K_{xx}^2 - \left(K_{xx}^2+2K_{xy}^2+2K_{xz}^2\right) = -\tfrac12 v_s^2\left(F_y^2+F_z^2\right).$$

So, **for any profile $F$**, $\rho = -\dfrac{v_s^2}{32\pi}\left(F_y^2+F_z^2\right)$. For $F = f(r_s)$,
$F_y = f'(r_s)\,y/r_s$ and $F_z = f'(r_s)\,z/r_s$, which gives Alcubierre's formula

$$\rho = -\frac{1}{8\pi}\,\frac{v_s^2\,(y^2+z^2)}{4 r_s^2}\,f'(r_s)^2 .$$

**Part 1 (direct route).** E09 computes the full Einstein tensor of the metric with $F$ an arbitrary
function (Christoffel symbols, Riemann, Ricci, $G_{ab}$) and checks by exact expansion that
$G_{ab}n^an^b = -\tfrac14 v_s^2(F_y^2+F_z^2)$. The two routes agree, and the chain-rule step to Alcubierre's
form is also checked symbolically (PHY-C16, PHY-C17; `proofs/alcubierre_energy.md`).

**Part 2, WEC.** The WEC requires $T_{\mu\nu}t^\mu t^\nu\ge0$ for every timelike $t$. Take $t=n$. Then
$\rho<0$ at every point with $f'(r_s)\neq0$ and $y^2+z^2>0$, which is the whole bubble wall except the
$x$-axis. So the WEC fails.

**Part 2, NEC.** The NEC requires $T_{\mu\nu}k^\mu k^\nu\ge0$ for every null $k$. A negative $\rho$ for one
observer does not by itself violate it. Write $j_i = -T(n,e_i)$ and $S_{ij} = T(e_i,e_j)$ for the
orthonormal spatial basis $e_i=\partial_i$. It is orthonormal and tangent to the slices, because
$\gamma_{ij}=\delta_{ij}$. For a unit spatial vector $e$, $k_\pm = n\pm e$ is null, and

$$T(k_\pm,k_\pm) = \rho \mp 2\,j\cdot e + S_{ee},\qquad \tfrac12\left[T(k_+,k_+)+T(k_-,k_-)\right] = \rho + S_{ee}.$$

Summing over $e = e_x, e_y, e_z$ gives $3\rho+\operatorname{tr}S$. **If $3\rho+\operatorname{tr}S<0$ at a
point, then $\rho+S_{ee}<0$ for some axis $e$, and then $T(k_+,k_+)<0$ or $T(k_-,k_-)<0$**: the NEC fails
there. This is the first answer's argument. The step it left unproved is that $3\rho+\operatorname{tr}S$ really
is negative somewhere. E10 checks this for the tanh profile $f = [\tanh\sigma(r+R)-\tanh\sigma(r-R)]/(2\tanh\sigma R)$
with $R=1$, $\sigma=4$, $v_s=1$, using the full Einstein tensor at 600 random points of the wall:

| quantity | value |
|---|---|
| minimum of $3\rho+\operatorname{tr}S$ | $-0.391$ |
| maximum | $+0.296$ |
| points with $3\rho+\operatorname{tr}S<0$ | 471 of 600 |
| on the axis of motion ($\rho = 0$ there), $x = 0.4,\ldots,1.0$ | negative ($-6\times10^{-4}$ to $-0.32$) |

So the NEC fails at many points of the wall, **including points on the axis where the Eulerian energy
density is zero**. E09 also finds $T_{\mu\nu}k^\mu k^\nu<0$ directly for null vectors in every sampled
direction (PHY-C18). These are numerical checks for one profile (EXPERIMENTALLY TESTED). The general
statement is a theorem. Santiago, Schuster and Visser (S-WP-09, Sec. 7.4) show that every warp drive of
this "Natário class" (unit lapse, flat slices, any shift) violates the NEC. Their argument: along an
Eulerian worldline the NEC would force the trace $K$ to decrease, yet $K$ has to return to zero after the
bubble has passed.

**The total Eulerian energy** on a slice follows from integrating $\rho$. With $\sin^2\theta$ measured from
the axis of motion and $\int\sin^2\theta\,d\Omega = 8\pi/3$,

$$E=\int\rho\,d^3x = -\frac{v_s^2}{32\pi}\cdot\frac{8\pi}{3}\int_0^\infty f'(r)^2r^2\,dr = -\frac{v_s^2}{12}\int_0^\infty f'(r)^2 r^2\,dr$$

(Pfenning–Ford Eq. 26; E09 step 5). For a general shift, Santiago–Schuster–Visser show
$E = -\frac{1}{32\pi}\int|\nabla\times\beta|^2\,d^3x\le0$ (their Eq. 7.17; our sympy check of the underlying
identity is in E10 `Q10`). Q7 and the theorem packet in `papers/T01_alcubierre_energy_bound/` continue from
here.

## The first answer (project chat, 2026-12-30): verdict

Correct. Its NEC argument asserted, without checking, that $3\rho+\operatorname{tr}S<0$ in parts of the
wall. E10 confirms this for the tanh profile, so the argument is now supported (listed under "confirmed" in
`ERRATA_FIRST_ANSWERS.md`). The citation of Santiago–Schuster–Visser is right.

## Sources

S-WP-01 (Alcubierre 1994), S-WP-02 (Pfenning–Ford 1997), S-WP-04 (Natário 2002), S-WP-09
(Santiago–Schuster–Visser 2022).
