# Q9. Positive-energy warp shells (Bobrick–Martire) and the speed of light

**Status: KNOWN RESULT** (Bobrick–Martire 2021; Fuchs et al. 2024; for the light-speed limit: Olum 1998,
Visser–Bassett–Liberati 2000, Gao–Wald 2000). The curvature identity used below is checked in
`experiments/E10_problem_checks/summary.json`, key `Q9`. The first answer to this question had three errors;
see the verdict at the end.

## Question (as posed, 2026-12-30)

In the Bobrick–Martire classification of physical warp drives, a general spherically symmetric subluminal
warp shell moving at constant velocity $v < c$ is constructed by joining a flat Minkowski interior ($r < R_1$),
a matter shell ($R_1 \le r \le R_2$), and an exterior Schwarzschild-like vacuum ($r > R_2$).

1. Using the ADM (Arnowitt–Deser–Misner) formalism, state the relationship between the shift vector
   $\beta^{i}$, the lapse function $\alpha$, and the extrinsic curvature $K_{ij}$ that allows the energy
   density $\rho = \frac{1}{16\pi} \left( {}^{(3)}R + K^2 - K_{ij}K^{ij} \right)$ to remain strictly
   non-negative ($\rho \ge 0$).
2. Why does this positive-energy shell fail to reach or exceed $v = c$ without violating the Null Energy
   Condition?

## Answer in brief

1. $K_{ij}=\frac{1}{2\alpha}\left(D_i\beta_j+D_j\beta_i-\partial_t\gamma_{ij}\right)$, and with
   $K_{ij}K^{ij}=|K^{\rm tf}|^2+\tfrac13K^2$ the constraint reads
   $16\pi\rho={}^{(3)}\!R+\tfrac23K^2-|K^{\rm tf}|^2$. So $\rho\ge0$ exactly when
   ${}^{(3)}\!R+\tfrac23K^2\ge|K^{\rm tf}|^2$: the positive curvature of space made by ordinary matter must
   outweigh the shear of the shift. In the static shell of Bobrick and Martire, $K_{ij}=0$ and
   ${}^{(3)}\!R = 4m'(r)/r^2\ge0$, so $\rho = m'(r)/(4\pi r^2)\ge0$ is just ordinary matter. The lapse does the
   "warping": clocks inside run slower than clocks far away.
2. The shell is a massive body, and its motion comes from a Lorentz boost, which exists only for $v<c$. More
   generally, theorems of Olum (1998) and Gao–Wald (2000), and the weak-field result of Visser, Bassett and
   Liberati (2000), show that faster-than-light travel needs a violation of the energy conditions. There is no
   single theorem for every possible shell, and the two arguments in the first answer do not work (below).

## Solution

**Part 1.** In ADM form, $ds^2=-\alpha^2dt^2+\gamma_{ij}(dx^i+\beta^idt)(dx^j+\beta^jdt)$, the extrinsic
curvature of the slices is

$$K_{ij}=\frac{1}{2\alpha}\left(D_i\beta_j+D_j\beta_i-\partial_t\gamma_{ij}\right)$$

(sign conventions differ; nothing below depends on the sign). The $nn$ component of Einstein's equations is
the Hamiltonian constraint $16\pi\rho={}^{(3)}\!R+K^2-K_{ij}K^{ij}$, with $\rho=T_{\mu\nu}n^\mu n^\nu$ measured by
Eulerian observers. Split $K_{ij}$ into trace and trace-free parts, $K_{ij}=K^{\rm tf}_{ij}+\frac13K\gamma_{ij}$.
Then $K_{ij}K^{ij} = |K^{\rm tf}|^2+\frac13K^2$ and

$$16\pi\rho = {}^{(3)}\!R+\tfrac23K^2-|K^{\rm tf}|^2 .$$

So $\rho \ge 0$ if and only if ${}^{(3)}\!R+\frac23K^2\ge|K^{\rm tf}|^2$. The lapse enters only through the factor
$1/\alpha$ in $K_{ij}$: a smaller lapse amplifies the effect of a given shift.

*Compare Alcubierre (Q5):* flat slices, so ${}^{(3)}\!R=0$, and the shift produces $|K^{\rm tf}|^2>\frac23K^2$ in the
wall, which is why $\rho<0$ there.

*The Bobrick–Martire spherical shell* is, in its own rest frame, static with **no shift at all**. Its spatial
metric is $\gamma = \frac{dr^2}{1-2m(r)/r}+r^2d\Omega^2$, with $m=0$ inside, $m$ increasing through the shell,
and $m=M$ outside. For this metric ${}^{(3)}\!R = 4m'(r)/r^2$ (E10 checks this symbolically), and $K_{ij}=0$, so

$$\rho=\frac{m'(r)}{4\pi r^2}\ \ge 0 \iff m \text{ is non-decreasing},$$

which is ordinary matter. The rest of Einstein's equations fix the pressure and the lapse $\alpha(r)$ (a
Tolman–Oppenheimer–Volkoff problem). The lapse is constant inside, with $\alpha_{\rm in}<\alpha_{\rm out}$: in
Bobrick and Martire's words (their Sec. 3.1, metric Eq. 5, which is diagonal), "the time inside the drive can
only pass more slowly than it does for a remote Minkowski observer comoving with the drive". They regard this
change of clock rates as the defining "warp" effect. The shell simply moves inertially. For a distant observer
who sees it moving, the solution is a Lorentz boost of the static one, and in those coordinates a shift
appears. (Their "Lorentz drive", Sec. 4.3, makes the boost explicit and is subluminal only.)

*A shell with a genuine shift* is the constant-velocity solution of Fuchs et al. (2024, S-WP-10). They add a
shift inside the matter shell of a static shell and check numerically with the Warp Factory code that all the
classical energy conditions still hold. In the language above, the positive ${}^{(3)}\!R$ of the matter
dominates the $|K^{\rm tf}|^2$ of the shift.

**Part 2.** Why not $v\ge c$?

- *For this construction:* the moving shell is a boosted static star, and Lorentz boosts exist only for
  $|v|<c$. A massive body with positive energy has a timelike worldline.
- *In general:* the relevant theorems are about faster-than-light *signalling* in a spacetime.
  - Olum (1998) defines "superluminal travel" precisely and proves that it requires negative energy, that is,
    a violation of the weak energy condition (given the null generic condition).
  - Visser, Bassett and Liberati (2000) show that in linearised gravity the null energy condition makes light
    cones only "narrow" (Shapiro delay). It never produces a time advance, so no warp effect can beat light.
  - Gao and Wald (2000, Theorem 1) prove a non-perturbative version: with the null energy condition, the null
    generic condition and null geodesic completeness, gravity produces time delays, never advances.
  - Bobrick and Martire cite Olum and Visser et al. for "negative energy densities are a general property of
    any superluminal drive" (their Sec. 1). In Sec. 5.2 they say that superluminal solutions "may always
    violate weak energy conditions", and that this still needs a strict independent proof.
  Together these support the statement in the question. None of them is a theorem covering *every*
  conceivable shell with arbitrary asymptotics, and Bobrick and Martire say so themselves. So "positive energy
  implies subluminal" is a well-supported principle, not a single proven theorem.

## The first answer (project chat, 2026-12-30): verdict

Part 1's inequality "$|D\beta|^2\lesssim{}^{(3)}\!R$ in the wall" is right in spirit. Three errors
(`ERRATA_FIRST_ANSWERS.md`):

- **E-01 (INCORRECT reasoning).** "Matter obeying the NEC has a timelike ADM 4-momentum (positive-mass
  theorem)." The positive energy theorem of Schoen–Yau and Witten assumes the *dominant* energy condition. The
  NEC allows negative energy density ($\rho<0$ with $\rho+p\ge0$), so the step is unsupported.
- **E-02 (INCORRECT reasoning).** "For $v\ge c$ the shell's matter would have a spacelike 4-velocity, and then
  some null $k$ gives $T_{kk}<0$." For ordinary (Hawking–Ellis type I) matter the stress-energy tensor always
  has a timelike eigenvector, its own rest frame, and the NEC is just $\rho+p_i\ge0$. "Matter moving faster than
  light" is not a property of $T_{\mu\nu}$ at all. The correct tools are the theorems listed in Part 2.
- **E-03 (misattribution).** It said Bobrick and Martire "add a shift β that is constant in the flat interior
  and changes only inside the matter shell". Their spherically symmetric positive-energy shell has no shift;
  the lapse does the work. The shell with a shift is Fuchs et al. (2024).

## Sources

S-WP-07 (Bobrick–Martire 2021), S-WP-10 (Fuchs et al. 2024), S-WP-11 (Warp Factory), S-WP-26 (Olum 1998),
S-WP-27 (Gao–Wald 2000), S-WP-29 (Visser–Bassett–Liberati 2000), S-WP-30 (Schoen–Yau 1979; Witten 1981),
S-WP-14 (Curiel, energy conditions).
