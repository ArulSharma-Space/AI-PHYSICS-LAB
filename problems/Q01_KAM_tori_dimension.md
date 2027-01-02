# Q1. KAM tori and dimension counting

**Status: KNOWN RESULT** (Kolmogorov 1954, Arnold 1963-64, Moser 1962). Nothing here is new.
Numbers and determinants: `experiments/E10_problem_checks/summary.json`, key `Q1`.

## Question (as posed by the maintainer, 2026-12-30; math delimiters converted to `$`)

Consider a near-integrable Hamiltonian system with $N$ degrees of freedom described by
$H(I,\theta)=H_{0}(I)+\epsilon H_{1}(I,\theta)$, where $I \in \mathbb{R}^N$ are action variables and
$\theta \in \mathbb{T}^N$ are angle variables.

1. State the dimension of the energy surface and the dimension of the invariant Kolmogorov–Arnold–Moser
   (KAM) tori for $N = 2$ and $N = 3$.
2. Explain topologically why KAM tori act as impenetrable barriers to global drift for $N = 2$ (such as
   the planar circular restricted three-body problem), whereas for $N \ge 3$ (the spatial or eccentric
   multi-body problem), trajectories can drift globally along the Arnold web.

## Answer in brief

| $N$ | phase space | energy surface | KAM torus | codimension of a torus in the energy surface |
|---|---|---|---|---|
| 2 | 4 | 3 | 2 | 1 |
| 3 | 6 | 5 | 3 | 2 |

A codimension-1 torus separates the energy surface, so nothing can cross it. A torus of codimension 2 or
more does not separate anything, so there is no topological obstruction to drift.

## Solution

**Part 1.** Phase space is (an open subset of) $\mathbb{R}^N\times\mathbb{T}^N$, of dimension $2N$. If
$\nabla H \neq 0$ on the level set $\Sigma_E = \{H = E\}$, the implicit function theorem makes
$\Sigma_E$ a smooth hypersurface of dimension $2N-1$. For $\epsilon = 0$ the sets $\{I = I^*\}\times
\mathbb{T}^N$ are invariant $N$-tori carrying the linear flow $\dot\theta = \omega(I^*) = \nabla H_0(I^*)$.
KAM theory says that, for $\epsilon$ small and a nondegeneracy condition on $H_0$, the tori with
Diophantine frequencies survive as slightly deformed invariant $N$-tori (Lagrangian, so of dimension
exactly $N$), filling most of phase space. For tori inside one energy surface one needs Arnold's
**isoenergetic** nondegeneracy:

$$\det\begin{pmatrix} \partial^2 H_0/\partial I^2 & \omega \\ \omega^{\mathsf T} & 0\end{pmatrix} \neq 0 .$$

So: $N=2$: energy surface 3, tori 2. $N=3$: energy surface 5, tori 3. In general the codimension of a torus
inside its energy surface is $(2N-1)-N = N-1$.

**Part 2, $N = 2$ (barrier).** Two facts give confinement.

*(a) A KAM torus separates its energy surface.* In action-angle variables the energy surface near the
unperturbed torus is $\Gamma\times\mathbb{T}^2$, with $\Gamma=\{H_0(I)=E\}$ a curve in the action plane,
locally an interval with parameter $s$. The unperturbed torus $\{s=s^*\}\times\mathbb{T}^2$ cuts
$\Gamma\times\mathbb{T}^2$ into $\{s<s^*\}$ and $\{s>s^*\}$. The KAM torus is the graph
$s = s^* + O(\epsilon)\,g(\theta)$ of a smooth function over the angles, so it also cuts the energy surface
into two components.

*(b) Separating invariant sets cannot be crossed.* Let $T\subset\Sigma$ be invariant and
$\Sigma\setminus T = U_1\sqcup U_2$ with $U_1, U_2$ open. Suppose $x\in U_1$ and $\varphi_t(x)\in U_2$ for
some $t>0$. The arc $\{\varphi_s(x): 0\le s\le t\}$ is connected and meets both $U_1$ and $U_2$, so it meets
$T$: $\varphi_s(x)\in T$ for some $s$. Invariance of $T$ and uniqueness of solutions give
$x=\varphi_{-s}(\varphi_s(x))\in T$, a contradiction. So $U_1$ and $U_2$ are invariant.

Hence an orbit that starts between two KAM tori stays between them for all $t\in\mathbb{R}$. The gaps
between surviving tori have width $O(\sqrt\epsilon)$ (the resonant zones), so the actions of every orbit in
the near-integrable region stay within $O(\sqrt\epsilon)$ of their initial values forever. This is
Arnold's "perpetual stability" for two degrees of freedom. Chaotic orbits do exist inside the gaps, but
they are trapped there.

*Application to the planar circular restricted three-body problem.* In Delaunay variables in the rotating
frame the unperturbed part is $H_0(L,G) = -1/(2L^2) - G$. Its Hessian is degenerate (determinant 0), so
Kolmogorov's condition fails. The isoenergetic determinant is
$3/L^4 \neq 0$ (checked with sympy, E10 `Q1`), so Arnold's isoenergetic KAM theorem applies for small
$\mu$, away from collisions. Two cautions:

- The confinement holds only for orbits that lie between two KAM tori. Orbits that pass through the
  $L_1$/$L_2$ necks, or come close to the planet, are not confined. The Interplanetary Transport Network
  lives in exactly that chaotic part.
- "Small $\mu$" in the theorem is much smaller than real mass ratios. A rigorous result at a realistic
  mass ratio needs computer-assisted estimates (Celletti and Chierchia did this for a Sun–Jupiter–asteroid
  model; citation from memory, see `literature/sources.yaml`, S-NB-20).

**Part 2, $N \ge 3$ (no barrier).** An $N$-torus in a $(2N-1)$-dimensional energy surface has codimension
$N-1\ge 2$. The complement of a closed submanifold of codimension $\ge 2$ in a connected manifold is
connected, because any path can be pushed off it by a small perturbation (transversality). So KAM tori give
no topological obstruction to drift. The resonant set
$\{I: k\cdot\omega(I)=0,\ k\in\mathbb{Z}^N\setminus\{0\}\}$ is a dense, connected network of hypersurfaces in
action space (the **Arnold web**). Arnold's 1964 example showed drift of order 1 in the actions, for
arbitrarily small $\epsilon$, along chains of whiskered tori (S-NB-01). That is **Arnold diffusion**.
Existence for generic systems is a deep and now largely settled theorem (S-NB-03, S-NB-04). In celestial
mechanics it has been proved for the planar *elliptic* restricted problem (S-NB-05, S-NB-06), which is
time-periodic: its extended phase space has dimension 5, the tori have dimension 3, and the codimension is
again 2. The drift is extremely slow, as Q2 shows.

*Caution for the spatial problem.* In the spatial restricted problem in the rotating frame the Kepler part
is $H_0 = -1/(2L^2) - H$ (three actions $L, G, H$, with $G$ absent). Its isoenergetic determinant is $0$
(E10 `Q1`): the problem is *properly degenerate*, and one must average first before KAM or Nekhoroshev
theory applies.

## The first answer (project chat, 2026-12-30): verdict

Correct. One overstatement, recorded in `ERRATA_FIRST_ANSWERS.md` (E-10): "this is why the planar
problem is confined" holds only for orbits between two KAM tori and for small enough $\mu$.

## Sources

S-NB-01 (Arnold 1964), S-NB-03 (Bernard–Kaloshin–Zhang 2016), S-NB-04 (Kaloshin–Zhang 2020), S-NB-05
(Capiński–Gidea–de la Llave), S-NB-06 (Delshams–Kaloshin–de la Rosa–Seara 2019), S-NB-19 (Arnold 1963,
from memory), S-NB-20 (Celletti–Chierchia 2007, from memory). Grades are in `literature/sources.yaml`.
