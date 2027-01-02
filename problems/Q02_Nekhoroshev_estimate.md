# Q2. A Nekhoroshev estimate for the Sun–Jupiter–asteroid problem

**Status: KNOWN RESULT** (Nekhoroshev 1977; exponents $a=b=1/(2N)$ for quasi-convex $H_0$: Lochak 1992,
Pöschel 1993). The arithmetic is checked in `experiments/E10_problem_checks/summary.json`, key `Q2`.

## Question (as posed, 2026-12-30)

In the Sun–Jupiter–Asteroid spatial restricted three-body problem ($N=3$), the perturbation parameter
$\epsilon$ is proportional to the mass ratio $\mu \approx 10^{-3}$. According to Nekhoroshev's theorem,
the drift in action variables is bounded by $|I(t) - I(0)| \le I_0 \epsilon^b$ for exponentially long
times $|t|\le T_{0}\exp(c\epsilon^{-a})$. Given stability exponents $a = \frac{1}{2N}$ and
$b = \frac{1}{2N}$ for a steep unperturbed Hamiltonian, calculate the order-of-magnitude ratio of the
stability timescale $T_{\text{system}}$ to the orbital period $T_{0}$ for $\epsilon = 10^{-3}$ and $c = 1$.

## Answer in brief

$a=b=1/6$, $\epsilon^{-a} = 10^{1/2} = 3.162$, so $T/T_0 = e^{3.162} = 23.6 \approx 10^{1.37}$, and the
allowed drift is $\epsilon^{b} I_0 = 0.316\,I_0$. The estimate guarantees almost nothing at a realistic
Jupiter mass: about 24 orbital periods and a 30 % drift.

## Solution

**The theorem.** Let $H = H_0(I) + \epsilon H_1(I,\theta)$ be real-analytic on a complex neighbourhood of
$D\times\mathbb{T}^N$, with $H_0$ steep (Nekhoroshev 1977) or, in the sharper form used here,
quasi-convex. Then there are constants $\epsilon_0, c, T_0, R_0>0$ such that for every
$0 \le \epsilon < \epsilon_0$ and every orbit,

$$ |I(t)-I(0)| \le R_0\,\epsilon^{b}\quad\text{for}\quad |t| \le T_0\,\exp\!\left(c\,\epsilon^{-a}\right).$$

For quasi-convex $H_0$ one can take $a=b=1/(2N)$ (Lochak; Pöschel, Math. Z. 213, 1993). For merely steep
$H_0$ the known exponents are smaller and depend on the steepness indices (Guzzo–Chierchia–Benettin). So the
question's phrase "for a steep unperturbed Hamiltonian" should read "quasi-convex".

**The numbers** ($c=1$, $N=3$, $\epsilon=10^{-3}$):

$$\epsilon^{-1/6} = 10^{3/6} = 10^{0.5} = 3.1623,\qquad
\frac{T}{T_0} = e^{3.1623} = 23.62 \approx 10^{1.373},\qquad
\epsilon^{1/6} = 0.3162 .$$

| $N$ | $\epsilon$ | $\epsilon^{-a}$ | $\log_{10}(T/T_0)$ | drift bound $\epsilon^{b}$ |
|---|---|---|---|---|
| 3 | $10^{-3}$ | 3.16 | 1.37 | 0.316 |
| 3 | $10^{-6}$ | 10.0 | 4.34 | 0.100 |
| 3 | $10^{-12}$ | 100 | 43.4 | 0.010 |
| 2 | $10^{-3}$ | 5.62 | 2.44 | 0.178 |
| 2 | $10^{-12}$ | 1000 | 434 | 0.001 |

(Values from E10. At $\epsilon = 10^{-12}$ and $N=3$, $T/T_0 = e^{100}$.)

**What the numbers mean.** With $T_0$ about one Jupiter period (11.9 years), the guaranteed time is about
280 years with a 30 % drift. The real Trojan asteroids have been stable for 4.5 billion years, so this
crude estimate is useless for them. Three reasons:

1. The theorem holds only for $\epsilon<\epsilon_0$, and the explicit thresholds in classical proofs are
   far below $10^{-3}$. With $c = 1$ and unknown $T_0, R_0$ the estimate is illustrative only.
2. In the restricted problem the Kepler part is degenerate. Its frequencies depend on the semi-major axis
   alone (Q1: in the planar rotating frame $H_0 = -1/(2L^2) - G$ is linear in $G$, so it is neither
   convex nor steep). Nekhoroshev's theorem does not apply to it directly.
3. Realistic results use a different small parameter, the distance from a stable equilibrium or an
   invariant torus, and optimised normal forms with explicit constants. This is how effective stability
   of real Trojan asteroids over very long times has been obtained (Giorgilli, Delshams, Fontich, Galgani
   and Simó 1989; Giorgilli and Skokos 1997; citations from memory, `sources.yaml` S-NB-23).

## The first answer (project chat, 2026-12-30): verdict

Correct: $e^{3.16}\approx 24$, drift $\approx 0.32$, and $e^{100}$ at $\epsilon=10^{-12}$. Its two cautions
(quasi-convex exponents; degeneracy of the Kepler part) are right and match points 1 and 2 above.

## Sources

S-NB-17 (Pöschel 1993), S-NB-18 (Guzzo–Chierchia–Benettin, steep exponents), S-NB-21 (Nekhoroshev 1977,
from memory), S-NB-22 (Lochak 1992, from memory), S-NB-23 (Trojan effective stability, from memory).
