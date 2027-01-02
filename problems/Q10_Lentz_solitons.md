# Q10. Lentz's gradient-shift solitons: local positivity, global failure, horizons

**Status: KNOWN RESULT.** The local identity is elementary. The global obstruction ($\int\rho=0$ for every
decaying gradient shift) is Santiago–Schuster–Visser 2022 (their Eqs. 7.12 and 7.14). The problems found in
Lentz's own solution are Celmaster–Rubin 2025. All identities are checked by computer algebra, and $\int\rho=0$
numerically, in `experiments/E10_problem_checks/summary.json`, key `Q10`. The first answer to this question
contained one wrong claim; see the verdict at the end.

## Question (as posed, 2026-12-30)

Erik Lentz proposed positive-energy warp solitons by replacing the Alcubierre shift vector with one governed
by a hyperbolic wave equation: $\frac{\partial ^{2}\phi }{\partial t^{2}}-c_{s}^{2}\nabla ^{2}\phi =0$, where the
shift vector components are derived from gradients of a potential $\phi$ ($\beta^i = \partial^i \phi$). Show how
choosing a potential whose second spatial derivatives satisfy
$\sum_{i \neq j} \left( \partial_i \partial_i \phi \, \partial_j \partial_j \phi - (\partial_i \partial_j \phi)^2 \right) \ge 0$
guarantees a positive Eulerian energy density $\rho \ge 0$, and identify the primary physical challenge
regarding the horizons and causality of such solitons.

## Answer in brief

- **Locally:** with unit lapse and flat slices, $K_{ij}=\partial_i\partial_j\phi$ is the Hessian $H$ of $\phi$, so
  $16\pi\rho = (\operatorname{tr}H)^2-\operatorname{tr}(H^2)=\sum_{i\ne j}(\phi_{ii}\phi_{jj}-\phi_{ij}^2) = 2\sigma_2(H)$.
  Wherever the stated sum is $\ge 0$, $\rho\ge0$.
- **Globally this cannot hold everywhere.** $2\sigma_2(H)=\partial_i(\phi_i\,\Delta\phi-\phi_j\phi_{ij})$ is a total
  divergence, so for any shift that decays at infinity $\int\rho\,d^3x=0$. If $\rho\ge0$ everywhere, then
  $\rho\equiv0$. Positive energy in one place is always paid for by negative energy somewhere else.
- **Horizons and causality:** a superluminal soliton has horizons at its front and back walls, where the shift
  outruns the lapse. A ship inside cannot send signals to the front wall, so it cannot create, steer or stop
  the soliton. The soliton would have to be set up in advance along the whole route by something outside it.

## Solution

**Local identity.** Take $\alpha=1$, $\gamma_{ij}=\delta_{ij}$ and $\beta_i=\partial_i\phi$. Then
$K_{ij}=\frac12(\partial_i\beta_j+\partial_j\beta_i)=\phi_{ij}$ (up to an overall sign), and the Hamiltonian
constraint with ${}^{(3)}\!R=0$ gives

$$16\pi\rho=K^2-K_{ij}K^{ij}=\Big(\sum_i\phi_{ii}\Big)^2-\sum_{i,j}\phi_{ij}^2=\sum_{i\ne j}\left(\phi_{ii}\phi_{jj}-\phi_{ij}^2\right)=2\sigma_2(H),$$

where $\sigma_2(H)=\sum_{i<j}(\phi_{ii}\phi_{jj}-\phi_{ij}^2)$ is the sum of the $2\times2$ principal minors of the
Hessian. So the condition in the question is exactly $\rho\ge0$ at that point. The wave equation for $\phi$
plays no role in this step.

**Global obstruction.** Expand the divergence:

$$\partial_i(\phi_i\Delta\phi)-\partial_i(\phi_j\phi_{ij}) = (\Delta\phi)^2+\phi_i\partial_i\Delta\phi-\phi_{ij}\phi_{ij}-\phi_j\partial_j\Delta\phi = (\operatorname{tr}H)^2-\operatorname{tr}(H^2).$$

So $16\pi\rho=\partial_i(\phi_i\Delta\phi-\phi_j\phi_{ij})$. If $\nabla\phi$ has compact support, or decays so that
$|\nabla\phi|\,|D^2\phi| = o(r^{-2})$, the divergence theorem gives

$$\int_{\mathbb R^3}\rho\,d^3x=0 .$$

Hence $\rho\ge0$ everywhere forces $\rho\equiv0$, which means $\sigma_2(H)\equiv0$. This is Santiago,
Schuster and Visser's Eq. 7.14 (S-WP-09). More generally, for *any* shift on flat slices with unit lapse,
$16\pi\rho=-\frac12|\nabla\times\beta|^2+\partial_i(\beta_i\nabla\cdot\beta-\beta_j\partial_j\beta_i)$, so
$\int\rho=-\frac{1}{32\pi}\int|\nabla\times\beta|^2\le0$ (their Eqs. 4.5 and 7.17). Gradient shifts are exactly the
curl-free case, and they give zero total, never positive.

*Numerical check* (E10): $\phi=e^{-r^2}(x+0.7xy+0.4z^2)$ on a $241^3$ grid over $[-6,6]^3$. The positive and
negative parts of $\int\rho$ are $\pm0.19217$, and the total is zero to a relative $4\times10^{-17}$. The
maximum and minimum of $\rho$ are $+0.275$ and $-0.053$. Sympy confirms all four identities above exactly.

**What this means for Lentz's solution.** Lentz's potential is built from bands that run at 45° out to
infinity, so it does not decay, and the divergence argument does not directly apply to it. Celmaster and Rubin
(2025, S-WP-25) re-derived the solution. They report a sign error and other derivation errors, regions of
negative Eulerian energy in Lentz's own soliton, and a total energy that diverges because of those bands.
Separately, Santiago–Schuster–Visser prove that every warp drive with unit lapse and flat slices violates the
null energy condition, so some (boosted) observers see negative energy in any such soliton.

**Horizons and causality.** For a bubble moving faster than light, the shift exceeds the lapse,
$|\beta|\ge\alpha$, on two surfaces in the walls. These are horizons for light sent from inside. Light from the
ship cannot reach the front wall, so the ship cannot build, steer or switch off the bubble. It would have to be
prepared in advance along the whole path by something outside (Krasnikov 1998, S-WP-16; Everett 1996,
S-WP-15). On top of that, quantum effects at such horizons make superluminal bubbles unstable (Finazzi,
Liberati and Barceló 2009, S-WP-12).

## The first answer (project chat, 2026-12-30): verdict

The local identity ($16\pi\rho = 2\sigma_2(H)$) and the horizon discussion are right. Errors
(`ERRATA_FIRST_ANSWERS.md`):

- **E-04 (INCORRECT).** "Imposing the hyperbolic equation on φ is what lets the Hessian keep σ₂ ≥ 0 across
  the soliton." No decaying gradient shift can have $\sigma_2\ge0$ everywhere unless $\sigma_2\equiv0$, by the
  divergence identity above.
- **E-05 (misattribution).** It credited Fell and Heisenberg (2021) with showing that boosted observers see
  negative energy in Lentz's solution. We could not verify that; Fell and Heisenberg proposed their own drive.
  The null energy violation for this class is Santiago–Schuster–Visser (2022), and the negative *Eulerian*
  energy in Lentz's own solution is Celmaster–Rubin (2025).
- **E-06 (UNVERIFIED).** "The total energy is still about $10^{-1}$ solar masses or more." We found no source
  for this number, and Celmaster–Rubin find the total diverges for Lentz's potential.

## Sources

S-WP-06 (Lentz 2021), S-WP-08 (Fell–Heisenberg 2021), S-WP-09 (Santiago–Schuster–Visser 2022), S-WP-25
(Celmaster–Rubin 2025), S-WP-12, S-WP-15, S-WP-16.
