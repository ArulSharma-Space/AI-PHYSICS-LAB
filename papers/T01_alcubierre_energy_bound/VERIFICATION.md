# T01 verification

**The proof is analytic** (`PAPER.md` §3) and needs no computer certificate. The script
`scripts/e11_warp_energy_bound.py` checks each algebraic step, computes every number in the paper by two
independent methods, and tries to break the theorem with trial shapes. A failure of any check would point to an
error. Passing the checks does not prove the theorem.

**Run it:** `python3 -I scripts/e11_warp_energy_bound.py` (Python 3, numpy, scipy, sympy, mpmath; under 5 s). It
writes `experiments/E11_warp_energy_bound/summary.json`. Then `./check.sh` compares the stored values with the
claims (claims PHY-T01 to PHY-T06 in `claims/claims.yaml`).

## What each check covers

| proof step (`PAPER.md`) | check in E11 (`summary.json` key) | result (2027-01-02) |
|---|---|---|
| Energy formula for any shape | E09, claim PHY-C16: $G_{\mu\nu}n^\mu n^\nu$ from the full Einstein tensor for arbitrary $F(t,x,y,z)$ | exact (difference 0) |
| Lemma 1: $L_{a,b}$ is harmonic and its energy is $2\pi/\ln(b/a)$ | `symbolic`: `2D_log_profile_harmonic`, `2D_energy_minus_2pi/ln(b/a)` | true; 0 |
| Theorem 2, radial optimum $f_{\rm cap}$, energy $R_1R_2/\Delta$ | `symbolic`: `3D_capacitor_*`, `3D_energy_minus_R1R2/(R2-R1)` | true; 0 |
| Theorem 2, $\int(R_1^2-x^2)dx=4R_1^3/3$; angular factor $8\pi/3$ | `symbolic` | 0; $8\pi/3$ |
| Theorem 2, ratio of the bounds $(1+\delta)(2+\delta)/2$ | `symbolic`: `J_rad/lower` | exact |
| Corollary 3, linear wall $=R^2/\Delta+\Delta/12$ | `symbolic`: `PF_linear_minus_(R^2/D + D/12)` | 0 |
| Remark 8, $1/\ln(1+u)=1/u+1/2-u/12+\dots$ | `symbolic`: `series_matches_1/u+1/2-u/12` | true |
| the weaker bound via $\ln(1+u)>2u/(2+u)$ | `symbolic`: `h'(u)_minus_...` | 0 |
| Q8: ${}^{(3)}\!R$ of $B^2\delta_{ij}$ | `symbolic`: `VdB_3R_minus_...` (general $B(x,y,z)$) | 0 |
| $J(R_1,R_2)$ for ten wall thicknesses | `J_table`: mpmath tanh-sinh at 30 digits and scipy QUADPACK after $x=R_1\sin\varphi$ | agree to $\le 2.6\times10^{-13}$ |
| Theorem 2 bounds hold | `J_table`: `lower<J`, `J<J_rad` | all 10 rows true |
| Theorem 1 cannot be beaten by trial shapes | `trials`: 27 admissible shapes for $R_1=1$, $R_2=1.5$ (round, thinner at poles, thinner at the equator, rippled, front–back asymmetric; linear, smoothstep and capacitor profiles); Gauss–Legendre $200^2$ and $400^2$ nodes | all above $4\pi J$ (lowest: the round capacitor profile, $1.0703\times4\pi J$); resolutions agree to $\le10^{-12}$ |
| Lemma 3: the sharpness sequence | `sharpness`: $\mathcal D[f_\varepsilon]/(4\pi J)$ for $\varepsilon=0.05\ldots10^{-5}$ | decreases to 1.0000477 at $\varepsilon=10^{-5}$ |
| Lemma 3: the construction really has that energy | `sharpness.grid_check`: finite differences of $f_\varepsilon$ on a $3001^2$ grid versus the formula of step 4 | agree to $3.4\times10^{-4}$ (finite-difference error) |
| Lemma 3: constraints | `sharpness.constraints_eps0.02`: 20,000 random points | $f=1$ at all 1,787 points in $\overline{B(R_1)}$, $f=0$ at all 13,849 points outside $B(R_2)$ |
| Corollary 6: $J\to0$ | `large_R2`: $R_2/R_1$ up to $10^{12}$ at 40 digits | $J/J_{\rm rad}=0.054$ at $10^{12}$; bound holds |
| Example 5: cylinder versus ball | `cylinder` | ratio $0.00746$ for $h/a=0.01$ (estimate $3h/4a=0.0075$) |
| Remark 7 (not proved) | `J_table`: `J_rad/J` | $1+2.45\times10^{-8}$ at $\delta=10^{-4}$; matches $\frac{\delta^2}{4}\ln\frac1\delta$ to 6.5% |
| Corollary 3, physical numbers | `physical`: 80-digit arithmetic, $R_2^2-R_1^2$ written as $\Delta(2R_1+\Delta)$ | $6.943\times10^{62}$ kg; Van Den Broeck region IV $6.249\times10^{29}$ kg |

## Known limitations of the checks

- The trial shapes are all of the form $f=\psi((r-R_1)/\ell(\theta))$. They test the inequality, not its sharpness.
- The finite-difference check has an error of order the grid spacing at the kinks of $f_\varepsilon$.
- Remark 7 rests on a formal expansion plus these numbers; its error term is not proved.
