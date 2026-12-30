# Alcubierre metric: Eulerian energy density and total energy (hand derivations)

Status of everything on this page: **KNOWN RESULT**, re-derived here by hand and checked by computer
algebra and quadrature in `experiments/E09_alcubierre_energy`. Nothing on this page is new. Units
G = c = 1. The tanh-wall asymptotics in Section 4 are an elementary calculation that we did ourselves and
did not find written in this form in the sources we opened. We still do not call them new: they are
routine and very likely appear somewhere.

## 1. Set-up

Alcubierre (1994) [S-WP-01] writes the metric as

    ds^2 = -dt^2 + (dx - v F dt)^2 + dy^2 + dz^2,

with F = f(r_s), r_s = sqrt((x - x_s(t))^2 + y^2 + z^2), x_s(t) = v t, and f a "top hat" that equals 1
inside the bubble and 0 far away. In 3+1 language this is lapse α = 1, shift β^i = (-vF, 0, 0) and flat
spatial slices γ_ij = δ_ij. The Eulerian (normal) observers have 4-velocity n^a = (1, vF, 0, 0) and
n_a = (-1, 0, 0, 0).

## 2. Eulerian energy density for an arbitrary F(t, x, y, z)

**Claim.** For any smooth F, ρ := T_ab n^a n^b = G_ab n^a n^b / (8π) = -(v^2 / 32π) (F_y^2 + F_z^2).

*Proof.* The Gauss equation (Hamiltonian constraint) gives 2 G_ab n^a n^b = ³R + K^2 - K_ij K^ij. The slices
are flat, so ³R = 0. With α = 1 and ∂_t γ_ij = 0, K_ij = ±(1/2)(∂_i β_j + ∂_j β_i); the sign convention
does not matter because only quadratic expressions appear. The non-zero components are
K_xx = ±v F_x, K_xy = K_yx = ±(v/2) F_y, K_xz = K_zx = ±(v/2) F_z. Hence K = ±v F_x and

    K^2 - K_ij K^ij = v^2 F_x^2 - (v^2 F_x^2 + 2 (v/2)^2 F_y^2 + 2 (v/2)^2 F_z^2) = -(v^2/2)(F_y^2 + F_z^2).

So 16π ρ = -(v^2/2)(F_y^2 + F_z^2). ∎

Computer check (E09, step 1): sympy builds the full 4-dimensional Einstein tensor from the metric with F an
undefined function of all four coordinates, contracts it with n, and `expand(G_nn + (v^2/4)(F_y^2 + F_z^2))`
returns exactly 0. Step 2 re-does the 3+1 computation above in sympy and also gets 0.

**Corollary (Alcubierre's formula).** For F = f(r_s), F_y = f'(r_s) y / r_s and F_z = f'(r_s) z / r_s, so

    ρ = -(1/8π) v^2 (y^2 + z^2) / (4 r_s^2) f'(r_s)^2,

which is Eq. 8 of Pfenning and Ford (1997) [S-WP-02] (checked against the ar5iv text) and Alcubierre's
expression. ρ < 0 wherever f' ≠ 0 and (y, z) ≠ 0, so the weak energy condition fails for Eulerian
observers. The stronger statement that the null energy condition fails for every observer family is
Santiago, Schuster and Visser (2022) [S-WP-09] for generic warp drives. E09 step 4 only *samples* it for the
tanh profile.

## 3. Total Eulerian energy

Integrate over a slice t = const (√γ = 1) and use spherical coordinates centred on the bubble, with
(y^2 + z^2)/r^2 = sin^2 θ and ∫ sin^2 θ dΩ = 8π/3:

    E = ∫ ρ d^3x = -(v^2/32π)(8π/3) ∫_0^∞ f'(r)^2 r^2 dr = -(v^2/12) ∫_0^∞ f'(r)^2 r^2 dr.

This is Pfenning and Ford's Eq. 26. In SI units E_kg = E_metres × c^2 / G.

**Piecewise-linear wall** (f = 1 for r < R - D/2, linear across a wall of thickness D, 0 outside):
f' = -1/D in the wall, so ∫ f'^2 r^2 dr = [(R + D/2)^3 - (R - D/2)^3] / (3 D^2) = R^2/D + D/12, which gives
E = -(v^2/12)(R^2/D + D/12) (Pfenning and Ford's Eq. 28).

## 4. Tanh wall: two-term asymptotics

Alcubierre's profile is f(r) = [tanh(σ(r + R)) - tanh(σ(r - R))] / (2 tanh(σR)), so

    f'(r) = σ [sech^2(σ(r + R)) - sech^2(σ(r - R))] / (2 tanh(σR)).

**Claim.** As σR → ∞,
I := ∫_0^∞ f'(r)^2 r^2 dr = σR^2/3 + (π^2 - 6)/(36 σ) + O(σ R^2 e^{-2σR}), and therefore
E = -v^2 [σR^2/36 + (π^2 - 6)/(432 σ)] + (exponentially small).

*Proof.* For r ≥ 0, sech^2(σ(r + R)) ≤ 4 e^{-2σR}, and 1/tanh^2(σR) = 1 + O(e^{-2σR}). The cross term and
the square of the first term contribute O(σ^2 R^3 e^{-4σR}) and less, so up to O(σR^2 e^{-2σR}),
I = (σ^2/4) ∫_0^∞ sech^4(σ(r - R)) r^2 dr. Substitute u = σ(r - R):

    (σ/4) ∫_{-σR}^∞ sech^4(u) (R + u/σ)^2 du
      = (σ/4) [ R^2 ∫ sech^4 + (2R/σ) ∫ u sech^4 + σ^{-2} ∫ u^2 sech^4 ] + O(R^2 e^{-4σR}),

where the integrals now run over the whole real line and the tails are bounded with sech^4 u ≤ 16 e^{-4|u|}.
The middle integral vanishes by oddness. For the other two, write g = sech^2 u. Then
g'' = 4 sech^2 u - 6 sech^4 u, so sech^4 u = (2/3) g - (1/6) g''. Integrating by parts twice (all boundary
terms vanish because g decays exponentially):

    ∫ sech^4 u du   = (2/3) ∫ g = (2/3)(2) = 4/3,
    ∫ u^2 sech^4 u du = (2/3) ∫ u^2 g - (1/6) ∫ u^2 g'' = (2/3)(π^2/6) - (1/6)(2 ∫ g) = π^2/9 - 2/3,

using the standard integral ∫ u^2 sech^2 u du = π^2/6 over the real line. So
I = (σ/4)[(4/3) R^2 + (π^2 - 6)/(9σ^2)] = σR^2/3 + (π^2 - 6)/(36σ), up to the stated error. ∎

Numerical check (E09, steps 5 and 5b): quadrature gives ∫ sech^4 = 4/3 and ∫ u^2 sech^4 = (π^2 - 6)/9 to
machine precision. For σR ≥ 50, I minus the two-term formula is below 4e-7 in absolute value, against
I ≈ 3e5; 3e-7 is the quadrature tolerance. For σR = 1 the formula is off by 0.24 out of 0.68, as it should
be, because then the wall is not thin.

**Remark (why the comparison matters).** Pfenning and Ford relate σ to a wall thickness Δ ≈ 2/σ for large
σR (their Eq. 5). Inserting D = Δ = 2/σ into the piecewise-linear formula gives a leading term
-v^2 σR^2/24, but the tanh profile itself has -v^2 σR^2/36. That is a factor 2/3 smaller in magnitude at
the same σ. The order of magnitude does not change, so Pfenning and Ford's conclusion is unaffected. The
point is only that "the" energy of a warp bubble depends on the wall shape at the O(1) level, so numbers
quoted for different profiles should not be compared digit by digit.
