# Equilibria of the CR3BP and their linear type: complete hand proofs

Status of every statement below: **PROVED** (hand proof, written out in full here) and **KNOWN RESULT**
(classical: Euler 1767 for the collinear points, Lagrange 1772 for the triangular points, Gascheau 1843 and
Routh 1875 for the stability criterion; dates as given in standard references such as Szebehely [S-ITN-18]
and Sicardy [S-ITN-23], not checked against the original works). Nothing here is new. The proofs are
written so that a reader who knows single-variable calculus can check every line. The algebraic identities used in §3
are also checked symbolically by `scripts/e02_linear_stability.py` (sympy), and §1–§4 are tested numerically
for 2,000 mass ratios in experiment E02.

Setting: `0 < mu <= 1/2`, primaries at `(-mu, 0, 0)` (mass `1 - mu`) and `(1 - mu, 0, 0)` (mass `mu`),

    Omega(x, y, z) = (x^2 + y^2)/2 + (1 - mu)/r1 + mu/r2,
    r1 = |(x + mu, y, z)|,  r2 = |(x - 1 + mu, y, z)|.

Equilibria of the equations of motion are exactly the critical points of `Omega` (set all velocities and
accelerations to zero in `x'' - 2y' = Omega_x`, `y'' + 2x' = Omega_y`, `z'' = Omega_z`).

## 1. No equilibrium has z ≠ 0

`Omega_z = -z((1 - mu)/r1^3 + mu/r2^3)`. The bracket is positive, so `Omega_z = 0` forces `z = 0`.

## 2. Exactly three equilibria on the x-axis (L1, L2, L3)

On the axis (`y = z = 0`) let `f(x) = Omega_x(x, 0, 0) = x - (1 - mu)(x + mu)/|x + mu|^3 - mu(x - 1 + mu)/|x - 1 + mu|^3`.
Away from the two primaries,

    f'(x) = 1 + 2(1 - mu)/|x + mu|^3 + 2 mu/|x - 1 + mu|^3 > 0,

so `f` is strictly increasing on each of the three intervals `I3 = (-inf, -mu)`, `I1 = (-mu, 1 - mu)`,
`I2 = (1 - mu, inf)`. On each interval `f` tends to `-inf` at the left end and `+inf` at the right end
(near a primary the `1/r^2` term dominates with the right sign; at `±inf` the term `x` dominates).
By the intermediate value theorem and strict monotonicity, `f` has exactly one zero in each interval.
These are L3 (in `I3`), L1 (in `I1`) and L2 (in `I2`). Points on the axis with `y = 0` are all the
candidates there, because `Omega_y = y(1 - (1 - mu)/r1^3 - mu/r2^3)` vanishes when `y = 0`.

## 3. The off-axis equilibria are the two equilateral points (L4, L5)

If `y ≠ 0`, `Omega_y = 0` gives `(1 - mu)/r1^3 + mu/r2^3 = 1`. Put this into `Omega_x = 0`:
`x - (1 - mu)(x + mu)/r1^3 - mu(x - 1 + mu)/r2^3 = 0`. Writing `A = (1 - mu)/r1^3`, `B = mu/r2^3`, the two
equations are `A + B = 1` and `x - A(x + mu) - B(x - 1 + mu) = 0`, i.e. `x - x(A + B) - mu A + (1 - mu) B = 0`,
i.e. `(1 - mu) B = mu A`, i.e. `mu(1 - mu)/r2^3 = mu(1 - mu)/r1^3`, so `r1 = r2`. Then `A + B = 1/r1^3 = 1`,
so `r1 = r2 = 1`: the third body is at unit distance from both primaries, the two points
`(1/2 - mu, ±sqrt(3)/2, 0)`. Conversely both points satisfy `A + B = 1` and `(1 - mu)B = mu A`, so they are
equilibria for **every** `mu`.

Their Jacobi constant: `x^2 + y^2 = (1/2 - mu)^2 + 3/4 = 1 - mu + mu^2`, so
`C(L4) = C(L5) = 2 Omega = (1 - mu + mu^2) + 2 = 3 - mu + mu^2`.
(In the convention that adds `mu(1 - mu)/2` to `Omega`, this becomes exactly 3.)

## 4. Every collinear point is a saddle × centre × centre: `c2 > 1`

At a collinear point put `c2 = (1 - mu)/r1^3 + mu/r2^3`. There `Omega_xx = 1 + 2 c2`, `Omega_yy = 1 - c2`,
`Omega_zz = -c2`, and all mixed second derivatives vanish. The linearised equations give the characteristic
polynomial `(lambda^2 + c2)(lambda^4 + (2 - c2) lambda^2 + (1 + 2 c2)(1 - c2))`. If `c2 > 1`, the quadratic in
`Lambda = lambda^2` has roots of opposite signs (their product `(1 + 2c2)(1 - c2)` is negative), so the six
eigenvalues are `±lambda` (real), `±i nu` and `±i sqrt(c2)`:

    lambda^2 = (c2 - 2 + sqrt(9 c2^2 - 8 c2))/2,   nu^2 = (2 - c2 + sqrt(9 c2^2 - 8 c2))/2.

So it remains to prove `c2 > 1` at L1, L2 and L3, for every `0 < mu < 1`.

**L1** (`r1 + r2 = 1`, `x = r1 - mu`). The equilibrium condition is `x - (1 - mu)/r1^2 + mu/r2^2 = 0`, i.e.
`(1 - mu)/r1^2 = r1 - mu + mu/r2^2`. Divide by `r1` and add `mu/r2^3`:

    c2 = 1 + mu [ (1/r1)(1/r2^2 - 1) + 1/r2^3 ].

Because `0 < r2 < 1`, the bracket is positive, so `c2 > 1`.

**L2** (`r1 = 1 + r2`, `x = r1 - mu`). The condition is `x - (1 - mu)/r1^2 - mu/r2^2 = 0`, i.e.
`(1 - mu)/r1^2 = r1 - mu - mu/r2^2`. As before,

    c2 = 1 + mu [ 1/r2^3 - 1/r1 - 1/(r1 r2^2) ] = 1 + mu (1 - r2^3)/(r1 r2^3),

using `r1 = 1 + r2` in the last step. So `c2 > 1` iff `r2 < 1`. And `r2 < 1` holds: at `x = 2 - mu`
(where `r2 = 1`, `r1 = 2`) we get `f(2 - mu) = 2 - mu - (1 - mu)/4 - mu = (7/4)(1 - mu) > 0`; since `f` is
increasing on `I2` and its zero is L2, L2 lies to the left of `2 - mu`.

**L3** (`r2 = 1 + r1`, `x = -r1 - mu`). The condition is `x + (1 - mu)/r1^2 + mu/r2^2 = 0`, i.e.
`(1 - mu)/r1^2 = r1 + mu - mu/r2^2`. Then

    c2 = 1 + mu [ (1/r1)(1 - 1/r2^2) + 1/r2^3 ],

and the bracket is positive because `r2 > 1`. ∎

## 5. Linear stability of L4, L5 (Gascheau–Routh)

At L4 the Hessian of `Omega` is `[[3/4, k], [k, 9/4]]` with `k = (3 sqrt(3)/4)(1 - 2mu)` (and `Omega_zz = -1`).
The planar characteristic polynomial is `lambda^4 + lambda^2 + (27/4) mu (1 - mu) = 0`. Its roots in
`Lambda = lambda^2` are real and negative (so all four `lambda` are purely imaginary and distinct) iff the
discriminant `1 - 27 mu (1 - mu)` is positive, i.e. iff

    mu < mu_R = (1 - sqrt(69)/9)/2 = 0.0385208965...

For `mu > mu_R` the roots are complex and some `lambda` has positive real part (linear instability).
Linear stability is **not** nonlinear (Lyapunov) stability; that needs KAM-type arguments and fails at
two resonant mass ratios inside `(0, mu_R)` — that refinement is cited, not proved, here.
