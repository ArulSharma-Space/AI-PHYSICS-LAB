"""Computer-assisted (interval-arithmetic) enclosures of the collinear Lagrange points and of the
Jacobi constants of all five Lagrange points.

Method.  On each of the three intervals I1 = (-mu, 1-mu), I2 = (1-mu, inf), I3 = (-inf, -mu) the
function f(x) = dOmega/dx(x, 0, 0) is continuous and strictly increasing (hand proof in
proofs/collinear_points.md: f'(x) = 1 + 2(1-mu)/|x+mu|^3 + 2mu/|x-1+mu|^3 > 0).  If outward-rounded
interval evaluation gives f(a) < 0 < f(b) with [a, b] inside the interval, the intermediate value
theorem puts a zero in (a, b) and monotonicity makes it the only zero in that whole interval.

mu is entered as a decimal string; the interval mu_iv encloses that exact decimal number, so every
statement holds for the exact decimal mass ratio (and for every mu in the tiny interval mu_iv).
"""
from __future__ import annotations

import mpmath as mp
from mpmath import iv

DPS = 50


def lo(x):
    """Exact lower endpoint of an mpmath interval, as an mpf."""
    return mp.mpf(x._mpi_[0])


def hi(x):
    return mp.mpf(x._mpi_[1])


def _f_iv(x, mu, which):
    """Outward-rounded enclosure of dOmega/dx at the point interval x (signs fixed per interval)."""
    one = iv.mpf(1)
    if which == "L1":    # x + mu > 0, x - 1 + mu < 0
        return x - (one - mu) / (x + mu) ** 2 + mu / (x - one + mu) ** 2
    if which == "L2":    # both > 0
        return x - (one - mu) / (x + mu) ** 2 - mu / (x - one + mu) ** 2
    if which == "L3":    # both < 0
        return x + (one - mu) / (x + mu) ** 2 + mu / (x - one + mu) ** 2
    raise ValueError(which)


def _f_mp(x, mu, which):
    if which == "L1":
        return x - (1 - mu) / (x + mu) ** 2 + mu / (x - 1 + mu) ** 2
    if which == "L2":
        return x - (1 - mu) / (x + mu) ** 2 - mu / (x - 1 + mu) ** 2
    return x + (1 - mu) / (x + mu) ** 2 + mu / (x - 1 + mu) ** 2


def _omega_iv(x, y, mu):
    one = iv.mpf(1)
    r1 = iv.sqrt((x + mu) ** 2 + y ** 2)
    r2 = iv.sqrt((x - one + mu) ** 2 + y ** 2)
    return (x ** 2 + y ** 2) / 2 + (one - mu) / r1 + mu / r2


def certify_collinear(mu_str: str, which: str, x_guess: float, half_width: str = "1e-35"):
    """Return a dict with a certified enclosure [a, b] of the collinear point `which` and an
    enclosure of its Jacobi constant C = 2 Omega(L)."""
    mp.mp.dps = DPS
    iv.dps = DPS
    mu_mp = mp.mpf(mu_str)
    # high-precision Newton refinement (only to choose a and b; the proof is the interval check)
    xs = mp.findroot(lambda t: _f_mp(t, mu_mp, which), mp.mpf(x_guess), tol=mp.mpf(10) ** (-45))
    h = mp.mpf(half_width)
    a, b = xs - h, xs + h
    mu = iv.mpf(mu_str)
    fa = _f_iv(iv.mpf(a), mu, which)
    fb = _f_iv(iv.mpf(b), mu, which)
    # [a, b] must lie inside the open interval of the claimed point (checked with intervals too)
    inside = {
        "L1": lo(iv.mpf(a) + mu) > 0 and hi(iv.mpf(b) - 1 + mu) < 0,
        "L2": lo(iv.mpf(a) - 1 + mu) > 0,
        "L3": hi(iv.mpf(b) + mu) < 0,
    }[which]
    ok = bool(hi(fa) < 0 and lo(fb) > 0 and inside)
    X = iv.mpf([a, b])
    C = 2 * _omega_iv(X, iv.mpf(0), mu)
    return {"point": which, "mu": mu_str, "certified": ok,
            "x_lo": mp.nstr(a, 40), "x_hi": mp.nstr(b, 40),
            "f_at_lo_upper": mp.nstr(hi(fa), 5), "f_at_hi_lower": mp.nstr(lo(fb), 5),
            "C_lo": mp.nstr(lo(C), 40), "C_hi": mp.nstr(hi(C), 40), "x_mid": mp.nstr(xs, 30)}


def certify_triangular(mu_str: str):
    """L4 = (1/2 - mu, sqrt(3)/2): equilibrium for every mu (algebraic identity, proofs/), and
    C(L4) = C(L5) = 3 - mu + mu^2 exactly in this lab's convention.  Here we only enclose the
    number 3 - mu + mu^2 and, as a check of the identity, 2 Omega evaluated at L4 in intervals."""
    iv.dps = DPS
    mu = iv.mpf(mu_str)
    x = iv.mpf(0.5) - mu
    y = iv.sqrt(iv.mpf(3)) / 2
    C_formula = 3 - mu + mu ** 2
    C_direct = 2 * _omega_iv(x, y, mu)
    overlap = bool(lo(C_formula) <= hi(C_direct) and lo(C_direct) <= hi(C_formula))
    return {"C_formula_lo": mp.nstr(lo(C_formula), 40), "C_formula_hi": mp.nstr(hi(C_formula), 40),
            "C_direct_lo": mp.nstr(lo(C_direct), 40), "C_direct_hi": mp.nstr(hi(C_direct), 40),
            "consistent": overlap}
