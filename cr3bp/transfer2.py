"""Two-impulse Earth-Moon transfers in the planar bicircular model (roadmap day 10).

The benchmark problem (Topputo 2013; Oshima, Topputo and Yanao 2019, eqs. 9-14; see
literature/EARTH_MOON_TRANSFER_BENCHMARKS.md): leave the circular orbit of radius r_i about the Earth (167 km
altitude) with a tangential burn, coast in the bicircular model (the CR3BP if m_s = 0), arrive tangentially at
distance r_f from the Moon (100 km altitude) and circularise there with a second tangential burn.
Cost dv = dv_i + dv_f, in units of l/t (convert with bcr4bp.V_UNITS_KMS; open question OQ-07).

Unknowns: alpha, the departure angle on the Earth orbit measured from the Earth-Moon line; beta, the inertial
speed after the burn in units of the circular speed (bcr4bp.leo_state, eq. 14); T, the flight time; theta_i,
the Sun's angle at departure (bcr4bp: theta(t) = theta_i + omega_s t).  Arrival conditions (eq. 13), written
here in normalised form: distance to the Moon minus r_f, and the radial velocity relative to the Moon.

    solve_fixed_time  for fixed T and theta_i, Newton's method on (alpha, beta) with the state-transition matrix
    family            continuation of that solution along a grid of flight times
    optimise_T        Brent's method for the flight time of least dv along the family
    periselene_guess  a first solution from a periselene condition (no guess of T needed)
    patched_conics    the patched-conic (Hohmann) estimate in the same units and with the same mu

Only direct transfers (arrival at the first close approach to the Moon) are handled well from the guesses
built here; longer transfers need multiple shooting (block 3).
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from . import bcr4bp as b4


# ---------------------------------------------------------------- boundary conditions
def departure(alpha, beta, r_i, mu):
    """State just after a tangential, prograde burn on the circle of radius r_i about the Earth (eq. 14), with
    its derivatives with respect to alpha and beta."""
    vc = math.sqrt((1 - mu) / r_i)
    w = beta * vc - r_i                       # speed in the rotating frame
    ca, sa = math.cos(alpha), math.sin(alpha)
    x0 = np.array([r_i * ca - mu, r_i * sa, -w * sa, w * ca])
    d_alpha = np.array([-r_i * sa, r_i * ca, -w * ca, -w * sa])
    d_beta = np.array([0.0, 0.0, -vc * sa, vc * ca])
    return x0, d_alpha, d_beta


def dv_i(beta, r_i, mu):
    """First burn: (beta - 1) times the circular speed (eq. 10 for the state of eq. 14)."""
    return (beta - 1.0) * math.sqrt((1 - mu) / r_i)


def arrival_residual(st, r_f, mu):
    """(distance to the Moon - r_f, radial velocity relative to the Moon) and its Jacobian with respect to the
    state.  Zero exactly when eq. 13 holds; the radial velocity is the same in the rotating and the inertial
    frame, because the frame's rotation adds only a velocity perpendicular to the radius."""
    xm, y, vx, vy = st[0] - 1 + mu, st[1], st[2], st[3]
    rho = math.hypot(xm, y)
    rdot = (xm * vx + y * vy) / rho
    g = np.array([rho - r_f, rdot])
    J = np.array([[xm / rho, y / rho, 0.0, 0.0],
                  [vx / rho - rdot * xm / rho ** 2, vy / rho - rdot * y / rho ** 2, xm / rho, y / rho]])
    return g, J


def arrival_sense(st, mu):
    """+1 if the spacecraft arrives counter-clockwise (prograde) about the Moon in the inertial sense, -1 if
    clockwise: the sign of the inertial angular momentum relative to the Moon."""
    xm, y = st[0] - 1 + mu, st[1]
    ux, uy = st[2] - y, st[3] + xm            # inertial velocity relative to the Moon
    return 1 if xm * uy - y * ux > 0 else -1


# ---------------------------------------------------------------- the fixed-time problem
def solve_fixed_time(alpha, beta, T, th0=0.0, p=None, radii=None, tol_d=1e-12, tol_v=1e-10, maxit=40,
                     rtol=1e-12, atol=1e-12, max_step_alpha=0.05, max_step_beta=0.002):
    """Newton's method on (alpha, beta) for the two arrival conditions at time T.  Returns a dict; 'ok' is True
    when both residuals are below tolerance (tol_d in length units, 1e-12 l = 0.4 mm; tol_v in l/t, 1e-10 l/t
    = 0.1 mm/s).  At a solution it also returns the tangent d(alpha, beta)/dT of the family, from the implicit
    function theorem (A d(alpha, beta)/dT = -J f(x(T), T)), which Family uses as a predictor."""
    p = b4.params() if p is None else tuple(p)
    mu = p[0]
    r_i, r_f = b4.radii() if radii is None else radii
    hist = []
    for it in range(maxit + 1):
        x0, da, db = departure(alpha, beta, r_i, mu)
        xT, Phi = b4.propagate_stm(x0, 0.0, T, th0, p, rtol=rtol, atol=atol)
        g, J = arrival_residual(xT, r_f, mu)
        hist.append((abs(g[0]), abs(g[1])))
        finite = bool(np.all(np.isfinite(g)))
        A = J @ Phi @ np.column_stack([da, db]) if finite else None
        if finite and abs(g[0]) < tol_d and abs(g[1]) < tol_v:
            res = _result(True, alpha, beta, T, th0, p, r_i, r_f, x0, xT, it, hist)
            try:
                res["tangent"] = np.linalg.solve(A, -J @ np.asarray(b4.eom(T, xT, th0, *p))).tolist()
                res["cond"] = float(np.linalg.cond(A))
            except np.linalg.LinAlgError:
                res["tangent"] = None
            return res
        if it == maxit or not finite:
            break
        try:
            step = np.linalg.solve(A, -g)
        except np.linalg.LinAlgError:
            break
        lam = min(1.0, max_step_alpha / max(abs(step[0]), 1e-300), max_step_beta / max(abs(step[1]), 1e-300))
        alpha, beta = alpha + lam * step[0], beta + lam * step[1]
    return _result(False, alpha, beta, T, th0, p, r_i, r_f, x0, xT, len(hist) - 1, hist)


def _result(ok, alpha, beta, T, th0, p, r_i, r_f, x0, xT, its, hist):
    mu = p[0]
    d1 = dv_i(beta, r_i, mu)
    d2 = b4.dv_arrival(xT, r_f, mu)
    return {"ok": ok, "alpha": float(alpha), "beta": float(beta), "T": float(T), "th0": float(th0),
            "dv_i": float(d1), "dv_f": float(d2), "dv": float(d1 + d2), "x0": x0.tolist(), "xT": xT.tolist(),
            "sense": arrival_sense(xT, mu), "iterations": its, "residual": [float(v) for v in hist[-1]]}


# ---------------------------------------------------------------- one-parameter family in T, and its minimum
class Family:
    """Solutions of the fixed-time problem for one branch, reached by continuation in T from a first solution.
    Newton always starts from the solved flight time nearest to the requested one, stepping at most dT_max."""

    def __init__(self, first, p=None, radii=None, dT_max=0.01, **kw):
        self.p = b4.params() if p is None else tuple(p)
        self.radii = b4.radii() if radii is None else radii
        self.dT_max, self.kw = dT_max, kw
        self.th0 = first["th0"]
        self.sense = first["sense"]
        self.sols = {first["T"]: first}

    def solve(self, T):
        if T in self.sols:
            return self.sols[T]
        T0 = min(self.sols, key=lambda s: abs(s - T))
        n = max(1, math.ceil(abs(T - T0) / self.dT_max))
        cur = self.sols[T0]
        for k in range(1, n + 1):
            Tk = T0 + (T - T0) * k / n
            a0, b0 = cur["alpha"], cur["beta"]
            if cur.get("tangent") is not None:          # first-order predictor along the family
                a0 += cur["tangent"][0] * (Tk - cur["T"])
                b0 += cur["tangent"][1] * (Tk - cur["T"])
            s = solve_fixed_time(a0, b0, Tk, self.th0, self.p, self.radii, **self.kw)
            if not s["ok"] or s["sense"] != self.sense:
                return None
            self.sols[Tk] = s
            cur = s
        return cur

    def dv(self, T):
        s = self.solve(T)
        return s["dv"] if s is not None else float("inf")


def optimise_T(fam, T_lo, T_hi, xatol=1e-10):
    """Least dv along the family on [T_lo, T_hi] (bounded Brent); returns the solution at the minimum."""
    r = minimize_scalar(fam.dv, bounds=(T_lo, T_hi), method="bounded", options={"xatol": xatol, "maxiter": 200})
    s = fam.solve(float(r.x))
    if s is None:
        return None
    s = dict(s)
    s["at_bound"] = bool(min(r.x - T_lo, T_hi - r.x) < 10 * xatol + 1e-9)
    return s


# ---------------------------------------------------------------- first solutions without a guess of T
def first_periselene(alpha, beta, th0, p, t_max, d_max=0.03, r_i=None):
    """First local minimum of the distance to the Moon closer than d_max: (t, state, distance) or None."""
    mu = p[0]
    r_i = b4.radii()[0] if r_i is None else r_i
    x0, _, _ = departure(alpha, beta, r_i, mu)

    def ev(t, s, *a):
        return (s[0] - 1 + mu) * s[2] + s[1] * s[3]
    ev.direction = 1

    def hit(t, s, *a):                       # stop before the Moon's centre (the equations are singular there)
        return math.hypot(s[0] - 1 + mu, s[1]) - 1e-4
    hit.terminal, hit.direction = True, -1
    sol = b4.propagate(x0, 0.0, t_max, th0, p, events=[ev, hit])
    cands = [(float(te), ye) for te, ye in zip(sol.t_events[0], sol.y_events[0])]
    cands += [(float(te), ye) for te, ye in zip(sol.t_events[1], sol.y_events[1])]
    for te, ye in sorted(cands, key=lambda c: c[0]):
        rho = math.hypot(ye[0] - 1 + mu, ye[1])
        if rho < d_max:
            return te, ye, rho
    return None


def periselene_guess(alpha, beta_lo, beta_hi, th0=0.0, p=None, radii=None, t_max=1.6, n=241, d_max=0.03):
    """Scan beta at fixed alpha and return, for each arrival sense found, the beta at which the first
    periselene is exactly at r_f (by Brent's method on the event-located periselene distance), as a solution
    of the fixed-time problem with T equal to that periselene time."""
    p = b4.params() if p is None else tuple(p)
    mu = p[0]
    r_i, r_f = b4.radii() if radii is None else radii
    betas = np.linspace(beta_lo, beta_hi, n)
    rows = []
    for b in betas:
        r = first_periselene(alpha, b, th0, p, t_max, d_max, r_i)
        rows.append(None if r is None else (r[2] - r_f, arrival_sense(r[1], mu)))
    out = {}
    for k in range(n - 1):
        a, b = rows[k], rows[k + 1]
        if a is None or b is None or a[1] != b[1] or a[0] * b[0] > 0:
            continue

        def f(bb):
            r = first_periselene(alpha, bb, th0, p, t_max, d_max, r_i)
            return r[2] - r_f
        bs = brentq(f, betas[k], betas[k + 1], xtol=1e-15, rtol=1e-15, maxiter=200)
        t, st, _ = first_periselene(alpha, bs, th0, p, t_max, d_max, r_i)
        sense = arrival_sense(st, mu)
        if sense in out:
            continue
        s = solve_fixed_time(alpha, bs, t, th0, p, (r_i, r_f))
        if s["ok"]:
            out[sense] = s
    return out


# ---------------------------------------------------------------- patched conics in the same units
def patched_conics(mu, r_i, r_f, r_a=1.0):
    """Hohmann transfer about the Earth (GM = 1 - mu) from r_i to apogee r_a (the Moon's distance, 1, by
    default), then a hyperbola about the Moon (GM = mu) with v_inf = |1 - v_apogee| (the Moon moves at speed 1
    relative to the Earth), circularised at r_f.  Dimensionless: speeds in l/t, time in t.  r_a = 1 -/+ r_f is
    the same estimate for a spacecraft that passes r_f from the Moon's centre on the Earth side (arriving
    counter-clockwise) or the far side (clockwise)."""
    a = (r_i + r_a) / 2
    vc = math.sqrt((1 - mu) / r_i)
    vp = math.sqrt((1 - mu) * (2 / r_i - 1 / a))
    va = math.sqrt((1 - mu) * (2 / r_a - 1 / a))
    vinf = abs(1.0 - va)
    loi = math.sqrt(vinf ** 2 + 2 * mu / r_f) - math.sqrt(mu / r_f)
    return {"tli": vp - vc, "loi": loi, "dv": vp - vc + loi, "v_inf": vinf, "tof": math.pi * math.sqrt(a ** 3 / (1 - mu)),
            "beta": vp / vc}


# ---------------------------------------------------------------- checks of a solution
def min_distances(sol, p=None, n=20000):
    """Closest approaches to the Earth and the Moon along a solution: dense samples, refined by Brent's method on
    the dense-output interpolant (accurate to a few millimetres near the Moon).  For a direct transfer the
    closest approach to the Moon is the arrival itself."""
    p = b4.params() if p is None else tuple(p)
    mu = p[0]
    dense = b4.propagate(np.array(sol["x0"]), 0.0, sol["T"], sol["th0"], p, dense=True)
    ts = np.linspace(0, sol["T"], n)
    Y = dense.sol(ts)
    out = {}
    for name, cx in (("earth", -mu), ("moon", 1 - mu)):
        d = np.hypot(Y[0] - cx, Y[1])
        k = int(np.argmin(d))
        lo, hi = ts[max(k - 1, 0)], ts[min(k + 1, n - 1)]
        r = minimize_scalar(lambda t: float(np.hypot(dense.sol(t)[0] - cx, dense.sol(t)[1])), bounds=(lo, hi),
                            method="bounded", options={"xatol": 1e-13})
        out[name] = (float(r.fun), float(r.x))
    return out
