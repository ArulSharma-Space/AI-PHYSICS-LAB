"""Planar bicircular restricted four-body problem (Sun, Earth, Moon, spacecraft): roadmap day 9.

This is the model of the Earth-Moon transfer benchmark (Topputo 2013; Oshima, Topputo and Yanao 2019, Eqs. 1-5;
literature/EARTH_MOON_TRANSFER_BENCHMARKS.md).  Frame and units as in cr3bp/core.py: the Earth-Moon rotating
frame centred at the Earth-Moon barycentre; unit distance = Earth-Moon distance, unit mass = m_E + m_M, unit
angular velocity of the Earth-Moon line.  The Earth (mass 1 - mu) is at (-mu, 0), the Moon (mass mu) at
(1 - mu, 0).  The Sun (mass m_s) moves on a circle of radius a_s about the barycentre; its angle from the
x axis is theta(t) = theta0 + omega_s t, with omega_s < 0 (it turns clockwise in this frame, once per synodic
month).  The spacecraft moves in the same plane:

    x'' - 2 y' = dOmega4/dx,     y'' + 2 x' = dOmega4/dy,
    Omega4 = Omega3 + m_s / r_s - (m_s / a_s^2) (x cos theta + y sin theta),
    Omega3 = (x^2 + y^2)/2 + (1 - mu)/r1 + mu/r2 + mu (1 - mu)/2.

The last term of Omega4 is the indirect term: the Sun's pull on the barycentre itself.  The model is not
coherent (the Earth and the Moon move on circles that ignore the Sun), which is accepted for the benchmark.
Omega3 includes the constant mu(1 - mu)/2, as in the benchmark papers, so the "Jacobi energy"
C = 2 Omega3 - v^2 used there equals core.jacobi + mu(1 - mu).  C is not conserved here; instead
J4 = 2 Omega4 - v^2 obeys dJ4/dt = 2 dOmega4/dt (explicit time derivative), which the tests check.

Constants (PHY-C34, E16): the values derived from the table of de Almeida Junior et al. (2021), who attribute it
to Simo et al. (1995); very probably those of Topputo 2013's Table 3, which we have not seen.  Two velocity units
are in use (open question OQ-07), so both are offered.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_ivp

GM_EARTH_KM3S2 = 398600.0   # Topputo (2013) footnote, as shown on the publisher's page
GM_MOON_KM3S2 = 4902.0
L_KM = 384405.0
OMEGA_SI = 2.66186135e-6    # 1/s, mean motion of the Earth-Moon line (de Almeida Junior et al. 2021, Table 1)

BENCHMARK = {
    "mu": 0.0121506683,
    "m_s": 328900.541,
    "a_s": 388.811143,
    "omega_s": -0.925195985,
    "l_km": L_KM,
    "t_s": 1.0 / OMEGA_SI,                        # 375,676.97 s = 4.34811305 days
    "R_E_km": 6378.0,
    "R_M_km": 1738.0,
    "h_i_km": 167.0,
    "h_f_km": 100.0,
}
V_UNITS_KMS = {
    "l_over_t": L_KM * OMEGA_SI,                                              # 1.0232328 km/s
    "sqrt_gm": math.sqrt((GM_EARTH_KM3S2 + GM_MOON_KM3S2) / L_KM),          # 1.0245386 km/s
}
RTOL = 1e-12
ATOL = 1e-12


def params(**over):
    """(mu, m_s, a_s, omega_s) with optional overrides, e.g. params(m_s=0.0)."""
    p = dict(BENCHMARK)
    p.update(over)
    return p["mu"], p["m_s"], p["a_s"], p["omega_s"]


def sun_angle(t, th0, om_s):
    return th0 + om_s * t


def sun_position(t, th0, a_s, om_s):
    th = th0 + om_s * t
    return a_s * math.cos(th), a_s * math.sin(th)


# ---------------------------------------------------------------- potential and derivatives
def omega3(x, y, mu):
    r1 = math.hypot(x + mu, y)
    r2 = math.hypot(x - 1 + mu, y)
    return 0.5 * (x * x + y * y) + (1 - mu) / r1 + mu / r2 + 0.5 * mu * (1 - mu)


def omega4(x, y, t, th0, mu, ms, a_s, om_s):
    th = th0 + om_s * t
    c, s = math.cos(th), math.sin(th)
    rs = math.hypot(x - a_s * c, y - a_s * s)
    return omega3(x, y, mu) + ms / rs - ms / a_s ** 2 * (x * c + y * s)


def grad_omega4(x, y, t, th0, mu, ms, a_s, om_s):
    th = th0 + om_s * t
    c, s = math.cos(th), math.sin(th)
    r1 = math.hypot(x + mu, y)
    r2 = math.hypot(x - 1 + mu, y)
    dxs, dys = x - a_s * c, y - a_s * s
    rs = math.hypot(dxs, dys)
    a, b, q, k = (1 - mu) / r1 ** 3, mu / r2 ** 3, ms / rs ** 3, ms / a_s ** 2
    gx = x - a * (x + mu) - b * (x - 1 + mu) - q * dxs - k * c
    gy = y - a * y - b * y - q * dys - k * s
    return gx, gy


def hess_omega4(x, y, t, th0, mu, ms, a_s, om_s):
    th = th0 + om_s * t
    c, s = math.cos(th), math.sin(th)
    H = np.array([[1.0, 0.0], [0.0, 1.0]])
    for (px, py, m) in ((-mu, 0.0, 1 - mu), (1 - mu, 0.0, mu), (a_s * c, a_s * s, ms)):
        dx, dy = x - px, y - py
        r2 = dx * dx + dy * dy
        r = math.sqrt(r2)
        f = m / (r2 * r)
        g = 3 * m / (r2 * r2 * r)
        H[0, 0] += -f + g * dx * dx
        H[1, 1] += -f + g * dy * dy
        H[0, 1] += g * dx * dy
    H[1, 0] = H[0, 1]
    return H


def domega4_dt(x, y, t, th0, mu, ms, a_s, om_s):
    """Explicit time derivative of Omega4 (through the Sun's angle)."""
    # d/dth [m_s/r_s - (m_s/a_s^2)(x c + y s)] = m_s (x s - y c) (1/a_s^2 - a_s/r_s^3).
    # The two terms are each ~2 and cancel to ~1e-2 (only the tidal part is left), and the naive form
    # also cancels a_s^2 c s terms, which cost ~1e-12 relative accuracy (found by E17). So the bracket is
    # evaluated without cancellation: 1/a^2 - a/r^3 = (r - a)(r^2 + r a + a^2)/(a^2 r^3), with
    # r - a = (r^2 - a^2)/(r + a) and r^2 - a^2 = x^2 + y^2 - 2 a (x c + y s) exactly.
    th = th0 + om_s * t
    c, s = math.cos(th), math.sin(th)
    rs = math.hypot(x - a_s * c, y - a_s * s)
    drs = (x * x + y * y - 2.0 * a_s * (x * c + y * s)) / (rs + a_s)
    fac = drs * (rs * rs + rs * a_s + a_s * a_s) / (a_s * a_s * rs ** 3)
    return om_s * ms * (x * s - y * c) * fac


# ---------------------------------------------------------------- equations of motion
def eom(t, st, th0, mu, ms, a_s, om_s):
    x, y, vx, vy = st[0], st[1], st[2], st[3]
    gx, gy = grad_omega4(x, y, t, th0, mu, ms, a_s, om_s)
    return [vx, vy, 2 * vy + gx, -2 * vx + gy]


def eom_stm(t, st, th0, mu, ms, a_s, om_s):
    d = np.empty(20)
    d[:4] = eom(t, st[:4], th0, mu, ms, a_s, om_s)
    A = np.zeros((4, 4))
    A[0, 2] = A[1, 3] = 1.0
    A[2:, :2] = hess_omega4(st[0], st[1], t, th0, mu, ms, a_s, om_s)
    A[2, 3], A[3, 2] = 2.0, -2.0
    d[4:] = (A @ st[4:].reshape(4, 4)).ravel()
    return d


def propagate(st0, t0, t1, th0, p=None, rtol=RTOL, atol=ATOL, dense=False, events=None, method="DOP853"):
    p = params() if p is None else p
    return solve_ivp(eom, (t0, t1), list(st0), method=method, args=(th0,) + tuple(p), rtol=rtol, atol=atol,
                     dense_output=dense, events=events)


def propagate_stm(st0, t0, t1, th0, p=None, rtol=RTOL, atol=ATOL, method="DOP853"):
    p = params() if p is None else p
    y0 = np.concatenate([np.asarray(st0, float), np.eye(4).ravel()])
    sol = solve_ivp(eom_stm, (t0, t1), y0, method=method, args=(th0,) + tuple(p), rtol=rtol, atol=atol)
    return sol.y[:4, -1], sol.y[4:, -1].reshape(4, 4)


# ---------------------------------------------------------------- energies and the benchmark's boundary terms
def jacobi3(st, mu):
    """The benchmark's Jacobi energy C = 2 Omega3 - v^2 (includes mu(1 - mu)); not conserved in this model."""
    return 2 * omega3(st[0], st[1], mu) - (st[2] ** 2 + st[3] ** 2)


def j4(st, t, th0, mu, ms, a_s, om_s):
    return 2 * omega4(st[0], st[1], t, th0, mu, ms, a_s, om_s) - (st[2] ** 2 + st[3] ** 2)


def dv_departure(st, r_i, mu):
    """Oshima et al. (2019) Eq. 10: burn that leaves a circular orbit of radius r_i about the Earth, given the
    state just after the burn (dimensionless)."""
    x, y, vx, vy = st[:4]
    return math.hypot(vx - y, vy + x + mu) - math.sqrt((1 - mu) / r_i)


def dv_arrival(st, r_f, mu):
    """Oshima et al. (2019) Eq. 11: burn into a circular orbit of radius r_f about the Moon, given the state just
    before the burn."""
    x, y, vx, vy = st[:4]
    return math.hypot(vx - y, vy + x + mu - 1) - math.sqrt(mu / r_f)


def psi_departure(st, r_i, mu):
    """Oshima et al. (2019) Eq. 12: on the circle of radius r_i about the Earth, with the velocity relative to
    the Earth (in the inertial sense) perpendicular to the radius."""
    x, y, vx, vy = st[:4]
    return np.array([(x + mu) ** 2 + y * y - r_i ** 2, (x + mu) * (vx - y) + y * (vy + x + mu)])


def psi_arrival(st, r_f, mu):
    """Oshima et al. (2019) Eq. 13, about the Moon."""
    x, y, vx, vy = st[:4]
    return np.array([(x + mu - 1) ** 2 + y * y - r_f ** 2, (x + mu - 1) * (vx - y) + y * (vy + x + mu - 1)])


def leo_state(alpha, beta, r_i, mu):
    """Oshima et al. (2019) Eq. 14: on the circle of radius r_i about the Earth at angle alpha from the
    Earth-Moon line, prograde, with inertial speed beta times the circular speed."""
    v = beta * math.sqrt((1 - mu) / r_i)
    return np.array([r_i * math.cos(alpha) - mu, r_i * math.sin(alpha),
                     -(v - r_i) * math.sin(alpha), (v - r_i) * math.cos(alpha)])


def radii(p_dict=None):
    """Dimensionless radii of the departure and arrival orbits (167 km and 100 km altitude)."""
    b = BENCHMARK if p_dict is None else p_dict
    return (b["R_E_km"] + b["h_i_km"]) / b["l_km"], (b["R_M_km"] + b["h_f_km"]) / b["l_km"]


# ---------------------------------------------------------------- an independent formulation, for tests
def inertial_rhs(t, w, th0, mu, ms, a_s, om_s):
    """The same model written in a NON-rotating frame centred at the Earth-Moon barycentre (which accelerates
    towards the Sun): the Earth and the Moon on the unit circle at angle t, the Sun at angle th0 + (1 + om_s) t,
    and the barycentre's own acceleration m_s r_S / a_s^3 subtracted.  Used only to test eom()."""
    X, Y, VX, VY = w
    c, s = math.cos(t), math.sin(t)
    ths = th0 + (1 + om_s) * t
    bodies = ((-mu * c, -mu * s, 1 - mu), ((1 - mu) * c, (1 - mu) * s, mu),
              (a_s * math.cos(ths), a_s * math.sin(ths), ms))
    ax = ay = 0.0
    for px, py, m in bodies:
        dx, dy = X - px, Y - py
        r3 = (dx * dx + dy * dy) ** 1.5
        ax -= m * dx / r3
        ay -= m * dy / r3
    sx, sy = bodies[2][0], bodies[2][1]
    ax -= ms * sx / a_s ** 3
    ay -= ms * sy / a_s ** 3
    return [VX, VY, ax, ay]


def rot_to_inertial(st, t):
    x, y, vx, vy = st[:4]
    c, s = math.cos(t), math.sin(t)
    ux, uy = vx - y, vy + x          # velocity in the inertial sense, expressed in rotating axes
    return np.array([c * x - s * y, s * x + c * y, c * ux - s * uy, s * ux + c * uy])


def inertial_to_rot(w, t):
    X, Y, VX, VY = w
    c, s = math.cos(t), math.sin(t)
    x, y = c * X + s * Y, -s * X + c * Y
    ux, uy = c * VX + s * VY, -s * VX + c * VY
    return np.array([x, y, ux + y, uy - x])
