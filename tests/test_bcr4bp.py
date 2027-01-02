"""Fast unit tests for the planar bicircular four-body model (cr3bp/bcr4bp.py), a few seconds.
Run:  python3 -m pytest -q tests"""
import math
import os
import sys

import numpy as np
import pytest
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from cr3bp import bcr4bp as b4, core  # noqa: E402

P = b4.params()
MU = P[0]


def _random_states(n, seed):
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < n:
        x, y = rng.uniform(-1.6, 1.6), rng.uniform(-1.6, 1.6)
        if math.hypot(x + MU, y) < 0.15 or math.hypot(x - 1 + MU, y) < 0.08:
            continue
        out.append((np.array([x, y, rng.uniform(-0.5, 0.5), rng.uniform(-0.5, 0.5)]), rng.uniform(0, 2 * math.pi)))
    return out


def test_constants():
    assert abs(b4.BENCHMARK["t_s"] / 86400 - 4.34811305) < 1e-8
    assert abs(b4.V_UNITS_KMS["l_over_t"] - 1.0232328) < 1e-7
    assert abs(b4.V_UNITS_KMS["sqrt_gm"] - 1.0245386) < 1e-7
    # Kepler's third law for the Sun about the Earth-Moon barycentre: (1 + omega_s)^2 a_s^3 = m_s + 1.
    # It holds to 4.1e-8, the effect of rounding omega_s to nine digits (1 + omega_s is only 0.0748).
    mu, ms, a_s, om = P
    assert abs((1 + om) ** 2 * a_s ** 3 / (ms + 1) - 1) < 5e-8


def test_reduces_to_cr3bp_without_sun():
    p0 = b4.params(m_s=0.0)
    for st, th0 in _random_states(5, 1):
        a = b4.propagate(st, 0.0, 2.0, th0, p0).y[:, -1]
        s6 = [st[0], st[1], 0.0, st[2], st[3], 0.0]
        c = core.propagate(s6, 2.0, p0[0]).y[:, -1]
        assert np.max(np.abs(a - c[[0, 1, 3, 4]])) < 1e-11


def test_same_as_inertial_formulation():
    for st, th0 in _random_states(5, 2):
        t0, t1 = 0.7, 3.7
        a = b4.propagate(st, t0, t1, th0, P).y[:, -1]
        w0 = b4.rot_to_inertial(st, t0)
        sol = solve_ivp(b4.inertial_rhs, (t0, t1), w0, method="DOP853", args=(th0,) + P, rtol=1e-12, atol=1e-12)
        c = b4.inertial_to_rot(sol.y[:, -1], t1)
        assert np.max(np.abs(a - c)) < 1e-9


def test_energy_balance():
    """dJ4/dt = 2 dOmega4/dt (explicit): integrate the right-hand side as an extra quadrature."""
    def rhs(t, w, th0):
        d = b4.eom(t, w[:4], th0, *P)
        return d + [2 * b4.domega4_dt(w[0], w[1], t, th0, *P)]
    for st, th0 in _random_states(4, 3):
        err = []
        for tol in (1e-11, 1e-13):
            sol = solve_ivp(rhs, (0.0, 3.0), list(st) + [0.0], method="DOP853", args=(th0,), rtol=tol, atol=tol)
            w = sol.y[:, -1]
            err.append(abs(b4.j4(w[:4], 3.0, th0, *P) - b4.j4(st, 0.0, th0, *P) - w[4]))
        # the residual is integration error: small, and it falls as the tolerance is tightened
        assert err[1] < 1e-9 and (err[1] < 1e-12 or err[1] < 0.2 * err[0])


def test_gradient_hessian_and_time_derivative_by_differences():
    h = 1e-6
    for st, th0 in _random_states(5, 4):
        x, y, t = st[0], st[1], 0.9
        g = b4.grad_omega4(x, y, t, th0, *P)
        fx = (b4.omega4(x + h, y, t, th0, *P) - b4.omega4(x - h, y, t, th0, *P)) / (2 * h)
        fy = (b4.omega4(x, y + h, t, th0, *P) - b4.omega4(x, y - h, t, th0, *P)) / (2 * h)
        assert abs(g[0] - fx) < 1e-5 and abs(g[1] - fy) < 1e-5
        H = b4.hess_omega4(x, y, t, th0, *P)
        gxp, gyp = b4.grad_omega4(x + h, y, t, th0, *P)
        gxm, gym = b4.grad_omega4(x - h, y, t, th0, *P)
        assert abs(H[0, 0] - (gxp - gxm) / (2 * h)) < 1e-4 and abs(H[1, 0] - (gyp - gym) / (2 * h)) < 1e-4
        ft = (b4.omega4(x, y, t + h, th0, *P) - b4.omega4(x, y, t - h, th0, *P)) / (2 * h)
        assert abs(b4.domega4_dt(x, y, t, th0, *P) - ft) < 1e-5


def test_stm_by_differences():
    st, th0 = _random_states(1, 5)[0]
    xf, Phi = b4.propagate_stm(st, 0.0, 1.5, th0, P)
    h = 1e-7
    for j in range(4):
        e = np.zeros(4)
        e[j] = h
        fd = (b4.propagate(st + e, 0.0, 1.5, th0, P).y[:, -1] - b4.propagate(st - e, 0.0, 1.5, th0, P).y[:, -1]) / (2 * h)
        assert np.max(np.abs(fd - Phi[:, j])) < 1e-5 * max(1.0, np.max(np.abs(Phi[:, j])))


@pytest.mark.parametrize("alpha", [0.0, 1.0, 2.5, 4.0])
def test_departure_and_arrival_terms(alpha):
    ri, rf = b4.radii()
    st = b4.leo_state(alpha, 1.0, ri, MU)
    assert abs(b4.dv_departure(st, ri, MU)) < 1e-14
    assert np.max(np.abs(b4.psi_departure(st, ri, MU))) < 1e-15
    st2 = b4.leo_state(alpha, 1.4, ri, MU)
    assert abs(b4.dv_departure(st2, ri, MU) - 0.4 * math.sqrt((1 - MU) / ri)) < 1e-13
    # a prograde circular orbit about the Moon: zero arrival burn, psi = 0
    v = math.sqrt(MU / rf)
    x, y = 1 - MU + rf * math.cos(alpha), rf * math.sin(alpha)
    vx, vy = -(v - rf) * math.sin(alpha), (v - rf) * math.cos(alpha)
    assert abs(b4.dv_arrival([x, y, vx, vy], rf, MU)) < 1e-13
    assert np.max(np.abs(b4.psi_arrival([x, y, vx, vy], rf, MU))) < 1e-15
