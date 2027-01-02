"""Unit tests for the two-impulse transfer solver (cr3bp/transfer2.py), a few seconds.
Run:  python3 -m pytest -q tests"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from cr3bp import bcr4bp as b4, transfer2 as tr  # noqa: E402

P0 = b4.params(m_s=0.0)          # benchmark mu, no Sun
MU = P0[0]
R_I, R_F = b4.radii()


def test_departure_is_eq14_with_correct_derivatives():
    rng = np.random.default_rng(1)
    for _ in range(6):
        a, b = rng.uniform(0, 2 * math.pi), rng.uniform(1.0, 1.45)
        x0, da, db = tr.departure(a, b, R_I, MU)
        assert np.allclose(x0, b4.leo_state(a, b, R_I, MU), rtol=0, atol=1e-15)
        # eq. 10 on this state gives (beta - 1) v_circ; eq. 12 holds
        assert abs(b4.dv_departure(x0, R_I, MU) - tr.dv_i(b, R_I, MU)) < 1e-13
        assert np.all(np.abs(b4.psi_departure(x0, R_I, MU)) < 1e-15)
        h = 1e-6
        fa = (tr.departure(a + h, b, R_I, MU)[0] - tr.departure(a - h, b, R_I, MU)[0]) / (2 * h)
        fb = (tr.departure(a, b + h, R_I, MU)[0] - tr.departure(a, b - h, R_I, MU)[0]) / (2 * h)
        assert np.allclose(da, fa, rtol=0, atol=1e-8) and np.allclose(db, fb, rtol=0, atol=1e-8)


def test_arrival_residual_jacobian_and_eq13():
    rng = np.random.default_rng(2)
    for _ in range(6):
        st = np.array([1 - MU + rng.uniform(-0.02, 0.02), rng.uniform(-0.02, 0.02), rng.uniform(-2, 2), rng.uniform(-2, 2)])
        g, J = tr.arrival_residual(st, R_F, MU)
        h = 1e-7
        fd = np.column_stack([(tr.arrival_residual(st + h * e, R_F, MU)[0] - tr.arrival_residual(st - h * e, R_F, MU)[0]) / (2 * h)
                              for e in np.eye(4)])
        assert np.allclose(J, fd, rtol=0, atol=1e-6)
    # on the arrival circle with a purely tangential velocity, both residuals vanish and so does eq. 13
    for ang in (0.3, 2.0, 4.4):
        for sense in (1, -1):
            xm, y = R_F * math.cos(ang), R_F * math.sin(ang)
            u = 2.3 * sense                              # inertial speed relative to the Moon, along the tangent
            ux, uy = -u * math.sin(ang), u * math.cos(ang)
            st = np.array([1 - MU + xm, y, ux + y, uy - xm])   # rotating velocity = inertial - omega x r
            g, _ = tr.arrival_residual(st, R_F, MU)
            # 1e-13, not 1e-14: x - 1 + mu loses ~1e-16 near x = 1, amplified by |v| / rho ~ 500 in the radial velocity
            assert abs(g[0]) < 1e-15 and abs(g[1]) < 1e-13
            assert np.all(np.abs(b4.psi_arrival(st, R_F, MU)) < 1e-14)
            assert tr.arrival_sense(st, MU) == sense
            assert abs(b4.dv_arrival(st, R_F, MU) - (abs(u) - math.sqrt(MU / R_F))) < 1e-13


def test_patched_conics_two_body_limit():
    pc = tr.patched_conics(0.0, R_I, R_F)
    a = (1 + R_I) / 2
    assert abs(pc["tli"] - math.sqrt(1 / R_I) * (math.sqrt(2 / (1 + R_I)) - 1)) < 1e-14
    assert abs(pc["beta"] - math.sqrt(2 / (1 + R_I))) < 1e-14
    assert abs(pc["tof"] - math.pi * a ** 1.5) < 1e-14
    assert abs(pc["loi"] - pc["v_inf"]) < 1e-15                # no Moon: the insertion burn is v_inf


def test_fixed_time_newton_and_tangent():
    # a guess near the counter-clockwise Hohmann-like optimum without the Sun (E18); Newton must converge
    a0, b0, T = math.radians(243.6), 1.40220, 1.0522
    s = tr.solve_fixed_time(a0, b0, T, 0.0, P0)
    assert s["ok"] and s["sense"] == 1 and s["iterations"] <= 8
    xT = np.array(s["xT"])
    psi = b4.psi_arrival(xT, R_F, MU)
    assert abs(psi[0]) < 2 * R_F * 2e-12 and abs(psi[1]) < R_F * 2e-10
    assert abs(s["dv"] - 3.8573) < 2e-4
    # tangent of the family against a central difference of two solves
    h = 2e-4
    sp = tr.solve_fixed_time(s["alpha"], s["beta"], T + h, 0.0, P0)
    sm = tr.solve_fixed_time(s["alpha"], s["beta"], T - h, 0.0, P0)
    fd = [(sp["alpha"] - sm["alpha"]) / (2 * h), (sp["beta"] - sm["beta"]) / (2 * h)]
    assert abs(s["tangent"][0] - fd[0]) < 1e-5 * max(1, abs(fd[0])) and abs(s["tangent"][1] - fd[1]) < 1e-5 * max(1, abs(fd[1]))
