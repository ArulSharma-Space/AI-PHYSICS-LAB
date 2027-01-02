"""Fast unit tests for the Levi-Civita regularisation (cr3bp/regularize.py), a few seconds.
Run:  python3 -m pytest -q tests"""
import math
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from cr3bp import core, periodic as po, regularize as lc  # noqa: E402

MU = core.MU["earth-moon"]


@pytest.mark.parametrize("k", [1, 2])
def test_round_trip_and_K_zero(k):
    rng = np.random.default_rng(7)
    for _ in range(100):
        st = np.array([rng.uniform(-1.5, 1.5), rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1)])
        w = lc.to_lc(st, MU, k)
        assert np.max(np.abs(lc.from_lc(w, MU, k) - st)) < 1e-13
        assert abs(lc.K_value(w, MU, k)) < 1e-12


@pytest.mark.parametrize("k", [1, 2])
def test_agrees_with_plain_integrator_away_from_primaries(k):
    # a planar orbit that stays > 0.1 from both primaries over the interval
    s0 = np.array([0.82, 0.0, 0.0, 0.0, 0.12, 0.0])
    T = 1.5
    sf = po.flow(s0, T, MU, rtol=1e-13, atol=1e-13)
    xT, Phi, dg = lc.flow(s0[[0, 1, 3, 4]], T, MU, k, rtol=1e-13, atol=1e-13, stm=True)
    assert np.max(np.abs(xT - sf[[0, 1, 3, 4]])) < 1e-10
    _, M = po.flow_stm(s0, T, MU, rtol=1e-13, atol=1e-13)
    M4 = M[np.ix_((0, 1, 3, 4), (0, 1, 3, 4))]
    assert np.max(np.abs(Phi - M4)) / np.max(np.abs(M4)) < 1e-9
    assert abs(dg["dC"]) < 1e-12


def test_near_collision_pass():
    # perpendicular x-axis crossing 1e-9 (about 0.4 m) from the Moon's centre, C = 3.  (A mirror test that
    # integrates backward and forward from this symmetric state is useless: the two runs are mirror images
    # bit for bit, whatever the error.  So test the Jacobi constant, the tolerance change, and a round trip
    # through the pericentre.)
    rp, C = 1e-9, 3.0
    x0 = 1 - MU + rp
    vy = math.sqrt(2 * core.omega(x0, 0.0, 0.0, MU) - C)
    s0 = np.array([x0, 0.0, 0.0, vy])
    f13, _ = lc.flow(s0, 0.3, MU, 2, rtol=1e-13, atol=1e-13)
    f12, _ = lc.flow(s0, 0.3, MU, 2, rtol=1e-12, atol=1e-12)
    assert np.max(np.abs(f13 - f12)) < 1e-11
    # At 1e-9 from the Moon, Omega is 1.2e7, so the Jacobi constant of a double-precision state is defined
    # only to about one unit in the last place of 2 Omega (3.7e-9).
    assert abs(core.jacobi([f13[0], f13[1], 0.0, f13[2], f13[3], 0.0], MU) - C) < 1e-8
    sA, _ = lc.flow(s0, -0.3, MU, 2, rtol=1e-13, atol=1e-13)
    sB, _ = lc.flow(sA, 0.6, MU, 2, rtol=1e-13, atol=1e-13)   # through the pericentre
    sA2, _ = lc.flow(sB, -0.6, MU, 2, rtol=1e-13, atol=1e-13)  # and back
    assert np.max(np.abs(sA2 - sA)) < 1e-12


def test_through_a_collision():
    # start exactly at the collision (u = 0) and integrate out and back in fictitious time
    w0 = lc.collision_state(MU, 2, angle=0.7, h=-1.5)
    out = lc.flow_from_lc(w0, 0.5, MU, 2, rtol=1e-13, atol=1e-13)
    w1 = out.y[:, -1]
    back = lc.flow_from_lc(w1, -0.5, MU, 2, rtol=1e-13, atol=1e-13)
    assert np.max(np.abs(back.y[:4, -1] - w0[:4])) < 1e-11
    assert max(abs(lc.K_value(out.y[:, i], MU, 2)) for i in range(out.y.shape[1])) < 1e-11
