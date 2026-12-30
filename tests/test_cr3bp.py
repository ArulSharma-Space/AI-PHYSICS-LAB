"""Fast unit tests for the cr3bp library (about 20 s).  Run:  python3 -m pytest -q tests"""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from cr3bp import certified, core, periodic as po  # noqa: E402

MU_EM = core.MU["earth-moon"]


@pytest.mark.parametrize("mu", [1e-7, 9.537e-4, MU_EM, 0.1, 0.5])
def test_lagrange_points_are_equilibria(mu):
    pts = core.lagrange_points(mu)
    for k, p in pts.items():
        g = core.grad_omega(*p, mu)
        assert np.max(np.abs(g)) < 1e-12, (k, g)
    x4, y4, _ = pts["L4"]
    assert abs(core.jacobi((x4, y4, 0, 0, 0, 0), mu) - (3 - mu + mu * mu)) < 1e-13


@pytest.mark.parametrize("mu", [1e-9, 1e-4, MU_EM, 0.3, 0.5])
def test_collinear_c2_exceeds_one(mu):
    pts = core.lagrange_points(mu)
    for k in ("L1", "L2", "L3"):
        assert core.collinear_c2(pts[k][0], mu) > 1.0


def test_routh_value():
    assert abs(core.routh_mu() - (1 - np.sqrt(69) / 9) / 2) < 1e-15


def test_jacobi_conserved_and_stm_matches_finite_differences():
    s0 = np.array([0.85, 0.02, 0.01, 0.01, 0.15, -0.02])
    sol = core.propagate(s0, 2.0, MU_EM, dense=True)
    C = [core.jacobi(sol.sol(t), MU_EM) for t in np.linspace(0, 2.0, 50)]
    assert max(C) - min(C) < 1e-10
    sf, Phi = po.flow_stm(s0, 2.0, MU_EM)
    h = 1e-6
    for j in range(6):
        e = np.zeros(6)
        e[j] = h
        fd = (po.flow(s0 + e, 2.0, MU_EM) - po.flow(s0 - e, 2.0, MU_EM)) / (2 * h)
        assert np.max(np.abs(fd - Phi[:, j])) < 1e-5 * max(1.0, np.max(np.abs(Phi[:, j])))


def test_small_lyapunov_orbit_has_linear_period():
    """A tiny L1 Lyapunov orbit has period close to 2 pi / nu (nu = in-plane linear frequency)."""
    X = po.lyapunov_first(MU_EM, "L1", 1e-5)
    pts = core.lagrange_points(MU_EM)
    lam, nu, nuz, c2 = core.collinear_linear_frequencies(pts["L1"][0], MU_EM)
    assert abs(2 * X[-1] - 2 * np.pi / nu) < 1e-6
    rec, M = po.orbit_record(X, MU_EM, False)
    assert rec["closure"] < 1e-9
    # monodromy of a periodic orbit of a Hamiltonian system: eigenvalues come in pairs (lambda, 1/lambda)
    ev = np.sort(np.abs(np.linalg.eigvals(M)))
    assert abs(ev[0] * ev[-1] - 1) < 1e-6


def test_corrector_refuses_the_trivial_solution(monkeypatch):
    """tau -> 0 solves the periodicity residual trivially (y = xdot = zdot = 0 at t = 0); the
    correctors must not return it.  Here a fake residual whose only root has tau = 0 forces it."""
    def fake_residual(X, mu, spatial):
        F = np.array([X[-1], X[0] - 1.0, X[1]])
        DF = np.array([[0.0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]])
        return F, DF, None, None
    monkeypatch.setattr(po, "residual", fake_residual)
    with pytest.raises(RuntimeError):
        po.correct_fixed(np.array([1.0, 0.0, 0.5, 1.0]), MU_EM, True, fix=2)


def test_certified_enclosure_contains_float_root():
    res = certified.certify_collinear(repr(MU_EM), "L1", 0.8369)
    assert res["certified"]
    x = core.lagrange_points(MU_EM)["L1"][0]
    assert float(res["x_lo"]) - 1e-15 <= x <= float(res["x_hi"]) + 1e-15
    t = certified.certify_triangular(repr(MU_EM))
    assert t["consistent"]
