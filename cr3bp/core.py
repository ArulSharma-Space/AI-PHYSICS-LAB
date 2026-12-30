"""Circular restricted three-body problem (CR3BP): equations of motion, Jacobi constant,
equilibria, linearisation and variational equations.

Conventions (the same as the NASA/JPL Three-Body Periodic Orbits database, checked in
experiments/E01): rotating frame centred at the barycentre, unit distance between the
primaries, unit total mass, unit angular velocity, G = 1.  The larger primary (mass 1 - mu)
sits at (-mu, 0, 0), the smaller one (mass mu) at (1 - mu, 0, 0).

    x'' - 2 y' = dOmega/dx,   y'' + 2 x' = dOmega/dy,   z'' = dOmega/dz,
    Omega(x, y, z) = (x^2 + y^2)/2 + (1 - mu)/r1 + mu/r2,
    C = 2 Omega - (x'^2 + y'^2 + z'^2)            (Jacobi constant).

Some books (e.g. Koon, Lo, Marsden & Ross) add the constant mu(1 - mu)/2 to Omega, which raises
every Jacobi constant by mu(1 - mu).  Everything in this file uses the convention above.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# Mass ratios used in this lab.  'earth-moon' and 'sun-earth' are the values in the JPL
# periodic-orbit API (fetched 2026-12-30, see experiments/E01); 'sun-jupiter' is the value used
# by Koon et al. (2000), Wilczak & Zglicz'nski (2003) and Capin'ski (2012).
MU = {
    "earth-moon": 1.215058560962404e-02,
    "sun-jupiter": 9.537e-4,
}

RTOL = 1e-12
ATOL = 1e-12


# ---------------------------------------------------------------- potential and its derivatives
def distances(x, y, z, mu):
    r1 = math.sqrt((x + mu) ** 2 + y ** 2 + z ** 2)
    r2 = math.sqrt((x - 1 + mu) ** 2 + y ** 2 + z ** 2)
    return r1, r2


def omega(x, y, z, mu):
    r1, r2 = distances(x, y, z, mu)
    return 0.5 * (x * x + y * y) + (1 - mu) / r1 + mu / r2


def grad_omega(x, y, z, mu):
    r1, r2 = distances(x, y, z, mu)
    a, b = (1 - mu) / r1 ** 3, mu / r2 ** 3
    return (x - a * (x + mu) - b * (x - 1 + mu), y - a * y - b * y, -a * z - b * z)


def hess_omega(x, y, z, mu):
    """Matrix of second derivatives of Omega (3 x 3)."""
    r1, r2 = distances(x, y, z, mu)
    a3, b3 = (1 - mu) / r1 ** 3, mu / r2 ** 3
    a5, b5 = 3 * (1 - mu) / r1 ** 5, 3 * mu / r2 ** 5
    d1 = (x + mu, y, z)
    d2 = (x - 1 + mu, y, z)
    H = np.empty((3, 3))
    for i in range(3):
        for j in range(3):
            H[i, j] = a5 * d1[i] * d1[j] + b5 * d2[i] * d2[j]
        H[i, i] -= a3 + b3
    H[0, 0] += 1.0
    H[1, 1] += 1.0
    return H


def jacobi(state, mu):
    x, y, z, vx, vy, vz = state[:6]
    return 2 * omega(x, y, z, mu) - (vx * vx + vy * vy + vz * vz)


# ---------------------------------------------------------------- equations of motion
def eom(t, s, mu):
    x, y, z, vx, vy, vz = s
    r1 = math.sqrt((x + mu) ** 2 + y * y + z * z)
    r2 = math.sqrt((x - 1 + mu) ** 2 + y * y + z * z)
    a, b = (1 - mu) / r1 ** 3, mu / r2 ** 3
    ax = 2 * vy + x - a * (x + mu) - b * (x - 1 + mu)
    ay = -2 * vx + y - a * y - b * y
    az = -a * z - b * z
    return [vx, vy, vz, ax, ay, az]


_TWO_J = np.array([[0.0, 2.0, 0.0], [-2.0, 0.0, 0.0], [0.0, 0.0, 0.0]])


def jacobian_matrix(s, mu):
    """A(s) with d(delta)/dt = A delta, state order (x, y, z, vx, vy, vz)."""
    A = np.zeros((6, 6))
    A[0:3, 3:6] = np.eye(3)
    A[3:6, 0:3] = hess_omega(s[0], s[1], s[2], mu)
    A[3:6, 3:6] = _TWO_J
    return A


def eom_stm(t, s, mu):
    """State (6) plus state-transition matrix (36, row-major)."""
    ds = np.empty(42)
    ds[:6] = eom(t, s[:6], mu)
    Phi = s[6:].reshape(6, 6)
    ds[6:] = (jacobian_matrix(s[:6], mu) @ Phi).ravel()
    return ds


def propagate(s0, t1, mu, t0=0.0, events=None, dense=False, rtol=RTOL, atol=ATOL, max_step=np.inf):
    return solve_ivp(eom, (t0, t1), list(s0), method="DOP853", args=(mu,), events=events,
                     dense_output=dense, rtol=rtol, atol=atol, max_step=max_step)


def propagate_stm(s0, t1, mu, events=None, rtol=RTOL, atol=ATOL):
    y0 = np.concatenate([np.asarray(s0, float), np.eye(6).ravel()])
    return solve_ivp(eom_stm, (0.0, t1), y0, method="DOP853", args=(mu,), events=events,
                     rtol=rtol, atol=atol)


# ---------------------------------------------------------------- equilibria
def omega_x_axis(x, mu):
    """dOmega/dx on the x axis (y = z = 0)."""
    return x - (1 - mu) * (x + mu) / abs(x + mu) ** 3 - mu * (x - 1 + mu) / abs(x - 1 + mu) ** 3


def lagrange_points(mu):
    """Return {'L1': (x, y, z), ...}.  Collinear points by Brent's method on the three intervals
    where dOmega/dx is strictly increasing (see proofs/collinear_points.md)."""
    f = lambda x: omega_x_axis(x, mu)
    e = 1e-15
    x1 = brentq(f, -mu + e, 1 - mu - e, xtol=1e-16, rtol=4 * np.finfo(float).eps, maxiter=500)
    x2 = brentq(f, 1 - mu + e, 3.0, xtol=1e-16, rtol=4 * np.finfo(float).eps, maxiter=500)
    x3 = brentq(f, -3.0, -mu - e, xtol=1e-16, rtol=4 * np.finfo(float).eps, maxiter=500)
    h = math.sqrt(3) / 2
    return {"L1": (x1, 0.0, 0.0), "L2": (x2, 0.0, 0.0), "L3": (x3, 0.0, 0.0),
            "L4": (0.5 - mu, h, 0.0), "L5": (0.5 - mu, -h, 0.0)}


def collinear_c2(xL, mu):
    r1, r2 = abs(xL + mu), abs(xL - 1 + mu)
    return (1 - mu) / r1 ** 3 + mu / r2 ** 3


def collinear_linear_frequencies(xL, mu):
    """lambda (real saddle rate), nu (in-plane frequency), nu_z (vertical frequency) at a
    collinear point, from c2 (closed form; checked against eigenvalues in E02)."""
    c2 = collinear_c2(xL, mu)
    d = math.sqrt(9 * c2 * c2 - 8 * c2)
    lam = math.sqrt((c2 - 2 + d) / 2)
    nu = math.sqrt((2 - c2 + d) / 2)
    return lam, nu, math.sqrt(c2), c2


def routh_mu():
    """Gascheau-Routh critical mass ratio: L4/L5 linearly stable iff 27 mu (1 - mu) < 1."""
    return 0.5 * (1 - math.sqrt(69) / 9)
