"""Levi-Civita regularisation of the planar CR3BP at either primary (roadmap day 5).

Why.  Near a primary the plain equations of motion have an acceleration ~ m/r^2 and a Jacobian ~ m/r^3, so an
explicit integrator needs tiny steps there and its error is concentrated in the close approach.  The
Levi-Civita transformation removes the 1/r singularity: the regularised equations are polynomial in the new
variables apart from the smooth attraction of the *other* primary.

Construction (canonical form, as in Stiefel & Scheifele 1971 and Szebehely 1967, ch. 3).  Rotating frame,
conventions of `core.py` (primary 1 of mass 1 - mu at x = -mu, primary 2 of mass mu at x = 1 - mu).
Canonical momenta px = vx - y, py = vy + x; Hamiltonian

    H = (px^2 + py^2)/2 + y px - x py - (1 - mu)/r1 - mu/r2,      H = -C/2.

Centre the frame on primary k (position x_k, mass m_k; the other primary has mass m_j at X = d, d = -/+1):
X = x - x_k, Y = y.  Levi-Civita:

    X + iY = (u1 + i u2)^2,
    P_X = (u1 p1 - u2 p2) / (2|u|^2),   P_Y = (u2 p1 + u1 p2) / (2|u|^2),

the point transformation extended canonically (p = (dQ/du)^T P).  Then |P|^2 = |p|^2/(4|u|^2),
Y P_X - X P_Y = (u2 p1 - u1 p2)/2 and r_k = |u|^2.  With the Poincare time transformation dt/ds = |u|^2 and
the energy h = -C/2 fixed, the regularised Hamiltonian

    K = |u|^2 (H - h) = |p|^2/8 + |u|^2 (u2 p1 - u1 p2)/2 - x_k (u2 p1 + u1 p2)/2 - m_k
                        - |u|^2 m_j / r_j - h |u|^2

is regular at u = 0.  Motion with K = 0 in the fictitious time s is the physical motion.

Variables.  w = (u1, u2, p1, p2, t, h): the physical time t is carried along (t' = |u|^2) and so is h
(h' = 0), so that the variational equations also describe perturbations that change the Jacobi constant.
For a perturbation dx0 of the physical state, dw0 = DW(x0) dx0 with the h-row dh = grad H(x0) . dx0.  At the
end, the physical state-transition matrix at FIXED physical time T is

    Phi_phys = (DPsi(w_end) Phi_w[0:4, :] - f(x_T) Phi_w[4, :]) DW(x0),

where Psi is the map back to (x, y, vx, vy) and f the plain vector field: a perturbation reaches the end of
the s-interval at physical time T + dt, and -f dt moves it back to time T.

The expressions are derived with sympy at import and compiled with lambdify (common subexpressions
eliminated); no derivative is typed by hand.
"""
from __future__ import annotations

import math

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

from . import core

RTOL = 1e-12
ATOL = 1e-12


# ---------------------------------------------------------------- symbolic derivation (once, at import)
def _build():
    u1, u2, p1, p2, t, h = sp.symbols("u1 u2 p1 p2 t h", real=True)
    xk, mk, mj, d = sp.symbols("x_k m_k m_j d", real=True)
    X = u1 ** 2 - u2 ** 2
    Y = 2 * u1 * u2
    r = u1 ** 2 + u2 ** 2
    rj = sp.sqrt((X - d) ** 2 + Y ** 2)
    K = (p1 ** 2 + p2 ** 2) / 8 + r * (u2 * p1 - u1 * p2) / 2 - xk * (u2 * p1 + u1 * p2) / 2 - mk - r * mj / rj - h * r
    w = [u1, u2, p1, p2, t, h]
    F = sp.Matrix([sp.diff(K, p1), sp.diff(K, p2), -sp.diff(K, u1), -sp.diff(K, u2), r, 0])
    J = F.jacobian(w)
    PX = (u1 * p1 - u2 * p2) / (2 * r)
    PY = (u2 * p1 + u1 * p2) / (2 * r)
    Psi = sp.Matrix([X + xk, Y, PX + Y, PY - X - xk])  # (x, y, vx, vy)
    DPsi = Psi.jacobian([u1, u2, p1, p2])
    args = (u1, u2, p1, p2, t, h, xk, mk, mj, d)
    return (sp.lambdify(args, K, "math", cse=True), sp.lambdify(args, list(F), "math", cse=True),
            sp.lambdify(args, J.tolist(), "math", cse=True), sp.lambdify(args, list(Psi), "math", cse=True),
            sp.lambdify(args, DPsi.tolist(), "math", cse=True))


_K, _F, _J, _PSI, _DPSI = _build()


def params(mu, k):
    """(x_k, m_k, m_j, d) for regularisation at primary k (1: mass 1 - mu at -mu; 2: mass mu at 1 - mu)."""
    if k == 1:
        return (-mu, 1.0 - mu, mu, 1.0)
    if k == 2:
        return (1.0 - mu, mu, 1.0 - mu, -1.0)
    raise ValueError("k must be 1 or 2")


# ---------------------------------------------------------------- transformations
def to_lc(state4, mu, k, t=0.0):
    """Physical planar state (x, y, vx, vy) -> w = (u1, u2, p1, p2, t, h).  Principal square root."""
    x, y, vx, vy = (float(v) for v in state4)
    xk = params(mu, k)[0]
    X, Y = x - xk, y
    u = complex(X, Y) ** 0.5
    u1, u2 = u.real, u.imag
    PX, PY = vx - y, vy + x
    p1 = 2 * (u1 * PX + u2 * PY)
    p2 = 2 * (-u2 * PX + u1 * PY)
    h = -core.jacobi([x, y, 0.0, vx, vy, 0.0], mu) / 2
    return np.array([u1, u2, p1, p2, t, h])


def from_lc(w, mu, k):
    """w -> physical planar state (x, y, vx, vy)."""
    return np.array(_PSI(*w[:6], *params(mu, k)))


def K_value(w, mu, k):
    """Regularised Hamiltonian; 0 on physical motion with the right h."""
    return _K(*w[:6], *params(mu, k))


def plain_field(state4, mu):
    x, y, vx, vy = state4
    f = core.eom(0.0, [x, y, 0.0, vx, vy, 0.0], mu)
    return np.array([f[0], f[1], f[3], f[4]])


def dW_dx(state4, mu, k):
    """6 x 4 Jacobian of the map (x, y, vx, vy) -> w at a physical state (t-row 0, h-row grad H)."""
    w = to_lc(state4, mu, k)
    D = np.array(_DPSI(*w, *params(mu, k)))
    out = np.zeros((6, 4))
    out[0:4] = np.linalg.inv(D)
    x, y, vx, vy = state4
    g = core.grad_omega(x, y, 0.0, mu)
    out[5] = [-g[0], -g[1], vx, vy]
    return out


# ---------------------------------------------------------------- equations of motion in s
def rhs(s, w, pk):
    return _F(*w, *pk)


def rhs_var(s, y, pk):
    w = y[:6]
    out = np.empty(42)
    out[:6] = _F(*w, *pk)
    J = np.array(_J(*w, *pk))
    out[6:] = (J @ y[6:].reshape(6, 6)).ravel()
    return out


def _t_event(T):
    def ev(s, y, pk):
        return y[4] - T
    ev.terminal = True
    ev.direction = 1 if T > 0 else -1
    return ev


def _s_bound(w0, T):
    """Upper end of the s-interval for the first pass.  The fictitious time needed, s_T = integral dt/|u|^2,
    is not known in advance, so the bound is generous; the event t(s) = T stops the integration."""
    return 1e6 * max(T, 1.0)


def flow(state4, T, mu, k, rtol=RTOL, atol=ATOL, stm=False):
    """Integrate the planar CR3BP from a physical state for physical time T (either sign) in Levi-Civita
    variables about primary k.  Returns the physical state at time T (and the 4 x 4 physical state-transition matrix
    if stm=True), plus diagnostics: the fictitious time used, max |K| along the steps, the Jacobi constant
    change, the number of right-hand-side evaluations.

    Two passes: the first finds the fictitious time s_T with t(s_T) = T (event); the second integrates to s_T
    exactly, so the endpoint is an integrator step, not an interpolated value.  The remaining mismatch
    t(s_T) - T (a few 1e-13) is removed to first order with the plain vector field.  min_r_k_at_steps is the
    smallest distance to primary k at the accepted steps, not the true closest approach."""
    pk = params(mu, k)
    w0 = to_lc(state4, mu, k)
    if stm:
        y0 = np.concatenate([w0, np.eye(6).ravel()])
        fun = rhs_var
    else:
        y0 = w0
        fun = rhs
    if T == 0:
        raise ValueError("T must be nonzero")
    sgn = 1.0 if T > 0 else -1.0
    sol1 = solve_ivp(fun, (0.0, sgn * _s_bound(w0, abs(T))), y0, method="DOP853", args=(pk,), rtol=rtol,
                     atol=atol, events=_t_event(T))
    if sol1.status != 1 or len(sol1.t_events[0]) == 0:
        raise RuntimeError("Levi-Civita flow: physical time T not reached (%s)" % sol1.message)
    sT = float(sol1.t_events[0][0])
    sol = solve_ivp(fun, (0.0, sT), y0, method="DOP853", args=(pk,), rtol=rtol, atol=atol)
    if sol.status != 0:
        raise RuntimeError(sol.message)
    yf = sol.y[:, -1]
    wf = yf[:6]
    xf = from_lc(wf, mu, k)
    dtm = wf[4] - T
    fT = plain_field(xf, mu)
    x_T = xf - fT * dtm
    Kmax = max(abs(K_value(sol.y[:6, i], mu, k)) for i in range(sol.y.shape[1]))
    diag = {"s_T": sT, "t_mismatch": float(dtm), "K_max": float(Kmax), "nfev": int(sol.nfev + sol1.nfev),
            "n_steps": int(sol.t.size - 1),
            "dC": float(core.jacobi([*x_T[:2], 0.0, *x_T[2:], 0.0], mu) - core.jacobi([*state4[:2], 0.0, *state4[2:], 0.0], mu)),
            "min_r_k_at_steps": float(np.min(sol.y[0] ** 2 + sol.y[1] ** 2))}  # at step points only
    if not stm:
        return x_T, diag
    Phi_w = yf[6:].reshape(6, 6)
    D_end = np.array(_DPSI(*wf, *pk))
    Phi = (D_end @ Phi_w[0:4, :] - np.outer(fT, Phi_w[4, :])) @ dW_dx(state4, mu, k)
    return x_T, Phi, diag


def flow_from_lc(w0, s_end, mu, k, rtol=RTOL, atol=ATOL, dense=False):
    """Integrate the regularised equations from a given w0 (which may have u = 0, a collision) for fictitious
    time s_end (either sign).  Returns the solve_ivp solution."""
    return solve_ivp(rhs, (0.0, s_end), np.asarray(w0, float), method="DOP853", args=(params(mu, k),),
                     rtol=rtol, atol=atol, dense_output=dense)


def collision_state(mu, k, angle, h):
    """A state AT the collision with primary k (u = 0), leaving in the direction set by `angle` of p, with
    energy h: K = 0 at u = 0 gives |p|^2 = 8 m_k."""
    mk = params(mu, k)[1]
    pm = math.sqrt(8 * mk)
    return np.array([0.0, 0.0, pm * math.cos(angle), pm * math.sin(angle), 0.0, h])
