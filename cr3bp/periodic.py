"""Symmetric periodic orbits of the CR3BP (planar Lyapunov and halo families):
differential correction, pseudo-arclength continuation, monodromy matrix, stability index,
halo bifurcation detection and branch switching.

A symmetric orbit crosses the plane y = 0 perpendicularly twice per period.  Starting at
s0 = (x0, 0, z0, 0, vy0, 0), the half period tau is reached at the next y = 0 crossing, where we
need vx = vz = 0.  Unknowns X = (x0, vy0, tau) (planar) or (x0, z0, vy0, tau) (spatial); the
residual F(X) is (y, vx) or (y, vx, vz) at time tau.  Each family is a curve F(X) = 0, traced by
pseudo-arclength continuation (Keller), so turning points in x0 do not stop it.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_ivp

from . import core

RTOL = 1e-12
ATOL = 1e-12


def _rhs_stm(t, s, mu):
    x, y, z, vx, vy, vz = s[:6]
    out = np.empty(42)
    out[:6] = core.eom(t, s[:6], mu)
    P = s[6:].reshape(6, 6)
    H = core.hess_omega(x, y, z, mu)
    dP = np.empty((6, 6))
    dP[0:3] = P[3:6]
    dP[3:6] = H @ P[0:3]
    dP[3] += 2 * P[4]
    dP[4] -= 2 * P[3]
    out[6:] = dP.ravel()
    return out


def flow_stm(s0, t, mu, rtol=RTOL, atol=ATOL):
    """State and STM at time t (t may be negative)."""
    y0 = np.concatenate([np.asarray(s0, float), np.eye(6).ravel()])
    sol = solve_ivp(_rhs_stm, (0.0, t), y0, method="DOP853", args=(mu,), rtol=rtol, atol=atol)
    if sol.status != 0:
        raise RuntimeError(sol.message)
    yf = sol.y[:, -1]
    return yf[:6], yf[6:].reshape(6, 6)


def flow(s0, t, mu, rtol=RTOL, atol=ATOL):
    sol = solve_ivp(core.eom, (0.0, t), list(s0), method="DOP853", args=(mu,), rtol=rtol, atol=atol)
    if sol.status != 0:
        raise RuntimeError(sol.message)
    return sol.y[:, -1]


def state0(X, spatial):
    if spatial:
        x0, z0, vy0 = X[0], X[1], X[2]
    else:
        x0, z0, vy0 = X[0], 0.0, X[1]
    return np.array([x0, 0.0, z0, 0.0, vy0, 0.0])


def residual(X, mu, spatial):
    """F(X) and its Jacobian DF(X) (2 x 3 planar, 3 x 4 spatial)."""
    tau = X[-1]
    sf, P = flow_stm(state0(X, spatial), tau, mu)
    f = core.eom(0.0, sf, mu)  # (vx, vy, vz, ax, ay, az)
    if spatial:
        rows, cols = (1, 3, 5), (0, 2, 4)
        F = np.array([sf[1], sf[3], sf[5]])
        dt = np.array([f[1], f[3], f[5]])
    else:
        rows, cols = (1, 3), (0, 4)
        F = np.array([sf[1], sf[3]])
        dt = np.array([f[1], f[3]])
    DF = np.column_stack([P[np.ix_(rows, cols)], dt])
    return F, DF, sf, P


def correct_fixed(X, mu, spatial, fix=0, tol=1e-12, maxit=25):
    """Newton with component `fix` of X held constant (square system)."""
    X = np.array(X, float)
    tau0 = X[-1]
    free = [i for i in range(len(X)) if i != fix]
    for it in range(maxit):
        F, DF, _, _ = residual(X, mu, spatial)
        if np.max(np.abs(F)) < tol:
            if X[-1] < 0.5 * tau0:
                raise RuntimeError("correct_fixed collapsed towards the trivial solution tau = 0")
            return X, it
        dX = np.linalg.solve(DF[:, free], -F)
        X[free] += dX
    raise RuntimeError("correct_fixed did not converge: |F| = %.3e" % np.max(np.abs(F)))


def correct_jacobi(X, mu, spatial, C_target, tol=1e-12, maxit=30):
    """Newton on F(X) = 0 together with C(X) = C_target (square system)."""
    X = np.array(X, float)
    tau0 = X[-1]
    for it in range(maxit):
        F, DF, _, _ = residual(X, mu, spatial)
        s0 = state0(X, spatial)
        C = core.jacobi(s0, mu)
        G = np.concatenate([F, [C - C_target]])
        if np.max(np.abs(G)) < tol:
            if X[-1] < 0.5 * tau0:
                raise RuntimeError("correct_jacobi collapsed towards the trivial solution tau = 0")
            return X, it
        gx = core.grad_omega(s0[0], 0.0, s0[2], mu)
        if spatial:
            dC = np.array([2 * gx[0], 2 * gx[2], -2 * s0[4], 0.0])
        else:
            dC = np.array([2 * gx[0], -2 * s0[4], 0.0])
        J = np.vstack([DF, dC])
        X = X + np.linalg.solve(J, -G)
    raise RuntimeError("correct_jacobi did not converge")


def null_vector(DF):
    _, _, Vt = np.linalg.svd(DF)
    return Vt[-1]


def pa_step(X, t, ds, mu, spatial, tol=1e-11, maxit=12):
    """One pseudo-arclength step from (X, tangent t).  Returns (X_new, iterations)."""
    Xp = X + ds * t
    Y = Xp.copy()
    for it in range(maxit):
        F, DF, _, _ = residual(Y, mu, spatial)
        g = np.concatenate([F, [t @ (Y - X) - ds]])
        if np.max(np.abs(g)) < tol:
            # Guard against branch jumping: the corrector must stay close to the predictor, and the
            # half-period must not collapse (tau -> 0 is the trivial solution of the residual, since
            # y = xdot = zdot = 0 at t = 0).  Without this guard one L1-halo run jumped to tau ~ 1e-19.
            if np.linalg.norm(Y - Xp) > 0.5 * abs(ds) + 1e-10 or Y[-1] < 0.5 * X[-1]:
                raise RuntimeError("pseudo-arclength corrector left the branch")
            return Y, it, DF
        J = np.vstack([DF, t])
        Y = Y + np.linalg.solve(J, -g)
        if not np.all(np.isfinite(Y)):
            break
    raise RuntimeError("pseudo-arclength step failed")


def monodromy(X, mu, spatial):
    s0 = state0(X, spatial)
    sf, M = flow_stm(s0, 2 * X[-1], mu)
    return M, float(np.max(np.abs(sf - s0)))


def stability_index(M):
    """nu = (|lambda_max| + 1/|lambda_max|)/2, lambda_max the eigenvalue of largest modulus.
    nu <= 1 iff all eigenvalues lie on the unit circle (linear stability)."""
    ev = np.linalg.eigvals(M)
    lam = np.max(np.abs(ev))
    return 0.5 * (lam + 1.0 / lam), ev


def orbit_record(X, mu, spatial):
    M, closure = monodromy(X, mu, spatial)
    nu, ev = stability_index(M)
    s0 = state0(X, spatial)
    rec = {"x0": X[0], "z0": X[1] if spatial else 0.0, "vy0": X[-2], "period": 2 * X[-1],
           "jacobi": core.jacobi(s0, mu), "stability": nu, "closure": closure}
    if not spatial:
        Mv = M[np.ix_((2, 5), (2, 5))]
        rec["vertical_trace_minus_2"] = float(np.trace(Mv) - 2.0)
    return rec, M


def lyapunov_first(mu, Lname, amp=1e-3):
    """Smallest Lyapunov orbit from the linear solution xi = -A cos(nu t), eta = kappa A sin(nu t)."""
    xL = core.lagrange_points(mu)[Lname][0]
    lam, nu, nuz, c2 = core.collinear_linear_frequencies(xL, mu)
    kappa = (nu * nu + 1 + 2 * c2) / (2 * nu)
    X = np.array([xL - amp, kappa * nu * amp, math.pi / nu])
    X, _ = correct_fixed(X, mu, spatial=False, fix=0)
    return X


def continue_family(X0, mu, spatial, n_steps, ds0=1e-3, ds_max=0.05, ds_min=1e-7, direction=None,
                    stop=None, record_every=1, log=None):
    """Pseudo-arclength continuation.  `direction` fixes the sign of the first tangent (a vector);
    `stop(rec, X)` returning True ends the run.  Returns a list of (X, record) pairs."""
    X = np.array(X0, float)
    _, DF, _, _ = residual(X, mu, spatial)
    t = null_vector(DF)
    if direction is not None and t @ direction < 0:
        t = -t
    out = []
    rec, _ = orbit_record(X, mu, spatial)
    out.append((X.copy(), rec))
    ds = ds0
    k = 0
    while k < n_steps:
        try:
            Y, it, DF = pa_step(X, t, ds, mu, spatial)
        except (RuntimeError, np.linalg.LinAlgError):
            ds *= 0.5
            if ds < ds_min:
                if log:
                    log("continuation stopped: step size below minimum")
                break
            continue
        t_new = null_vector(DF)
        if t_new @ t < 0:
            t_new = -t_new
        X, t = Y, t_new
        k += 1
        if it <= 3:
            ds = min(ds * 1.5, ds_max)
        elif it >= 7:
            ds *= 0.6
        if k % record_every == 0:
            rec, _ = orbit_record(X, mu, spatial)
            out.append((X.copy(), rec))
            if log and k % (10 * record_every) == 0:
                log(f"step {k}: C = {rec['jacobi']:.10f} T = {rec['period']:.8f} nu = {rec['stability']:.4f} ds = {ds:.2e}")
            if stop is not None and stop(rec, X):
                break
    return out


def bifurcation_to_halo(fam, mu, tol=1e-10):
    """Find where the vertical block of the monodromy of a planar family has trace 2 (a pair of
    eigenvalues +1 appears) by secant iteration on the arclength between two recorded orbits."""
    for (Xa, ra), (Xb, rb) in zip(fam[:-1], fam[1:]):
        ga, gb = ra["vertical_trace_minus_2"], rb["vertical_trace_minus_2"]
        if ga * gb < 0:
            break
    else:
        return None
    # secant / bisection in the straight segment parameter, re-corrected with x0 held fixed
    a, b = 0.0, 1.0
    fa, fb = ga, gb
    for _ in range(60):
        c = b - fb * (b - a) / (fb - fa)
        if not (min(a, b) < c < max(a, b)):
            c = 0.5 * (a + b)
        Xc = Xa + c * (Xb - Xa)
        Xc, _ = correct_fixed(Xc, mu, spatial=False, fix=0)
        rc, _ = orbit_record(Xc, mu, spatial=False)
        fc = rc["vertical_trace_minus_2"]
        if abs(fc) < tol:
            return Xc, rc
        if fa * fc < 0:
            b, fb = c, fc
        else:
            a, fa = c, fc
    return Xc, rc


def halo_from_bifurcation(Xb, mu, dz=1e-4, north=True):
    """Branch switching: step out of the planar family along z0 at the bifurcating orbit and
    correct with z0 fixed.  north=True gives z0 > 0 AT THE CROSSING x0 OF Xb (see e05 for how this
    relates to JPL's northern/southern labels)."""
    x0, vy0, tau = Xb
    X = np.array([x0, dz if north else -dz, vy0, tau])
    X, _ = correct_fixed(X, mu, spatial=True, fix=1)
    return X
