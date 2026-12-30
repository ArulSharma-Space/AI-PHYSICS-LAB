"""Stable and unstable manifolds ("tubes") of planar Lyapunov orbits, their cuts with Poincare
sections, and refinement of heteroclinic intersection points.

A manifold point with phase theta in [0, 1) is  s(theta T) + side * eps * v(theta) / |v(theta)_pos|,
where v(theta) = Phi(theta T) v0 transports the monodromy eigenvector v0 (eigenvalue lambda > 1 for
the unstable, 1/lambda for the stable manifold) along the orbit.  This is the standard first-order
(linear) approximation of the local manifold; its error is O(eps^2), and eps is reported with every
result.  Unstable manifolds are integrated forward in time, stable ones backward.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

from . import core, periodic as po


class Tube:
    def __init__(self, X, mu, kind, side, eps=1e-6):
        """X: planar periodic orbit (x0, vy0, tau); kind: 'unstable' | 'stable'; side: +1 / -1."""
        self.X, self.mu, self.kind, self.side, self.eps = np.array(X, float), mu, kind, side, eps
        self.s0 = po.state0(self.X, False)
        self.T = 2 * self.X[-1]
        M, _ = po.monodromy(self.X, mu, False)
        ev, V = np.linalg.eig(M)
        k = np.argmax(np.abs(ev)) if kind == "unstable" else np.argmin(np.abs(ev))
        self.lam = float(np.real(ev[k]))
        v = np.real(V[:, k])
        self.v0 = v / np.linalg.norm(v[:3])

    def base(self, theta):
        """Orbit state and transported eigenvector at phase theta (0 <= theta < 1)."""
        t = (theta % 1.0) * self.T
        if t == 0:
            return self.s0.copy(), self.v0.copy()
        sf, P = po.flow_stm(self.s0, t, self.mu)
        return sf, P @ self.v0

    def bases(self, thetas):
        """Vectorised version of base(): one STM integration with t_eval."""
        ts = np.sort(np.asarray(thetas) % 1.0) * self.T
        y0 = np.concatenate([self.s0, np.eye(6).ravel()])
        sol = solve_ivp(po._rhs_stm, (0, self.T), y0, method="DOP853", args=(self.mu,), t_eval=ts,
                        rtol=1e-12, atol=1e-12)
        out = []
        for j in range(len(ts)):
            P = sol.y[6:, j].reshape(6, 6)
            out.append((sol.y[:6, j], P @ self.v0))
        return ts / self.T, out

    def start_point(self, s, v):
        return s + self.side * self.eps * v / np.linalg.norm(v[:3])

    def point(self, theta):
        s, v = self.base(theta)
        return self.start_point(s, v)


def section_cuts(s, mu, direction, x_section, t_max, n_cuts, region=None, r2_min=1e-5):
    """Integrate s (forward if direction > 0, else backward) and return the first n_cuts crossings of
    x = x_section, each as (t, state).  Stops early if the trajectory leaves `region` = (xmin, xmax)
    or comes within r2_min of the smaller primary (treated as a collision)."""
    mu_ = mu
    ev_sec = lambda t, y, mu: y[0] - x_section
    ev_sec.terminal = False
    events = [ev_sec]
    if region is not None:
        ev_left = lambda t, y, mu: y[0] - region[0]
        ev_left.terminal = True
        ev_right = lambda t, y, mu: y[0] - region[1]
        ev_right.terminal = True
        events += [ev_left, ev_right]
    ev_col = lambda t, y, mu: np.sqrt((y[0] - 1 + mu) ** 2 + y[1] ** 2) - r2_min
    ev_col.terminal = True
    events.append(ev_col)
    tf = t_max if direction > 0 else -t_max
    sol = solve_ivp(core.eom, (0.0, tf), list(s), method="DOP853", args=(mu_,), events=events,
                    rtol=1e-12, atol=1e-12)
    cuts = [(float(t), y) for t, y in zip(sol.t_events[0], sol.y_events[0]) if abs(t) > 1e-9]
    ended = "time"
    if region is not None and (len(sol.t_events[1]) or len(sol.t_events[2])):
        ended = "left_region"
    if len(sol.t_events[-1]):
        ended = "collision"
    return cuts[:n_cuts], ended


def segment_intersections(P, Q):
    """All proper intersections between polyline P (n x 2) and polyline Q (m x 2).
    Returns a list of (i, j, a, b): P[i] + a (P[i+1] - P[i]) = Q[j] + b (Q[j+1] - Q[j])."""
    p0, p1 = P[:-1], P[1:]
    q0, q1 = Q[:-1], Q[1:]
    r = p1 - p0
    s = q1 - q0
    out = []
    for i in range(len(p0)):
        rxs = r[i, 0] * s[:, 1] - r[i, 1] * s[:, 0]
        qp = q0 - p0[i]
        with np.errstate(divide="ignore", invalid="ignore"):
            a = (qp[:, 0] * s[:, 1] - qp[:, 1] * s[:, 0]) / rxs
            b = (qp[:, 0] * r[i, 1] - qp[:, 1] * r[i, 0]) / rxs
        hit = np.where((rxs != 0) & (a >= 0) & (a <= 1) & (b >= 0) & (b <= 1))[0]
        for j in hit:
            out.append((i, int(j), float(a[j]), float(b[j])))
    return out


def point_in_polygon(pts, poly):
    """Even-odd rule; pts (n x 2), poly (m x 2, closed or not)."""
    x, y = pts[:, 0][:, None], pts[:, 1][:, None]
    xa, ya = poly[:, 0][None, :], poly[:, 1][None, :]
    xb, yb = np.roll(poly[:, 0], -1)[None, :], np.roll(poly[:, 1], -1)[None, :]
    cond = (ya > y) != (yb > y)
    with np.errstate(divide="ignore", invalid="ignore"):
        xint = (xb - xa) * (y - ya) / (yb - ya) + xa
    return (np.sum(cond & (x < xint), axis=1) % 2) == 1
