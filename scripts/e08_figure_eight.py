"""E08 (N-body track, first experiment): the equal-mass figure-eight choreography of the planar
three-body problem (Moore 1993; existence proved by Chenciner & Montgomery 2000).

We start from the widely quoted 8-digit initial conditions (G = m = 1)
    x1 = -x3 = (0.97000436, -0.24308753), x2 = (0, 0),
    v2 = (-0.93240737, -0.86473146), v1 = v3 = -v2/2,   period T ~ 6.32591398,
refine them by Newton's method on the periodicity condition (with the symmetries removed by fixing
x2 = 0 and the momentum to zero), and check: energy and angular momentum conservation, the
choreography property r_{i+1}(t) = r_i(t + T/3), and the monodromy spectrum (the orbit is known to
be linearly stable numerically; Simo).  EXPERIMENTALLY TESTED / reproduction only.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

from common import dump, out_dir, write_environment  # noqa: E402

TOL = 1e-13


def rhs(t, u):
    r = u[:6].reshape(3, 2)
    a = np.zeros((3, 2))
    for i in range(3):
        for j in range(3):
            if i != j:
                dr = r[j] - r[i]
                a[i] += dr / np.linalg.norm(dr) ** 3
    return np.concatenate([u[6:], a.ravel()])


def flow(u0, T):
    sol = solve_ivp(rhs, (0, T), u0, method="DOP853", rtol=TOL, atol=TOL)
    return sol.y[:, -1]


def energy(u):
    r = u[:6].reshape(3, 2)
    v = u[6:].reshape(3, 2)
    K = 0.5 * np.sum(v * v)
    U = -sum(1 / np.linalg.norm(r[i] - r[j]) for i in range(3) for j in range(i + 1, 3))
    return K + U


def ang_mom(u):
    r = u[:6].reshape(3, 2)
    v = u[6:].reshape(3, 2)
    return float(np.sum(r[:, 0] * v[:, 1] - r[:, 1] * v[:, 0]))


def pack(p):
    """p = (x1, y1, vx2, vy2, T): x3 = -x1, x2 = 0, v1 = v3 = -v2/2."""
    x1, y1, vx2, vy2, T = p
    u = np.array([x1, y1, 0, 0, -x1, -y1, -vx2 / 2, -vy2 / 2, vx2, vy2, -vx2 / 2, -vy2 / 2])
    return u, T


def residual(p):
    u, T = pack(p)
    return flow(u, T) - u


def main():
    d = out_dir("E08_figure_eight")
    write_environment(d, sys.argv)
    t0 = time.time()
    p = np.array([0.97000436, -0.24308753, -0.93240737, -0.86473146, 6.32591398])
    r0 = residual(p)
    hist = [float(np.max(np.abs(r0)))]
    # Gauss-Newton on the 12 periodicity equations.  Within this ansatz the solutions form a
    # two-parameter family: scaling (r -> a r, v -> v / sqrt(a), T -> a^1.5 T) and rotation about the
    # origin.  Holding the position of body 1 (x1, y1) at its quoted value removes both; the unknowns
    # are (vx2, vy2, T).
    free = [2, 3, 4]
    for it in range(12):
        r = residual(p)
        J = np.empty((12, len(free)))
        for c, k in enumerate(free):
            h = 1e-7
            e = np.zeros(5)
            e[k] = h
            J[:, c] = (residual(p + e) - residual(p - e)) / (2 * h)
        dp = np.linalg.lstsq(J, -r, rcond=None)[0]
        p[free] = p[free] + dp
        hist.append(float(np.max(np.abs(residual(p)))))
        if hist[-1] < 1e-11 or (len(hist) > 2 and hist[-1] > 0.5 * hist[-2]):
            break
    u0, T = pack(p)
    E0, L0 = energy(u0), ang_mom(u0)
    sol = solve_ivp(rhs, (0, T), u0, method="DOP853", rtol=TOL, atol=TOL, dense_output=True)
    ts = np.linspace(0, T, 601)
    U = sol.sol(ts)
    dE = max(abs(energy(U[:, k]) - E0) for k in range(len(ts)))
    dL = max(abs(ang_mom(U[:, k]) - L0) for k in range(len(ts)))
    # choreography: body 2 at t equals body 1 at t + T/3 (some cyclic order); test both orders
    def r_i(i, t):
        return sol.sol(t % T)[2 * i: 2 * i + 2]
    ch = {}
    for name, perm in (("1->2->3", (0, 1, 2)), ("1->3->2", (0, 2, 1))):
        err = 0.0
        for t in np.linspace(0, T, 97):
            for a, b in ((perm[0], perm[1]), (perm[1], perm[2]), (perm[2], perm[0])):
                err = max(err, float(np.linalg.norm(r_i(b, t) - r_i(a, t + T / 3))))
        ch[name] = err
    # monodromy by central differences (12 x 12), with two step sizes to see the numerical error
    moduli = {}
    for h in (1e-5, 1e-6):
        M = np.empty((12, 12))
        for k in range(12):
            e = np.zeros(12)
            e[k] = h
            M[:, k] = (flow(u0 + e, T) - flow(u0 - e, T)) / (2 * h)
        ev = np.linalg.eigvals(M)
        moduli[str(h)] = sorted(float(abs(x)) for x in ev)
    res = {"initial_guess_residual": hist[0], "newton_residual_history": hist,
           "refined": {"x1": p[0], "y1": p[1], "vx2": p[2], "vy2": p[3], "period": p[4]},
           "energy": E0, "angular_momentum": L0, "max_energy_drift": dE, "max_angmom_drift": dL,
           "choreography_error": ch,
           "monodromy_eigenvalue_moduli_by_fd_step": moduli,
           "max_abs_log_modulus": {h: float(max(abs(np.log(m)) for m in v)) for h, v in moduli.items()},
           "quoted_initial_conditions": "Chenciner-Montgomery / Simo values as widely quoted (8 digits)",
           "runtime_s": round(time.time() - t0, 1)}
    dump(d, "summary.json", res)
    print(res)


if __name__ == "__main__":
    main()
