"""E17: validation of the planar bicircular four-body model cr3bp/bcr4bp.py (roadmap day 9; claim PHY-C36).

  1. Without the Sun (m_s = 0) the model must give the circular restricted three-body flow of cr3bp/core.py.
  2. With the Sun it must agree with an independent formulation: the same forces written in a non-rotating
     frame centred at the Earth-Moon barycentre (bodies on their prescribed circles; the barycentre's own
     acceleration towards the Sun subtracted), integrated separately and rotated back.
  3. Energy balance: J4 = 2 Omega4 - v^2 must change at the rate 2 dOmega4/dt (explicit); the residual must be
     integration error only, falling with the tolerance.
  4. Derivatives: gradient, Hessian and explicit time derivative of Omega4 against 40-digit arithmetic
     (mpmath), and the state-transition matrix against central differences of the flow.
  5. Scales: the Sun's tidal acceleration at several distances from the barycentre, and how much the
     benchmark's Jacobi energy C changes over 100 days on free trajectories (it is not conserved).

All runs over one sidereal month (2 pi time units = 27.3 days) unless stated.
Usage: python3 -I scripts/e17_bcr4bp_validation.py
"""
import json
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

from common import dump, out_dir, write_environment  # noqa: E402
from cr3bp import bcr4bp as b4, core  # noqa: E402

P = b4.params()
MU, MS, AS, OMS = P
DAY_TU = b4.BENCHMARK["t_s"] / 86400.0


def random_states(n, seed, rmin_e=0.1, rmin_m=0.05):
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < n:
        x, y = rng.uniform(-1.8, 1.8), rng.uniform(-1.8, 1.8)
        if math.hypot(x + MU, y) < rmin_e or math.hypot(x - 1 + MU, y) < rmin_m:
            continue
        out.append((np.array([x, y, rng.uniform(-0.6, 0.6), rng.uniform(-0.6, 0.6)]), rng.uniform(0, 2 * math.pi)))
    return out


def min_dist(sol, n=4000):
    """closest approach to the Earth and the Moon along a dense solution (to flag near-collisions)."""
    ts = np.linspace(sol.t[0], sol.t[-1], n)
    Y = sol.sol(ts)
    return float(np.min(np.hypot(Y[0] + MU, Y[1]))), float(np.min(np.hypot(Y[0] - 1 + MU, Y[1])))


def part1(T=2 * math.pi):
    p0 = b4.params(m_s=0.0)
    errs = []
    for st, th0 in random_states(50, 11):
        a = b4.propagate(st, 0.0, T, th0, p0, dense=True)
        c = core.propagate([st[0], st[1], 0.0, st[2], st[3], 0.0], T, p0[0]).y[:, -1]
        de, dm = min_dist(a)
        errs.append({"err": float(np.max(np.abs(a.y[:, -1] - c[[0, 1, 3, 4]]))), "min_dist_earth": de,
                     "min_dist_moon": dm})
    return errs


def part2(T=2 * math.pi):
    rows = []
    for st, th0 in random_states(50, 12):
        t0 = 0.3
        a = b4.propagate(st, t0, t0 + T, th0, P, dense=True)
        sol = solve_ivp(b4.inertial_rhs, (t0, t0 + T), b4.rot_to_inertial(st, t0), method="DOP853",
                        args=(th0,) + P, rtol=1e-12, atol=1e-12)
        c = b4.inertial_to_rot(sol.y[:, -1], t0 + T)
        de, dm = min_dist(a)
        rows.append({"err": float(np.max(np.abs(a.y[:, -1] - c))), "min_dist_earth": de, "min_dist_moon": dm,
                     "growth": float(np.max(np.abs(a.y[:, -1])))})
    return rows


def part3(T=2 * math.pi):
    def rhs(t, w, th0):
        return b4.eom(t, w[:4], th0, *P) + [2 * b4.domega4_dt(w[0], w[1], t, th0, *P)]
    rows = []
    for st, th0 in random_states(20, 13):
        r = {}
        for tol in (1e-11, 1e-12, 1e-13):
            sol = solve_ivp(rhs, (0.0, T), list(st) + [0.0], method="DOP853", args=(th0,), rtol=tol, atol=tol,
                            dense_output=(tol == 1e-13))
            w = sol.y[:, -1]
            dJ = b4.j4(w[:4], T, th0, *P) - b4.j4(st, 0.0, th0, *P)
            r[f"{tol:.0e}"] = {"residual": float(abs(dJ - w[4])), "dJ4": float(dJ)}
            if tol == 1e-13:
                r["min_dist_earth"], r["min_dist_moon"] = min_dist(sol)
        rows.append(r)
    return rows


def part4():
    mp.mp.dps = 40
    mu, ms, a, om = (mp.mpf(float(v)) for v in P)  # the same binary values as the double code

    def om4(x, y, t, th0):
        th = th0 + om * t
        r1 = mp.sqrt((x + mu) ** 2 + y ** 2)
        r2 = mp.sqrt((x - 1 + mu) ** 2 + y ** 2)
        rs = mp.sqrt((x - a * mp.cos(th)) ** 2 + (y - a * mp.sin(th)) ** 2)
        return ((x * x + y * y) / 2 + (1 - mu) / r1 + mu / r2 + mu * (1 - mu) / 2 + ms / rs
                - ms / a ** 2 * (x * mp.cos(th) + y * mp.sin(th)))
    worst = {"grad": 0.0, "hess": 0.0, "dt": 0.0}
    for st, th0 in random_states(10, 14):
        x, y, t = mp.mpf(float(st[0])), mp.mpf(float(st[1])), mp.mpf(0.9)
        T0 = mp.mpf(float(th0))
        g = b4.grad_omega4(float(x), float(y), 0.9, th0, *P)
        gm = (mp.diff(lambda u: om4(u, y, t, T0), x), mp.diff(lambda u: om4(x, u, t, T0), y))
        worst["grad"] = max(worst["grad"], max(abs(g[i] - float(gm[i])) for i in range(2)))
        H = b4.hess_omega4(float(x), float(y), 0.9, th0, *P)
        Hm = [[mp.diff(lambda u, v: om4(u, v, t, T0), (x, y), (2, 0)), mp.diff(lambda u, v: om4(u, v, t, T0), (x, y), (1, 1))],
              [mp.diff(lambda u, v: om4(u, v, t, T0), (x, y), (1, 1)), mp.diff(lambda u, v: om4(u, v, t, T0), (x, y), (0, 2))]]
        worst["hess"] = max(worst["hess"], max(abs(H[i, j] - float(Hm[i][j])) for i in range(2) for j in range(2)))
        dt = b4.domega4_dt(float(x), float(y), 0.9, th0, *P)
        dtm = float(mp.diff(lambda u: om4(x, y, u, T0), t))
        worst["dt"] = max(worst["dt"], abs(dt - dtm))
        worst["dt_rel"] = max(worst.get("dt_rel", 0.0), abs(dt - dtm) / abs(dtm))
    # STM against central differences
    st, th0 = random_states(1, 15)[0]
    _, Phi = b4.propagate_stm(st, 0.0, 2.0, th0, P, rtol=1e-13, atol=1e-13)
    h = 1e-6
    fd = np.zeros((4, 4))
    for j in range(4):
        e = np.zeros(4)
        e[j] = h
        fd[:, j] = (b4.propagate(st + e, 0.0, 2.0, th0, P, rtol=1e-13, atol=1e-13).y[:, -1]
                    - b4.propagate(st - e, 0.0, 2.0, th0, P, rtol=1e-13, atol=1e-13).y[:, -1]) / (2 * h)
    worst["stm_rel"] = float(np.max(np.abs(Phi - fd)) / np.max(np.abs(Phi)))
    worst["stm_max_abs"] = float(np.max(np.abs(Phi)))
    return worst


def part5():
    tid = {}
    for r in (0.0, 1.0, 1.5, 3.89):
        best = 0.0
        for th in np.linspace(0, 2 * math.pi, 73):
            for ph in np.linspace(0, 2 * math.pi, 73):
                x, y = r * math.cos(ph), r * math.sin(ph)
                g4 = b4.grad_omega4(x, y, 0.0, th, *P)
                g0 = b4.grad_omega4(x, y, 0.0, th, MU, 0.0, AS, OMS)
                best = max(best, math.hypot(g4[0] - g0[0], g4[1] - g0[1]))
        tid[f"r={r}"] = best
    # change of the three-body Jacobi energy C over 100 days, with and without the Sun, on free trajectories
    # that never come within 38,440 km of the Earth or 19,220 km of the Moon and stay within 4 l of the
    # barycentre (closer passes make C huge and say nothing about the Sun)
    T = 100.0 / DAY_TU
    kept, n_all = [], 0
    for st, th0 in random_states(200, 16, rmin_e=0.3, rmin_m=0.1):
        n_all += 1
        sol = b4.propagate(st, 0.0, T, th0, P, rtol=1e-12, atol=1e-12, dense=True)
        if sol.status != 0:
            continue
        ts = np.linspace(0, sol.t[-1], 6000)
        Y = sol.sol(ts)
        if (np.min(np.hypot(Y[0] + MU, Y[1])) < 0.1 or np.min(np.hypot(Y[0] - 1 + MU, Y[1])) < 0.05
                or np.max(np.hypot(Y[0], Y[1])) > 4.0):
            continue
        s0 = b4.propagate(st, 0.0, T, th0, b4.params(m_s=0.0), rtol=1e-12, atol=1e-12)
        si = solve_ivp(b4.inertial_rhs, (0.0, T), b4.rot_to_inertial(st, 0.0), method="DOP853",
                       args=(th0,) + P, rtol=1e-12, atol=1e-12)
        kept.append({"dC_sun": float(b4.jacobi3(sol.y[:, -1], MU) - b4.jacobi3(st, MU)),
                     "dC_sun_inertial": float(b4.jacobi3(b4.inertial_to_rot(si.y[:, -1], T), MU) - b4.jacobi3(st, MU)),
                     "dC_no_sun": float(b4.jacobi3(s0.y[:, -1], MU) - b4.jacobi3(st, MU))})
    a_sun = [abs(k["dC_sun"]) for k in kept]
    a_0 = [abs(k["dC_no_sun"]) for k in kept]
    d_fm = [abs(k["dC_sun"] - k["dC_sun_inertial"]) for k in kept]
    exact = {f"r={r}": MS / AS ** 2 * ((1 - r / AS) ** -2 - 1) for r in (1.0, 1.5, 3.89)}
    return {"sun_tidal_accel_max": tid, "tidal_formula_2ms_r_over_as3": {f"r={r}": 2 * MS * r / AS ** 3 for r in (1.0, 1.5, 3.89)},
            "tidal_ratio_expected_1_plus_1p5r_over_as": {f"r={r}": 1 + 1.5 * r / AS for r in (1.0, 1.5, 3.89)},
            "tidal_exact_near_side": exact,
            "tidal_max_rel_diff_vs_exact": max(abs(tid[k] - exact[k]) / exact[k] for k in exact),
            "jacobi_change_100_days": {"n_started": n_all, "n_kept": len(kept),
                                       "with_sun_median_abs": float(np.median(a_sun)), "with_sun_max_abs": float(np.max(a_sun)),
                                       "with_sun_min_abs": float(np.min(a_sun)),
                                       "without_sun_max_abs": float(np.max(a_0)),
                                       "rotating_vs_inertial_max_abs_diff": float(np.max(d_fm))},
            "sun_period_rotating_days": 2 * math.pi / abs(OMS) * DAY_TU,
            "sun_period_inertial_days": 2 * math.pi / (1 + OMS) * DAY_TU}


L = b4.BENCHMARK["l_km"]
R_E, R_M = b4.BENCHMARK["R_E_km"] / L, b4.BENCHMARK["R_M_km"] / L


def outside(r):
    """True if the trajectory never passes inside the Earth's or the Moon's physical radius."""
    return r["min_dist_earth"] > R_E and r["min_dist_moon"] > R_M


def main():
    d = out_dir("E17_bcr4bp_validation")
    write_environment(d, sys.argv)
    t0 = time.time()
    r1, r2, r3, r4, r5 = part1(), part2(), part3(), part4(), part5()
    summ = {
        "constants": dict(zip(("mu", "m_s", "a_s", "omega_s"), P)),
        "no_sun_vs_cr3bp": {"n": len(r1), "max_err": max(r["err"] for r in r1),
                            "median_err": float(np.median([r["err"] for r in r1])),
                            "min_dist_earth": min(r["min_dist_earth"] for r in r1),
                            "min_dist_moon": min(r["min_dist_moon"] for r in r1)},
        "vs_inertial_formulation": {"n": len(r2), "max_err": max(r["err"] for r in r2),
                                    "median_err": float(np.median([r["err"] for r in r2])),
                                    "min_dist_earth": min(r["min_dist_earth"] for r in r2),
                                    "min_dist_moon": min(r["min_dist_moon"] for r in r2),
                                    "n_outside_bodies": len([r for r in r2 if outside(r)]),
                                    "max_err_outside_bodies": max(r["err"] for r in r2 if outside(r)),
                                    "passing_inside_earth_km": sorted(round(r["min_dist_earth"] * L) for r in r2 if not outside(r)),
                                    "max_err_passing_inside": max([r["err"] for r in r2 if not outside(r)], default=None)},
        "energy_balance": {tol: {"max": max(r[tol]["residual"] for r in r3),
                                 "median": float(np.median([r[tol]["residual"] for r in r3])),
                                 "max_outside_bodies": max(r[tol]["residual"] for r in r3 if outside(r))}
                           for tol in ("1e-11", "1e-12", "1e-13")},
        "energy_balance_n": len(r3), "energy_balance_n_outside_bodies": len([r for r in r3 if outside(r)]),
        "energy_balance_dJ4_range": [min(abs(r["1e-13"]["dJ4"]) for r in r3), max(abs(r["1e-13"]["dJ4"]) for r in r3)],
        "derivatives_vs_40_digits": r4,
        "scales": r5,
        "runtime_s": time.time() - t0,
    }
    dump(d, "summary.json", summ)
    dump(d, "rows.json", {"no_sun": r1, "inertial": r2, "energy": r3})
    print(json.dumps(summ, indent=1, default=float))


if __name__ == "__main__":
    main()
