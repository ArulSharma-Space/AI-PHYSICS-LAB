"""E13: validation of the Levi-Civita regularised integrator (cr3bp/regularize.py; roadmap day 5).

Tests, for the Earth-Moon mass ratio:
  1. Transformations: physical state -> regularised -> physical, and K = 0, at 1000 random states per primary.
  2. Agreement with the plain integrator away from the primaries: 20 JPL L1 and 20 JPL L3 Lyapunov orbits,
     one period, regularised at the Earth (k = 1) and at the Moon (k = 2) vs plain DOP853 (all at 1e-13):
     end state, in-plane state-transition matrix, stability index, Jacobi constant.
  3. Near-collision orbits: perpendicular crossings of the x axis at r_p = 1e-3 ... 1e-9 from the Moon's centre
     (C = 3; 1e-9 is 0.39 m): Jacobi constant, tolerance change and a round trip through the pericentre,
     regularised and plain (details in test_near_collisions).
  4. An exact collision orbit (u = 0 at s = 0): out for s = 0.5 and back; K along the way.
  5. Jacobi constant over 1, 5 and 10 periods of a near-Moon L2 Lyapunov orbit (JPL index 0, pericentre
     824 km), regularised vs plain.

Usage: python3 -I scripts/e13_regularization_tests.py
"""
import json
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

from common import dump, load_jpl, out_dir, write_environment  # noqa: E402
from cr3bp import core, periodic as po, regularize as lc  # noqa: E402

MU = core.MU["earth-moon"]
TOL = 1e-13
IP = (0, 1, 3, 4)


def C4(st):
    return core.jacobi([st[0], st[1], 0.0, st[2], st[3], 0.0], MU)


def nu_of(P):
    lam = float(np.max(np.abs(np.linalg.eigvals(P))))
    return 0.5 * (lam + 1.0 / lam)


def min_dists(s0, T):
    from scipy.integrate import solve_ivp
    sol = solve_ivp(core.eom, (0, T), list(s0), method="DOP853", args=(MU,), rtol=1e-12, atol=1e-12,
                    dense_output=True)
    P = sol.sol(np.linspace(0, T, 4000))
    r1 = np.hypot(P[0] + MU, P[1])
    r2 = np.hypot(P[0] - 1 + MU, P[1])
    return float(r1.min()), float(r2.min())


def test_transformations():
    rng = np.random.default_rng(2027)
    out = {}
    for k in (1, 2):
        e_rt, e_K = 0.0, 0.0
        for _ in range(1000):
            st = np.array([rng.uniform(-1.5, 1.5), rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1)])
            w = lc.to_lc(st, MU, k)
            e_rt = max(e_rt, float(np.max(np.abs(lc.from_lc(w, MU, k) - st))))
            e_K = max(e_K, abs(float(lc.K_value(w, MU, k))))
        out[f"k{k}"] = {"round_trip_max": e_rt, "K_max": e_K}
    return out


def test_families():
    out = {}
    for fam in ("L1", "L3"):
        jpl = load_jpl(f"earth-moon_lyapunov_{fam}.json")
        data = jpl["data"]
        idx = np.unique(np.linspace(0, len(data) - 1, 20).round().astype(int))
        rows = []
        for i in idx:
            r = [float(v) for v in data[i]]
            s0 = np.array(r[:6])
            T = r[7]
            sf, M = po.flow_stm(s0, T, MU, rtol=TOL, atol=TOL)
            M4 = M[np.ix_(IP, IP)]
            d1, d2 = min_dists(s0, T)
            row = {"jpl_index": int(i), "C": r[6], "T": T, "min_r1": d1, "min_r2": d2, "nu_plain": nu_of(M4),
                   "dC_plain": float(core.jacobi(sf, MU) - core.jacobi(s0, MU))}
            for k in (1, 2):
                xT, Phi, dg = lc.flow(s0[list(IP)], T, MU, k, rtol=TOL, atol=TOL, stm=True)
                row[f"k{k}"] = {"state_diff": float(np.max(np.abs(xT - sf[list(IP)]))),
                                "stm_rel_diff": float(np.max(np.abs(Phi - M4)) / np.max(np.abs(M4))),
                                "nu_rel_diff": abs(nu_of(Phi) - row["nu_plain"]) / row["nu_plain"],
                                "dC": dg["dC"], "K_max": dg["K_max"], "n_steps": dg["n_steps"]}
            rows.append(row)
        q = lambda key, k: max(rw[f"k{k}"][key] for rw in rows)  # noqa: E731
        out[fam] = {"n": len(rows), "rows": rows,
                    "min_r1_over_family": min(rw["min_r1"] for rw in rows),
                    "min_r2_over_family": min(rw["min_r2"] for rw in rows),
                    **{f"k{k}_max_{key}": q(key, k) for k in (1, 2)
                       for key in ("state_diff", "stm_rel_diff", "nu_rel_diff", "K_max")},
                    "k1_max_abs_dC": max(abs(rw["k1"]["dC"]) for rw in rows),
                    "k2_max_abs_dC": max(abs(rw["k2"]["dC"]) for rw in rows),
                    "plain_max_abs_dC": max(abs(rw["dC_plain"]) for rw in rows)}
    return out


def test_near_collisions():
    """For r_p = 1e-3 ... 1e-9: (a) from the pericentre state s0 forward for t = 0.3: Jacobi constant at the
    end against the C = 3 the state was built for, and the change between tolerances 1e-12 and 1e-13;
    (b) a pass THROUGH the pericentre: s_A = state at t = -0.3 (regularised, backward from s0), then 0.6
    forward from s_A at two tolerances, and back again (round trip).  The plain integrator is run on (a) for
    all r_p and on (b) for r_p >= 1e-7 (at 1e-9 it needs over a million steps per pass).
    Note: a mirror test (backward and forward from the symmetric state s0) is NOT used: the two runs are
    mirror images bit for bit, whatever the error, so it measures nothing."""
    from scipy.integrate import solve_ivp

    def plain(s6, T):
        sol = solve_ivp(core.eom, (0, T), list(s6), method="DOP853", args=(MU,), rtol=TOL, atol=TOL)
        if sol.status != 0:
            raise RuntimeError(sol.message)
        return sol.y[:, -1], int(sol.t.size - 1)

    rows = []
    for rp in (1e-3, 1e-5, 1e-7, 1e-9):
        C = 3.0
        x0 = 1 - MU + rp
        vy = math.sqrt(2 * core.omega(x0, 0.0, 0.0, MU) - C)
        s0 = np.array([x0, 0.0, 0.0, vy])
        ulp_2omega = math.ulp(2 * core.omega(x0, 0.0, 0.0, MU))
        row = {"r_p": rp, "r_p_m": rp * 389703264.829278, "vy_at_pericentre": vy, "ulp_of_2_Omega": ulp_2omega}
        t1 = time.time()
        f13, d13 = lc.flow(s0, 0.3, MU, 2, rtol=TOL, atol=TOL)
        f12, _ = lc.flow(s0, 0.3, MU, 2, rtol=1e-12, atol=1e-12)
        sA, _ = lc.flow(s0, -0.3, MU, 2, rtol=TOL, atol=TOL)
        sB13, dB = lc.flow(sA, 0.6, MU, 2, rtol=TOL, atol=TOL)
        sB12, _ = lc.flow(sA, 0.6, MU, 2, rtol=1e-12, atol=1e-12)
        sA2, _ = lc.flow(sB13, -0.6, MU, 2, rtol=TOL, atol=TOL)
        row["lc"] = {"C_end_minus_C": C4(f13) - C, "tol_change_from_pericentre": float(np.max(np.abs(f13 - f12))),
                     "tol_change_through_pericentre": float(np.max(np.abs(sB13 - sB12))),
                     "round_trip_through_pericentre": float(np.max(np.abs(sA2 - sA))),
                     "C_after_pass_minus_C": C4(sB13) - C,
                     "steps_from_pericentre": d13["n_steps"], "steps_through_pericentre": dB["n_steps"],
                     "seconds": time.time() - t1}
        t1 = time.time()
        pf, nf = plain([x0, 0.0, 0.0, 0.0, vy, 0.0], 0.3)
        row["plain"] = {"C_end_minus_C": C4(pf[list(IP)]) - C, "steps_from_pericentre": nf,
                        "end_state_minus_lc": float(np.max(np.abs(pf[list(IP)] - f13)))}
        if rp >= 1e-7:
            try:
                pB, nB = plain([sA[0], sA[1], 0.0, sA[2], sA[3], 0.0], 0.6)
                row["plain"].update({"through_pericentre_minus_lc": float(np.max(np.abs(pB[list(IP)] - sB13))),
                                     "C_after_pass_minus_C": C4(pB[list(IP)]) - C, "steps_through_pericentre": nB})
            except RuntimeError as e:
                row["plain"]["through_pericentre_failed"] = str(e)
        row["plain"]["seconds"] = time.time() - t1
        rows.append(row)
        print(f"  r_p = {rp:.0e}: LC dC {row['lc']['C_end_minus_C']:.1e} (ulp {ulp_2omega:.1e}), tol change "
              f"{row['lc']['tol_change_through_pericentre']:.1e}, round trip {row['lc']['round_trip_through_pericentre']:.1e}; "
              f"plain dC {row['plain']['C_end_minus_C']:.1e} ({nf} steps)", flush=True)
    return rows


def test_collision():
    h = -1.5
    w0 = lc.collision_state(MU, 2, angle=0.7, h=h)
    out = lc.flow_from_lc(w0, 0.5, MU, 2, rtol=TOL, atol=TOL)
    w1 = out.y[:, -1]
    back = lc.flow_from_lc(w1, -0.5, MU, 2, rtol=TOL, atol=TOL)
    x1 = lc.from_lc(w1, MU, 2)
    return {"h": h, "return_error": float(np.max(np.abs(back.y[:4, -1] - w0[:4]))),
            "K_max": max(abs(float(lc.K_value(out.y[:, i], MU, 2))) for i in range(out.y.shape[1])),
            "physical_time_out": float(w1[4]), "distance_from_moon_out": float(math.hypot(x1[0] - 1 + MU, x1[1])),
            "C_out": C4(x1), "C_expected": -2 * h}


def test_long_run():
    jpl = load_jpl("earth-moon_lyapunov_L2.json")
    r = [float(v) for v in jpl["data"][0]]
    s0 = np.array(r[:6])
    T = r[7]
    out = {"jpl_index": 0, "C": r[6]}
    C0 = core.jacobi(s0, MU)
    for n in (1, 5, 10):
        xT, dg = lc.flow(s0[list(IP)], n * T, MU, 2, rtol=TOL, atol=TOL)
        sf = po.flow(s0, n * T, MU, rtol=TOL, atol=TOL)
        out[f"{n}_periods"] = {"dC_lc": C4(xT) - C0, "dC_plain": float(core.jacobi(sf, MU) - C0),
                               "K_max_lc": dg["K_max"], "lc_vs_plain_state": float(np.max(np.abs(xT - sf[list(IP)])))}
    return out


def main():
    d = out_dir("E13_regularization_tests")
    write_environment(d, sys.argv)
    t0 = time.time()
    summ = {"mu": MU, "tol": TOL}
    print("1. transformations", flush=True)
    summ["transformations"] = test_transformations()
    print("2. families away from the primaries", flush=True)
    fam = test_families()
    summ["families"] = {k: {kk: vv for kk, vv in v.items() if kk != "rows"} for k, v in fam.items()}
    print("3. near-collision orbits", flush=True)
    nc = test_near_collisions()
    summ["near_collision"] = nc
    print("4. exact collision", flush=True)
    summ["collision"] = test_collision()
    print("5. long run", flush=True)
    summ["long_run"] = test_long_run()
    summ["runtime_s"] = time.time() - t0
    dump(d, "family_rows.json", {k: v["rows"] for k, v in fam.items()})
    dump(d, "summary.json", summ)
    print(json.dumps(summ, indent=1, default=float))


if __name__ == "__main__":
    main()
