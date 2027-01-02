"""E14: the 52 near-Moon Earth-Moon L2 Lyapunov stability indices with the regularised integrator, a third
method (roadmap day 6; claims PHY-C07, PHY-C27, PHY-C28).

For each of the 52 JPL orbits sampled in E04 that pass inside the Moon's radius:
  LC-far  JPL's listed state is carried half a period to its far crossing with the Levi-Civita integrator
          (regularised at the Moon), corrected there by Newton to JPL's Jacobi constant using only the
          regularised integrator (its own physical state-transition matrix), and the monodromy is computed
          from there at rtol = atol = 1e-12 and 1e-13.  Nothing from E12 is used as input.
  compare with E12's two DOP853 values (A-far: JPL's data; B-far: our family).
Why the listed (near-Moon) crossing gives a different number, with the regularised integrator:
  near-JPL   monodromy from JPL's listed state;
  near-ours  monodromy from our own near-crossing state (LC-far state carried half a period);
  ulp        monodromy from JPL's listed state with x, or vy, changed by one unit in the last place.
These use the same integrator and tolerance (1e-13), so any spread between them comes from the starting
state, not from the integration.

Usage: python3 -I scripts/e14_regularized_stability.py
"""
import json
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

from common import ROOT, dump, load_jpl, out_dir, write_environment  # noqa: E402
from cr3bp import core, regularize as lc  # noqa: E402

MU = core.MU["earth-moon"]
K_MOON = 2


def nu_eig(P):
    lam = float(np.max(np.abs(np.linalg.eigvals(P))))
    return 0.5 * (lam + 1.0 / lam)


def nu_trace(P):
    return abs(float(np.trace(P)) - 2.0) / 2.0


def C4(st):
    return core.jacobi([st[0], st[1], 0.0, st[2], st[3], 0.0], MU)


def lc_correct(x0, vy0, tau, C_target, tol_int=1e-13, tol=1e-12, step_tol=1e-14, maxit=30):
    """Newton for a symmetric planar orbit at fixed Jacobi constant with the regularised integrator only.
    Unknowns (x0, vy0, tau) at a y = 0 crossing with vx = 0; equations y(tau) = vx(tau) = 0 and
    C = C_target.  Same stopping rule as E12 (residual below tol, or Newton step below step_tol)."""
    X = np.array([x0, vy0, tau], float)
    last, step = np.inf, np.inf
    for it in range(maxit):
        s0 = np.array([X[0], 0.0, 0.0, X[1]])
        sf, P, _ = lc.flow(s0, X[2], MU, K_MOON, rtol=tol_int, atol=tol_int, stm=True)
        f = lc.plain_field(sf, MU)
        G = np.array([sf[1], sf[2], C4(s0) - C_target])
        last = float(np.max(np.abs(G)))
        if last < tol:
            return X, it, last, step, "residual"
        g = core.grad_omega(X[0], 0.0, 0.0, MU)
        J = np.array([[P[1, 0], P[1, 3], f[1]],
                      [P[2, 0], P[2, 3], f[2]],
                      [2 * g[0], -2 * X[1], 0.0]])
        dX = np.linalg.solve(J, -G)
        X = X + dX
        step = float(np.max(np.abs(dX)) / np.max(np.abs(X)))
        if it >= 1 and step < step_tol and last < 1e-9:
            return X, it + 1, last, step, "step"
    raise RuntimeError("lc_correct did not converge: residual %.2e, last step %.2e" % (last, step))


def qstats(v):
    v = [x for x in v if x is not None]
    return {"n": len(v), "max": float(np.max(v)), "median": float(np.median(v)), "min": float(np.min(v))}


def main():
    d = out_dir("E14_regularized_stability")
    write_environment(d, sys.argv)
    t0 = time.time()
    jpl = load_jpl("earth-moon_lyapunov_L2.json")
    lunit = float(jpl["system"]["lunit"])
    with open(os.path.join(ROOT, "experiments", "E12_far_crossing_stability", "rows.json")) as fh:
        e12 = [r for r in json.load(fh) if r["inside_moon"]]
    rows = []
    for k, r12 in enumerate(e12):
        i = r12["jpl_index"]
        r = [float(v) for v in jpl["data"][i]]
        s_list = np.array(r[:6])[[0, 1, 3, 4]]
        C, T, nuJ = r[6:]
        row = {"jpl_index": i, "jpl_C": C, "jpl_T": T, "jpl_nu": nuJ, "min_dist_moon_km": r12["min_dist_moon_km"]}
        # far crossing by the regularised integrator, then its own Newton
        s_far0, _ = lc.flow(s_list, T / 2, MU, K_MOON, rtol=1e-13, atol=1e-13)
        X, it, res, step, rule = lc_correct(s_far0[0], s_far0[3], T / 2, C)
        s_far = np.array([X[0], 0.0, 0.0, X[1]])
        row.update({"far_x": float(X[0]), "far_vy": float(X[1]), "period": float(2 * X[2]),
                    "far_dist_km": abs(X[0] - 1 + MU) * lunit, "newton_iterations": it, "newton_residual": res,
                    "newton_last_step": step, "newton_stop": rule,
                    "vx_at_far_before_correction": float(s_far0[2])})
        for tol in (1e-12, 1e-13):
            xT, P, dg = lc.flow(s_far, 2 * X[2], MU, K_MOON, rtol=tol, atol=tol, stm=True)
            row[f"lc_far_{tol:.0e}"] = {"nu_eig": nu_eig(P), "nu_trace": nu_trace(P),
                                        "closure": float(np.max(np.abs(xT - s_far))), "P_max_abs": float(np.max(np.abs(P))),
                                        "n_steps": dg["n_steps"], "dC": dg["dC"]}
        nu = row["lc_far_1e-13"]["nu_eig"]
        a, b = r12["A_far"]["1e-13"], r12["B_far"]
        row["vs_E12_A_far"] = abs(nu - a["nu_eig"]) / a["nu_eig"]
        row["vs_E12_B_far"] = abs(nu - b["nu_eig"]) / b["nu_eig"]
        row["state_vs_E12_A_far"] = max(abs(X[0] - a["x"]), abs(X[1] - a["vy"]))
        row["period_vs_E12_A_far_rel"] = abs(2 * X[2] - a["period"]) / a["period"]
        row["jpl_vs_lc_far"] = abs(nuJ - nu) / nu
        # the near-Moon crossing, same integrator and tolerance
        s_near, _ = lc.flow(s_far, X[2], MU, K_MOON, rtol=1e-13, atol=1e-13)
        near = {}
        for label, st in (("jpl_listed", s_list), ("ours", s_near),
                          ("jpl_x_plus_1ulp", s_list + np.array([math.ulp(s_list[0]), 0, 0, 0])),
                          ("jpl_vy_plus_1ulp", s_list + np.array([0, 0, 0, math.ulp(s_list[3])]))):
            xT, P, dg = lc.flow(st, T, MU, K_MOON, rtol=1e-13, atol=1e-13, stm=True)
            near[label] = {"nu_eig": nu_eig(P), "rel_vs_far": abs(nu_eig(P) - nu) / nu,
                           "closure": float(np.max(np.abs(xT - st))), "P_max_abs": float(np.max(np.abs(P)))}
        row["near"] = near
        row["near_state_ours_minus_jpl"] = [float(v) for v in (s_near - s_list)]
        vals = [v["nu_eig"] for v in near.values()]
        row["near_spread_rel"] = (max(vals) - min(vals)) / nu
        row["ulp_change_rel"] = max(abs(near["jpl_x_plus_1ulp"]["nu_eig"] - near["jpl_listed"]["nu_eig"]),
                                    abs(near["jpl_vy_plus_1ulp"]["nu_eig"] - near["jpl_listed"]["nu_eig"])) / nu
        rows.append(row)
        if k % 10 == 0:
            print(f"[{k + 1}/{len(e12)}] idx {i}: LC-far {nu:.10f}  vs A {row['vs_E12_A_far']:.1e}  vs B "
                  f"{row['vs_E12_B_far']:.1e}  JPL {row['jpl_vs_lc_far']:.1e}  near spread {row['near_spread_rel']:.1e}  "
                  f"t={time.time() - t0:.0f}s", flush=True)
    summ = {
        "n": len(rows), "newton_stops": {s: sum(r["newton_stop"] == s for r in rows) for s in ("residual", "step")},
        "lc_tol_change_rel": qstats([abs(r["lc_far_1e-12"]["nu_eig"] - r["lc_far_1e-13"]["nu_eig"]) / r["lc_far_1e-13"]["nu_eig"] for r in rows]),
        "lc_eig_vs_trace_rel": qstats([abs(r["lc_far_1e-13"]["nu_trace"] - r["lc_far_1e-13"]["nu_eig"]) / r["lc_far_1e-13"]["nu_eig"] for r in rows]),
        "lc_vs_E12_A_far_rel": qstats([r["vs_E12_A_far"] for r in rows]),
        "lc_vs_E12_B_far_rel": qstats([r["vs_E12_B_far"] for r in rows]),
        "lc_state_vs_E12_A_far": qstats([r["state_vs_E12_A_far"] for r in rows]),
        "lc_period_vs_E12_rel": qstats([r["period_vs_E12_A_far_rel"] for r in rows]),
        "lc_closure": qstats([r["lc_far_1e-13"]["closure"] for r in rows]),
        "three_methods_max_rel_spread": max(
            (max(v) - min(v)) / min(v) for v in
            ([r["lc_far_1e-13"]["nu_eig"], e["A_far"]["1e-13"]["nu_eig"], e["B_far"]["nu_eig"]] for r, e in zip(rows, e12))),
        "jpl_vs_lc_far_rel": qstats([r["jpl_vs_lc_far"] for r in rows]),
        "near_jpl_listed_vs_far_rel": qstats([r["near"]["jpl_listed"]["rel_vs_far"] for r in rows]),
        "near_ours_vs_far_rel": qstats([r["near"]["ours"]["rel_vs_far"] for r in rows]),
        "near_spread_rel": qstats([r["near_spread_rel"] for r in rows]),
        "one_ulp_change_rel": qstats([r["ulp_change_rel"] for r in rows]),
        "near_state_ours_minus_jpl_max_abs": qstats([max(abs(v) for v in r["near_state_ours_minus_jpl"]) for r in rows]),
        "runtime_s": time.time() - t0,
    }
    dump(d, "rows.json", rows)
    dump(d, "summary.json", summ)
    print(json.dumps(summ, indent=1, default=float))


if __name__ == "__main__":
    main()
