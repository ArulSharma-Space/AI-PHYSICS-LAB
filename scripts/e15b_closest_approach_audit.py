"""E15b: audit of E04's closest-approach values (claim PHY-X13).

E04 (scripts/e04_lyapunov_families.py, min_dist_moon) took the closest approach to the secondary as the
smallest distance over 20,000 equally spaced times along one period.  For the Sun-Earth L2 family, whose
orbits JPL lists at the crossing far from the Earth, the samples are about 35 minutes apart and the pass
near the Earth is fast (about 9 km/s), so the sampled minimum can miss it.

For every orbit that E04 compared, in all four E04 comparison sets, this script refines the closest approach:
the same DOP853 integration (tolerance 1e-13, dense output), then a bounded scalar minimisation of the
distance around every local minimum of the 20,000 samples.  It reports E04's value against the refined one.

Usage: python3 -I scripts/e15b_closest_approach_audit.py
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.optimize import minimize_scalar  # noqa: E402

from common import ROOT, dump, load_jpl, out_dir, write_environment  # noqa: E402
from cr3bp import core  # noqa: E402

SETS = [("earth-moon_lyapunov_L1.json", "E04_lyapunov_L1"), ("earth-moon_lyapunov_L2.json", "E04_lyapunov_L2"),
        ("sun-earth_lyapunov_L1.json", "E04_lyapunov_sun-earth_L1"),
        ("sun-earth_lyapunov_L2.json", "E04_lyapunov_sun-earth_L2")]


def refined_min(s0, T, mu, n=20000):
    sol = solve_ivp(core.eom, (0, T), list(s0), args=(mu,), method="DOP853", rtol=1e-13, atol=1e-13,
                    dense_output=True)
    ts = np.linspace(0, T, n)
    P = sol.sol(ts)
    r = np.sqrt((P[0] - 1 + mu) ** 2 + P[1] ** 2 + P[2] ** 2)

    def dist(t):
        q = sol.sol(t)
        return float(np.sqrt((q[0] - 1 + mu) ** 2 + q[1] ** 2 + q[2] ** 2))
    best = float(r.min())
    for k in np.where((r[1:-1] <= r[:-2]) & (r[1:-1] <= r[2:]))[0] + 1:
        res = minimize_scalar(dist, bounds=(ts[k - 1], ts[k + 1]), method="bounded", options={"xatol": 1e-15})
        best = min(best, float(res.fun))
    return float(r.min()), best


def main():
    d = out_dir("E15b_closest_approach_audit")
    write_environment(d, sys.argv)
    t0 = time.time()
    summ, rows_all = {}, {}
    for fname, ex in SETS:
        J = load_jpl(fname)
        mu, L = float(J["system"]["mass_ratio"]), float(J["system"]["lunit"])
        R = float(J["system"]["radius_secondary"])
        with open(os.path.join(ROOT, "experiments", ex, "comparison_rows.json")) as fh:
            rows = json.load(fh)
        out = []
        for r in rows:
            v = [float(x) for x in J["data"][r["jpl_index"]]]
            resampled, fine = refined_min(np.array(v[:6]), v[7], mu)
            out.append({"jpl_index": r["jpl_index"], "jpl_C": r["jpl_C"], "e04_km": r["min_dist_moon"] * L,
                        "resampled_km": resampled * L, "refined_km": fine * L,
                        "overestimate_rel": r["min_dist_moon"] / fine - 1.0})
        worst = max(out, key=lambda o: o["overestimate_rel"])
        summ[ex] = {"n": len(out), "radius_secondary_km": R,
                    "max_overestimate_rel": worst["overestimate_rel"], "worst": worst,
                    "median_overestimate_rel": float(np.median([o["overestimate_rel"] for o in out])),
                    "min_refined_km": min(o["refined_km"] for o in out),
                    "max_abs_e04_minus_resampled_km": max(abs(o["e04_km"] - o["resampled_km"]) for o in out),
                    "n_inside_radius_e04": sum(o["e04_km"] <= R for o in out),
                    "n_inside_radius_refined": sum(o["refined_km"] <= R for o in out),
                    "n_classification_changes": sum((o["e04_km"] <= R) != (o["refined_km"] <= R) for o in out)}
        rows_all[ex] = out
        print(ex, json.dumps({k: v for k, v in summ[ex].items() if k != "worst"}), f"t={time.time() - t0:.0f}s", flush=True)
    # distance bins of E12 (Earth-Moon L2): does the refinement move any orbit across a bin edge?
    edges = [1737.1, 3000.0, 6000.0, 12000.0]
    em = rows_all["E04_lyapunov_L2"]
    summ["E12_bin_changes"] = sum(int(np.searchsorted(edges, o["e04_km"])) != int(np.searchsorted(edges, o["refined_km"]))
                                  for o in em)
    summ["runtime_s"] = time.time() - t0
    dump(d, "rows.json", rows_all)
    dump(d, "summary.json", summ)
    print(json.dumps(summ, indent=1, default=float))


if __name__ == "__main__":
    main()
