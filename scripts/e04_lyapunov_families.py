"""E04: planar Lyapunov families about L1, L2, L3 (Earth-Moon) by our own continuation, compared
orbit by orbit with the NASA/JPL periodic-orbit database.

Two independent comparisons for ~200 JPL orbits per family (evenly spaced in the JPL list):
 (A) "re-integration": JPL's initial state is integrated with our code for JPL's period; we report
     the closure error |s(T) - s(0)|, our Jacobi constant minus JPL's, and our stability index.
 (B) "re-computation": the nearest member of OUR family is corrected (Newton) to JPL's Jacobi
     constant; we report the differences in x0, vy0, period and stability index.

Usage: python3 -I scripts/e04_lyapunov_families.py L1|L2|L3 [system]
       system defaults to earth-moon (outputs in experiments/E04_lyapunov_<L>); for another JPL system,
       e.g. sun-earth, outputs go to experiments/E04_lyapunov_<system>_<L>.  The keys "outside_moon" /
       "passing_inside_moon" then refer to the secondary body of that system (the Earth for sun-earth).
"""
import csv
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

from common import dump, load_jpl, out_dir, write_environment  # noqa: E402
from cr3bp import core, periodic as po  # noqa: E402

MU = core.MU["earth-moon"]
SETTINGS = {  # continuation settings per (system, family): (first amplitude, initial step, ds_max, max steps)
    ("earth-moon", "L1"): (1e-3, 2e-3, 0.02, 3000),
    ("earth-moon", "L2"): (1e-3, 2e-3, 0.02, 3000),
    ("earth-moon", "L3"): (1e-3, 2e-3, 0.02, 3000),
    ("sun-earth", "L1"): (1e-5, 2e-5, 0.02, 4000),
    ("sun-earth", "L2"): (1e-5, 2e-5, 0.02, 4000),
}


def compare(fam, jpl, n_cmp=200):
    data = jpl["data"]
    idx = np.unique(np.linspace(0, len(data) - 1, n_cmp).round().astype(int))
    ours = []
    for X, _ in fam:
        h = po.flow(po.state0(X, False), X[-1], MU)
        ours.append([X[0], X[1], h[0], h[4]])
    ours = np.array(ours)
    Cfam = np.array([r["jacobi"] for _, r in fam])
    rows = []
    for i in idx:
        r = [float(v) for v in data[i]]
        x, y, z, vx, vy, vz, C, T, nu = r
        s0 = np.array([x, y, z, vx, vy, vz])
        # (A) re-integrate JPL's state for JPL's period
        sf, M = po.flow_stm(s0, T, MU)
        nuA, _ = po.stability_index(M)
        rowA = {"jpl_index": int(i), "jpl_C": C, "jpl_T": T, "jpl_nu": nu,
                "A_closure": float(np.max(np.abs(sf - s0))), "A_dC": core.jacobi(s0, MU) - C,
                "A_nu_rel": abs(nuA - nu) / nu, "min_dist_moon": min_dist_moon(s0, T)}
        # (B) nearest of our orbits, corrected to JPL's Jacobi constant.  JPL sometimes lists the
        # state at the other y = 0 crossing, so compare with both of our crossings.
        dist = np.sqrt(np.minimum((ours[:, 0] - x) ** 2 + (ours[:, 1] - vy) ** 2,
                                  (ours[:, 2] - x) ** 2 + (ours[:, 3] - vy) ** 2))
        k = int(np.argmin(dist))
        rowA["nearest_dist"] = float(dist[k])
        if not (Cfam.min() <= C <= Cfam.max()):
            rowA["B_ok"] = None  # outside the energy range our continuation reached
            rows.append(rowA)
            continue
        try:
            XB, _ = po.correct_jacobi(fam[k][0], MU, False, C)
            moved = float(np.hypot(XB[0] - fam[k][0][0], XB[1] - fam[k][0][1]))
            if moved > 3 * dist[k] + 1e-9:
                raise RuntimeError(f"correction left our family (moved {moved:.2e}, nearest {dist[k]:.2e})")
            recB, _ = po.orbit_record(XB, MU, False)
            half = po.flow(po.state0(XB, False), XB[-1], MU)
            dA = (XB[0] - x, XB[1] - vy)
            dB = (half[0] - x, half[4] - vy)
            dd = dA if max(map(abs, dA)) <= max(map(abs, dB)) else dB
            rowA.update({"B_dx0": dd[0], "B_dvy0": dd[1], "B_T_rel": abs(recB["period"] - T) / T,
                         "B_nu_rel": abs(recB["stability"] - nu) / nu, "B_ok": True,
                         "B_other_crossing": dd is dB})
        except (RuntimeError, np.linalg.LinAlgError) as e:
            rowA.update({"B_ok": False, "B_error": str(e)})
        rows.append(rowA)
    return rows


R_MOON = 1737.1 / 389703.264829278  # JPL radius_secondary / lunit


def min_dist_moon(s0, T, n=20000):
    sol = solve_ivp(core.eom, (0, T), list(s0), method="DOP853", args=(MU,), rtol=1e-12, atol=1e-12,
                    dense_output=True)
    P = sol.sol(np.linspace(0, T, n))
    return float(np.min(np.sqrt((P[0] - 1 + MU) ** 2 + P[1] ** 2 + P[2] ** 2)))


def summarize(rows):
    q = lambda key, rs: ({"max": float(max(abs(r[key]) for r in rs)), "median": float(np.median([abs(r[key]) for r in rs]))}
                         if rs else None)
    out = {"n_compared": len(rows), "n_B_in_range": len([r for r in rows if r.get("B_ok") is not None]),
           "n_B_converged": len([r for r in rows if r.get("B_ok")])}
    for label, rs in (("all", rows), ("outside_moon", [r for r in rows if r["min_dist_moon"] > R_MOON]),
                      ("passing_inside_moon", [r for r in rows if r["min_dist_moon"] <= R_MOON])):
        ok = [r for r in rs if r.get("B_ok")]
        out[label] = {"n": len(rs), "A_closure": q("A_closure", rs), "A_dC": q("A_dC", rs), "A_nu_rel": q("A_nu_rel", rs),
                      "B_dx0": q("B_dx0", ok), "B_dvy0": q("B_dvy0", ok), "B_T_rel": q("B_T_rel", ok),
                      "B_nu_rel": q("B_nu_rel", ok)}
    return out


def main():
    global MU, R_MOON
    L = sys.argv[1]
    system = sys.argv[2] if len(sys.argv) > 2 else "earth-moon"
    d = out_dir(f"E04_lyapunov_{L}" if system == "earth-moon" else f"E04_lyapunov_{system}_{L}")
    write_environment(d, sys.argv)
    jpl = load_jpl(f"{system}_lyapunov_{L}.json")
    MU = float(jpl["system"]["mass_ratio"])
    R_MOON = float(jpl["system"]["radius_secondary"]) / float(jpl["system"]["lunit"])
    Cmin = jpl["limits"]["jacobi"][0]
    amp, ds0, ds_max, nmax = SETTINGS[(system, L)]
    t0 = time.time()
    logf = open(os.path.join(d, "log.txt"), "w")
    log = lambda m: (logf.write(m + "\n"), logf.flush())
    X0 = po.lyapunov_first(MU, L, amp)
    fam = po.continue_family(X0, MU, False, n_steps=nmax, ds0=ds0, ds_max=ds_max,
                             direction=np.array([-1.0, 0.0, 0.0]),
                             stop=lambda rec, X: rec["jacobi"] < Cmin - 1e-3, log=log)
    log(f"family: {len(fam)} orbits, {time.time() - t0:.0f} s")
    with open(os.path.join(d, "family.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["x0", "vy0", "period", "jacobi", "stability", "vertical_trace_minus_2", "closure"])
        for X, r in fam:
            w.writerow([repr(float(X[0])), repr(float(X[1])), repr(float(r["period"])), repr(float(r["jacobi"])),
                        repr(float(r["stability"])), repr(float(r["vertical_trace_minus_2"])), repr(float(r["closure"]))])
    rows = compare(fam, jpl)
    summ = summarize(rows)
    summ.update({"family": f"{system} Lyapunov {L}", "mu": MU, "n_family_orbits": len(fam),
                 "secondary_radius_nondim": R_MOON,
                 "C_range_ours": [float(min(r["jacobi"] for _, r in fam)), float(max(r["jacobi"] for _, r in fam))],
                 "C_range_jpl": jpl["limits"]["jacobi"], "max_closure_ours": float(max(r["closure"] for _, r in fam)),
                 "runtime_s": round(time.time() - t0, 1)})
    dump(d, "comparison_rows.json", rows)
    dump(d, "summary.json", summ)
    log("summary: " + str(summ))
    print(summ)


if __name__ == "__main__":
    main()
