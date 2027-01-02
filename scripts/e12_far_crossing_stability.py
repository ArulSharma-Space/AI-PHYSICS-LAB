"""E12: stability index of the Earth-Moon L2 Lyapunov orbits, computed from the crossing FAR from the Moon
(roadmap day 4; claim PHY-C07).

Why.  JPL lists the large L2 Lyapunov orbits at their y = 0 crossing next to the Moon: for the 52 orbits
sampled in E04 that pass inside the Moon's radius, that crossing is 824-1721 km from the Moon's centre.  The
monodromy matrix computed from that crossing has entries of order 1e9, and its eigenvalues changed by about
1e-3 (relative) between integration tolerances in E04.  The monodromy from the other crossing is similar to it
(M_far = P^-1 M_near P, with P the half-period state-transition matrix), so it has the same eigenvalues, but
its entries are of order 1e3.

For each of the 200 JPL orbits sampled in E04:
  listed  monodromy from JPL's listed state (as in E04); for the 52 orbits inside the Moon's radius at five
          tolerances, to measure the spread.
  A-far   JPL's state propagated half a period to its other y = 0 crossing; if that crossing is farther from
          the Moon, Newton-corrected there to JPL's Jacobi constant (unknowns x, vy and the half period) and
          the monodromy taken from there.
  B-far   (the 52 orbits only) our own family from E04 (family.csv): the member nearest in C, moved to its
          far crossing and corrected there to JPL's C.  Independent initial data.
The far-crossing monodromy is computed at rtol = atol = 1e-12 and 1e-13.  The stability index is computed
three ways: from the eigenvalues, nu = (|lambda_max| + 1/|lambda_max|)/2 (JPL's definition, as in E04); from
the in-plane trace, nu = |tr M_4 - 2|/2, which needs no eigenvectors (valid when the in-plane pair is real);
and from the reversing symmetry, M = G A^-1 G A with A the half-period matrix and
G = diag(1, -1, 1, -1, 1, -1), which needs only half the integration.

Usage: python3 -I scripts/e12_far_crossing_stability.py [--quick]
       --quick: every fifth sampled orbit only (a smoke test; outputs go to E12_far_crossing_stability_quick).
"""
import csv
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

from common import ROOT, dump, load_jpl, out_dir, write_environment  # noqa: E402
from cr3bp import core, periodic as po  # noqa: E402

MU = core.MU["earth-moon"]
G = np.diag([1.0, -1.0, 1.0, -1.0, 1.0, -1.0])
IN_PLANE = (0, 1, 3, 4)
LISTED_TOLS = (1e-10, 1e-11, 1e-12, 1e-13, 3e-14)


def correct_C(X, C_target, tol_int, tol=1e-12, step_tol=1e-14, maxit=30):
    """Newton for a symmetric planar orbit with fixed Jacobi constant: unknowns X = (x0, vy0, tau), equations
    y(tau) = vx(tau) = 0 and C(x0, vy0) = C_target.  The same equations as cr3bp.periodic.correct_jacobi, with
    the integration tolerance as a parameter.

    Stopping rule.  Started at the far crossing, the equations are evaluated at the crossing next to the
    Moon, where integration noise keeps |vx| near 1e-11 however good X is: the half-period matrix has entries
    up to ~1e6 there, so a change of X at the level of rounding (1e-16) already moves vx by ~1e-10.  So the
    iteration also stops when the Newton step itself is below step_tol (relative to |X|): X is then fixed to
    working precision.  Returns X, iterations, final residual, last step, and which rule stopped it."""
    X = np.array(X, float)
    last, step = np.inf, np.inf
    for it in range(maxit):
        s0 = po.state0(X, False)
        sf, P = po.flow_stm(s0, X[-1], MU, rtol=tol_int, atol=tol_int)
        f = core.eom(0.0, sf, MU)
        Gv = np.array([sf[1], sf[3], core.jacobi(s0, MU) - C_target])
        last = float(np.max(np.abs(Gv)))
        if last < tol:
            return X, it, last, step, "residual"
        DF = np.column_stack([P[np.ix_((1, 3), (0, 4))], [f[1], f[3]]])
        gx = core.grad_omega(s0[0], 0.0, 0.0, MU)
        J = np.vstack([DF, [2 * gx[0], -2 * s0[4], 0.0]])
        dX = np.linalg.solve(J, -Gv)
        X = X + dX
        step = float(np.max(np.abs(dX)) / np.max(np.abs(X)))
        if it >= 1 and step < step_tol and last < 1e-9:
            return X, it + 1, last, step, "step"
    raise RuntimeError("correct_C did not converge: residual %.2e, last step %.2e" % (last, step))


def nu_three_ways(s_far, tau, tol):
    """Stability index from the far-crossing state, by eigenvalues, trace and the symmetric formula."""
    sf, M = po.flow_stm(s_far, 2 * tau, MU, rtol=tol, atol=tol)
    nu_eig, ev = po.stability_index(M)
    M4 = M[np.ix_(IN_PLANE, IN_PLANE)]
    tr = float(np.trace(M4) - 2.0)
    _, A = po.flow_stm(s_far, tau, MU, rtol=tol, atol=tol)
    Msym = G @ np.linalg.solve(A, G @ A)
    nu_sym, _ = po.stability_index(Msym)
    return {"nu_eig": float(nu_eig), "nu_trace": abs(tr) / 2.0, "trace_sign": int(np.sign(tr)),
            "nu_sym": float(nu_sym), "closure": float(np.max(np.abs(sf - s_far))),
            "M_max_abs": float(np.max(np.abs(M))), "A_max_abs": float(np.max(np.abs(A)))}


def moon_distance(s):
    return float(np.hypot(s[0] - 1 + MU, s[1]))


def far_state(s0, tau):
    """Return (state at the crossing farther from the Moon, which: 'listed' or 'other', other-crossing state)."""
    sh = po.flow(s0, tau, MU, rtol=1e-13, atol=1e-13)
    return (sh, "other", sh) if moon_distance(sh) > moon_distance(s0) else (np.array(s0, float), "listed", sh)


def rel(a, b):
    return abs(a - b) / abs(b)


def qstats(v):
    v = [x for x in v if x is not None]
    if not v:
        return None
    return {"n": len(v), "max": float(np.max(v)), "median": float(np.median(v)), "min": float(np.min(v))}


def main():
    quick = "--quick" in sys.argv
    d = out_dir("E12_far_crossing_stability_quick" if quick else "E12_far_crossing_stability")
    write_environment(d, sys.argv)
    t_start = time.time()
    jpl = load_jpl("earth-moon_lyapunov_L2.json")
    R = float(jpl["system"]["radius_secondary"]) / float(jpl["system"]["lunit"])
    lunit = float(jpl["system"]["lunit"])
    with open(os.path.join(ROOT, "experiments", "E04_lyapunov_L2", "comparison_rows.json")) as fh:
        e04 = json.load(fh)
    with open(os.path.join(ROOT, "experiments", "E04_lyapunov_L2", "family.csv")) as fh:
        fam = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(fh)]
    famC = np.array([r["jacobi"] for r in fam])
    if quick:
        e04 = e04[::5]
    rows = []
    for k, r04 in enumerate(e04):
        i = r04["jpl_index"]
        r = [float(v) for v in jpl["data"][i]]
        s0 = np.array(r[:6])
        C, T, nuJ = r[6:]
        inside = r04["min_dist_moon"] <= R
        row = {"jpl_index": i, "jpl_C": C, "jpl_T": T, "jpl_nu": nuJ, "inside_moon": inside,
               "min_dist_moon_km": r04["min_dist_moon"] * lunit,
               "listed_dist_km": moon_distance(s0) * lunit}
        s_far, which, s_other = far_state(s0, T / 2)
        row["far_is"] = which
        row["far_dist_km"] = moon_distance(s_far) * lunit
        row["other_crossing_vx"] = float(s_other[3])
        # listed crossing, several tolerances (inside) or the E04 tolerance (outside)
        tols = LISTED_TOLS if inside else (1e-12,)
        lst = {}
        for tol in tols:
            _, M = po.flow_stm(s0, T, MU, rtol=tol, atol=tol)
            lst["%.0e" % tol] = float(po.stability_index(M)[0])
        row["listed_nu"] = lst
        row["listed_M_max_abs"] = float(np.max(np.abs(M)))
        # A-far
        XA = np.array([s_far[0], s_far[4], T / 2])
        resA = {}
        for tol in ((1e-12, 1e-13, 3e-14) if inside else (1e-12, 1e-13)):
            try:
                X, it, res, step, rule = correct_C(XA, C, tol)
            except (RuntimeError, np.linalg.LinAlgError) as e:
                resA["%.0e" % tol] = {"ok": False, "error": str(e)}
                continue
            out = nu_three_ways(po.state0(X, False), X[-1], tol)
            out.update({"ok": True, "x": float(X[0]), "vy": float(X[1]), "period": float(2 * X[-1]),
                        "newton_iterations": it, "newton_residual": res, "newton_last_step": step,
                        "newton_stop": rule,
                        "moved_x": float(X[0] - s_far[0]), "moved_vy": float(X[1] - s_far[4])})
            resA["%.0e" % tol] = out
        row["A_far"] = resA
        # B-far (inside only): our own family
        if inside:
            j = int(np.argmin(np.abs(famC - C)))
            fX = np.array([fam[j]["x0"], fam[j]["vy0"], fam[j]["period"] / 2])
            fs0 = po.state0(fX, False)
            fs_far, fwhich, _ = far_state(fs0, fX[-1])
            XB = np.array([fs_far[0], fs_far[4], fX[-1]])
            try:
                X, it, res, step, rule = correct_C(XB, C, 1e-13)
                out = nu_three_ways(po.state0(X, False), X[-1], 1e-13)
                out.update({"ok": True, "x": float(X[0]), "vy": float(X[1]), "period": float(2 * X[-1]),
                            "newton_iterations": it, "newton_residual": res, "newton_last_step": step,
                            "newton_stop": rule, "family_member": j,
                            "family_dC": float(fam[j]["jacobi"] - C), "family_far_is": fwhich})
            except (RuntimeError, np.linalg.LinAlgError) as e:
                out = {"ok": False, "error": str(e), "family_member": j}
            row["B_far"] = out
        rows.append(row)
        if k % 10 == 0:
            print(f"[{k + 1}/{len(e04)}] idx {i} inside={inside} nuJ={nuJ:.10g} "
                  f"nuAfar={resA.get('1e-13', {}).get('nu_eig')} t={time.time() - t_start:.0f}s", flush=True)

    # ---------------------------------------------------------------- summaries
    def pick(rw, path):
        cur = rw
        for p in path:
            if not isinstance(cur, dict) or p not in cur:
                return None
            cur = cur[p]
        return cur

    summ = {"mu": MU, "moon_radius_nondim": R, "n_rows": len(rows), "quick": quick}
    for label, sel in (("inside_moon", [rw for rw in rows if rw["inside_moon"]]),
                       ("outside_moon", [rw for rw in rows if not rw["inside_moon"]])):
        ok = [rw for rw in sel if pick(rw, ("A_far", "1e-13", "ok")) and pick(rw, ("A_far", "1e-12", "ok"))]
        s = {"n": len(sel), "n_A_far_ok": len(ok),
             "far_is_other_crossing": sum(rw["far_is"] == "other" for rw in sel)}
        nu = lambda rw: rw["A_far"]["1e-13"]["nu_eig"]  # noqa: E731
        s["A_far_tol_change_rel"] = qstats([rel(rw["A_far"]["1e-12"]["nu_eig"], nu(rw)) for rw in ok])
        s["A_far_eig_vs_trace_rel"] = qstats([rel(rw["A_far"]["1e-13"]["nu_trace"], nu(rw)) for rw in ok])
        s["A_far_eig_vs_sym_rel"] = qstats([rel(rw["A_far"]["1e-13"]["nu_sym"], nu(rw)) for rw in ok])
        s["A_far_period_vs_jpl_rel"] = qstats([rel(rw["A_far"]["1e-13"]["period"], rw["jpl_T"]) for rw in ok])
        s["A_far_closure"] = qstats([rw["A_far"]["1e-13"]["closure"] for rw in ok])
        s["A_far_M_max_abs"] = qstats([rw["A_far"]["1e-13"]["M_max_abs"] for rw in ok])
        s["listed_M_max_abs"] = qstats([rw["listed_M_max_abs"] for rw in sel])
        s["jpl_vs_A_far_rel"] = qstats([rel(rw["jpl_nu"], nu(rw)) for rw in ok])
        s["listed_1e-12_vs_A_far_rel"] = qstats([rel(rw["listed_nu"]["1e-12"], nu(rw)) for rw in ok])
        if label == "inside_moon":
            ok3 = [rw for rw in ok if pick(rw, ("A_far", "3e-14", "ok"))]
            s["A_far_tol_change_1e-13_to_3e-14_rel"] = qstats(
                [rel(rw["A_far"]["3e-14"]["nu_eig"], nu(rw)) for rw in ok3])
            okB = [rw for rw in ok if pick(rw, ("B_far", "ok"))]
            s["n_B_far_ok"] = len(okB)
            s["B_far_vs_A_far_nu_rel"] = qstats([rel(rw["B_far"]["nu_eig"], nu(rw)) for rw in okB])
            s["B_far_vs_A_far_dx"] = qstats([abs(rw["B_far"]["x"] - rw["A_far"]["1e-13"]["x"]) for rw in okB])
            s["B_far_vs_A_far_dvy"] = qstats([abs(rw["B_far"]["vy"] - rw["A_far"]["1e-13"]["vy"]) for rw in okB])
            spread, within = [], 0
            for rw in ok:
                v = list(rw["listed_nu"].values())
                spread.append((max(v) - min(v)) / nu(rw))
                within += min(v) <= rw["jpl_nu"] <= max(v)
            s["listed_spread_over_5_tols_rel"] = qstats(spread)
            s["jpl_within_listed_spread"] = within
            s["jpl_minus_far_sign"] = {"positive": sum(rw["jpl_nu"] > nu(rw) for rw in ok),
                                       "negative": sum(rw["jpl_nu"] < nu(rw) for rw in ok)}
        summ[label] = s
    # JPL's deviation against the closest-approach distance, all rows
    bins = [(0, 1737.1), (1737.1, 3000), (3000, 6000), (6000, 12000), (12000, 1e9)]
    summ["jpl_vs_A_far_by_min_distance_km"] = []
    for lo, hi in bins:
        sel = [rw for rw in rows if lo <= rw["min_dist_moon_km"] < hi and pick(rw, ("A_far", "1e-13", "ok"))]
        summ["jpl_vs_A_far_by_min_distance_km"].append(
            {"range_km": [lo, hi], "stats": qstats([rel(rw["jpl_nu"], rw["A_far"]["1e-13"]["nu_eig"]) for rw in sel])})
    summ["runtime_s"] = time.time() - t_start
    dump(d, "rows.json", rows)
    dump(d, "summary.json", summ)
    plot(d, rows, R * lunit)
    print(json.dumps(summ, indent=1, default=float))


def plot(d, rows, r_moon_km):
    """Static figure: relative deviation from the far-crossing value against the closest approach to the
    Moon.  Palette: slots 1-2 of the lab's categorical order (validated pair); text in text inks."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ok = [rw for rw in rows if rw["A_far"].get("1e-13", {}).get("ok")]
    dist = np.array([rw["min_dist_moon_km"] for rw in ok])
    far = np.array([rw["A_far"]["1e-13"]["nu_eig"] for rw in ok])
    dev_jpl = np.abs(np.array([rw["jpl_nu"] for rw in ok]) - far) / far
    dev_listed = np.abs(np.array([rw["listed_nu"]["1e-12"] for rw in ok]) - far) / far
    floor = 1e-13  # plotting floor for exact agreement
    ink, ink2, grid = "#191919", "#666666", "#e6e6e6"
    fig, ax = plt.subplots(figsize=(7.2, 4.4), dpi=150)
    ax.set_xscale("log")
    ax.set_yscale("log")
    kw = dict(s=30, linewidths=1.2, edgecolors="#ffffff", zorder=3)
    ax.scatter(dist, np.maximum(dev_listed, floor), color="#f47230", label="our value from the listed crossing (tol 1e-12)", **kw)
    ax.scatter(dist, np.maximum(dev_jpl, floor), color="#257de0", label="JPL's listed value", **kw)
    ax.axvline(r_moon_km, color=ink2, lw=1, ls=(0, (4, 3)), zorder=2)
    ax.text(r_moon_km * 1.06, 3e-3, "Moon's radius", color=ink2, fontsize=8, va="top")
    ax.set_xlabel("closest approach to the Moon's centre (km)", color=ink, fontsize=9)
    ax.set_ylabel("|nu - nu_far| / nu_far", color=ink, fontsize=9)
    ax.set_title("Earth-Moon L2 Lyapunov orbits: stability index against the far-crossing value (E12)",
                 color=ink, fontsize=9.5, loc="left")
    ax.grid(True, which="major", color=grid, lw=0.6, zorder=0)
    for sp in ax.spines.values():
        sp.set_color("#bdbdbd")
    ax.tick_params(colors=ink2, labelsize=8)
    ax.legend(fontsize=8, frameon=False, labelcolor=ink, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(d, "deviation_vs_distance.png"))
    plt.close(fig)


if __name__ == "__main__":
    main()
