"""E15: the Sun-Earth L2 Lyapunov family past its stall at C = 2.998804 (roadmap day 7; claim PHY-C22).

E04 continued the family with the orbit's y = 0 crossing on the Earth side as the unknown.  Near
C = 2.998804 that crossing is 10,640 km from the Earth's centre, the Newton steps there stopped converging
and the step size fell below its minimum; 50 JPL orbits with C < 2.99975 also failed the comparison.
Here the family is continued from its OTHER crossing (beyond L2, far from the Earth), with the Levi-Civita
integrator regularised at the Earth (cr3bp/regularize.py), and with the periodicity equations written so
that they do not mostly measure the arrival time at the fast near-Earth crossing (see `residual`).  A first
run with the far crossing alone stalled at almost the same place (C = 2.99880297), which is how the second
cause was found.

Steps:
  1. Stall diagnosis: for E04's last orbit, the Newton matrix and the half-period state-transition matrix
     from the near-Earth crossing and from the far crossing (condition numbers, largest entries).
  2. Move E04's last orbit to its far crossing, correct it there, and continue the family by
     pseudo-arclength (unknowns x, vy and the half period at the far crossing) in both directions: up to
     C > 2.99976, over the 50 JPL orbits that failed in E04, and down to C < 2.99838, below JPL's smallest
     C (2.998447).
  3. For all 332 JPL orbits with C < 2.99975 (they include the 57 orbits of E04's sample that failed or lay
     beyond the stall): the family member nearest in C, corrected to JPL's C at the far crossing; period,
     state (at the crossing JPL lists) and stability index against JPL.  The stability index is computed
     twice: regularised (planar monodromy) and plain DOP853 (full 6 x 6 monodromy, which also has the
     vertical pair), both from the far crossing.
  4. Where the family's closest approach to the Earth reaches the Earth's radius as JPL lists it (6,378 km),
     and a figure (closest approach and stability index against C, with JPL's orbits and E04's stall).

Usage: python3 -I scripts/e15_sun_earth_L2_past_stall.py
"""
import csv
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

from common import ROOT, dump, load_jpl, out_dir, write_environment  # noqa: E402
from cr3bp import core, periodic as po, regularize as lc  # noqa: E402

JPL = load_jpl("sun-earth_lyapunov_L2.json")
MU = float(JPL["system"]["mass_ratio"])
LUNIT = float(JPL["system"]["lunit"])
K_EARTH = 2
TOL = 1e-13


def C4(st):
    return core.jacobi([st[0], st[1], 0.0, st[2], st[3], 0.0], MU)


def nu_eig(P):
    lam = float(np.max(np.abs(np.linalg.eigvals(P))))
    return 0.5 * (lam + 1.0 / lam)


def half(X, stm=False, tol=TOL):
    s0 = np.array([X[0], 0.0, 0.0, X[1]])
    return lc.flow(s0, X[2], MU, K_EARTH, rtol=tol, atol=tol, stm=stm)


def residual_plain_form(X):
    """The usual periodicity equations y(tau) = vx(tau) = 0 and their Jacobian (as in E04)."""
    sf, P, _ = half(X, stm=True)
    f = lc.plain_field(sf, MU)
    F = np.array([sf[1], sf[2]])
    DF = np.array([[P[1, 0], P[1, 3], f[1]], [P[2, 0], P[2, 3], f[2]]])
    return F, DF, sf


def residual(X):
    """Equivalent equations G1 = y(tau), G2 = vx(tau) - (ax/vy) y(tau), which vanish exactly when y = vx = 0
    (vy != 0).  At the fast near-Earth crossing both y(tau) and vx(tau) mainly measure WHEN the crossing
    happens (vx changes by ax = 600 per unit time there), so their gradients are almost parallel: singular
    values ~2e5 and ~2e-2 at the stall orbit.  Subtracting the timing part leaves G2 ~ vx at the crossing,
    and the Jacobian's singular values become ~2e3 and ~1.6 (see the stall diagnosis).  The derivative of
    the coefficient ax/vy is left out; it multiplies y(tau), which is zero at the solution."""
    F, DF, sf = residual_plain_form(X)
    f = lc.plain_field(sf, MU)
    a = f[2] / f[1]
    return np.array([F[0], F[1] - a * F[0]]), np.vstack([DF[0], DF[1] - a * DF[0]]), sf


def dC_dX(X):
    g = core.grad_omega(X[0], 0.0, 0.0, MU)
    return np.array([2 * g[0], -2 * X[1], 0.0])


def small_step(dX):
    """Stopping rule when the residual is noise-limited.  The equations are evaluated at the near-Earth
    crossing, where the acceleration is ~600: an arrival-time error of 2e-13 already gives 1e-10 in vx, so
    the residual cannot go below ~1e-10.  The far-crossing state (x, vy) is then fixed to a few units in the
    last place (steps < 2e-14) and the half period to ~1e-12 (steps < 5e-12)."""
    return abs(dX[0]) < 2e-14 and abs(dX[1]) < 2e-14 and abs(dX[2]) < 5e-12


def correct_C(X, C_target, tol=1e-12, maxit=30):
    X = np.array(X, float)
    last, dX = np.inf, np.full(3, np.inf)
    for it in range(maxit):
        F, DF, _ = residual(X)
        G = np.concatenate([F, [C4([X[0], 0, 0, X[1]]) - C_target]])
        last = float(np.max(np.abs(G)))
        if last < tol:
            return X, it, last, "residual"
        dX = np.linalg.solve(np.vstack([DF, dC_dX(X)]), -G)
        X = X + dX
        if it >= 1 and small_step(dX) and last < 1e-8:
            return X, it + 1, last, "step"
    raise RuntimeError("correct_C did not converge: residual %.2e, step %s" % (last, dX))


def pa_step(X, t, ds, tol=1e-12, maxit=12):
    Xp = X + ds * t
    Y = Xp.copy()
    last = np.inf
    for it in range(maxit):
        F, DF, _ = residual(Y)
        g = np.concatenate([F, [t @ (Y - X) - ds]])
        last = float(np.max(np.abs(g)))
        done = last < tol
        if not done:
            dY = np.linalg.solve(np.vstack([DF, t]), -g)
            Y = Y + dY
            done = it >= 1 and small_step(dY) and last < 1e-8
        if done:
            if np.linalg.norm(Y - Xp) > 0.5 * abs(ds) + 1e-10 or Y[2] < 0.5 * X[2]:
                raise RuntimeError("corrector left the branch")
            return Y, it, DF
    raise RuntimeError("pseudo-arclength step failed (residual %.2e)" % last)


def record(X):
    s_far = np.array([X[0], 0.0, 0.0, X[1]])
    s_near, _ = half(X)
    xT, P, dg = lc.flow(s_far, 2 * X[2], MU, K_EARTH, rtol=TOL, atol=TOL, stm=True)
    return {"x_far": float(X[0]), "vy_far": float(X[1]), "period": float(2 * X[2]), "C": C4(s_far),
            "x_near": float(s_near[0]), "vy_near": float(s_near[3]),
            "near_dist_km": abs(s_near[0] - 1 + MU) * LUNIT, "nu_lc": nu_eig(P),
            "closure": float(np.max(np.abs(xT - s_far)))}


def diagnose_stall(Xn):
    """Newton matrix and half-period STM at the near-Earth crossing (E04's unknowns) and at the far crossing."""
    out = {}
    s0 = po.state0(Xn, False)
    F, DF, sf, P = po.residual(Xn, MU, False)
    gx = core.grad_omega(s0[0], 0.0, 0.0, MU)
    J = np.vstack([DF, [2 * gx[0], -2 * s0[4], 0.0]])
    out["near"] = {"x": float(Xn[0]), "dist_km": abs(Xn[0] - 1 + MU) * LUNIT, "cond_newton": float(np.linalg.cond(J)),
                   "singular_values": [float(v) for v in np.linalg.svd(DF)[1]],
                   "half_stm_max_abs": float(np.max(np.abs(P))), "residual": float(np.max(np.abs(F)))}
    return out, sf


def plot(d, fam, ok, R_E, C_stall):
    """Left: closest approach against C (our family, every 8th JPL orbit, the Earth's radius).
    Right: our period and stability index against JPL's, for all compared JPL orbits."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    blue, orange, grey, ink = "#257de0", "#f47230", "#8a8a8a", "#333333"
    C = np.array([f["C"] for f in fam])
    ok = sorted(ok, key=lambda r: r["jpl_C"])
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.2), dpi=150, sharex=True)
    ax = axes[0]
    ax.plot(C, [f["near_dist_km"] for f in fam], color=blue, lw=2, label="our family (E15)", zorder=2)
    sub = ok[::8]
    ax.scatter([r["jpl_C"] for r in sub], [r["near_dist_km"] for r in sub], s=22, color=orange, edgecolor="white",
               linewidth=1.0, label=f"JPL's orbits (every 8th of {len(ok)})", zorder=3)
    ax.axhline(R_E, color=grey, ls=":", lw=1)
    ax.text(C.max(), R_E * 1.04, "Earth's radius", ha="right", va="bottom", color=ink, fontsize=8)
    ax.set_yscale("log")
    ax.set_ylabel("closest approach to the Earth's centre (km)", color=ink)
    ax.legend(frameon=False, fontsize=8, loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=2)
    ax.text(C_stall, 0.97, "  E04 stopped here", transform=ax.get_xaxis_transform(), color=ink, fontsize=8, va="top")
    ax = axes[1]
    x = [r["jpl_C"] for r in ok]
    ax.scatter(x, [max(r["T_rel"], 1e-14) for r in ok], s=12, color=blue, edgecolor="white", linewidth=0.6,
               label="period", zorder=3)
    ax.scatter(x, [max(r["nu_rel_vs_jpl"], 1e-14) for r in ok], s=12, color=orange, edgecolor="white",
               linewidth=0.6, label="stability index", zorder=3)
    ax.set_yscale("log")
    ax.set_ylabel("relative difference from JPL's value", color=ink)
    ax.legend(frameon=False, fontsize=8, loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=2)
    ax.text(C_stall, 0.03, "  E04 stopped here", transform=ax.get_xaxis_transform(), color=ink, fontsize=8)
    for ax in axes:
        ax.axvline(C_stall, color=grey, ls="--", lw=1, zorder=1)
        ax.set_xlabel("Jacobi constant C", color=ink)
        ax.grid(True, color="#e6e6e6", lw=0.6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(d, "family_past_stall.png"))
    plt.close(fig)


def plot_only():
    """Redraw the figure from the stored outputs (python3 -I scripts/e15_sun_earth_L2_past_stall.py --plot-only)."""
    d = os.path.join(ROOT, "experiments", "E15_sun_earth_L2_past_stall")
    with open(os.path.join(d, "family.csv")) as fh:
        fam = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(fh)]
    with open(os.path.join(d, "comparison_rows.json")) as fh:
        ok = [r for r in json.load(fh) if "error" not in r]
    with open(os.path.join(d, "summary.json")) as fh:
        summ = json.load(fh)
    plot(d, fam, ok, summ["earth_radius"]["radius_km"], summ["E04_last_orbit"]["jacobi"])


def main():
    d = out_dir("E15_sun_earth_L2_past_stall")
    write_environment(d, sys.argv)
    t0 = time.time()
    with open(os.path.join(ROOT, "experiments", "E04_lyapunov_sun-earth_L2", "family.csv")) as fh:
        fam04 = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(fh)]
    last = fam04[-1]
    Xn = np.array([last["x0"], last["vy0"], last["period"] / 2])
    summ = {"mu": MU, "lunit_km": LUNIT, "E04_last_orbit": last}
    # 1. diagnosis
    diag, s_other = diagnose_stall(Xn)
    s_far0 = po.flow(po.state0(Xn, False), Xn[2], MU, rtol=TOL, atol=TOL)
    Xf0 = np.array([s_far0[0], s_far0[4], Xn[2]])
    Xf, it, res, rule = correct_C(Xf0, last["jacobi"])
    F, DF, _ = residual_plain_form(Xf)
    G, DG, _ = residual(Xf)
    _, P = po.flow_stm(po.state0(Xf, False), Xf[2], MU, rtol=TOL, atol=TOL)
    diag["far"] = {"x": float(Xf[0]), "dist_km": abs(Xf[0] - 1 + MU) * LUNIT,
                   "singular_values_plain_form": [float(v) for v in np.linalg.svd(DF)[1]],
                   "singular_values_timing_corrected": [float(v) for v in np.linalg.svd(DG)[1]],
                   "cond_newton_plain_form": float(np.linalg.cond(np.vstack([DF, dC_dX(Xf)]))),
                   "cond_newton_timing_corrected": float(np.linalg.cond(np.vstack([DG, dC_dX(Xf)]))),
                   "half_stm_max_abs": float(np.max(np.abs(P))), "newton_iterations": it, "newton_stop": rule,
                   "moved": float(np.max(np.abs(Xf - Xf0)))}
    summ["stall_diagnosis"] = diag
    print("diagnosis:", json.dumps(diag), flush=True)
    # 2. continuation at the far crossing, in both directions from E04's last orbit: up to C > 2.99976
    #    (to cover the 50 JPL orbits that failed in E04) and down to C < 2.99838 (past JPL's smallest C).
    def run(direction_sign, C_stop):
        _, DF, _ = residual(Xf)
        t = po.null_vector(DF)
        eps = 1e-7
        up = C4([Xf[0] + eps * t[0], 0, 0, Xf[1] + eps * t[1]]) > C4([Xf[0], 0, 0, Xf[1]])
        if (direction_sign > 0) != up:
            t = -t
        X = Xf.copy()
        out = []
        ds, ds_min, ds_max = 1e-4, 1e-9, 2e-3
        k = 0
        while k < 2000:
            try:
                Y, its, DF = pa_step(X, t, ds)
            except (RuntimeError, np.linalg.LinAlgError):
                ds *= 0.5
                if ds < ds_min:
                    print("continuation stopped: step below minimum", flush=True)
                    break
                continue
            tn = po.null_vector(DF)
            if tn @ t < 0:
                tn = -tn
            X, t = Y, tn
            k += 1
            ds = min(ds * 1.5, ds_max) if its <= 3 else (ds * 0.6 if its >= 7 else ds)
            out.append(record(X))
            f = out[-1]
            if k % 10 == 0:
                print(f"step {k} ({'up' if direction_sign > 0 else 'down'}): C = {f['C']:.10f} T = {f['period']:.8f} "
                      f"nu = {f['nu_lc']:.4f} near {f['near_dist_km']:.0f} km ds = {ds:.1e} t={time.time() - t0:.0f}s", flush=True)
            if (direction_sign > 0 and f["C"] > C_stop) or (direction_sign < 0 and f["C"] < C_stop):
                break
        return out, k

    up_part, k_up = run(+1, 2.99976)
    down_part, k_down = run(-1, 2.99838)
    fam = sorted(up_part + [record(Xf)] + down_part, key=lambda f: -f["C"])
    k = k_up + k_down
    ds = None
    summ["continuation"] = {"n_orbits": len(fam), "steps": k, "C_range": [min(f["C"] for f in fam), max(f["C"] for f in fam)],
                            "near_dist_km_range": [min(f["near_dist_km"] for f in fam), max(f["near_dist_km"] for f in fam)],
                            "max_closure": max(f["closure"] for f in fam), "final_ds": ds}
    with open(os.path.join(d, "family.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(fam[0].keys()))
        w.writeheader()
        w.writerows(fam)
    # 3. comparison with JPL for C < 2.99975
    famC = np.array([f["C"] for f in fam])
    with open(os.path.join(ROOT, "experiments", "E04_lyapunov_sun-earth_L2", "comparison_rows.json")) as fh:
        e04 = {r["jpl_index"]: ("ok" if r.get("B_ok") else ("failed" if r.get("B_ok") is False else "beyond_stall"))
               for r in json.load(fh)}
    rows = []
    for i, r in enumerate(JPL["data"]):
        r = [float(v) for v in r]
        C, T, nuJ = r[6:]
        if C >= 2.99975:
            continue
        row = {"jpl_index": i, "jpl_C": C, "jpl_T": T, "jpl_nu": nuJ, "in_range": bool(famC.min() <= C <= famC.max()),
               "e04_status": e04.get(i, "not_sampled")}
        j = int(np.argmin(np.abs(famC - C)))
        try:
            XJ, its, res, rule = correct_C(np.array([fam[j]["x_far"], fam[j]["vy_far"], fam[j]["period"] / 2]), C)
        except (RuntimeError, np.linalg.LinAlgError) as e:
            row["error"] = str(e)
            rows.append(row)
            continue
        rec = record(XJ)
        s6 = po.state0(XJ, False)
        _, M6 = po.flow_stm(s6, 2 * XJ[2], MU, rtol=TOL, atol=TOL)
        nu_plain, ev = po.stability_index(M6)
        Mv = M6[np.ix_((2, 5), (2, 5))]
        x_jpl, vy_jpl = r[0], r[4]
        d_far = max(abs(x_jpl - rec["x_far"]), abs(vy_jpl - rec["vy_far"]))
        d_near = max(abs(x_jpl - rec["x_near"]), abs(vy_jpl - rec["vy_near"]))
        row.update({"family_member": j, "family_dC": fam[j]["C"] - C, "newton_stop": rule,
                    "jpl_lists": "far" if d_far < d_near else "near", "state_diff": min(d_far, d_near),
                    "T_rel": abs(rec["period"] - T) / T, "nu_lc": rec["nu_lc"], "nu_plain_6x6": float(nu_plain),
                    "nu_lc_vs_plain_rel": abs(rec["nu_lc"] - nu_plain) / nu_plain,
                    "nu_rel_vs_jpl": abs(rec["nu_lc"] - nuJ) / nuJ, "near_dist_km": rec["near_dist_km"],
                    "vertical_trace_minus_2": float(np.trace(Mv) - 2.0)})
        rows.append(row)
        if len(rows) % 5 == 0:
            print(f"  compared {len(rows)}: C = {C:.9f} T_rel {row['T_rel']:.1e} nu_rel {row['nu_rel_vs_jpl']:.1e} "
                  f"lists {row['jpl_lists']} t={time.time() - t0:.0f}s", flush=True)
    ok = [r for r in rows if "error" not in r]

    def q(key, sel):
        v = [r[key] for r in sel]
        return {"n": len(v), "max": float(np.max(v)), "median": float(np.median(v))} if v else None
    summ["comparison"] = {"n_jpl_below_2.99975": len(rows), "n_converged": len(ok), "n_in_range": sum(r["in_range"] for r in rows),
                          "jpl_lists": {s: sum(r["jpl_lists"] == s for r in ok) for s in ("far", "near")},
                          "T_rel": q("T_rel", ok), "state_diff": q("state_diff", ok), "nu_rel_vs_jpl": q("nu_rel_vs_jpl", ok),
                          "nu_lc_vs_plain_rel": q("nu_lc_vs_plain_rel", ok),
                          "near_dist_km_range": [min(r["near_dist_km"] for r in ok), max(r["near_dist_km"] for r in ok)] if ok else None}
    summ["comparison"]["by_e04_status"] = {}
    for st in ("ok", "failed", "beyond_stall", "not_sampled"):
        sel = [r for r in ok if r["e04_status"] == st]
        summ["comparison"]["by_e04_status"][st] = {
            "n": len(sel), "n_errors": sum(r["e04_status"] == st for r in rows if "error" in r),
            "T_rel_max": max((r["T_rel"] for r in sel), default=None),
            "state_diff_max": max((r["state_diff"] for r in sel), default=None),
            "nu_rel_vs_jpl_max": max((r["nu_rel_vs_jpl"] for r in sel), default=None)}
    # 4. the Earth's radius
    R_E = float(JPL["system"]["radius_secondary"])
    famD = np.array([f["near_dist_km"] for f in fam])
    inside = np.where(famD < R_E)[0]
    earth = {"radius_km": R_E, "n_family_orbits_inside": int(len(inside))}
    if len(inside):
        j = int(inside[0])  # fam is sorted by decreasing C, and the distance falls with C here
        w = (famD[j - 1] - R_E) / (famD[j - 1] - famD[j])
        earth["C_at_radius"] = float(famC[j - 1] + w * (famC[j] - famC[j - 1]))
    jmin = min(ok, key=lambda r: r["jpl_C"])
    earth["jpl_smallest_C"] = jmin["jpl_C"]
    earth["jpl_smallest_C_near_dist_km"] = jmin["near_dist_km"]
    earth["jpl_smallest_C_altitude_km"] = jmin["near_dist_km"] - R_E
    summ["earth_radius"] = earth
    plot(d, fam, ok, R_E, last["jacobi"])
    summ["runtime_s"] = time.time() - t0
    dump(d, "comparison_rows.json", rows)
    dump(d, "summary.json", summ)
    print(json.dumps(summ, indent=1, default=float))


if __name__ == "__main__":
    plot_only() if "--plot-only" in sys.argv else main()
