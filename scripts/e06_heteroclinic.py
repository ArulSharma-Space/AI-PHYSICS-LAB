"""E06: the L1 -> L2 heteroclinic connection in the Sun-Jupiter CR3BP (mu = 0.0009537), the
building block of the "Interplanetary Transport Network".  Reproduction of Koon, Lo, Marsden &
Ross (Chaos 2000, Sec. III.E): the unstable tube of the L1 Lyapunov orbit and the stable tube of the
L2 Lyapunov orbit (same energy) are cut by the plane x = 1 - mu inside the Jupiter region; points
where the cuts cross are heteroclinic points.

Energy convention: KLMR and Wilczak-Zgliczynski add mu(1-mu)/2 to Omega, so their C equals ours
plus mu(1-mu).  The argument of this script is THEIR C; it is converted before use.

Usage: python3 -I scripts/e06_heteroclinic.py 3.037      (KLMR Fig. 22 energy)
       python3 -I scripts/e06_heteroclinic.py 3.03       (Oterma energy; W-Z computer-assisted proof)
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

from common import dump, out_dir, write_environment  # noqa: E402
from cr3bp import core, manifolds as mf, periodic as po  # noqa: E402

MU = core.MU["sun-jupiter"]
SHIFT = MU * (1 - MU)
N_THETA = 800
EPS = 1e-6
N_CUTS = 3


def lyapunov_at(L, C):
    X0 = po.lyapunov_first(MU, L, 1e-4)
    fam = po.continue_family(X0, MU, False, n_steps=2000, ds0=1e-3, ds_max=5e-3,
                             direction=np.array([-1.0, 0.0, 0.0]), stop=lambda rec, X: rec["jacobi"] < C)
    X, _ = po.correct_jacobi(fam[-1][0], MU, False, C)
    return X


def orbit_points(X, n=4000):
    s0 = po.state0(X, False)
    T = 2 * X[-1]
    sol = solve_ivp(core.eom, (0, T), list(s0), method="DOP853", args=(MU,), rtol=1e-12, atol=1e-12,
                    t_eval=np.linspace(0, T, n))
    return sol.y.T


def pick_side(X, kind, L, xL):
    """Side (+1/-1) whose branch enters the Jupiter region (x > xL for L1, x < xL for L2)."""
    for side in (+1, -1):
        tube = mf.Tube(X, MU, kind, side, EPS)
        s = tube.point(0.0)
        tf = 8.0 if kind == "unstable" else -8.0
        ev = lambda t, y, mu: abs(y[0] - xL) - 0.03
        ev.terminal = True
        sol = solve_ivp(core.eom, (0, tf), list(s), method="DOP853", args=(MU,), events=ev, rtol=1e-11, atol=1e-11)
        xe = sol.y[0, -1]
        into_jupiter = (xe > xL) if L == "L1" else (xe < xL)
        if into_jupiter:
            return side
    raise RuntimeError("no branch enters the Jupiter region")


def cuts_by_half(tube, thetas, direction, region):
    """For each phase: list of crossings of x = 1 - mu, split by half-plane (y > 0: 'U3', y < 0: 'U2'),
    keeping the order of crossings within each half-plane."""
    ts, bases = tube.bases(thetas)
    res = []
    for th, (s, v) in zip(ts, bases):
        p = tube.start_point(s, v)
        cuts, ended = mf.section_cuts(p, MU, direction, 1 - MU, 12.0, 2 * N_CUTS, region=region)
        halves = {"U3": [], "U2": []}
        for t, y in cuts:
            halves["U3" if y[1] > 0 else "U2"].append((t, y))
        res.append((th, halves, ended))
    return res


def cut_point(tube, theta, direction, region, half, q):
    p = tube.point(theta)
    cuts, _ = mf.section_cuts(p, MU, direction, 1 - MU, 12.0, 2 * N_CUTS, region=region)
    hs = [(t, y) for t, y in cuts if (y[1] > 0) == (half == "U3")]
    if len(hs) < q:
        raise RuntimeError("cut missing")
    return hs[q - 1][1]


def refine(tu, ts_, region, half, q, p, th_u, th_s, tol=1e-12):
    """Newton on (theta_u, theta_s): cut_q(W^u)(theta_u) = cut_p(W^s)(theta_s) in (y, ydot)."""
    def G(a, b):
        yu = cut_point(tu, a, +1, region, half, q)
        ys = cut_point(ts_, b, -1, region, half, p)
        return np.array([yu[1] - ys[1], yu[4] - ys[4]]), yu, ys
    a, b = th_u, th_s
    for it in range(30):
        g, yu, ys = G(a, b)
        if np.max(np.abs(g)) < tol:
            return a, b, yu, ys, it
        h = 1e-7
        J = np.column_stack([(G(a + h, b)[0] - G(a - h, b)[0]) / (2 * h), (G(a, b + h)[0] - G(a, b - h)[0]) / (2 * h)])
        da, db = np.linalg.solve(J, -g)
        a, b = a + da, b + db
    return a, b, yu, ys, -1


def distance_to_orbit(traj, orb):
    """Phase-space distance of each trajectory sample to the nearest of the orbit samples."""
    out = []
    for s in traj:
        out.append(np.min(np.linalg.norm(orb - s, axis=1)))
    return np.array(out)


def main():
    C_theirs = float(sys.argv[1])
    C = C_theirs - SHIFT
    d = out_dir(f"E06_heteroclinic_C{sys.argv[1]}")
    write_environment(d, sys.argv)
    t0 = time.time()
    pts = core.lagrange_points(MU)
    xL1, xL2 = pts["L1"][0], pts["L2"][0]
    CL = {k: core.jacobi((*pts[k], 0, 0, 0), MU) for k in ("L1", "L2", "L3")}
    X1 = lyapunov_at("L1", C)
    X2 = lyapunov_at("L2", C)
    o1, o2 = orbit_points(X1), orbit_points(X2)
    region = (o1[:, 0].min() - 0.02, o2[:, 0].max() + 0.02)
    side_u = pick_side(X1, "unstable", "L1", xL1)
    side_s = pick_side(X2, "stable", "L2", xL2)
    tu = mf.Tube(X1, MU, "unstable", side_u, EPS)
    ts_ = mf.Tube(X2, MU, "stable", side_s, EPS)
    thetas = np.linspace(0, 1, N_THETA, endpoint=False)
    cu = cuts_by_half(tu, thetas, +1, region)
    cs = cuts_by_half(ts_, thetas, -1, region)
    # polylines per (half, cut index); NaN where a trajectory has no such cut (breaks the polyline)
    def poly(cutlist, half, q):
        P = np.full((len(cutlist) + 1, 2), np.nan)
        xd = np.full(len(cutlist) + 1, np.nan)
        for i, (th, halves, _) in enumerate(cutlist):
            if len(halves[half]) >= q:
                y = halves[half][q - 1][1]
                P[i] = (y[1], y[4])
                xd[i] = y[3]
        P[-1], xd[-1] = P[0], xd[0]  # close the curve (phase is periodic)
        return P, xd
    found = []
    for half in ("U3", "U2"):
        for q in range(1, N_CUTS + 1):
            Pu, xu = poly(cu, half, q)
            for p in range(1, N_CUTS + 1):
                Ps, xs = poly(cs, half, p)
                for (i, j, a, b) in mf.segment_intersections(Pu, Ps):
                    if not (np.all(np.isfinite(Pu[i:i + 2])) and np.all(np.isfinite(Ps[j:j + 2]))):
                        continue
                    if np.sign(xu[i]) != np.sign(xs[j]):
                        continue  # same (y, ydot) but opposite xdot: not the same state
                    th_u = (thetas[i % N_THETA] + a / N_THETA) % 1.0
                    th_s = (thetas[j % N_THETA] + b / N_THETA) % 1.0
                    try:
                        A, B, yu, ys, it = refine(tu, ts_, region, half, q, p, th_u, th_s)
                    except (RuntimeError, np.linalg.LinAlgError) as e:
                        found.append({"half": half, "q": q, "p": p, "refined": False, "error": str(e)})
                        continue
                    found.append({"half": half, "q": q, "p": p, "refined": it >= 0, "newton_iterations": it,
                                  "theta_u": A, "theta_s": B, "y": yu[1], "ydot": yu[4], "xdot": yu[3],
                                  "state_mismatch": float(np.max(np.abs(yu - ys))), "state": yu.tolist()})
    # de-duplicate refined points
    uniq = []
    for f in found:
        if f.get("refined") and not any(g.get("refined") and g["half"] == f["half"] and g["q"] == f["q"] and g["p"] == f["p"]
                                         and abs(g["y"] - f["y"]) < 1e-8 and abs(g["ydot"] - f["ydot"]) < 1e-8 for g in uniq):
            uniq.append(f)
    # validate the connecting orbit of the lowest (q, p)
    validation = None
    if uniq:
        best = sorted(uniq, key=lambda f: (f["q"] + f["p"], f["q"]))[0]
        Z = np.array(best["state"])
        fw = solve_ivp(core.eom, (0, 3 * 2 * X2[-1]), list(Z), method="DOP853", args=(MU,), rtol=1e-12, atol=1e-12,
                       t_eval=np.linspace(0, 3 * 2 * X2[-1], 3000))
        bw = solve_ivp(core.eom, (0, -3 * 2 * X1[-1]), list(Z), method="DOP853", args=(MU,), rtol=1e-12, atol=1e-12,
                       t_eval=np.linspace(0, -3 * 2 * X1[-1], 3000))
        d2 = distance_to_orbit(fw.y.T, o2)
        d1 = distance_to_orbit(bw.y.T, o1)
        validation = {"connection": f"(q, p) = ({best['q']}, {best['p']}) on {best['half']}",
                      "min_distance_forward_to_L2_orbit": float(d2.min()),
                      "min_distance_backward_to_L1_orbit": float(d1.min()),
                      "jacobi_drift": float(max(abs(core.jacobi(s, MU) - C) for s in fw.y.T))}
        # figure: orbit in the plane
        fig, ax = plt.subplots(1, 2, figsize=(13, 5.5))
        xs = np.linspace(region[0] - 0.02, region[1] + 0.02, 600)
        ys = np.linspace(-0.12, 0.12, 400)
        XX, YY = np.meshgrid(xs, ys)
        r1 = np.sqrt((XX + MU) ** 2 + YY ** 2)
        r2 = np.sqrt((XX - 1 + MU) ** 2 + YY ** 2)
        ax[0].contourf(XX, YY, (XX ** 2 + YY ** 2 + 2 * (1 - MU) / r1 + 2 * MU / r2 < C).astype(float),
                       levels=[0.5, 1.5], colors=["#c8ccd2"])
        ax[0].plot(o1[:, 0], o1[:, 1], color="#1f5fa8", lw=1.2, label="L1 Lyapunov orbit")
        ax[0].plot(o2[:, 0], o2[:, 1], color="#c0392b", lw=1.2, label="L2 Lyapunov orbit")
        ax[0].plot(bw.y[0], bw.y[1], color="#1f5fa8", lw=0.6, alpha=0.7)
        ax[0].plot(fw.y[0], fw.y[1], color="#c0392b", lw=0.6, alpha=0.7)
        ax[0].plot([1 - MU], [0], "ko", ms=4)
        ax[0].axvline(1 - MU, color="k", lw=0.4, ls=":")
        ax[0].plot(Z[0], Z[1], "k*", ms=9, label="heteroclinic point")
        ax[0].set_aspect("equal")
        ax[0].set_title(f"Sun-Jupiter, C = {C_theirs} (KLMR convention): L1 -> L2 connection {validation['connection']}", fontsize=8)
        ax[0].legend(fontsize=7, loc="lower left")
        for half, col in (("U3", None),):
            for q in range(1, N_CUTS + 1):
                Pu, _ = poly(cu, half, q)
                ax[1].plot(Pu[:, 0], Pu[:, 1], color="#1f5fa8", lw=0.8, alpha=1.0 / q)
                Ps, _ = poly(cs, half, q)
                ax[1].plot(Ps[:, 0], Ps[:, 1], color="#c0392b", lw=0.8, alpha=1.0 / q)
        for f in uniq:
            if f["half"] == "U3":
                ax[1].plot(f["y"], f["ydot"], "k*", ms=7)
        ax[1].set_xlabel("y on x = 1 - mu (y > 0)")
        ax[1].set_ylabel("ydot")
        ax[1].set_title("cuts of the L1 unstable tube (blue) and L2 stable tube (red); fainter = later cuts", fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(d, "heteroclinic.png"), dpi=150)
    summary = {"mu": MU, "C_their_convention": C_theirs, "C_ours": C, "C_L_ours": CL,
               "L1_orbit": {"x0": X1[0], "vy0": X1[1], "period": 2 * X1[-1], "lambda_u": tu.lam},
               "L2_orbit": {"x0": X2[0], "vy0": X2[1], "period": 2 * X2[-1], "lambda_s": ts_.lam},
               "eps": EPS, "n_theta": N_THETA, "sides": [side_u, side_s],
               "heteroclinic_points": sorted(uniq, key=lambda f: (f["half"], f["q"], f["p"], f["y"])),
               "n_unrefined": len([f for f in found if not f.get("refined")]),
               "validation": validation, "runtime_s": round(time.time() - t0, 1)}
    dump(d, "summary.json", summary)
    for f in summary["heteroclinic_points"]:
        print(f["half"], (f["q"], f["p"]), "y = %.6f ydot = %.6f mismatch %.1e" % (f["y"], f["ydot"], f["state_mismatch"]))
    print("validation:", validation)
    print("runtime", summary["runtime_s"])


if __name__ == "__main__":
    main()
