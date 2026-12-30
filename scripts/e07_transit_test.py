"""E07: numerical test of Conley's transit criterion (Sun-Jupiter, KLMR energy C = 3.03).

Statement tested (Conley 1968, McGehee 1969; global form as used by Koon-Lo-Marsden-Ross 2000):
on the section U2 = {x = 1 - mu, y < 0} in the Jupiter region, a point (with the energy fixed and
xdot > 0) lies inside the first cut Gamma of the unstable tube of the L1 Lyapunov orbit if and
only if its backward orbit passes through the L1 neck into the Sun region before it last crossed
x = 1 - mu.  We sample random points on U2 near Gamma, integrate each backwards, and count how often
"inside Gamma" and "came through the L1 neck" agree.  This is an EXPERIMENTAL TEST of a known theorem,
not a proof.

Caveat found by running it: at C = 3.03 part of the tube passes within ~1e-5 of Jupiter and crosses
x = 1 - mu ABOVE Jupiter first, so the first cut is not a closed curve inside U2 (the closing chord of
the polygon is then meaningless near y = 0).  The script reports this ("clean_closed_curve_on_U2") and
the clean test is the run at C = 3.037.

Usage: python3 -I scripts/e07_transit_test.py 3.037 2000
       python3 -I scripts/e07_transit_test.py 3.03 2000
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
from cr3bp import core, manifolds as mf  # noqa: E402
import e06_heteroclinic as e6  # noqa: E402

MU = e6.MU


def classify(s, x_sun, x_ext, t_max=12.0):
    """Integrate backwards: 'L1_transit' if x < x_sun first, 'L2_transit' if x > x_ext first,
    'recross' if it crosses x = 1 - mu again first, 'collision', or 'undecided'."""
    ev_sun = lambda t, y, mu: y[0] - x_sun
    ev_sun.terminal = True
    ev_ext = lambda t, y, mu: y[0] - x_ext
    ev_ext.terminal = True
    ev_sec = lambda t, y, mu: y[0] - (1 - mu)
    ev_sec.terminal = True
    ev_col = lambda t, y, mu: np.sqrt((y[0] - 1 + mu) ** 2 + y[1] ** 2) - 1e-5
    ev_col.terminal = True
    # step off the section first so that the start point does not trigger the section event
    sol0 = solve_ivp(core.eom, (0, -1e-3), list(s), method="DOP853", args=(MU,), rtol=1e-12, atol=1e-12)
    s1 = sol0.y[:, -1]
    sol = solve_ivp(core.eom, (-1e-3, -t_max), list(s1), method="DOP853", args=(MU,),
                    events=[ev_sun, ev_ext, ev_sec, ev_col], rtol=1e-11, atol=1e-11)
    for k, name in enumerate(["L1_transit", "L2_transit", "recross", "collision"]):
        if len(sol.t_events[k]):
            return name
    return "undecided"


def main():
    C_theirs = float(sys.argv[1])
    n = int(sys.argv[2])
    C = C_theirs - e6.SHIFT
    d = out_dir(f"E07_transit_test_C{sys.argv[1]}")
    write_environment(d, sys.argv)
    t0 = time.time()
    pts = core.lagrange_points(MU)
    xL1, xL2 = pts["L1"][0], pts["L2"][0]
    X1 = e6.lyapunov_at("L1", C)
    o1 = e6.orbit_points(X1)
    X2 = e6.lyapunov_at("L2", C)
    o2 = e6.orbit_points(X2)
    region = (o1[:, 0].min() - 0.02, o2[:, 0].max() + 0.02)
    side_u = e6.pick_side(X1, "unstable", "L1", xL1)
    tube = mf.Tube(X1, MU, "unstable", side_u, e6.EPS)
    thetas = np.linspace(0, 1, 1200, endpoint=False)
    ts, bases = tube.bases(thetas)
    first = []
    for th, (s, v) in zip(ts, bases):
        cuts, ended = mf.section_cuts(tube.start_point(s, v), MU, +1, 1 - MU, 12.0, 1, region=region)
        if cuts:
            first.append(cuts[0][1])
    first = np.array(first)
    n_no_cut = len(ts) - len(first)
    on_U2 = bool(np.all(first[:, 1] < 0))
    n_above = int(np.sum(first[:, 1] >= 0))
    closest_y = float(np.min(np.abs(first[:, 1])))
    # The simple closed-curve form of the criterion needs Gamma inside U2 and away from Jupiter (y = 0 on
    # this section is the collision with Jupiter, where ydot is unbounded).
    clean = on_U2 and n_no_cut == 0 and closest_y > 1e-3
    xdot_sign = np.sign(np.median(first[:, 3]))
    first = first[first[:, 1] < 0]
    gamma = first[:, [1, 4]]  # (y, ydot)
    # random points in a box around Gamma (y < 0), energy C, xdot with the tube's sign
    rng = np.random.default_rng(20261230)
    lo, hi = gamma.min(axis=0), gamma.max(axis=0)
    pad = 0.25 * (hi - lo)
    samples, labels, inside = [], [], []
    x = 1 - MU
    while len(samples) < n:
        y, yd = rng.uniform(lo - pad, hi + pad)
        if y >= 0:
            continue
        r1, r2 = np.hypot(x + MU, y), np.hypot(x - 1 + MU, y)
        k = x * x + y * y + 2 * (1 - MU) / r1 + 2 * MU / r2 - C - yd * yd
        if k <= 0:
            continue
        s = np.array([x, y, 0.0, xdot_sign * np.sqrt(k), yd, 0.0])
        samples.append((y, yd))
        labels.append(classify(s, o1[:, 0].min() - 0.01, o2[:, 0].max() + 0.01))
    samples = np.array(samples)
    inside = mf.point_in_polygon(samples, gamma)
    transit = np.array([l == "L1_transit" for l in labels])
    agree = inside == transit
    # distance of disagreeing points to Gamma (in (y, ydot)), to see whether they sit on the boundary
    dis = samples[~agree]
    dmin = [float(np.min(np.hypot(gamma[:, 0] - p[0], gamma[:, 1] - p[1]))) for p in dis]
    counts = {k: labels.count(k) for k in set(labels)}
    res = {"mu": MU, "C_their_convention": C_theirs, "C_ours": C, "n_samples": n,
           "n_tube_phases": len(ts), "n_phases_without_first_cut": int(n_no_cut),
           "n_first_cuts_above_jupiter_y_ge_0": n_above, "closest_approach_of_cut_to_y0": closest_y,
           "clean_closed_curve_on_U2": bool(clean),
           "first_cut_entirely_on_U2": on_U2,
           "xdot_sign_on_cut": float(xdot_sign), "label_counts": counts,
           "inside_gamma": int(inside.sum()), "transit_L1": int(transit.sum()),
           "agreement": int(agree.sum()), "agreement_fraction": float(agree.mean()),
           "disagreements_distance_to_gamma": sorted(dmin),
           "disagreements_points_y_ydot_label": [[float(p[0]), float(p[1]), l] for p, l in
                                                 zip(dis, [lb for lb, a in zip(labels, agree) if not a])],
           "gamma_sampling_spacing_median": float(np.median(np.hypot(*np.diff(gamma, axis=0).T))),
           "runtime_s": round(time.time() - t0, 1)}
    dump(d, "summary.json", res)
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    ax.plot(np.append(gamma[:, 0], gamma[0, 0]), np.append(gamma[:, 1], gamma[0, 1]), "k-", lw=0.8,
            label="first cut of L1 unstable tube")
    ax.scatter(samples[transit, 0], samples[transit, 1], s=3, color="#1f5fa8", label="came through L1 neck")
    ax.scatter(samples[~transit, 0], samples[~transit, 1], s=3, color="#e0a030", label="did not")
    if (~agree).any():
        ax.scatter(dis[:, 0], dis[:, 1], s=25, facecolors="none", edgecolors="#c0392b", label="disagreement")
    ax.set_xlabel("y  (section x = 1 - mu, y < 0)")
    ax.set_ylabel("ydot")
    ax.set_title(f"Conley transit test, Sun-Jupiter, C = {C_theirs} (KLMR convention)\n"
                 f"agreement {agree.sum()}/{n}" + ("" if clean else "  [first cut touches Jupiter: degenerate case]"),
                 fontsize=9)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(d, "transit_test.png"), dpi=150)
    print(res)


if __name__ == "__main__":
    main()
