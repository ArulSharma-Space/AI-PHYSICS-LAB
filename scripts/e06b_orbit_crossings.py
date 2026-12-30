"""E06b: which of the heteroclinic points found by E06 lie on the SAME orbit.

E06 numbers the cuts of each tube separately in each half of the section x = 1 - mu (U2: y < 0, U3: y > 0).
One heteroclinic orbit can cross the section several times inside the Jupiter region, so several E06
"points" can belong to one connection.  This script integrates every refined E06 point backward (towards
the L1 orbit) and forward (towards the L2 orbit), lists all its crossings of x = 1 - mu, and groups points
whose crossings coincide.  It also gives each crossing's index counted over the WHOLE line x = 1 - mu, the
way Koon-Lo-Marsden-Ross count cuts.

Usage: python3 -I scripts/e06b_orbit_crossings.py 3.037      (reads experiments/E06_heteroclinic_C3.037)
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

from common import ROOT, dump, out_dir, write_environment  # noqa: E402
from cr3bp import core  # noqa: E402

T_MAX = 8.0          # integration time each way (both tubes reach their orbits within ~2.5)
MATCH_TOL = 1e-6     # two crossings are the same point if (y, ydot) agree to this


def crossings(state, mu, sign, x_stop):
    """Crossings of x = 1 - mu before the orbit leaves the Jupiter region past x_stop."""
    def sec(t, y, mu):
        return y[0] - (1 - mu)

    def leave(t, y, mu):
        return y[0] - x_stop
    leave.terminal = True
    sol = solve_ivp(core.eom, (0, sign * T_MAX), list(state), method="DOP853", args=(mu,),
                    rtol=1e-12, atol=1e-12, events=(sec, leave))
    out = []
    for t, y in zip(sol.t_events[0], sol.y_events[0]):
        if abs(t) > 1e-9:
            out.append({"t": float(t), "half": "U3" if y[1] > 0 else "U2", "y": float(y[1]), "ydot": float(y[4])})
    return sorted(out, key=lambda c: abs(c["t"])), bool(len(sol.t_events[1]))


def main():
    C_theirs = sys.argv[1]
    src = os.path.join(ROOT, "experiments", f"E06_heteroclinic_C{C_theirs}", "summary.json")
    s = json.load(open(src))
    mu = s["mu"]
    d = out_dir(f"E06b_orbit_crossings_C{C_theirs}")
    write_environment(d, sys.argv)
    xL1 = core.lagrange_points(mu)["L1"][0]
    xL2 = core.lagrange_points(mu)["L2"][0]
    rows = []
    for f in s["heteroclinic_points"]:
        if not f.get("refined"):
            continue
        st = np.array(f["state"], float)
        st6 = np.array([st[0], st[1], 0.0, st[2], st[3], 0.0]) if st.size == 4 else st
        back, left_back = crossings(st6, mu, -1, xL1)
        fwd, left_fwd = crossings(st6, mu, +1, xL2)
        # crossing index along the whole line, in the time direction of each tube:
        #   unstable tube of the L1 orbit runs forward in time, so the point is crossing number len(back) + 1;
        #   stable tube of the L2 orbit runs backward from L2, so the point is crossing number len(fwd) + 1.
        rows.append({"half": f["half"], "q": f["q"], "p": f["p"], "y": f["y"], "ydot": f["ydot"],
                     "crossings_before_on_L1_side": back, "crossings_after_on_L2_side": fwd,
                     "reached_L1_side": left_back, "reached_L2_side": left_fwd,
                     "index_whole_line_unstable_tube": len(back) + 1,
                     "index_whole_line_stable_tube": len(fwd) + 1})
    # group points lying on the same orbit
    groups = []
    for i, r in enumerate(rows):
        pts = [(r["y"], r["ydot"])] + [(c["y"], c["ydot"]) for c in r["crossings_before_on_L1_side"] + r["crossings_after_on_L2_side"]]
        for g in groups:
            if any(abs(a - rows[j]["y"]) < MATCH_TOL and abs(b - rows[j]["ydot"]) < MATCH_TOL for j in g for a, b in pts):
                g.append(i)
                break
        else:
            groups.append([i])
    summary = {"source": os.path.relpath(src, ROOT), "match_tolerance": MATCH_TOL, "n_refined_points": len(rows),
               "n_distinct_orbits": len(groups),
               "orbits": [[f"{rows[j]['half']} ({rows[j]['q']},{rows[j]['p']}) y = {rows[j]['y']:.6f}" for j in g] for g in groups],
               "points": rows}
    dump(d, "summary.json", summary)
    print(json.dumps({k: summary[k] for k in ("n_refined_points", "n_distinct_orbits", "orbits")}, indent=1))
    for r in rows:
        print(r["half"], (r["q"], r["p"]), "whole-line index (unstable, stable) =",
              (r["index_whole_line_unstable_tube"], r["index_whole_line_stable_tube"]),
              "reached both sides:", r["reached_L1_side"] and r["reached_L2_side"])


if __name__ == "__main__":
    main()
