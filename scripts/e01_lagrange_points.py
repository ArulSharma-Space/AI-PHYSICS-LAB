"""E01: Lagrange points and their Jacobi constants for the seven JPL systems and Sun-Jupiter.

(1) float64 values (Brent's method), (2) certified interval enclosures (mpmath.iv, 50 digits),
(3) comparison with the JPL API's L1..L5 coordinates, (4) comparison of C(L1), C(L2), C(L3) with
the upper Jacobi limit of JPL's planar Lyapunov families (the family shrinks to the point).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ROOT, dump, load_jpl, out_dir, write_environment  # noqa: E402
from cr3bp import core, certified  # noqa: E402

SYSTEMS = ["earth-moon", "sun-earth", "sun-mars", "mars-phobos", "jupiter-europa",
           "saturn-enceladus", "saturn-titan"]


def main():
    d = out_dir("E01_lagrange_points")
    write_environment(d, sys.argv)
    rows, worst = [], 0.0
    systems = [(s, load_jpl(f"{s}_system.json")["system"]) for s in SYSTEMS]
    systems.append(("sun-jupiter", {"mass_ratio": "9.537e-4"}))
    family_limits = {}
    for s, L in [("earth-moon", 1), ("earth-moon", 2), ("earth-moon", 3), ("sun-earth", 1), ("sun-earth", 2)]:
        family_limits[(s, L)] = load_jpl(f"{s}_lyapunov_L{L}.json")["limits"]["jacobi"][1]
    for name, sysd in systems:
        mu_str = sysd["mass_ratio"]
        mu = float(mu_str)
        pts = core.lagrange_points(mu)
        rec = {"system": name, "mu": mu_str, "points": {}}
        for k, p in pts.items():
            C = core.jacobi((*p, 0, 0, 0), mu)
            e = {"x": p[0], "y": p[1], "C_float": C}
            if k in ("L1", "L2", "L3"):
                cert = certified.certify_collinear(mu_str, k, p[0])
                e["certified"] = cert
                lam, nu, nuz, c2 = core.collinear_linear_frequencies(p[0], mu)
                e.update({"c2": c2, "lambda": lam, "nu": nu, "nu_z": nuz})
            if "L1" in sysd:
                jx, jy = float(sysd[k][0]), float(sysd[k][1])
                e["jpl_x"], e["jpl_y"] = jx, jy
                e["abs_diff_vs_jpl"] = max(abs(jx - p[0]), abs(jy - p[1]))
                worst = max(worst, e["abs_diff_vs_jpl"])
            if (name, int(k[1])) in family_limits:
                e["jpl_lyapunov_family_C_max"] = family_limits[(name, int(k[1]))]
                e["C_minus_family_limit"] = C - family_limits[(name, int(k[1]))]
            rec["points"][k] = e
        rec["triangular"] = certified.certify_triangular(mu_str)
        rows.append(rec)
    all_cert = all(r["points"][k]["certified"]["certified"] for r in rows for k in ("L1", "L2", "L3"))
    all_tri = all(r["triangular"]["consistent"] for r in rows)
    summary = {"all_collinear_certified": all_cert, "all_triangular_consistent": all_tri,
               "max_abs_diff_vs_jpl_coordinates": worst, "systems": rows}
    dump(d, "results.json", summary)
    # human-readable table
    lines = ["| system | mu | point | x (ours, float64) | |ours - JPL| | C (certified, 20 digits) |",
             "|---|---|---|---|---|---|"]
    for r in rows:
        for k, e in r["points"].items():
            C = e["certified"]["C_lo"][:22] if "certified" in e else f"{e['C_float']:.15f}"
            diff = f"{e['abs_diff_vs_jpl']:.1e}" if "abs_diff_vs_jpl" in e else "n/a"
            lines.append(f"| {r['system']} | {r['mu']} | {k} | {e['x']:.15f} | {diff} | {C} |")
    with open(f"{d}/table.md", "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("all collinear certified:", all_cert, "| triangular identity consistent:", all_tri)
    print("max |ours - JPL| over all coordinates:", worst)
    for r in rows:
        if r["system"] in ("earth-moon", "sun-earth"):
            for k in ("L1", "L2", "L3"):
                e = r["points"][k]
                if "C_minus_family_limit" in e:
                    print(r["system"], k, "C(L) - JPL family C_max =", e["C_minus_family_limit"])


if __name__ == "__main__":
    main()
