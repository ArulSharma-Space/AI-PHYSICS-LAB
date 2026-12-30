"""E03: Hill's regions (where motion is allowed, 2 Omega >= C) for Earth-Moon at five energies, one in
each of Conley's energy cases.  The necks at L1, L2, L3 and finally L4/L5 open as C decreases."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from common import dump, out_dir, write_environment  # noqa: E402
from cr3bp import core  # noqa: E402

MU = core.MU["earth-moon"]


def main():
    d = out_dir("E03_hill_regions")
    write_environment(d, sys.argv)
    pts = core.lagrange_points(MU)
    CL = {k: core.jacobi((*p, 0, 0, 0), MU) for k, p in pts.items()}
    cases = [
        ("Case 1: C > C1 (no neck open)", CL["L1"] + 0.02),
        ("Case 2: C2 < C < C1 (L1 neck open)", 0.5 * (CL["L1"] + CL["L2"])),
        ("Case 3: C3 < C < C2 (L1, L2 necks open)", 0.5 * (CL["L2"] + CL["L3"])),
        ("Case 4: C4 < C < C3 (L3 open too)", 0.5 * (CL["L3"] + CL["L4"])),
        ("Case 5: C < C4 = C5 (whole plane)", CL["L4"] - 0.01),
    ]
    xs = np.linspace(-1.5, 1.5, 1201)
    X, Y = np.meshgrid(xs, xs)
    r1 = np.sqrt((X + MU) ** 2 + Y ** 2)
    r2 = np.sqrt((X - 1 + MU) ** 2 + Y ** 2)
    twoOm = X ** 2 + Y ** 2 + 2 * (1 - MU) / r1 + 2 * MU / r2
    fig, axes = plt.subplots(1, 5, figsize=(20, 4.4))
    stats = []
    for ax, (title, C) in zip(axes, cases):
        forbidden = twoOm < C
        ax.contourf(X, Y, forbidden.astype(float), levels=[0.5, 1.5], colors=["#9aa4b1"])
        ax.contour(X, Y, twoOm, levels=[C], colors="k", linewidths=0.6)
        ax.plot([-MU], [0], "o", color="#1f5fa8", ms=5)
        ax.plot([1 - MU], [0], "o", color="#7a7a7a", ms=3)
        for k, p in pts.items():
            ax.plot(p[0], p[1], "+", color="#c0392b", ms=6)
            ax.annotate(k, (p[0], p[1]), textcoords="offset points", xytext=(3, 3), fontsize=7)
        ax.set_title(f"{title}\nC = {C:.5f}", fontsize=8)
        ax.set_aspect("equal")
        ax.set_xlim(-1.5, 1.5)
        ax.set_ylim(-1.5, 1.5)
        ax.tick_params(labelsize=7)
        stats.append({"case": title, "C": C, "forbidden_fraction_of_box": float(forbidden.mean())})
    fig.suptitle("Earth-Moon Hill's regions (grey = forbidden, 2*Omega < C); mu = %.15g" % MU, fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(d, "hill_regions_earth_moon.png"), dpi=150)
    dump(d, "results.json", {"mu": MU, "C_L": CL, "cases": stats})
    print({k: round(v, 12) for k, v in CL.items()})
    for s in stats:
        print(s)


if __name__ == "__main__":
    main()
