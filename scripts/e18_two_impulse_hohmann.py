"""E18: Hohmann-like two-impulse Earth-Moon transfers in the benchmark model (roadmap day 10; claims PHY-C38..C41).

Problem of Topputo (2013) and Oshima et al. (2019): 167 km circular Earth orbit to 100 km circular Moon orbit,
two tangential burns, planar bicircular model with the constants of PHY-C34 (cr3bp/transfer2.py).

A. Without the Sun (CR3BP, benchmark mu): the counter-clockwise (prograde) and clockwise arrival families of
   direct transfers as functions of the flight time, and the least-dv transfer of each.
B. Patched conics with the same mu and units (transfer2.patched_conics), against A.
C. Patched conics as a limit: mu scaled by 1 ... 0.01 with the Sun off; difference between the three-body
   optimum and patched conics.
D. With the Sun: least dv over the flight time for each Sun phase theta_i (10 degree grid, minima refined).
E. Independent rechecks of the four optimal transfers of A and D: the non-rotating formulation of bcr4bp, a
   second integrator (Radau), both burns recomputed from inertial velocities, a tolerance sweep, closest
   approaches to the Earth and the Moon.
F. Published values (de Almeida Junior et al. 2021, S-ITN-34; Topputo 2013 as quoted there) for comparison.

Usage: python3 -I scripts/e18_two_impulse_hohmann.py [--plot-only]
"""
import json
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.optimize import minimize_scalar  # noqa: E402

from common import dump, out_dir, write_environment  # noqa: E402
from cr3bp import bcr4bp as b4, transfer2 as tr  # noqa: E402

DAY = b4.BENCHMARK["t_s"] / 86400.0
U = {k: 1000.0 * v for k, v in b4.V_UNITS_KMS.items()}          # m/s per unit of l/t
P_SUN = b4.params()
P0 = b4.params(m_s=0.0)
MU = P_SUN[0]
RI, RF = b4.radii()
L_KM = b4.BENCHMARK["l_km"]
NAME = {1: "ccw", -1: "cw"}


def ms(v):
    return {k: v * u for k, u in U.items()}


def first_solutions(p):
    """Direct-transfer solutions on both sides of the Moon, from the patched-conic departure angle."""
    pc = tr.patched_conics(p[0], RI, RF)
    a_g = (pc["tof"] - math.pi) % (2 * math.pi)       # perigee opposite the Moon's position at arrival
    for da in (0.0, 0.5, -0.5, 1.0, -1.0, 2.0, -2.0, 3.0, -3.0):
        g = tr.periselene_guess(a_g + math.radians(da), pc["beta"] - 0.0013, pc["beta"] + 0.0013, 0.0, p, n=53)
        if len(g) == 2:
            return g
    raise RuntimeError("no first solutions")


def family_and_optimum(first, p, T_grid=None, half_window=0.03):
    fam = tr.Family(first, p)
    rows = []
    if T_grid is not None:
        for T in T_grid:
            s = fam.solve(float(T))
            rows.append({"T_days": float(T) * DAY, "dv": None if s is None else s["dv"],
                         "alpha_deg": None if s is None else math.degrees(s["alpha"]), "beta": None if s is None else s["beta"]})
        okr = [r for r in rows if r["dv"] is not None]
        Tm = min(okr, key=lambda r: r["dv"])["T_days"] / DAY
    else:
        Tm = first["T"]
    o = tr.optimise_T(fam, Tm - half_window, Tm + half_window)
    return fam, rows, o


def describe(o, p):
    d = tr.min_distances(o, p)
    return {"alpha_deg": math.degrees(o["alpha"]), "beta": o["beta"], "T": o["T"], "T_days": o["T"] * DAY,
            "th0_deg": math.degrees(o["th0"]) % 360, "dv": o["dv"], "dv_i": o["dv_i"], "dv_f": o["dv_f"],
            "dv_ms": ms(o["dv"]), "dv_i_ms": ms(o["dv_i"]), "dv_f_ms": ms(o["dv_f"]), "sense": NAME[o["sense"]],
            "residual": o["residual"], "cond": o.get("cond"), "at_bound": o.get("at_bound"),
            "min_dist_earth_km": d["earth"][0] * L_KM, "min_dist_moon_km": d["moon"][0] * L_KM,
            "t_min_dist_moon_days": d["moon"][1] * DAY, "x0": o["x0"], "xT": o["xT"]}


# ------------------------------------------------------------------ A, B: no Sun, benchmark mu
def part_ab():
    g = first_solutions(P0)
    T_grid = np.arange(0.80, 1.60001, 0.01)
    out, fams = {}, {}
    for sense, first in sorted(g.items()):
        fam, rows, o = family_and_optimum(first, P0, T_grid)
        out[NAME[sense]] = {"optimum": describe(o, P0), "family": rows}
        fams[sense] = o
    pc = tr.patched_conics(MU, RI, RF)
    comp = {}
    for k in ("ccw", "cw"):
        oo = out[k]["optimum"]
        comp[k] = {"total_minus_pc_ms": ms(oo["dv"] - pc["dv"]), "dv_i_minus_tli_ms": ms(oo["dv_i"] - pc["tli"]),
                   "dv_f_minus_loi_ms": ms(oo["dv_f"] - pc["loi"]), "T_minus_tof_days": oo["T_days"] - pc["tof"] * DAY,
                   "beta_minus_pc": oo["beta"] - pc["beta"]}
    return out, {"patched_conics": {**pc, "dv_ms": ms(pc["dv"]), "tli_ms": ms(pc["tli"]), "loi_ms": ms(pc["loi"]),
                                    "tof_days": pc["tof"] * DAY}, "optimum_minus_patched_conics": comp}, fams


# ------------------------------------------------------------------ C: the patched-conic limit
def part_c(factors=(1.0, 0.5, 0.25, 0.1, 0.05, 0.025, 0.01)):
    rows = []
    for f in factors:
        p = b4.params(mu=MU * f, m_s=0.0)
        pc = tr.patched_conics(p[0], RI, RF)
        g = first_solutions(p)
        r = {"factor": f, "mu": p[0], "pc_dv": pc["dv"], "pc_tof": pc["tof"]}
        for sense, first in sorted(g.items()):
            fam, _, o = family_and_optimum(first, p, np.arange(first["T"] - 0.12, first["T"] + 0.12001, 0.01))
            r[NAME[sense]] = {"dv": o["dv"], "T": o["T"], "dv_i": o["dv_i"], "dv_f": o["dv_f"],
                              "diff_dv": o["dv"] - pc["dv"], "diff_tli": o["dv_i"] - pc["tli"],
                              "diff_loi": o["dv_f"] - pc["loi"], "diff_T": o["T"] - pc["tof"], "at_bound": o["at_bound"]}
        rows.append(r)
        print(f"  C: mu x {f}: ccw {r['ccw']['diff_dv']:+.3e}  cw {r['cw']['diff_dv']:+.3e}", flush=True)
    return {"rows": rows, "limit": limit_analysis(rows)}


def limit_analysis(rows):
    """Split each three-body optimum into the average of the two arrival senses and half their difference.
    Patched conics aims the apogee at the Moon's centre; a spacecraft that passes r_f from the centre has its
    apogee at 1 - r_f (counter-clockwise) or 1 + r_f (clockwise), which shifts the estimate by about
    -/+ g = [pc(1 + r_f) - pc(1 - r_f)] / 2 however small mu is, because r_f does not shrink with mu.  So the
    checks are: average - pc(1) -> 0, and half-difference / g -> 1, as mu -> 0."""
    out = []
    for r in rows:
        pc1 = tr.patched_conics(r["mu"], RI, RF)["dv"]
        g = (tr.patched_conics(r["mu"], RI, RF, 1 + RF)["dv"] - tr.patched_conics(r["mu"], RI, RF, 1 - RF)["dv"]) / 2
        avg = (r["ccw"]["dv"] + r["cw"]["dv"]) / 2 - pc1
        half = (r["cw"]["dv"] - r["ccw"]["dv"]) / 2
        out.append({"factor": r["factor"], "mu": r["mu"], "average_minus_pc": avg, "half_difference": half,
                    "geometric_offset_g": g, "half_difference_over_g": half / g,
                    "average_minus_pc_ms": avg * U["l_over_t"], "half_difference_ms": half * U["l_over_t"],
                    "g_ms": g * U["l_over_t"]})
    x = np.log([o["mu"] for o in out])
    y = np.log([abs(o["average_minus_pc"]) for o in out])
    return {"rows": out, "slope_log_average_vs_log_mu": float(np.polyfit(x, y, 1)[0]),
            "average_monotone_to_zero": bool(all(abs(out[i + 1]["average_minus_pc"]) < abs(out[i]["average_minus_pc"])
                                                 for i in range(len(out) - 1))),
            "ratio_monotone_to_one": bool(all(abs(out[i + 1]["half_difference_over_g"] - 1) < abs(out[i]["half_difference_over_g"] - 1)
                                              for i in range(len(out) - 1)))}


# ------------------------------------------------------------------ D: with the Sun
def best_over_T(alpha, beta, T, th0, half=0.12):
    s = tr.solve_fixed_time(alpha, beta, T, th0, P_SUN)
    if not s["ok"]:
        return None
    fam = tr.Family(s, P_SUN)
    return tr.optimise_T(fam, T - half, T + half, xatol=1e-9)


def part_d(opt0, step_deg=10):
    out = {}
    for sense, o in sorted(opt0.items()):
        grid = []
        cur = o
        for k in range(0, 360, step_deg):
            th = math.radians(k)
            r = best_over_T(cur["alpha"], cur["beta"], cur["T"], th)
            if r is None:
                r = best_over_T(o["alpha"], o["beta"], o["T"], th)
            grid.append({"th0_deg": k, "dv": r["dv"], "T": r["T"], "alpha": r["alpha"], "beta": r["beta"],
                         "at_bound": r["at_bound"]})
            cur = r
        # local minima on the periodic grid, refined by Brent's method in theta
        n = len(grid)
        mins = []
        for i in range(n):
            if grid[i]["dv"] < grid[i - 1]["dv"] and grid[i]["dv"] <= grid[(i + 1) % n]["dv"]:
                g0 = grid[i]
                cache = {}

                def F(thd):
                    r = best_over_T(g0["alpha"], g0["beta"], g0["T"], math.radians(thd))
                    cache[thd] = r
                    return r["dv"]
                res = minimize_scalar(F, bounds=(g0["th0_deg"] - step_deg, g0["th0_deg"] + step_deg), method="bounded",
                                      options={"xatol": 1e-4})
                best = cache[min(cache, key=lambda z: abs(z - res.x))]
                mins.append(describe(best, P_SUN))
        mins.sort(key=lambda m: m["dv"])
        dvs = [g["dv"] for g in grid]
        out[NAME[sense]] = {"grid": grid, "minima": mins, "grid_range_ms": ms(max(dvs) - min(dvs)),
                            "n_at_T_bound": sum(g["at_bound"] for g in grid)}
        print(f"  D: {NAME[sense]}: minima " + ", ".join(f"{m['th0_deg']:.2f} deg {m['dv_ms']['l_over_t']:.4f} m/s" for m in mins), flush=True)
    return out


# ------------------------------------------------------------------ E: independent rechecks
def recheck(sol, p):
    mu = p[0]
    x0, T, th0 = np.array(sol["x0"]), sol["T"], math.radians(sol["th0_deg"])
    xT = np.array(sol["xT"])
    # (i) non-rotating formulation, integrated separately
    w = solve_ivp(b4.inertial_rhs, (0.0, T), b4.rot_to_inertial(x0, 0.0), method="DOP853", args=(th0,) + tuple(p),
                  rtol=1e-12, atol=1e-12).y[:, -1]
    xi = b4.inertial_to_rot(w, T)
    # burns from inertial velocities: the Earth and the Moon move on circles of radius mu and 1 - mu
    W0 = b4.rot_to_inertial(x0, 0.0)
    vE0 = np.array([0.0, -mu])
    dvi_in = float(np.hypot(*(W0[2:] - vE0)) - math.sqrt((1 - mu) / RI))
    vM = (1 - mu) * np.array([-math.sin(T), math.cos(T)])
    dvf_in = float(np.hypot(*(w[2:] - vM)) - math.sqrt(mu / RF))
    WT = b4.rot_to_inertial(xT, T)                 # the same arrival state, only converted: tests the formula alone
    dvf_formula = float(np.hypot(*(WT[2:] - vM)) - math.sqrt(mu / RF))
    # (ii) a second integrator in the rotating frame
    xr = b4.propagate(x0, 0.0, T, th0, tuple(p), rtol=1e-12, atol=1e-12, method="Radau").y[:, -1]
    # (iii) tolerance sweep: Newton re-solved at each tolerance, same T and theta_i
    sweep = {}
    for tol in (1e-10, 1e-11, 1e-12, 1e-13):
        s = tr.solve_fixed_time(math.radians(sol["alpha_deg"]), sol["beta"], T, th0, tuple(p), rtol=tol, atol=tol)
        sweep[f"{tol:.0e}"] = s["dv"] if s["ok"] else None
    ref = sweep["1e-13"]
    g_in, _ = tr.arrival_residual(xi, RF, mu)
    g_r, _ = tr.arrival_residual(xr, RF, mu)
    return {"inertial_state_diff": float(np.max(np.abs(xi - xT))), "radau_state_diff": float(np.max(np.abs(xr - xT))),
            "inertial_residual": [float(v) for v in g_in], "radau_residual": [float(v) for v in g_r],
            "dv_i_inertial_minus_eq10": dvi_in - sol["dv_i"], "dv_f_inertial_minus_eq11": dvf_in - sol["dv_f"],
            "dv_f_inertial_formula_same_state_minus_eq11": dvf_formula - sol["dv_f"],
            "dv_f_from_inertial_run_minus": float(b4.dv_arrival(xi, RF, mu) - sol["dv_f"]),
            "dv_f_from_radau_run_minus": float(b4.dv_arrival(xr, RF, mu) - sol["dv_f"]),
            "tolerance_sweep_dv": sweep,
            "tolerance_sweep_max_dev_ms": max(abs(v - ref) for v in sweep.values() if v is not None) * U["l_over_t"]}


# ------------------------------------------------------------------ F: published values
PUBLISHED = [
    {"source": "de Almeida Junior et al. 2021, Table 2/4 (PCR3BP, TFC, counter-clockwise)", "model": "no Sun",
     "sense": "ccw", "dv_ms": 3946.93, "T_days": 4.5625},
    {"source": "de Almeida Junior et al. 2021, Table 2 (PCR3BP, TFC, clockwise)", "model": "no Sun",
     "sense": "cw", "dv_ms": 3952.01, "T_days": None},
    {"source": "de Almeida Junior et al. 2021, Table 3/4 (bicircular, TFC, counter-clockwise; Sun phase 95.7 deg in their convention)",
     "model": "Sun", "sense": "ccw", "dv_ms": 3944.83, "T_days": 4.625},
    {"source": "de Almeida Junior et al. 2021, Table 3 (bicircular, TFC, clockwise; Sun phase 97.3 deg in their convention)",
     "model": "Sun", "sense": "cw", "dv_ms": 3949.73, "T_days": 4.81961},
    {"source": "Topputo 2013, as quoted by de Almeida Junior et al. 2021, Table 4 (bicircular)", "model": "Sun",
     "sense": None, "dv_ms": 3944.8, "T_days": 4.6},
    {"source": "Topputo 2013, as quoted by S-ITN-30 and S-ITN-34 ('Hohmann-like', patched two-body)", "model": "patched conics",
     "sense": None, "dv_ms": 3954.0, "T_days": 5.0},
]


def at_published(A, D):
    """Our dv at the published flight time (and Sun phase, taken in our convention), re-solved there."""
    out = []
    cases = [("no Sun", "ccw", 4.5625, None, A["ccw"]["optimum"], P0),
             ("Sun", "ccw", 4.625, 95.7, D["ccw"]["minima"][0], P_SUN),
             ("Sun", "cw", 4.81961, 97.3, D["cw"]["minima"][0], P_SUN)]
    for model, sense, Td, thd, o, p in cases:
        th = 0.0 if thd is None else math.radians(thd)
        s = tr.solve_fixed_time(math.radians(o["alpha_deg"]), o["beta"], Td / DAY, th, p)
        out.append({"model": model, "sense": sense, "T_days": Td, "th0_deg": thd, "ok": s["ok"], "dv_ms": ms(s["dv"]),
                    "above_our_optimum_ms": (s["dv"] - o["dv"]) * U["l_over_t"]})
    return out


def part_f(A, B, D):
    rows = []
    for pub in PUBLISHED:
        if pub["model"] == "no Sun":
            o = A[pub["sense"]]["optimum"]
        elif pub["model"] == "Sun":
            o = min((D[k]["minima"][0] for k in (["ccw", "cw"] if pub["sense"] is None else [pub["sense"]])), key=lambda m: m["dv"])
        else:
            o = {"dv_ms": B["patched_conics"]["dv_ms"], "T_days": B["patched_conics"]["tof_days"]}
        rows.append({**pub, "ours_ms": o["dv_ms"], "ours_T_days": o["T_days"],
                     "diff_ms": {k: o["dv_ms"][k] - pub["dv_ms"] for k in U}})
    return rows


# ------------------------------------------------------------------ figure
def plot(d, S):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    blue, orange, grey, ink = "#257de0", "#f47230", "#8a8a8a", "#333333"
    col = {"ccw": blue, "cw": orange}
    lab = {"ccw": "arrival counter-clockwise (prograde)", "cw": "arrival clockwise (retrograde)"}
    u = U["l_over_t"]
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4), constrained_layout=True)
    ax = axs[0]
    for k in ("ccw", "cw"):
        fam = [r for r in S["A"][k]["family"] if r["dv"] is not None]
        ax.plot([r["T_days"] for r in fam], [r["dv"] * u for r in fam], color=col[k], lw=2, label=lab[k])
        o = S["A"][k]["optimum"]
        ax.scatter([o["T_days"]], [o["dv_ms"]["l_over_t"]], s=40, color=col[k], edgecolor="white", linewidth=1.2, zorder=3)
        txt = f"{o['dv_ms']['l_over_t']:.2f} m/s, {o['T_days']:.2f} days"
        if k == "ccw":
            ax.annotate(txt, (o["T_days"], o["dv_ms"]["l_over_t"]), textcoords="offset points", xytext=(0, -16),
                        ha="center", fontsize=8, color=ink)
        else:
            ax.annotate(txt, (o["T_days"], o["dv_ms"]["l_over_t"]), xytext=(5.15, 3973), ha="left", fontsize=8, color=ink,
                        arrowprops={"arrowstyle": "-", "color": grey, "lw": 0.8})
    pc = S["B"]["patched_conics"]
    ax.scatter([pc["tof_days"]], [pc["dv_ms"]["l_over_t"]], marker="D", s=36, color=grey, edgecolor="white", zorder=3,
               label="patched conics (same mu, same units)")
    ax.annotate(f"patched conics: {pc['dv_ms']['l_over_t']:.2f} m/s, {pc['tof_days']:.2f} days",
                (pc["tof_days"], pc["dv_ms"]["l_over_t"]), xytext=(4.05, 3985), ha="left", fontsize=8, color=ink,
                arrowprops={"arrowstyle": "-", "color": grey, "lw": 0.8})
    ax.set_xlim(3.4, 7.0)
    ax.set_ylim(3940, 3995)
    ax.set_xlabel("flight time (days)", color=ink)
    ax.set_ylabel("total Δv (m/s, unit l/t)", color=ink)
    ax.set_title("Without the Sun: Δv along each family", color=ink, fontsize=10)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=1, frameon=False, fontsize=8)
    ax = axs[1]
    for k in ("ccw", "cw"):
        g = S["D"][k]["grid"]
        th = [r["th0_deg"] for r in g] + [360]
        dv = [r["dv"] * u for r in g] + [g[0]["dv"] * u]
        ax.plot(th, dv, color=col[k], lw=2, label=lab[k])
        ax.axhline(S["A"][k]["optimum"]["dv_ms"]["l_over_t"], color=col[k], lw=1, ls=":")
        m = S["D"][k]["minima"][0]
        ax.scatter([m["th0_deg"]], [m["dv_ms"]["l_over_t"]], s=40, color=col[k], edgecolor="white", linewidth=1.2, zorder=3)
        ax.annotate(f"{m['dv_ms']['l_over_t']:.2f} m/s at {m['th0_deg']:.1f}°", (m["th0_deg"], m["dv_ms"]["l_over_t"]),
                    textcoords="offset points", xytext=(0, -15), ha="center", fontsize=8, color=ink)
    ax.set_xlim(0, 360)
    ax.set_ylim(3943.4, 3955)
    ax.set_xticks(range(0, 361, 60))
    ax.set_xlabel("Sun's angle at departure, θ_i (degrees)", color=ink)
    ax.set_ylabel("least total Δv over the flight time (m/s)", color=ink)
    ax.set_title("With the Sun (dotted: without)", color=ink, fontsize=10)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=1, frameon=False, fontsize=8)
    for ax in axs:
        ax.grid(True, color="#e6e6e6", lw=0.6)
        ax.tick_params(colors=ink, labelsize=8)
        for sp in ax.spines.values():
            sp.set_color("#bbbbbb")
    fig.savefig(os.path.join(d, "hohmann_like_transfers.png"), dpi=200)


def main():
    d = out_dir("E18_two_impulse_hohmann")
    if "--plot-only" in sys.argv:
        plot(d, json.load(open(os.path.join(d, "summary.json"))))
        return
    write_environment(d, sys.argv)
    t0 = time.time()
    A, B, opt0 = part_ab()
    print("A/B done", round(time.time() - t0), "s", flush=True)
    C = part_c()
    print("C done", round(time.time() - t0), "s", flush=True)
    D = part_d(opt0)
    print("D done", round(time.time() - t0), "s", flush=True)
    E = {"A_ccw": recheck(A["ccw"]["optimum"], P0), "A_cw": recheck(A["cw"]["optimum"], P0),
         "D_ccw": recheck(D["ccw"]["minima"][0], P_SUN), "D_cw": recheck(D["cw"]["minima"][0], P_SUN)}
    F = part_f(A, B, D)
    F2 = at_published(A, D)
    S = {"units_ms_per_l_over_t": U, "day": DAY, "radii": [RI, RF], "A": A, "B": B, "C": C, "D": D, "E": E, "F": F,
         "F_at_published_T_and_phase": F2, "runtime_s": time.time() - t0}
    dump(d, "summary.json", S)
    plot(d, S)
    short = {"A": {k: {kk: A[k]["optimum"][kk] for kk in ("dv_ms", "T_days", "alpha_deg", "beta", "dv_i_ms", "dv_f_ms",
                                                            "min_dist_moon_km", "t_min_dist_moon_days", "residual")}
                   for k in ("ccw", "cw")},
             "B": B, "C_limit": C["limit"], "D": {k: [{kk: m[kk] for kk in ("th0_deg", "dv_ms", "T_days")} for m in D[k]["minima"]]
                                             for k in ("ccw", "cw")},
             "E": E, "F": F, "F2": F2, "runtime_s": S["runtime_s"]}
    print(json.dumps(short, indent=1, default=float))


if __name__ == "__main__":
    main()
