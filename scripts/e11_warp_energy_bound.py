"""E11: checks for theorem T01, the sharp Eulerian-energy bound for Alcubierre-class warp bubbles.

T01 (papers/T01_alcubierre_energy_bound/PAPER.md).  Shift beta = -v f e_x on flat slices with unit lapse,
any shape function f (not necessarily radial) with f = 1 on the closed ball B(R1) and f = 0 outside the
open ball B(R2).  Then E[f] = int rho = -(v^2/32 pi) D[f], D[f] = int (f_y^2 + f_z^2) d^3x, and

    inf D = 4 pi J,   J(R1, R2) = int_{-R1}^{R1} dx / ln((R2^2 - x^2)/(R1^2 - x^2)),
    4 R1^3/(3 Dsq) < J <= min(4 R1^3/(3 Dsq) + R1, (2/3) R1 R2/(R2 - R1)),  Dsq = R2^2 - R1^2.

This script checks the symbolic steps of the proof, computes J two independent ways, tests many admissible
trial functions (none may go below 4 pi J), follows the sharpness sequence of the proof, and computes the
physical numbers.  It proves nothing by itself: the proof is in PAPER.md.

Usage: python3 -I scripts/e11_warp_energy_bound.py        (about 1 minute)
Output: experiments/E11_warp_energy_bound/summary.json (+ stdout.txt, command.txt, environment.txt)
"""
import json
import math
import os
import sys
import time

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import out_dir, write_environment  # noqa: E402

# CODATA 2018 (same constants as E10)
C_LIGHT = 299792458.0
G_NEWTON = 6.67430e-11
HBAR = 1.054571817e-34
M_SUN = 1.98847e30
L_PLANCK = math.sqrt(HBAR * G_NEWTON / C_LIGHT**3)
C2_OVER_G = C_LIGHT**2 / G_NEWTON          # kg per metre (geometric length -> mass)


# ----------------------------------------------------------------------------------------- 1. symbolic
def symbolic_checks():
    out = {}
    rho, a, b, r, R1, R2, u, x, d = sp.symbols("rho a b r R1 R2 u x delta", positive=True)
    # 2D condenser: g = ln(b/rho)/ln(b/a) is harmonic (radially) and has Dirichlet energy 2 pi / ln(b/a)
    g = sp.log(b / rho) / sp.log(b / a)
    out["2D_log_profile_harmonic"] = sp.simplify(sp.diff(rho * sp.diff(g, rho), rho)) == 0
    out["2D_log_profile_boundary_values"] = (sp.simplify(g.subs(rho, a)) == 1, sp.simplify(g.subs(rho, b)) == 0)
    e2 = sp.simplify(2 * sp.pi * sp.integrate(sp.diff(g, rho) ** 2 * rho, (rho, a, b)))
    out["2D_energy_minus_2pi/ln(b/a)"] = str(sp.simplify(e2 - 2 * sp.pi / sp.log(b / a)))
    # 3D radial optimum: f = (R1 R2/(R2-R1)) (1/r - 1/R2), int f'^2 r^2 dr = R1 R2/(R2-R1)
    f = R1 * R2 / (R2 - R1) * (1 / r - 1 / R2)
    out["3D_capacitor_profile_harmonic"] = sp.simplify(sp.diff(r**2 * sp.diff(f, r), r)) == 0
    out["3D_capacitor_boundary_values"] = (sp.simplify(f.subs(r, R1)) == 1, sp.simplify(f.subs(r, R2)) == 0)
    e3 = sp.simplify(sp.integrate(sp.diff(f, r) ** 2 * r**2, (r, R1, R2)))
    out["3D_energy_minus_R1R2/(R2-R1)"] = str(sp.simplify(e3 - R1 * R2 / (R2 - R1)))
    # h(u) = ln(1+u) - 2u/(2+u): h(0) = 0 and h'(u) = u^2/((1+u)(2+u)^2) >= 0
    h = sp.log(1 + u) - 2 * u / (2 + u)
    out["h(0)"] = str(h.subs(u, 0))
    out["h'(u)_minus_u^2/((1+u)(2+u)^2)"] = str(sp.simplify(sp.diff(h, u) - u**2 / ((1 + u) * (2 + u) ** 2)))
    # 1/ln(1+u) = 1/u + 1/2 - u/12 + O(u^2)
    ser = sp.series(1 / sp.log(1 + u), u, 0, 2).removeO()
    out["series_1/ln(1+u)"] = str(sp.simplify(ser))
    out["series_matches_1/u+1/2-u/12"] = sp.simplify(ser - (1 / u + sp.Rational(1, 2) - u / 12)) == 0
    # int_{-R1}^{R1} (R1^2 - x^2) dx = 4 R1^3 / 3
    out["int(R1^2-x^2)_minus_4R1^3/3"] = str(sp.simplify(sp.integrate(R1**2 - x**2, (x, -R1, R1)) - 4 * R1**3 / 3))
    # angular factor: int sin^2(theta) dOmega = 8 pi / 3 = (2/3) * 4 pi
    th, ph = sp.symbols("theta phi")
    ang = sp.integrate(sp.integrate(sp.sin(th) ** 2 * sp.sin(th), (th, 0, sp.pi)), (ph, 0, 2 * sp.pi))
    out["int_sin^2_dOmega"] = str(ang)
    # ratio J_rad / lower bound = (1+delta)(2+delta)/2 for R2 = R1 (1 + delta)
    Jrad = sp.Rational(2, 3) * R1 * R2 / (R2 - R1)
    low = 4 * R1**3 / (3 * (R2**2 - R1**2))
    ratio = sp.simplify((Jrad / low).subs(R2, R1 * (1 + d)))
    out["J_rad/lower"] = str(sp.factor(ratio))
    out["J_rad/lower_minus_(1+d)(2+d)/2"] = str(sp.simplify(ratio - (1 + d) * (2 + d) / 2))
    # Pfenning-Ford linear wall: int f'^2 r^2 dr = (R1^2 + R1 R2 + R2^2)/(3 Delta) = R^2/Delta + Delta/12, R midpoint
    Dl = R2 - R1
    pf = sp.integrate((1 / Dl) ** 2 * r**2, (r, R1, R2))
    Rm = (R1 + R2) / 2
    out["PF_linear_minus_(R^2/D + D/12)"] = str(sp.simplify(pf - (Rm**2 / Dl + Dl / 12)))
    # Van Den Broeck region II: 3R of B^2 delta_ij equals 2|grad B|^2/B^4 - 4 lap B/B^3 (general B(x,y,z))
    X = sp.symbols("x y z")
    B = sp.Function("B")(*X)
    gm = sp.diag(B**2, B**2, B**2)
    gi = gm.inv()
    Gam = [[[sum(gi[i, l] * (sp.diff(gm[l, j], X[k]) + sp.diff(gm[l, k], X[j]) - sp.diff(gm[j, k], X[l]))
                 for l in range(3)) / 2 for k in range(3)] for j in range(3)] for i in range(3)]

    def ricci(j, k):
        s = 0
        for i in range(3):
            s += sp.diff(Gam[i][j][k], X[i]) - sp.diff(Gam[i][j][i], X[k])
            for p in range(3):
                s += Gam[i][i][p] * Gam[p][j][k] - Gam[i][k][p] * Gam[p][j][i]
        return s

    R3 = sum(gi[j, k] * ricci(j, k) for j in range(3) for k in range(3))
    grad2 = sum(sp.diff(B, xi) ** 2 for xi in X)
    lap = sum(sp.diff(B, xi, 2) for xi in X)
    out["VdB_3R_minus_(2|gradB|^2/B^4 - 4 lapB/B^3)"] = str(sp.simplify(R3 - (2 * grad2 / B**4 - 4 * lap / B**3)))
    return out


# ----------------------------------------------------------------------------------------- 2. J(R1, R2)
def J_mpmath(R1, R2, dps=30):
    with mp.workdps(dps):
        R1m, R2m = mp.mpf(R1), mp.mpf(R2)
        fn = lambda t: 1 / mp.log((R2m**2 - t**2) / (R1m**2 - t**2))
        return 2 * mp.quad(fn, [0, R1m * (1 - mp.mpf(10) ** -3), R1m])


def J_scipy(R1, R2):
    # independent route: x = R1 sin(phi), dx = R1 cos(phi) dphi, QUADPACK
    def fn(p):
        c = math.cos(p)
        if c <= 0:
            return 0.0
        num = R2**2 - (R1 * math.sin(p)) ** 2
        return R1 * c / math.log(num / (R1 * c) ** 2)
    val, err = integrate.quad(fn, 0, math.pi / 2, limit=400, epsabs=0, epsrel=1e-13)
    return 2 * val, 2 * err


def bounds(R1, R2):
    Dsq = R2**2 - R1**2
    low = 4 * R1**3 / (3 * Dsq)
    return low, low + R1, 2 * R1 * R2 / (3 * (R2 - R1))


def J_table():
    rows = []
    for dr in (1e-4, 1e-3, 1e-2, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 100.0):
        R1, R2 = 1.0, 1.0 + dr
        jm = float(J_mpmath(R1, R2))
        js, jerr = J_scipy(R1, R2)
        low, up1, jrad = bounds(R1, R2)
        rows.append({"Delta/R1": dr, "J_mpmath": jm, "J_scipy": js, "rel_diff_methods": abs(jm - js) / jm,
                     "lower_4R1^3/(3D)": low, "upper_lower+R1": up1, "J_rad": jrad,
                     "lower<J": low < jm, "J<=upper": jm <= up1 * (1 + 1e-14), "J<J_rad": jm < jrad,
                     "J/lower": jm / low, "(upper-J)/R1": (up1 - jm) / R1, "J_rad/J": jrad / jm,
                     "bound_ratio_(1+d)(2+d)/2": (1 + dr) * (2 + dr) / 2})
    return rows


# ----------------------------------------------------------------------------------------- 3. trial functions
def D_perp_trial(R1, Delta, ell, dell, psi, dpsi, n):
    """D = int 2 pi rho (d f/d rho)^2 dx drho for f(r, theta) = psi((r - R1)/ell(theta)) on R1 <= r <= R1 + ell.

    theta is the polar angle from the direction of motion.  Inside r < R1, f = 1 (no contribution);
    outside r > R1 + ell(theta), f = 0.  d/drho = sin(th) d/dr + cos(th)/r d/dth.  Gauss-Legendre in (s, theta).
    """
    xs, ws = np.polynomial.legendre.leggauss(n)
    s = 0.5 * (xs + 1.0)
    wsn = 0.5 * ws
    th = 0.5 * np.pi * (xs + 1.0)
    wth = 0.5 * np.pi * ws
    S, TH = np.meshgrid(s, th, indexing="ij")
    W = np.outer(wsn, wth)
    L = ell(TH)
    dL = dell(TH)
    r = R1 + S * L
    fr = dpsi(S) / L
    fth = -dpsi(S) * S * dL / L
    frho = np.sin(TH) * fr + np.cos(TH) * fth / r
    integrand = 2 * np.pi * (r * np.sin(TH)) * frho**2 * r * L      # dx drho = r dr dth, dr = L ds
    return float(np.sum(W * integrand))


def trial_table(R1, R2):
    Delta = R2 - R1
    J = float(J_mpmath(R1, R2))
    target = 4 * math.pi * J
    psis = {
        "linear": (lambda s: 1 - s, lambda s: -np.ones_like(s)),
        "smoothstep": (lambda s: 1 - 3 * s**2 + 2 * s**3, lambda s: -6 * s + 6 * s**2),
        "capacitor_radial": (lambda s: (R1 * R2 / Delta) * (1 / (R1 + s * Delta) - 1 / R2),
                             lambda s: -(R1 * R2 / Delta) * Delta / (R1 + s * Delta) ** 2),
    }
    walls = {"round": (lambda t: Delta + 0 * t, lambda t: 0 * t)}
    for amp in (0.3, 0.6, 0.9):
        walls[f"thin_at_poles_a{amp}"] = (lambda t, a=amp: Delta * (1 - a * np.cos(t) ** 2),
                                          lambda t, a=amp: Delta * 2 * a * np.cos(t) * np.sin(t))
        walls[f"thin_at_equator_a{amp}"] = (lambda t, a=amp: Delta * (1 - a * np.sin(t) ** 2),
                                            lambda t, a=amp: -Delta * 2 * a * np.sin(t) * np.cos(t))
        walls[f"rippled_k3_a{amp}"] = (lambda t, a=amp: Delta * (1 - a * np.sin(3 * t) ** 2),
                                       lambda t, a=amp: -Delta * 6 * a * np.sin(3 * t) * np.cos(3 * t))
        walls[f"front_back_asym_a{amp}"] = (lambda t, a=amp: Delta * (1 - a * (1 + np.cos(t)) / 2),
                                            lambda t, a=amp: Delta * a * np.sin(t) / 2)
    rows = []
    for wn, (ell, dell) in walls.items():
        for pn, (psi, dpsi) in psis.items():
            if pn == "capacitor_radial" and wn != "round":
                continue
            d1 = D_perp_trial(R1, Delta, ell, dell, psi, dpsi, 200)
            d2 = D_perp_trial(R1, Delta, ell, dell, psi, dpsi, 400)
            rows.append({"wall": wn, "profile": pn, "D_perp_n200": d1, "D_perp_n400": d2,
                         "rel_change_n200_n400": abs(d1 - d2) / d2, "D_perp/(4 pi J)": d2 / target,
                         "above_infimum": d2 > target})
    exact = {"round_linear_(8pi/3)(R2^3-R1^3)/(3 Delta^2)": 8 * math.pi / 3 * (R2**3 - R1**3) / (3 * Delta**2),
             "round_capacitor_(8pi/3)R1R2/Delta": 8 * math.pi / 3 * R1 * R2 / Delta}
    return {"R1": R1, "R2": R2, "4piJ": target, "rows": rows, "exact_radial_values": exact}


# ----------------------------------------------------------------------------------------- 4. sharpness sequence
def sharp_construction(R1, R2, eps):
    """The Lipschitz f_eps of the proof (PAPER.md, Lemma 3), as functions of x and rho."""
    R1p, R2p, eta, m = R1 + eps, R2 - eps, eps, eps

    def alpha(x):
        return np.maximum(np.sqrt(np.maximum(R1p**2 - x**2, 0.0)), m)

    def beta(x):
        return np.sqrt(R2p**2 - x**2)

    def chi(x):
        return np.clip((R1p + eta - np.abs(x)) / eta, 0.0, 1.0)

    def f(x, rho):
        a, bb, c = alpha(x), beta(x), chi(x)
        inside = np.abs(x) <= R1p + eta
        with np.errstate(divide="ignore", invalid="ignore"):
            F = np.where(rho <= a, 1.0, np.where(rho >= bb, 0.0, np.log(bb / rho) / np.log(bb / a)))
        return np.where(inside, c * F, 0.0)

    return R1p, R2p, eta, alpha, beta, chi, f


def sharp_D_formula(R1, R2, eps):
    R1p, R2p, eta, alpha, beta, chi, _ = sharp_construction(R1, R2, eps)
    fn = lambda x: chi(np.array(x)) ** 2 * 2 * math.pi / math.log(float(beta(np.array(x)) / alpha(np.array(x))))
    brk = sorted({0.0, math.sqrt(max(R1p**2 - eps**2, 0.0)), R1p, R1p + eta})
    val = 0.0
    for lo, hi in zip(brk[:-1], brk[1:]):
        v, _ = integrate.quad(fn, lo, hi, limit=200, epsabs=0, epsrel=1e-12)
        val += v
    return 2 * val


def sharp_D_grid(R1, R2, eps, nx=3001, nr=3001):
    """Independent check: finite-difference transverse gradient of f_eps on an (x, rho) grid."""
    R1p, R2p, eta, alpha, beta, chi, f = sharp_construction(R1, R2, eps)
    xg = np.linspace(-(R1p + eta), R1p + eta, nx)
    rg = np.linspace(0.0, R2, nr)
    Xg, Rg = np.meshgrid(xg, rg, indexing="ij")
    Fv = f(Xg, Rg)
    dF = np.diff(Fv, axis=1) / np.diff(rg)[None, :]
    rmid = 0.5 * (rg[1:] + rg[:-1])
    integrand = 2 * np.pi * rmid[None, :] * dF**2
    inner = integrand.sum(axis=1) * (rg[1] - rg[0])
    return float(np.trapezoid(inner, xg))


def sharp_constraints(R1, R2, eps, n=20000, seed=11):
    _, _, _, _, _, _, f = sharp_construction(R1, R2, eps)
    rng = np.random.default_rng(seed)
    p = rng.uniform(-R2 * 1.2, R2 * 1.2, size=(n, 3))
    rr = np.linalg.norm(p, axis=1)
    rho = np.hypot(p[:, 1], p[:, 2])
    vals = f(p[:, 0], rho)
    ins = rr <= R1
    outs = rr >= R2
    return {"n_inside_B(R1)": int(ins.sum()), "f=1_inside": bool(np.all(vals[ins] == 1.0)),
            "n_outside_B(R2)": int(outs.sum()), "f=0_outside": bool(np.all(vals[outs] == 0.0)),
            "min_f": float(vals.min()), "max_f": float(vals.max())}


def sharp_table(R1, R2):
    J = float(J_mpmath(R1, R2))
    target = 4 * math.pi * J
    rows = []
    for eps in (0.05, 0.02, 0.01, 0.005, 0.002, 0.001, 1e-4, 1e-5):
        d = sharp_D_formula(R1, R2, eps)
        rows.append({"eps": eps, "D_perp_formula": d, "D_perp/(4 pi J)": d / target})
    grid = {"eps": 0.02, "D_perp_formula": sharp_D_formula(R1, R2, 0.02),
            "D_perp_finite_difference_3001x3001": sharp_D_grid(R1, R2, 0.02)}
    grid["rel_diff"] = abs(grid["D_perp_formula"] - grid["D_perp_finite_difference_3001x3001"]) / grid["D_perp_formula"]
    radial = 8 * math.pi / 3 * R1 * R2 / (R2 - R1)
    return {"R1": R1, "R2": R2, "4piJ": target, "radial_optimum_(8pi/3)R1R2/Delta": radial,
            "radial/(4piJ)": radial / target, "rows": rows, "grid_check": grid,
            "constraints_eps0.02": sharp_constraints(R1, R2, 0.02)}


# ----------------------------------------------------------------------------------------- 5. no support bound
def large_R2_table():
    rows = []
    for q in (2.0, 10.0, 1e2, 1e3, 1e6, 1e12):
        R1, R2 = 1.0, q
        J = float(J_mpmath(R1, R2, dps=40))
        rows.append({"R2/R1": q, "J": J, "upper_2R1/ln((R2^2-R1^2)/R1^2)": 2 / math.log(q**2 - 1),
                     "asymptotic_R1/ln(R2/R1)": 1 / math.log(q), "J_rad": 2 * q / (3 * (q - 1)),
                     "J/J_rad": J / (2 * q / (3 * (q - 1)))})
    return rows


# ----------------------------------------------------------------------------------------- 6. cylinder
def cylinder_example():
    # passenger cylinder of radius a, length h along x; warp region radius b; inf D = 2 pi h / ln(b/a)
    a, w = 1.0, 0.01
    b = a + w
    ball = float(4 * math.pi * J_mpmath(a, b))       # ball of radius a with a radial wall of the same w
    rows = []
    for h in (2.0, 0.5, 0.1, 0.02, 0.01):
        cyl = 2 * math.pi * h / math.log(b / a)
        rows.append({"h/a": h / a, "D_cylinder": cyl, "D_cylinder/D_ball": cyl / ball, "3h/(4a)": 3 * h / (4 * a)})
    return {"a": a, "w": w, "D_ball_inf": ball, "rows": rows}


# ----------------------------------------------------------------------------------------- 7. physical numbers
def physical_numbers():
    # the differences are ~Delta/R1 ~ 1e-35, so write R2^2 - R1^2 = D (2 R1 + D) etc. to avoid cancellation
    with mp.workdps(80):
        lP = mp.sqrt(mp.mpf(HBAR) * mp.mpf(G_NEWTON) / mp.mpf(C_LIGHT) ** 3)
        k = mp.mpf(C_LIGHT) ** 2 / mp.mpf(G_NEWTON)
        out = {}
        for name, R1, D in (("R1=100m_Delta=1e2_lP", mp.mpf(100), 100 * lP),
                            ("vdb_region_IV_R=3e-15m_Delta=1e2_lP", mp.mpf("3e-15"), 100 * lP)):
            R2 = R1 + D
            lower = mp.mpf(1) / 6 * R1**3 / (D * (2 * R1 + D)) * k           # v = c
            radial = mp.mpf(1) / 12 * R1 * R2 / D * k
            pf = mp.mpf(1) / 12 * (3 * R1**2 + 3 * R1 * D + D**2) / (3 * D) * k
            out[name] = {"R1_m": float(R1), "Delta_m": float(D),
                         "universal_lower_bound_kg": float(lower),
                         "radial_optimum_kg": float(radial),
                         "pfenning_ford_linear_kg": float(pf),
                         "in_solar_masses_lower": float(lower / M_SUN),
                         "pf/lower_minus_1": float(pf / lower - 1),
                         "radial/lower_minus_1": float(radial / lower - 1),
                         "1.5*Delta/R1": float(mp.mpf(3) / 2 * D / R1)}
    return out


def main():
    od = out_dir("E11_warp_energy_bound")
    write_environment(od, sys.argv)
    t0 = time.time()
    res = {"description": "checks for theorem T01 (papers/T01_alcubierre_energy_bound)", "units": "G = c = 1, v = 1"}
    res["symbolic"] = symbolic_checks()
    print("symbolic:", json.dumps(res["symbolic"], indent=1))
    res["J_table"] = J_table()
    for row in res["J_table"]:
        print("J  D/R1=%-7g J=%.15g  methods %.1e  J/lower=%.10f  (up-J)/R1=%.3e  Jrad/J=%.12f" % (
            row["Delta/R1"], row["J_mpmath"], row["rel_diff_methods"], row["J/lower"], row["(upper-J)/R1"],
            row["J_rad/J"]))
    res["trials"] = trial_table(1.0, 1.5)
    for row in res["trials"]["rows"]:
        print("trial %-26s %-16s D/(4piJ)=%.6f  conv %.1e" % (row["wall"], row["profile"], row["D_perp/(4 pi J)"],
                                                              row["rel_change_n200_n400"]))
    res["sharpness"] = sharp_table(1.0, 1.5)
    for row in res["sharpness"]["rows"]:
        print("sharp eps=%-7g D/(4piJ)=%.8f" % (row["eps"], row["D_perp/(4 pi J)"]))
    print("sharp grid check:", res["sharpness"]["grid_check"], res["sharpness"]["constraints_eps0.02"])
    res["large_R2"] = large_R2_table()
    for row in res["large_R2"]:
        print("large R2/R1=%-8g J=%.6f upper=%.6f asym=%.6f J/Jrad=%.4f" % (
            row["R2/R1"], row["J"], row["upper_2R1/ln((R2^2-R1^2)/R1^2)"], row["asymptotic_R1/ln(R2/R1)"],
            row["J/J_rad"]))
    res["cylinder"] = cylinder_example()
    print("cylinder:", json.dumps(res["cylinder"], indent=1))
    res["physical"] = physical_numbers()
    print("physical:", json.dumps(res["physical"], indent=1))
    res["vdb_region_IV"] = res["physical"]["vdb_region_IV_R=3e-15m_Delta=1e2_lP"]
    res["runtime_s"] = round(time.time() - t0, 1)
    with open(os.path.join(od, "summary.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    print(f"done in {res['runtime_s']} s")


if __name__ == "__main__":
    main()
