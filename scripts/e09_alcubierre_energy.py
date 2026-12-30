"""E09 (warp-metric track, first experiment): energy density of the Alcubierre metric from scratch.

Metric (G = c = 1):  ds^2 = -dt^2 + (dx - v F dt)^2 + dy^2 + dz^2.

Step 1 keeps F = F(t, x, y, z) an ARBITRARY function, so every component of the Einstein tensor is a
polynomial in F and its partial derivatives and sympy can decide identities by plain expansion (no
square roots, no `simplify`).  We compute Christoffels -> Riemann -> Ricci -> G_ab and contract with the
Eulerian (normal) observer n^a = (1, vF, 0, 0) (lapse 1).  Claim checked: G_ab n^a n^b = -(v^2/4)(F_y^2 + F_z^2).
Step 2 is an independent route to the same number: the 3+1 Hamiltonian constraint with unit lapse and flat
slices, 16 pi rho = K^2 - K_ij K^ij.
Step 3 specialises to Alcubierre's choice F = f(r_s), r_s = sqrt((x - vt)^2 + y^2 + z^2); the chain rule
then gives his closed form  rho = -(1/8 pi) v^2 (y^2 + z^2)/(4 r_s^2) f'(r_s)^2  (checked symbolically).
Step 4 tests the null energy condition numerically: G_ab k^a k^b for null k = n + e (e a unit spatial
vector) at random points of the bubble wall, for the tanh profile.  Negative = NEC violated.
Step 5 integrates the total Eulerian energy E = int rho dV = -(v^2/12) int_0^oo f'(r)^2 r^2 dr for the tanh
profile with two independent quadratures, compares it with the thin-wall value -v^2 R^2 sigma/36 (valid
when sigma R >> 1) and converts metres to kilograms (multiply by c^2/G).
Everything here REPRODUCES known results (KNOWN RESULT); see claims/claims.yaml.
"""
import itertools
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402
from scipy.integrate import quad, simpson  # noqa: E402

from common import dump, out_dir, write_environment  # noqa: E402

C_LIGHT = 299792458.0          # m/s (exact)
G_NEWTON = 6.67430e-11         # m^3 kg^-1 s^-2 (CODATA 2018)
M_SUN = 1.98847e30             # kg (IAU nominal GM_sun / G, rounded)


def sech2(u):
    """sech(u)^2 without overflow."""
    e = np.exp(-2.0 * np.abs(u))
    return 4.0 * e / (1.0 + e) ** 2


def einstein_tensor(g, X):
    """Einstein tensor G_ab of the metric g in coordinates X (no simplification; caller expands)."""
    n = len(X)
    ginv = g.inv()
    ginv = ginv.applyfunc(sp.expand)
    dg = [[[sp.diff(g[a, b], X[c]) for c in range(n)] for b in range(n)] for a in range(n)]
    Gam = [[[sp.expand(sum(ginv[a, d] * (dg[d][b][c] + dg[d][c][b] - dg[b][c][d]) for d in range(n)) / 2)
             for c in range(n)] for b in range(n)] for a in range(n)]
    Ric = sp.zeros(n, n)
    for b in range(n):
        for c in range(n):
            expr = 0
            for a in range(n):
                expr += sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
                for d in range(n):
                    expr += Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a]
            Ric[b, c] = sp.expand(expr)
    R = sp.expand(sum(ginv[a, b] * Ric[a, b] for a in range(n) for b in range(n)))
    G = (Ric - g * R / 2).applyfunc(sp.expand)
    return G, ginv


def main():
    d = out_dir("E09_alcubierre_energy")
    write_environment(d, sys.argv)
    t0 = time.time()
    t, x, y, z, v = sp.symbols("t x y z v", real=True)
    X = [t, x, y, z]
    F = sp.Function("F")(t, x, y, z)
    g = sp.Matrix([[-1 + v ** 2 * F ** 2, -v * F, 0, 0],
                   [-v * F, 1, 0, 0],
                   [0, 0, 1, 0],
                   [0, 0, 0, 1]])
    G, ginv = einstein_tensor(g, X)
    inverse_ok = (g * ginv).applyfunc(sp.expand) == sp.eye(4)
    nvec = sp.Matrix([1, v * F, 0, 0])
    normal_ok = sp.expand((nvec.T * g * nvec)[0, 0]) == -1
    Gnn = sp.expand((nvec.T * G * nvec)[0, 0])
    target = -(v ** 2 / 4) * (sp.diff(F, y) ** 2 + sp.diff(F, z) ** 2)
    step1 = sp.expand(Gnn - target)
    t1 = time.time() - t0

    # Step 2: Hamiltonian constraint, unit lapse, flat slices, shift beta^i = (-vF, 0, 0)
    beta = [-v * F, 0, 0]
    sx = [x, y, z]
    K = sp.Matrix(3, 3, lambda i, j: -(sp.diff(beta[j], sx[i]) + sp.diff(beta[i], sx[j])) / 2)
    ham = sp.expand(K.trace() ** 2 - sum(K[i, j] ** 2 for i in range(3) for j in range(3)))
    step2 = sp.expand(ham / (16 * sp.pi) - target / (8 * sp.pi))

    # Step 3: Alcubierre's F = f(r_s); chain rule by hand (f1 = f'(r_s)), then compare with his formula.
    r_s = sp.sqrt((x - v * t) ** 2 + y ** 2 + z ** 2)
    f1 = sp.Symbol("f1")
    Fy, Fz = f1 * y / r_s, f1 * z / r_s                     # d/dy f(r_s), d/dz f(r_s)
    rho_alc_from_ours = (-(v ** 2 / 4) * (Fy ** 2 + Fz ** 2)) / (8 * sp.pi)
    rho_alcubierre_1994 = -(1 / (8 * sp.pi)) * v ** 2 * (y ** 2 + z ** 2) / (4 * r_s ** 2) * f1 ** 2
    step3 = sp.simplify(rho_alc_from_ours - rho_alcubierre_1994)

    # Step 4: NEC sampling for the tanh profile.  Replace every derivative of F by a symbol, then
    # evaluate those symbols from the explicit profile.
    R0, sig, vv = 1.0, 4.0, 1.0
    derivs = {}
    for order in (1, 2):
        for combo in itertools.combinations_with_replacement(range(4), order):
            der = sp.diff(F, *[X[i] for i in combo])
            derivs[der] = sp.Symbol("F_" + "".join("txyz"[i] for i in combo))
    Fsym = sp.Symbol("F_0")
    G_poly = G.applyfunc(lambda e: e.xreplace(derivs).xreplace({F: Fsym}))
    leftover = [str(a) for a in G_poly.atoms(sp.Derivative)] + [str(a) for a in G_poly.atoms(sp.Function)]
    syms = [Fsym] + list(derivs.values())
    G_fun = sp.lambdify([v] + syms, G_poly, "numpy")
    r_e = sp.sqrt((x - v * t) ** 2 + y ** 2 + z ** 2)
    prof = (sp.tanh(sig * (r_e + R0)) - sp.tanh(sig * (r_e - R0))) / (2 * sp.tanh(sig * R0))
    prof_funs = [sp.lambdify((t, x, y, z, v), prof, "numpy")]
    for der in derivs:
        combo = [a[0] for a in der.variable_count for _ in range(a[1])]
        prof_funs.append(sp.lambdify((t, x, y, z, v), sp.diff(prof, *combo), "numpy"))
    rng = np.random.default_rng(1)
    dirs = {"+x": [1, 0, 0], "-x": [-1, 0, 0], "+y": [0, 1, 0], "-y": [0, -1, 0], "+z": [0, 0, 1],
            "random": None}
    nec = {k: {"min": np.inf, "n_negative": 0, "n": 0} for k in dirs}
    rho_check_max = 0.0
    n_pts = 400
    for _ in range(n_pts):
        # sample in a shell around the wall r_s in [R0 - 0.6, R0 + 0.6], t = 0
        rr = rng.uniform(R0 - 0.6, R0 + 0.6)
        u = rng.normal(size=3)
        u /= np.linalg.norm(u)
        px, py, pz = rr * u
        vals = [fn(0.0, px, py, pz, vv) for fn in prof_funs]
        Gn = np.array(G_fun(vv, *vals), dtype=float)
        nn = np.array([1.0, vv * vals[0], 0, 0])
        # consistency: G_nn / 8pi equals Alcubierre's rho at this point
        fprime = sig * (sech2(sig * (rr + R0)) - sech2(sig * (rr - R0))) / (2 * np.tanh(sig * R0))
        rho_formula = -(1 / (8 * np.pi)) * vv ** 2 * (py ** 2 + pz ** 2) / (4 * rr ** 2) * fprime ** 2
        rho_check_max = max(rho_check_max, abs(nn @ Gn @ nn / (8 * np.pi) - rho_formula))
        for name, e in dirs.items():
            if e is None:
                e = rng.normal(size=3)
                e /= np.linalg.norm(e)
            k = nn + np.array([0.0, *e])
            val = float(k @ Gn @ k)
            rec = nec[name]
            rec["n"] += 1
            rec["n_negative"] += int(val < -1e-12)
            if val < rec["min"]:
                rec["min"], rec["argmin"] = val, [float(px), float(py), float(pz)]

    # Step 5: total Eulerian energy for a few (R, sigma) in metres, v = c.
    rows = []
    for R, sigma in ((100.0, 1.0), (100.0, 10.0), (100.0, 100.0), (1.0, 1.0), (10.0, 5.0)):
        tR = np.tanh(sigma * R)
        dg = lambda s: sigma * (sech2(sigma * (s + R)) - sech2(sigma * (s - R))) / (2 * tR)
        # Method A: adaptive quadrature on pieces around the wall (a single call can miss a thin wall).
        cuts = sorted({0.0, max(0.0, R - 40 / sigma), max(0.0, R - 5 / sigma), R, R + 5 / sigma, R + 40 / sigma})
        I, err = 0.0, 0.0
        for a, b in zip(cuts[:-1], cuts[1:]):
            Ii, ei = quad(lambda s: dg(s) ** 2 * s * s, a, b, limit=1000, epsabs=0, epsrel=1e-12)
            I, err = I + Ii, err + ei
        # Method B: composite Simpson on a uniform grid fine enough to resolve the wall (independent check).
        n_grid = 2_000_001
        sgrid = np.linspace(0.0, R + 40 / sigma, n_grid)
        I_simpson = simpson(dg(sgrid) ** 2 * sgrid ** 2, x=sgrid)
        E_m = -I / 12.0
        thin = -R * R * sigma / 36.0
        rows.append({"R_m": R, "sigma_per_m": sigma, "integral_fprime2_r2": I, "quad_error": err,
                     "integral_simpson": float(I_simpson), "rel_diff_methods": abs(I - I_simpson) / I,
                     "E_geometric_m": E_m, "thin_wall_-R^2_sigma/36": thin, "ratio_to_thin_wall": E_m / thin,
                     "E_kg": E_m * C_LIGHT ** 2 / G_NEWTON,
                     "E_solar_masses": E_m * C_LIGHT ** 2 / G_NEWTON / M_SUN})
    # Step 5b: two closed forms to compare against.
    #  (i) tanh wall, sigma R >> 1:  I = sigma R^2/3 + (pi^2 - 6)/(36 sigma) + O(sigma R^2 e^{-2 sigma R})
    #      (uses int sech^4 = 4/3, int u sech^4 = 0, int u^2 sech^4 = (pi^2 - 6)/9 over the real line);
    # (ii) piecewise-linear wall of thickness D (f' = -1/D on [R - D/2, R + D/2]):  I = R^2/D + D/12 exactly,
    #      i.e. E = -(v^2/12)(R^2/D + D/12) (the form used by Pfenning and Ford 1997).
    sech4_u2, _ = quad(lambda u: u * u * sech2(u) ** 2, -60, 60, epsabs=0, epsrel=1e-13, limit=500)
    sech4_0, _ = quad(lambda u: sech2(u) ** 2, -60, 60, epsabs=0, epsrel=1e-13, limit=500)
    for row in rows:
        R, sigma = row["R_m"], row["sigma_per_m"]
        row["two_term_asymptotic"] = sigma * R * R / 3 + (np.pi ** 2 - 6) / (36 * sigma)
        row["integral_minus_two_term"] = row["integral_fprime2_r2"] - row["two_term_asymptotic"]
    lin_rows = []
    for R, D in ((100.0, 1.0), (100.0, 0.01), (2.0, 1.0)):
        I_lin, _ = quad(lambda s: s * s / D ** 2, R - D / 2, R + D / 2, epsabs=0, epsrel=1e-13)
        lin_rows.append({"R": R, "D": D, "integral_numeric": I_lin, "closed_form_R2/D+D/12": R * R / D + D / 12,
                         "abs_diff": abs(I_lin - (R * R / D + D / 12))})
    res_asym = {"int_sech4": sech4_0, "int_sech4_minus_4/3": sech4_0 - 4 / 3,
                "int_u2_sech4": sech4_u2, "int_u2_sech4_minus_(pi^2-6)/9": sech4_u2 - (np.pi ** 2 - 6) / 9,
                "piecewise_linear_wall": lin_rows}
    res = {"inverse_metric_ok": inverse_ok, "normal_is_unit_timelike": normal_ok,
           "step1_Gnn_minus_target_expanded": str(step1),
           "step1_runtime_s": round(t1, 1),
           "step2_hamiltonian_constraint_minus_target": str(step2),
           "step3_chain_rule_minus_alcubierre_1994": str(step3),
           "step4_leftover_derivative_atoms": leftover,
           "step4_rho_pointwise_max_abs_diff": rho_check_max,
           "step4_nec": {k: {kk: (float(vv_) if isinstance(vv_, (float, np.floating)) else vv_)
                             for kk, vv_ in r.items()} for k, r in nec.items()},
           "step4_profile": {"R": R0, "sigma": sig, "v": vv, "n_points": n_pts,
                             "sample": "t = 0, r_s uniform in [R-0.6, R+0.6], isotropic direction"},
           "step5_total_energy": rows,
           "step5b_closed_forms": res_asym,
           "constants": {"c": C_LIGHT, "G": G_NEWTON, "M_sun": M_SUN},
           "runtime_s": round(time.time() - t0, 1)}
    dump(d, "summary.json", res)
    for k, val in res.items():
        print(k, ":", val)


if __name__ == "__main__":
    main()
