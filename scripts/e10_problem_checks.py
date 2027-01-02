"""E10: independent numerical and symbolic checks for the ten worked problems in problems/Q01..Q10.

Every number quoted in problems/*.md that can be computed is computed here, and every identity that can be
decided by plain polynomial expansion is decided here with sympy.  Nothing here is new: the problems are
textbook/literature results (KNOWN RESULT).  The point is to check the first answers given in the project
chat on 2026-12-30 instead of copying them; disagreements are listed in problems/ERRATA_FIRST_ANSWERS.md.

  Q1  dimensions; isoenergetic (non)degeneracy of the Kepler part in Delaunay variables (sympy)
  Q2  Nekhoroshev time and drift bounds for a = b = 1/(2N)
  Q3  connectivity of the Earth-Moon Hill region for C just above C_L1, between C_L2 and C_L1, just below C_L2
  Q4  monodromy of a small Sun-Earth L1 Lyapunov orbit: eigenvalue structure and symplecticity
  Q5  Alcubierre metric: sign of 3 rho + tr S in the wall (the first answer's NEC argument needs it < 0)
  Q6  quantum-inequality wall thickness, with and without the Alcubierre prefactor 1/(32 pi)
  Q7  Pfenning-Ford energy for R = 100 m, Delta = 1e-33 m (question's formula and exact prefactor)
  Q8  Van Den Broeck numbers
  Q9  3-curvature of a static spherical matter shell: 3R = 4 m'(r)/r^2 (sympy)
  Q10 Lentz-type shift beta = grad phi: K^2 - K_ij K^ij = 2 sigma_2(Hess phi) = a total divergence (sympy);
      the general vorticity identity of Santiago-Schuster-Visser 2022; a numerical example showing that a
      decaying gradient shift has zero total Eulerian energy and an energy density of both signs.
Run:  python3 -I scripts/e10_problem_checks.py      (about a minute)
"""
import itertools
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402
from scipy import ndimage  # noqa: E402

from common import dump, load_jpl, out_dir, write_environment  # noqa: E402
from e09_alcubierre_energy import einstein_tensor  # noqa: E402
from cr3bp import core, periodic  # noqa: E402

# CODATA 2018 / IAU values (SI)
C_LIGHT = 299792458.0
G_NEWTON = 6.67430e-11
HBAR = 1.054571817e-34
M_SUN = 1.98847e30
M_UNIVERSE = 1e53          # order of magnitude used in the question (kg)


def q1_kam():
    dims = {str(N): {"phase_space": 2 * N, "energy_surface": 2 * N - 1, "torus": N,
                     "codimension_in_energy_surface": N - 1} for N in (2, 3, 4)}
    L, G, H = sp.symbols("L G H", positive=True)

    def bordered_det(H0, acts):
        grad = sp.Matrix([sp.diff(H0, a) for a in acts])
        hess = sp.hessian(H0, acts)
        n = len(acts)
        B = sp.zeros(n + 1, n + 1)
        B[:n, :n] = hess
        B[:n, n] = grad
        B[n, :n] = grad.T
        return sp.simplify(B.det()), sp.simplify(hess.det())

    planar_rot = bordered_det(-1 / (2 * L ** 2) - G, [L, G])          # rotating frame, planar (2 dof)
    planar_inertial = bordered_det(-1 / (2 * L ** 2), [L, G])         # inertial Kepler, planar
    spatial_rot = bordered_det(-1 / (2 * L ** 2) - H, [L, G, H])      # rotating frame, spatial (3 dof)
    return {"dimensions": dims,
            "isoenergetic_det_planar_rotating_Kepler(-1/2L^2 - G)": str(planar_rot[0]),
            "hessian_det_planar_rotating_Kepler": str(planar_rot[1]),
            "isoenergetic_det_planar_inertial_Kepler(-1/2L^2)": str(planar_inertial[0]),
            "isoenergetic_det_spatial_rotating_Kepler(-1/2L^2 - H)": str(spatial_rot[0]),
            "planar_rotating_det_equals_3/L^4": sp.simplify(planar_rot[0] - 3 / L ** 4) == 0}


def q2_nekhoroshev():
    rows = []
    for N in (2, 3):
        a = b = 1.0 / (2 * N)
        for eps in (1e-3, 1e-6, 1e-12):
            x = eps ** (-a)
            rows.append({"N": N, "eps": eps, "a=b": a, "eps^-a": x, "T/T0=exp(eps^-a)": math.exp(x) if x < 700 else None,
                         "log10(T/T0)": x / math.log(10), "drift_bound_eps^b": eps ** b})
    return rows


def q3_hill_region():
    sysd = load_jpl("earth-moon_system.json")["system"]
    mu = float(sysd["mass_ratio"])
    Lp = core.lagrange_points(mu)
    CL = {k: core.jacobi(np.array([*Lp[k], 0.0, 0.0, 0.0]), mu) for k in ("L1", "L2", "L3")}
    n = 2401
    xs = np.linspace(-1.6, 1.6, n)
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    r1 = np.sqrt((X + mu) ** 2 + Y ** 2)
    r2 = np.sqrt((X - 1 + mu) ** 2 + Y ** 2)
    with np.errstate(divide="ignore"):
        two_omega = X ** 2 + Y ** 2 + 2 * (1 - mu) / r1 + 2 * mu / r2
    idx = lambda x, y: (int(round((x + 1.6) / 3.2 * (n - 1))), int(round((y + 1.6) / 3.2 * (n - 1))))
    probes = {"earth_realm": idx(-mu + 0.1, 0.0), "moon_realm": idx(1 - mu + 0.03, 0.0),
              "exterior": idx(0.0, 1.55)}
    d = CL["L1"] - CL["L2"]
    cases = {"C_L1 + d/4": CL["L1"] + d / 4, "(C_L1 + C_L2)/2": 0.5 * (CL["L1"] + CL["L2"]),
             "C_L2 - d/4": CL["L2"] - d / 4}
    out = {"mu": mu, "C": CL, "grid": n, "spacing": 3.2 / (n - 1), "cases": {}}
    for name, C in cases.items():
        allowed = two_omega >= C
        lab, ncomp = ndimage.label(allowed)          # 4-connectivity
        comp = {k: int(lab[v]) for k, v in probes.items()}
        out["cases"][name] = {"C": C, "n_components": int(ncomp), "probe_components": comp,
                              "earth_and_moon_connected": comp["earth_realm"] == comp["moon_realm"],
                              "exterior_connected_to_earth": comp["exterior"] == comp["earth_realm"],
                              "all_probes_allowed": all(bool(allowed[v]) for v in probes.values())}
    return out


def q4_monodromy():
    sysd = load_jpl("sun-earth_lyapunov_L1.json")["system"]
    mu = float(sysd["mass_ratio"])
    X = periodic.lyapunov_first(mu, "L1", amp=1e-4)
    M, closure = periodic.monodromy(X, mu, spatial=False)
    ev = np.linalg.eigvals(M)
    # canonical momenta p = v + A q (px = vx - y, py = vy + x): the STM in (q, p) must be symplectic
    T = np.eye(6)
    T[3, 1], T[4, 0] = -1.0, 1.0
    Mp = T @ M @ np.linalg.inv(T)
    J = np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]])
    symp = float(np.max(np.abs(Mp.T @ J @ Mp - J)))
    order = np.argsort(-np.abs(ev))
    ev = ev[order]
    lam_u = ev[0]
    near_one = sorted(ev, key=lambda z: abs(z - 1))[:2]
    on_circle = [z for z in ev if abs(abs(z) - 1) < 1e-6 and abs(z - 1) > 1e-3]
    xL = core.lagrange_points(mu)["L1"][0]
    lam, nu, nuz, c2 = core.collinear_linear_frequencies(xL, mu)
    return {"mu": mu, "x0": X[0], "vy0": X[1], "period": 2 * X[2], "closure": closure,
            "eigenvalues": [[float(z.real), float(z.imag)] for z in ev],
            "lambda_u": float(lam_u.real), "lambda_u_imag": float(abs(lam_u.imag)),
            "product_of_largest_and_smallest_modulus": float(abs(ev[0]) * abs(ev[-1])),
            "two_closest_to_1": [[float(z.real), float(z.imag)] for z in near_one],
            "vertical_pair_on_unit_circle": [[float(z.real), float(z.imag)] for z in on_circle],
            "symplecticity_max_abs(Mp^T J Mp - J)": symp,
            "linear_at_L1": {"saddle_rate_lambda": lam, "planar_frequency_nu": nu,
                             "vertical_frequency": nuz, "exp(lambda*T)": math.exp(lam * 2 * X[2])}}


def q5_trace_check(n_pts=600, seed=7):
    """rho = G_nn/8pi, S_ij = G_ij/8pi (the coordinate basis d_i is orthonormal and tangent to the slices),
    Q = 3 rho + tr S.  If Q < 0 at a point, then rho + S_ee < 0 for some axis e, and one of k = n +- e has
    T_kk < 0: the NEC fails there.  Tanh profile R = 1, sigma = 4, v = 1, t = 0 (as in E09)."""
    t, x, y, z, v = sp.symbols("t x y z v", real=True)
    Xc = [t, x, y, z]
    F = sp.Function("F")(t, x, y, z)
    g = sp.Matrix([[-1 + v ** 2 * F ** 2, -v * F, 0, 0], [-v * F, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    G, _ = einstein_tensor(g, Xc)
    derivs = {}
    for order in (1, 2):
        for combo in itertools.combinations_with_replacement(range(4), order):
            der = sp.diff(F, *[Xc[i] for i in combo])
            derivs[der] = sp.Symbol("F_" + "".join("txyz"[i] for i in combo))
    F0 = sp.Symbol("F_0")
    Gp = G.applyfunc(lambda e: e.xreplace(derivs).xreplace({F: F0}))
    syms = [F0] + list(derivs.values())
    Gf = sp.lambdify([v] + syms, Gp, "numpy")
    R0, sig, vv = 1.0, 4.0, 1.0
    r_e = sp.sqrt((x - v * t) ** 2 + y ** 2 + z ** 2)
    prof = (sp.tanh(sig * (r_e + R0)) - sp.tanh(sig * (r_e - R0))) / (2 * sp.tanh(sig * R0))
    funs = [sp.lambdify((t, x, y, z, v), prof, "numpy")]
    for der in derivs:
        combo = [a[0] for a in der.variable_count for _ in range(a[1])]
        funs.append(sp.lambdify((t, x, y, z, v), sp.diff(prof, *combo), "numpy"))
    rng = np.random.default_rng(seed)
    Qmin, Qmax, nneg, worst = np.inf, -np.inf, 0, None
    on_axis = []
    for i in range(n_pts):
        rr = rng.uniform(R0 - 0.6, R0 + 0.6)
        u = rng.normal(size=3)
        u /= np.linalg.norm(u)
        p = rr * u
        vals = [f(0.0, *p, vv) for f in funs]
        Gn = np.array(Gf(vv, *vals), dtype=float)
        nvec = np.array([1.0, vv * vals[0], 0, 0])
        rho = nvec @ Gn @ nvec / (8 * np.pi)
        trS = (Gn[1, 1] + Gn[2, 2] + Gn[3, 3]) / (8 * np.pi)
        Q = 3 * rho + trS
        nneg += int(Q < -1e-12)
        if Q < Qmin:
            Qmin, worst = Q, {"point": p.tolist(), "rho": rho, "trS": trS}
        Qmax = max(Qmax, Q)
    for xx in np.linspace(0.4, 1.6, 7):            # on the axis of motion, where rho = 0
        p = np.array([xx, 0.0, 0.0])
        vals = [f(0.0, *p, vv) for f in funs]
        Gn = np.array(Gf(vv, *vals), dtype=float)
        nvec = np.array([1.0, vv * vals[0], 0, 0])
        rho = nvec @ Gn @ nvec / (8 * np.pi)
        trS = (Gn[1, 1] + Gn[2, 2] + Gn[3, 3]) / (8 * np.pi)
        on_axis.append({"x": float(xx), "rho": float(rho), "3rho+trS": float(3 * rho + trS)})
    return {"profile": {"R": R0, "sigma": sig, "v": vv}, "n_points": n_pts, "seed": seed,
            "min_3rho+trS": Qmin, "max_3rho+trS": Qmax, "n_negative": nneg, "argmin": worst,
            "on_axis": on_axis}


def q6_qi():
    lP = math.sqrt(HBAR * G_NEWTON / C_LIGHT ** 3)
    C_FR = 3 / (32 * math.pi ** 2)       # Ford-Roman 1997, massless scalar, Lorentzian sampling
    return {"planck_length_m": lP, "C_FordRoman=3/(32pi^2)": C_FR, "sqrt(C)": math.sqrt(C_FR),
            "Delta_max_as_posed(sqrt(C) lP)_m": math.sqrt(C_FR) * lP,
            "Delta_max_with_alcubierre_prefactor(sqrt(32 pi C) lP)_m": math.sqrt(32 * math.pi * C_FR) * lP,
            "sqrt(32 pi C)": math.sqrt(32 * math.pi * C_FR),
            "Pfenning_Ford_bound_~1e2_lP_m": 1e2 * lP}


def q7_pf():
    c2G = C_LIGHT ** 2 / G_NEWTON
    R, D = 100.0, 1e-33
    lP = math.sqrt(HBAR * G_NEWTON / C_LIGHT ** 3)
    E_q = c2G * R * R / D
    E_exact = c2G * (R * R / D + D / 12) / 12
    E_pf = c2G * (R * R / (1e2 * lP)) / 12
    return {"c^2/G_kg_per_m": c2G, "R_m": R, "Delta_m": D,
            "|E|/c^2_question_formula_kg": E_q, "ratio_to_1e53kg": E_q / M_UNIVERSE,
            "|E|/c^2_exact_piecewise_linear_(1/12)(R^2/D + D/12)_kg": E_exact,
            "ratio_exact_to_1e53kg": E_exact / M_UNIVERSE,
            "|E|/c^2_with_Delta=1e2_lP_and_1/12_kg": E_pf}


def q8_vdb():
    c2G = C_LIGHT ** 2 / G_NEWTON
    R_out, D, B = 1e-15, 1e-33, 1e17
    E1 = c2G * R_out ** 2 / D
    return {"inner_proper_radius_B*R_m": B * R_out, "wall_energy_question_formula_kg": E1,
            "wall_energy_in_solar_masses": E1 / M_SUN,
            "with_exact_1/12_prefactor_kg": E1 / 12, "with_1/12_in_solar_masses": E1 / 12 / M_SUN,
            "reduction_factor_vs_Q7": (c2G * 100.0 ** 2 / 1e-33) / E1}


def ricci_scalar_3d(gm, X):
    Gt, ginv = einstein_tensor(gm, X)
    trG = sp.expand(sum(ginv[a, b] * Gt[a, b] for a in range(3) for b in range(3)))
    return sp.simplify(-2 * trG)            # in 3 dimensions g^ab G_ab = R - (3/2) R = -R/2


def q9_shell():
    r, th, ph = sp.symbols("r theta phi", positive=True)
    m = sp.Function("m")(r)
    gm = sp.diag(1 / (1 - 2 * m / r), r ** 2, r ** 2 * sp.sin(th) ** 2)
    R3 = ricci_scalar_3d(gm, [r, th, ph])
    diff = sp.simplify(R3 - 4 * sp.diff(m, r) / r ** 2)
    # constant shift in a flat region: K_ij = (d_i b_j + d_j b_i)/2 = 0
    x, y, z = sp.symbols("x y z", real=True)
    b = sp.symbols("b1 b2 b3", real=True)
    K = sp.Matrix(3, 3, lambda i, j: (sp.diff(b[j], [x, y, z][i]) + sp.diff(b[i], [x, y, z][j])) / 2)
    return {"3R_of_dr^2/(1-2m/r)+r^2dOmega^2": str(R3), "3R_minus_4m'/r^2": str(diff),
            "constant_shift_K_ij_all_zero": K == sp.zeros(3, 3)}


def q10_identities():
    x, y, z = sp.symbols("x y z", real=True)
    X = [x, y, z]
    phi = sp.Function("phi")(x, y, z)
    Hs = sp.hessian(phi, X)
    K2_minus = sp.expand(Hs.trace() ** 2 - sum(Hs[i, j] ** 2 for i in range(3) for j in range(3)))
    sum_ij = sp.expand(sum(Hs[i, i] * Hs[j, j] - Hs[i, j] ** 2 for i in range(3) for j in range(3) if i != j))
    sigma2 = sp.expand(Hs[0, 0] * Hs[1, 1] + Hs[0, 0] * Hs[2, 2] + Hs[1, 1] * Hs[2, 2]
                       - Hs[0, 1] ** 2 - Hs[0, 2] ** 2 - Hs[1, 2] ** 2)
    lap = Hs.trace()
    grad = [sp.diff(phi, a) for a in X]
    div_form = sp.expand(sum(sp.diff(grad[i] * lap - sum(grad[j] * Hs[i, j] for j in range(3)), X[i])
                             for i in range(3)))
    # general shift (Santiago-Schuster-Visser 2022, Eq. 4.5): K^2 - K.K = -|curl b|^2/2 + div(...)
    b = [sp.Function(f"b{i}")(x, y, z) for i in range(3)]
    Db = sp.Matrix(3, 3, lambda i, j: sp.diff(b[j], X[i]))          # Db[i, j] = d_i b_j
    Kb = (Db + Db.T) / 2
    lhs = sp.expand(Kb.trace() ** 2 - sum(Kb[i, j] ** 2 for i in range(3) for j in range(3)))
    curl = [sp.diff(b[2], y) - sp.diff(b[1], z), sp.diff(b[0], z) - sp.diff(b[2], x),
            sp.diff(b[1], x) - sp.diff(b[0], y)]
    divb = Db.trace()
    flux = [b[i] * divb - sum(b[j] * sp.diff(b[i], X[j]) for j in range(3)) for i in range(3)]
    rhs = sp.expand(-sum(c ** 2 for c in curl) / 2 + sum(sp.diff(flux[i], X[i]) for i in range(3)))
    ident = {"K2-KK_equals_sum_i!=j": sp.expand(K2_minus - sum_ij) == 0,
             "K2-KK_equals_2sigma2": sp.expand(K2_minus - 2 * sigma2) == 0,
             "2sigma2_is_divergence_of(phi_i lap - phi_j phi_ij)": sp.expand(2 * sigma2 - div_form) == 0,
             "general_shift_K2-KK_equals_-|curl|^2/2+div": sp.expand(lhs - rhs) == 0}
    # numerical example: phi = exp(-r^2) (x + 0.7 x y + 0.4 z^2); rho = sigma_2 / (8 pi)
    ph = sp.exp(-(x ** 2 + y ** 2 + z ** 2)) * (x + sp.Rational(7, 10) * x * y + sp.Rational(2, 5) * z ** 2)
    Hn = sp.hessian(ph, X)
    s2 = Hn[0, 0] * Hn[1, 1] + Hn[0, 0] * Hn[2, 2] + Hn[1, 1] * Hn[2, 2] - Hn[0, 1] ** 2 - Hn[0, 2] ** 2 - Hn[1, 2] ** 2
    f = sp.lambdify((x, y, z), s2 / (8 * sp.pi), "numpy")
    g1 = np.linspace(-6, 6, 241)
    XX, YY, ZZ = np.meshgrid(g1, g1, g1, indexing="ij")
    rho = f(XX, YY, ZZ)
    h = g1[1] - g1[0]
    tot = float(np.sum(rho) * h ** 3)
    pos = float(np.sum(np.clip(rho, 0, None)) * h ** 3)
    neg = float(np.sum(np.clip(rho, None, 0)) * h ** 3)
    return {"identities": ident, "example": {"phi": str(ph), "grid": "241^3 on [-6,6]^3",
                                             "integral_rho": tot, "integral_positive_part": pos,
                                             "integral_negative_part": neg,
                                             "relative_total": abs(tot) / (pos - neg),
                                             "min_rho": float(rho.min()), "max_rho": float(rho.max())}}


def main():
    d = out_dir("E10_problem_checks")
    write_environment(d, sys.argv)
    t0 = time.time()
    res = {"Q1": q1_kam(), "Q2": q2_nekhoroshev(), "Q3": q3_hill_region(), "Q4": q4_monodromy(),
           "Q5": q5_trace_check(), "Q6": q6_qi(), "Q7": q7_pf(), "Q8": q8_vdb(), "Q9": q9_shell(),
           "Q10": q10_identities()}
    res["runtime_s"] = round(time.time() - t0, 1)
    dump(d, "summary.json", res)
    import json
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
