"""E02: symbolic checks of the identities in proofs/collinear_points.md, and a numerical scan of the
linear type of all five Lagrange points over 2,000 mass ratios in (0, 1/2]."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

from common import dump, out_dir, write_environment  # noqa: E402
from cr3bp import core  # noqa: E402


def symbolic_checks():
    mu, r1, r2, lam = sp.symbols("mu r1 r2 lambda", positive=True)
    out = {}
    # L1: (1-mu)/r1^2 = r1 - mu + mu/r2^2 (with r1 + r2 = 1, used only through the condition)
    one_minus_mu = r1 ** 2 * (r1 - mu + mu / r2 ** 2)
    c2 = one_minus_mu / r1 ** 3 + mu / r2 ** 3
    out["L1_identity"] = sp.simplify(c2 - (1 + mu * ((1 / r1) * (1 / r2 ** 2 - 1) + 1 / r2 ** 3))) == 0
    # L2: (1-mu)/r1^2 = r1 - mu - mu/r2^2, r1 = 1 + r2
    one_minus_mu = r1 ** 2 * (r1 - mu - mu / r2 ** 2)
    c2 = (one_minus_mu / r1 ** 3 + mu / r2 ** 3).subs(r1, 1 + r2)
    out["L2_identity"] = sp.simplify(c2 - (1 + mu * (1 - r2 ** 3) / ((1 + r2) * r2 ** 3))) == 0
    x = 2 - mu
    out["L2_f_at_2_minus_mu"] = str(sp.factor(sp.simplify(x - (1 - mu) / 4 - mu)))
    # L3: (1-mu)/r1^2 = r1 + mu - mu/r2^2
    one_minus_mu = r1 ** 2 * (r1 + mu - mu / r2 ** 2)
    c2 = one_minus_mu / r1 ** 3 + mu / r2 ** 3
    out["L3_identity"] = sp.simplify(c2 - (1 + mu * ((1 / r1) * (1 - 1 / r2 ** 2) + 1 / r2 ** 3))) == 0
    # characteristic polynomial at a collinear point
    c = sp.symbols("c2", positive=True)
    M = sp.Matrix([[0, 0, 1, 0], [0, 0, 0, 1], [1 + 2 * c, 0, 0, 2], [0, 1 - c, -2, 0]])
    p = sp.expand((M - lam * sp.eye(4)).det())
    out["collinear_charpoly_matches"] = sp.simplify(p - (lam ** 4 + (2 - c) * lam ** 2 + (1 + 2 * c) * (1 - c))) == 0
    # L4: equilibrium for all mu, Hessian, characteristic polynomial, Routh value
    X, Y = sp.symbols("x y", real=True)
    R1 = sp.sqrt((X + mu) ** 2 + Y ** 2)
    R2 = sp.sqrt((X - 1 + mu) ** 2 + Y ** 2)
    Om = (X ** 2 + Y ** 2) / 2 + (1 - mu) / R1 + mu / R2
    L4 = {X: sp.Rational(1, 2) - mu, Y: sp.sqrt(3) / 2}
    out["L4_gradient_zero"] = [sp.simplify(sp.diff(Om, v).subs(L4)) == 0 for v in (X, Y)]
    H = sp.Matrix([[sp.diff(Om, a, b) for b in (X, Y)] for a in (X, Y)]).subs(L4).applyfunc(sp.simplify)
    out["L4_hessian"] = [[str(H[i, j]) for j in range(2)] for i in range(2)]
    M4 = sp.Matrix([[0, 0, 1, 0], [0, 0, 0, 1], [H[0, 0], H[0, 1], 0, 2], [H[1, 0], H[1, 1], -2, 0]])
    p4 = sp.expand(sp.simplify((M4 - lam * sp.eye(4)).det()))
    out["L4_charpoly_matches"] = sp.simplify(p4 - (lam ** 4 + lam ** 2 + sp.Rational(27, 4) * mu * (1 - mu))) == 0
    out["L4_C"] = str(sp.simplify(2 * Om.subs(L4)))
    roots = sp.solve(sp.Eq(27 * mu * (1 - mu), 1), mu)
    muR = min(roots, key=lambda r: float(r))
    out["routh_mu_exact"] = str(sp.nsimplify(muR))
    out["routh_mu_equals_(1-sqrt(69)/9)/2"] = sp.simplify(muR - (1 - sp.sqrt(69) / 9) / 2) == 0
    out["routh_mu_numeric"] = float(muR)
    return out


def numerical_scan(n=2000):
    mus = np.concatenate([np.logspace(-9, np.log10(0.5), n // 2), np.linspace(1e-3, 0.5, n // 2)])
    bad, worst_formula = [], 0.0
    l4 = {"stable_ok": 0, "unstable_ok": 0, "violations": []}
    muR = core.routh_mu()
    for mu in mus:
        pts = core.lagrange_points(mu)
        for k in ("L1", "L2", "L3"):
            p = pts[k]
            ev = np.linalg.eigvals(core.jacobian_matrix((*p, 0, 0, 0), mu))
            real = ev[np.abs(ev.imag) < 1e-9 * max(1, np.abs(ev).max())]
            imag = ev[np.abs(ev.real) < 1e-9 * max(1, np.abs(ev).max())]
            lam, nu, nuz, c2 = core.collinear_linear_frequencies(p[0], mu)
            if not (len(real) == 2 and len(imag) == 4 and c2 > 1):
                bad.append((float(mu), k))
            worst_formula = max(worst_formula, abs(np.max(real.real) - lam) / lam,
                                min(abs(np.sort(np.abs(imag.imag)) - np.array([min(nu, nuz)] * 2 + [max(nu, nuz)] * 2)).max(), 1))
        ev4 = np.linalg.eigvals(core.jacobian_matrix((*pts["L4"], 0, 0, 0), mu))
        maxre = np.max(np.abs(ev4.real))
        if abs(mu - muR) < 1e-6:
            continue  # too close to the double root to classify in floating point
        predicted_stable = mu < muR
        observed_stable = maxre < 1e-7
        if predicted_stable and observed_stable:
            l4["stable_ok"] += 1
        elif not predicted_stable and not observed_stable:
            l4["unstable_ok"] += 1
        else:
            l4["violations"].append(float(mu))
    return {"n_mass_ratios": int(len(mus)), "collinear_not_saddle_centre": bad,
            "max_rel_error_closed_form_vs_eig": float(worst_formula), "L4": l4, "routh_mu": muR}


def main():
    d = out_dir("E02_linear_stability")
    write_environment(d, sys.argv)
    res = {"symbolic": symbolic_checks(), "numerical": numerical_scan()}
    dump(d, "results.json", res)
    for k, v in res["symbolic"].items():
        print(k, v)
    n = res["numerical"]
    print("mass ratios scanned:", n["n_mass_ratios"], "| collinear points not saddle x centre:", len(n["collinear_not_saddle_centre"]))
    print("max rel. error closed form vs numerical eigenvalues:", n["max_rel_error_closed_form_vs_eig"])
    print("L4: stable as predicted:", n["L4"]["stable_ok"], "unstable as predicted:", n["L4"]["unstable_ok"],
          "violations:", len(n["L4"]["violations"]))


if __name__ == "__main__":
    main()
