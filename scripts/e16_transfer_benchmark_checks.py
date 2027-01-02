"""E16: independent checks of the numbers quoted by the Earth-Moon transfer benchmarks (roadmap day 8).

The benchmark papers are summarised in literature/EARTH_MOON_TRANSFER_BENCHMARKS.md.  This script checks,
with our own arithmetic, the numbers that can be checked without the four-body model (which is built on
day 9):

  A. The Hohmann reference used by Topputo (2013) and Oshima et al. (2019), 3954 m/s and 5 days from a
     167 km circular Earth orbit to a 100 km circular Moon orbit: patched conics with the gravitational
     parameters of Topputo's footnote (398,600 and 4,902 km^3/s^2), in three conventions for the Moon's
     speed.
  B. Koon et al. (2001, Sec. 3.6): from a 200 km circular Earth orbit "approximately 3150 m/s" reaches the
     energy of the Earth-Moon L1 and L2, and "another 50 m/s" that of the Sun-Earth L1 and L2.  We compute
     the tangential burn that brings the Jacobi constant down to C(L1) and C(L2), in each circular restricted
     three-body problem, at the best point of the circular orbit; and, as a second reading of "reach", the
     two-body burn that raises the apogee to the distance of each point.
  C. The bicircular-model constants of Simo et al. (1995) as tabulated by de Almeida Junior et al. (2021,
     Table 1): the dimensionless parameters (mu, m_s, a_s, omega_s), their internal consistency (Kepler's
     third law for the Earth-Moon pair and for the Sun), and the two velocity units found in use.
  D. Arithmetic on quoted numbers: Oshima et al.'s "about 200 m/s" gain, and what the "18 %" (Belbruno and
     Miller 1993, abstract) and "about 20 %" (Koon et al. 2001) savings can refer to.

Usage: python3 -I scripts/e16_transfer_benchmark_checks.py
"""
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
from scipy.optimize import minimize_scalar  # noqa: E402

from common import dump, out_dir, write_environment  # noqa: E402
from cr3bp import core  # noqa: E402

GM_E, GM_M = 398600.0, 4902.0          # km^3/s^2, Topputo (2013) footnote (as shown on the publisher's page)
R_E, R_M = 6378.0, 1738.0              # km, de Almeida Junior et al. (2021) Table 1
D_EM = 384405.0                        # km, same table (Simo et al. 1995)
H_I, H_F = 167.0, 100.0                # km, benchmark parking orbits
DAY = 86400.0


def hohmann(v_moon):
    """Patched conics: Earth-centred Hohmann ellipse from r1 to the Moon's distance, then a hyperbola at the
    Moon with periapsis at the final circular orbit.  Returns m/s and days."""
    r1, r2 = R_E + H_I, R_M + H_F
    a = 0.5 * (r1 + D_EM)
    vc1 = math.sqrt(GM_E / r1)
    vp = math.sqrt(GM_E * (2 / r1 - 1 / a))
    va = vp * r1 / D_EM
    vinf = v_moon - va
    vhyp = math.sqrt(vinf ** 2 + 2 * GM_M / r2)
    vc2 = math.sqrt(GM_M / r2)
    tof = math.pi * math.sqrt(a ** 3 / GM_E) / DAY
    return {"dv_tli_ms": 1e3 * (vp - vc1), "dv_loi_ms": 1e3 * (vhyp - vc2),
            "dv_total_ms": 1e3 * (vp - vc1 + vhyp - vc2), "tof_days": tof, "v_inf_kms": vinf, "v_moon_kms": v_moon}


def tangential_dv(mu, centre, gm_nd, r_nd, C_target):
    """Prograde circular orbit of radius r_nd about `centre` (x coordinate of the body), circular speed
    sqrt(gm_nd / r_nd) in the inertial frame; in the rotating frame its speed is sqrt(gm_nd/r_nd) - r_nd.
    A tangential burn dv gives rotating speed v' and C = 2 Omega - v'^2.  Returns the minimum over the
    position angle of the burn that reaches C_target, and the angle."""
    v_rot0 = math.sqrt(gm_nd / r_nd) - r_nd

    def dv(th):
        x, y = centre + r_nd * math.cos(th), r_nd * math.sin(th)
        return math.sqrt(2 * core.omega(x, y, 0.0, mu) - C_target) - v_rot0
    grid = np.linspace(0, 2 * math.pi, 721)
    k = int(np.argmin([dv(t) for t in grid]))
    res = minimize_scalar(dv, bounds=(grid[max(k - 1, 0)], grid[min(k + 1, 720)]), method="bounded",
                          options={"xatol": 1e-12})
    return float(res.fun), float(res.x), float(max(dv(t) for t in grid))


def part_B():
    out = {}
    # Earth-Moon: JPL's mass ratio; length 384,400 km; speed unit from GM_E + GM_M (the problem's own unit)
    systems = {
        "earth-moon": {"mu": 0.01215058560962404, "l_km": 384400.0, "gm_total": GM_E + GM_M, "earth_is": "P1",
                       "gm_earth": GM_E},
        # Sun-Earth, with the Earth alone as the smaller primary (LEO speed from the Earth's own GM)
        "sun-earth (Earth only)": {"gm_total": 1.32712440018e11 + GM_E, "l_km": 149597870.7, "earth_is": "P2",
                                   "gm_earth": GM_E},
        # Sun-(Earth+Moon), JPL's mass ratio; the LEO speed then includes the Moon's mass (an approximation)
        "sun-earth (JPL mu, Earth+Moon)": {"mu": 3.0542e-6, "l_km": 149597870.7, "earth_is": "P2",
                                           "gm_total": 1.32712440018e11 + GM_E + GM_M, "gm_earth": None},
    }
    for name, s in systems.items():
        mu = s.get("mu") or s["gm_earth"] / s["gm_total"]
        v_unit = math.sqrt(s["gm_total"] / s["l_km"])
        r_nd = (R_E + 200.0) / s["l_km"]
        if s["earth_is"] == "P1":
            centre, gm_nd = -mu, (s["gm_earth"] / s["gm_total"]) if s["gm_earth"] else 1 - mu
        else:
            centre, gm_nd = 1 - mu, (s["gm_earth"] / s["gm_total"]) if s["gm_earth"] else mu
        L = core.lagrange_points(mu)
        row = {"mu": mu, "v_unit_kms": v_unit}
        for p in ("L1", "L2"):
            C = core.jacobi([L[p][0], 0, 0, 0, 0, 0], mu)
            dmin, th, dmax = tangential_dv(mu, centre, gm_nd, r_nd, C)
            row[p] = {"C": C, "dv_min_ms": 1e3 * v_unit * dmin, "dv_max_over_angle_ms": 1e3 * v_unit * dmax,
                      "best_angle_deg": math.degrees(th) % 360}
        out[name] = row
    # second reading of "reach L1 and L2": a two-body burn that raises the apogee of the 200 km orbit to the
    # distance of the point from the Earth's centre (Earth's GM only).
    r1 = R_E + 200.0
    vc = math.sqrt(GM_E / r1)
    apo = {}
    for name, mu, l_km, earth_x in (("earth-moon", out["earth-moon"]["mu"], 384400.0, None),
                                    ("sun-earth", out["sun-earth (Earth only)"]["mu"], 149597870.7, None)):
        L = core.lagrange_points(mu)
        ex = -mu if name == "earth-moon" else 1 - mu
        for p in ("L1", "L2"):
            ra = abs(L[p][0] - ex) * l_km
            apo[f"{name} {p}"] = {"distance_km": ra,
                                  "dv_ms": 1e3 * (math.sqrt(GM_E * (2 / r1 - 2 / (r1 + ra))) - vc)}
    apo["sun-earth L1 minus earth-moon L2"] = apo["sun-earth L1"]["dv_ms"] - apo["earth-moon L2"]["dv_ms"]
    out["two_body_apogee_reading"] = apo
    em = out["earth-moon"]
    for name in ("sun-earth (Earth only)", "sun-earth (JPL mu, Earth+Moon)"):
        out[name]["extra_over_earth_moon_L1_ms"] = out[name]["L1"]["dv_min_ms"] - em["L1"]["dv_min_ms"]
        out[name]["extra_over_earth_moon_L2_ms"] = out[name]["L2"]["dv_min_ms"] - em["L2"]["dv_min_ms"]
    return out


def part_C():
    """de Almeida Junior et al. (2021), Table 1 (SI units), attributed there to Simo et al. (1995)."""
    R, Rs = 3.84405000e8, 1.49460947424915e11
    mu1, mu2, mus = 3.975837768911438e14, 4.890329364450684e12, 1.3237395128595653e20
    om, oms = 2.66186135e-6, -2.462743433827215e-6
    gm = mu1 + mu2
    mu = mu2 / gm
    n_sun = math.sqrt((mus + gm) / Rs ** 3)
    t_unit = 1 / om
    out = {"mu": mu, "m_s": mus / gm, "a_s": Rs / R, "omega_s": oms / om,
           "kepler_EM_rel": om ** 2 * R ** 3 / gm - 1.0,
           "sun_relative_rate_from_kepler": (n_sun - om) / om, "sun_relative_rate_tabulated": oms / om,
           "t_unit_days": t_unit / DAY, "t_unit_s": t_unit,
           "v_unit_l_over_t_kms": R * om / 1e3,
           "v_unit_sqrt_GM_over_l_kms_standard_GM": math.sqrt((GM_E + GM_M) / (R / 1e3)),
           "gm_total_table_km3s2": gm / 1e9, "gm_total_standard_km3s2": GM_E + GM_M,
           "sun_period_days_in_rotating_frame": 2 * math.pi / abs(oms) / DAY}
    out["v_units_rel_difference"] = out["v_unit_sqrt_GM_over_l_kms_standard_GM"] / out["v_unit_l_over_t_kms"] - 1
    return out


def main():
    d = out_dir("E16_transfer_benchmark_checks")
    write_environment(d, sys.argv)
    C = part_C()
    A = {"v_moon=sqrt((GM_E+GM_M)/D)": hohmann(math.sqrt((GM_E + GM_M) / D_EM)),
         "v_moon=sqrt(GM_E/D)": hohmann(math.sqrt(GM_E / D_EM)),
         "v_moon=omega*D (Simo omega)": hohmann(2.66186135e-6 * D_EM)}
    A["quoted"] = {"dv_total_ms": 3954, "tof_days": 5, "source": "Topputo 2013 via Oshima et al. 2019 Table 1 and "
                   "de Almeida Junior et al. 2021"}
    tot = [v["dv_total_ms"] for k, v in A.items() if k != "quoted"]
    A["range_total_ms"] = [min(tot), max(tot)]
    A["gap_to_quoted_ms"] = [min(tot) - 3954, max(tot) - 3954]
    B = part_B()
    loi = [v["dv_loi_ms"] for k, v in A.items() if k.startswith("v_moon")]
    Dd = {"oshima_gain_ms": 3954 - 3753.2,
          "total_if_18pct_of_hohmann_total_ms": 0.82 * 3954, "sweetser_lower_bound_ms": 3726,
          "loi_if_18pct_less_ms": [0.82 * min(loi), 0.82 * max(loi)],
          "loi_if_20pct_less_ms": [0.80 * min(loi), 0.80 * max(loi)],
          "oshima_table1_circularisation_ms": 676}
    summ = {"A_hohmann": A, "B_koon_energy_statement": B, "C_bicircular_constants": C, "D_quoted_arithmetic": Dd}
    dump(d, "summary.json", summ)
    print(json.dumps(summ, indent=1, default=float))


if __name__ == "__main__":
    main()
