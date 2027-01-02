"""Check that the stored experiment outputs still support the claims in claims/claims.yaml.

Each check reads an output file and tests the number a claim relies on, with the tolerance stated in
the claim.  It does not re-run anything (check.sh --rerun-fast does that for the quick experiments).
Exit code 1 if any check fails.  Usage: python3 -I scripts/verify_results.py
"""
import json
import math
import os
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
EXP = os.path.join(ROOT, "experiments")


def load(*parts):
    with open(os.path.join(EXP, *parts)) as fh:
        return json.load(fh)


def main():
    checks = []

    def check(claim, desc, ok):
        checks.append((claim, desc, bool(ok)))

    e1 = load("E01_lagrange_points", "results.json")
    n_cert = sum(1 for sy in e1["systems"] for k in ("L1", "L2", "L3") if sy["points"][k]["certified"]["certified"])
    check("PHY-C02", f"all collinear enclosures certified ({n_cert} points)",
          e1["all_collinear_certified"] and n_cert == 3 * len(e1["systems"]))
    check("PHY-C01", "C(L4) = 3 - mu + mu^2 consistent in intervals", e1["all_triangular_consistent"])
    check("PHY-C02", "max |ours - JPL| <= 2e-12", e1["max_abs_diff_vs_jpl_coordinates"] <= 2e-12)

    e2 = load("E02_linear_stability", "results.json")
    sym = e2["symbolic"]
    check("PHY-C03", "c2 identities hold symbolically", sym["L1_identity"] and sym["L2_identity"] and sym["L3_identity"])
    check("PHY-C04", "Routh value", sym["routh_mu_equals_(1-sqrt(69)/9)/2"])
    num = e2["numerical"]
    check("PHY-C03", "no collinear exception in 2000 mass ratios", num["collinear_not_saddle_centre"] == [])
    check("PHY-C04", "no L4 classification violation", num["L4"]["violations"] == [])

    for L, tol in (("L1", 1e-9), ("L2", 1e-9), ("L3", 1e-9)):
        s = load(f"E04_lyapunov_{L}", "summary.json")
        check("PHY-C06", f"Lyapunov {L}: period rel. diff. <= {tol}", s["all"]["B_T_rel"]["max"] <= tol)
    s = load("E04_lyapunov_L2", "summary.json")
    check("PHY-C06", "Lyapunov L2 (outside Moon): nu rel. diff. <= 1e-4", s["outside_moon"]["B_nu_rel"]["max"] <= 1e-4)

    s = load("E05_halo_L1_N", "summary.json")
    check("PHY-C08", "halo L1N: all in-range JPL orbits matched", s["n_B_converged"] == s["n_B_in_range"] > 0)
    check("PHY-C08", "halo L1N: period rel. diff. <= 1e-9", s["B_T_rel"]["max"] <= 1e-9)
    s = load("E05_halo_L2_S", "summary.json")
    check("PHY-C09", "halo L2S: bifurcation within 1e-6 in C of JPL's smallest-|z| member",
          abs(s["bifurcation"]["dC_vs_that_member"]) <= 1e-6)
    check("PHY-C09", "halo L2S: matched JPL orbits agree in period to 1e-9",
          s["B_T_rel"] is not None and s["B_T_rel"]["max"] <= 1e-9)
    check("PHY-C09", "halo L2S: southern family (z0 at JPL's crossing agrees to 1e-9), >= 235 of 239 matched",
          s["B_dz0"]["max"] <= 1e-9 and s["n_B_converged"] >= 235)
    check("PHY-C09", "halo L2S: stability index at JPL's crossing agrees to 1e-4",
          s["B_nu_rel"]["max"] <= 1e-4)
    sol = s["nrho_9_2"]["A_jpl"]["solutions"]
    check("PHY-C10", "9:2 NRHO found (JPL units), perilune 2900-2970 km",
          len(sol) >= 1 and 2900 <= sol[0]["perilune_radius_km"] <= 2970)
    solB = s["nrho_9_2"]["B_384400km"]["solutions"]
    check("PHY-C10", "9:2 NRHO (384,400 km units) within 1% of 3233 km",
          len(solB) >= 1 and abs(solB[0]["perilune_radius_km"] - 3233) / 3233 <= 0.01)
    check("PHY-C10", "9:2 NRHO: perilune above the north pole (z > 0), apolune south (z < 0)",
          sol[0]["z0"] > 0 and sol[0]["apolune_crossing"]["z0"] < 0)
    check("PHY-C10", "9:2 NRHO: stability index the same from perilune and apolune (1e-6)",
          abs(sol[0]["stability"] - sol[0]["stability_from_perilune"]) <= 1e-6)

    s = load("E07_transit_test_C3.037", "summary.json")
    check("PHY-C11", "transit test C=3.037: clean cut and full agreement",
          s["clean_closed_curve_on_U2"] and s["agreement"] == s["n_samples"])

    s = load("E06_heteroclinic_C3.03", "summary.json")
    v = s["validation"]
    check("PHY-C12", "C=3.03: a validated L1->L2 connection",
          v is not None and v["min_distance_forward_to_L2_orbit"] < 1e-4 and v["min_distance_backward_to_L1_orbit"] < 1e-4)

    s = load("E06_heteroclinic_C3.037", "summary.json")
    u3 = [f for f in s["heteroclinic_points"] if f["half"] == "U3" and f["q"] == 1 and f["p"] == 1]
    check("PHY-C13", "C=3.037: (1,1) connection on U3 at y = 0.0422 (KLMR Fig. 22)",
          len(u3) == 1 and abs(u3[0]["y"] - 0.042237) < 1e-5 and u3[0]["state_mismatch"] < 1e-10)
    v = s["validation"]
    check("PHY-C13", "C=3.037: U3 connection validated (approach < 1e-4 both ways)",
          v["min_distance_forward_to_L2_orbit"] < 1e-4 and v["min_distance_backward_to_L1_orbit"] < 1e-4)

    s = load("E06b_orbit_crossings_C3.037", "summary.json")
    check("PHY-C13", "C=3.037: the refined points are one orbit; its U3 crossing is the (2,2) intersection",
          s["n_distinct_orbits"] == 1 and any(r["half"] == "U3" and r["index_whole_line_unstable_tube"] == 2
                                              and r["index_whole_line_stable_tube"] == 2 for r in s["points"]))

    for L, n_min in (("L1", 190), ("L2", 140)):
        s = load(f"E04_lyapunov_sun-earth_{L}", "summary.json")
        check("PHY-C22", f"Sun-Earth Lyapunov {L}: >= {n_min} matched, period rel. diff. <= 1e-10",
              s["n_B_converged"] >= n_min and s["all"]["B_T_rel"]["max"] <= 1e-10)

    s = load("E08_figure_eight", "summary.json")
    check("PHY-C14", "figure-eight periodicity residual <= 1e-12", s["newton_residual_history"][-1] <= 1e-12)
    check("PHY-C14", "choreography error <= 1e-10", s["choreography_error"]["1->2->3"] <= 1e-10)

    s = load("E09_alcubierre_energy", "summary.json")
    check("PHY-C16", "G_nn identity is exactly 0", s["step1_Gnn_minus_target_expanded"] == "0")
    check("PHY-C16", "3+1 identity is exactly 0", s["step2_hamiltonian_constraint_minus_target"] == "0")
    check("PHY-C17", "Alcubierre formula difference is exactly 0", s["step3_chain_rule_minus_alcubierre_1994"] == "0")
    check("PHY-C18", "NEC violated at some sampled points in every direction",
          all(r["n_negative"] > 0 for r in s["step4_nec"].values()))
    rows = s["step5_total_energy"]
    check("PHY-C21", "two quadratures agree to 1e-10", all(r["rel_diff_methods"] < 1e-10 for r in rows))
    check("PHY-C20", "two-term asymptotics within 1e-6 relative for sigma R >= 50",
          all(abs(r["integral_minus_two_term"]) / r["integral_fprime2_r2"] < 1e-6 for r in rows
              if r["R_m"] * r["sigma_per_m"] >= 50))

    # ---------------------------------------------------------------- worked problems Q1-Q10 (E10)
    s = load("E10_problem_checks", "summary.json")
    q = s["Q1"]
    check("PHY-P01", "Q1: planar rotating Kepler isoenergetic determinant 3/L^4; Hessian, inertial, spatial 0",
          q["planar_rotating_det_equals_3/L^4"] and q["hessian_det_planar_rotating_Kepler"] == "0"
          and q["isoenergetic_det_planar_inertial_Kepler(-1/2L^2)"] == "0"
          and q["isoenergetic_det_spatial_rotating_Kepler(-1/2L^2 - H)"] == "0")
    row = [r for r in s["Q2"] if r["N"] == 3 and r["eps"] == 1e-3][0]
    check("PHY-P02", "Q2: N=3, eps=1e-3: T/T0 = 23.62, drift 0.3162",
          abs(row["T/T0=exp(eps^-a)"] - 23.6243) < 1e-3 and abs(row["drift_bound_eps^b"] - 0.316228) < 1e-5)
    c = s["Q3"]["cases"]
    check("PHY-P03", "Q3: Hill-region components 3 / 2 / 1 with the right connections",
          c["C_L1 + d/4"]["n_components"] == 3 and not c["C_L1 + d/4"]["earth_and_moon_connected"]
          and c["(C_L1 + C_L2)/2"]["n_components"] == 2 and c["(C_L1 + C_L2)/2"]["earth_and_moon_connected"]
          and not c["(C_L1 + C_L2)/2"]["exterior_connected_to_earth"]
          and c["C_L2 - d/4"]["n_components"] == 1 and c["C_L2 - d/4"]["exterior_connected_to_earth"])
    q = s["Q4"]
    check("PHY-P04", "Q4: lambda_u ~ 2051, |lambda_u lambda_s| = 1 to 1e-9, vertical pair on the unit circle, symplectic to 1e-8",
          abs(q["lambda_u"] - 2051.05) < 0.01 and abs(q["product_of_largest_and_smallest_modulus"] - 1) < 1e-9
          and all(abs(complex(*z)) - 1 < 1e-9 for z in q["vertical_pair_on_unit_circle"])
          and q["symplecticity_max_abs(Mp^T J Mp - J)"] < 1e-8 and q["closure"] < 1e-11)
    q = s["Q5"]
    check("PHY-P05", "Q5: 3 rho + tr S < 0 at 471/600 wall points and on the axis at x = 0.4..1.0",
          q["n_negative"] == 471 and q["min_3rho+trS"] < -0.39
          and all(r["3rho+trS"] < 0 for r in q["on_axis"] if r["x"] <= 1.0 + 1e-9))
    q = s["Q6"]
    check("PHY-P06", "Q6: sqrt(C) l_P = 1.575e-36 m; sqrt(32 pi C) = sqrt(3/pi)",
          abs(q["Delta_max_as_posed(sqrt(C) lP)_m"] / 1.5752e-36 - 1) < 1e-4
          and abs(q["sqrt(32 pi C)"] - (3 / 3.141592653589793) ** 0.5) < 1e-12)
    q = s["Q7"]
    check("PHY-P07", "Q7: 1.3466e64 kg (formula as posed), 1.1222e63 kg (1/12), 6.943e62 kg (Delta = 1e2 l_P)",
          abs(q["|E|/c^2_question_formula_kg"] / 1.34659e64 - 1) < 1e-5
          and abs(q["|E|/c^2_exact_piecewise_linear_(1/12)(R^2/D + D/12)_kg"] / 1.12216e63 - 1) < 1e-5
          and abs(q["|E|/c^2_with_Delta=1e2_lP_and_1/12_kg"] / 6.94296e62 - 1) < 1e-5)
    q = s["Q8"]
    check("PHY-P08", "Q8: pocket proper radius 100 m; reduction factor 1e34",
          abs(q["inner_proper_radius_B*R_m"] - 100) < 1e-9 and abs(q["reduction_factor_vs_Q7"] / 1e34 - 1) < 1e-9)
    q = s["Q9"]
    check("PHY-P09", "Q9: 3R = 4 m'/r^2 exactly; constant shift gives K = 0",
          q["3R_minus_4m'/r^2"] == "0" and q["constant_shift_K_ij_all_zero"])
    q = s["Q10"]
    check("PHY-P10", "Q10: four identities exact; int rho = 0 to 1e-12 relative in the example",
          all(q["identities"].values()) and abs(q["example"]["relative_total"]) < 1e-12)

    # ---------------------------------------------------------------- theorem T01 (E11)
    s = load("E11_warp_energy_bound", "summary.json")
    sy = s["symbolic"]
    zero_keys = ["2D_energy_minus_2pi/ln(b/a)", "3D_energy_minus_R1R2/(R2-R1)", "h'(u)_minus_u^2/((1+u)(2+u)^2)",
                 "int(R1^2-x^2)_minus_4R1^3/3", "J_rad/lower_minus_(1+d)(2+d)/2", "PF_linear_minus_(R^2/D + D/12)",
                 "VdB_3R_minus_(2|gradB|^2/B^4 - 4 lapB/B^3)"]
    check("PHY-T01", "T01 proof steps: all symbolic identities exact",
          all(sy[k] == "0" for k in zero_keys) and sy["2D_log_profile_harmonic"] and sy["3D_capacitor_profile_harmonic"]
          and all(sy["2D_log_profile_boundary_values"]) and all(sy["3D_capacitor_boundary_values"])
          and sy["series_matches_1/u+1/2-u/12"] and sy["int_sin^2_dOmega"] == "8*pi/3")
    t = s["trials"]
    check("PHY-T01", f"T01: all {len(t['rows'])} trial shapes above 4 pi J; two resolutions agree to 1e-10",
          len(t["rows"]) == 27 and all(r["above_infimum"] for r in t["rows"])
          and all(r["rel_change_n200_n400"] < 1e-10 for r in t["rows"]))
    sh = s["sharpness"]
    rats = [r["D_perp/(4 pi J)"] for r in sh["rows"]]
    check("PHY-T01", "T01 sharpness: D[f_eps]/(4 pi J) > 1, decreasing, < 1.0001 at eps = 1e-5; grid check 1e-3",
          all(x > 1 for x in rats) and all(a > b for a, b in zip(rats, rats[1:])) and rats[-1] < 1.0001
          and sh["grid_check"]["rel_diff"] < 1e-3 and sh["constraints_eps0.02"]["f=1_inside"]
          and sh["constraints_eps0.02"]["f=0_outside"])
    jt = s["J_table"]
    check("PHY-T02", "T02: J by two quadratures (1e-12) inside the bounds for 10 wall thicknesses",
          len(jt) == 10 and all(r["rel_diff_methods"] < 1e-12 and r["lower<J"] and r["J<J_rad"] for r in jt))
    ph = s["physical"]["R1=100m_Delta=1e2_lP"]
    check("PHY-T03", "T03: 6.943e62 kg bound; PF and round optimum above it by 1.5 Delta/R1 (2.42e-35)",
          abs(ph["universal_lower_bound_kg"] / 6.94296e62 - 1) < 1e-5
          and abs(ph["pf/lower_minus_1"] / ph["1.5*Delta/R1"] - 1) < 1e-6)
    cyl = s["cylinder"]["rows"]
    check("PHY-T04", "T04: cylinder/ball energy ratio within 1% of 3h/(4a) for h/a <= 0.1",
          all(abs(r["D_cylinder/D_ball"] / r["3h/(4a)"] - 1) < 0.01 for r in cyl if r["h/a"] <= 0.1))
    lr = s["large_R2"]
    check("PHY-T05", "T05: J decreases to 0.036 at R2/R1 = 1e12 and stays below 2R1/ln((R2^2-R1^2)/R1^2)",
          all(r["J"] <= r["upper_2R1/ln((R2^2-R1^2)/R1^2)"] for r in lr)
          and all(a["J"] > b["J"] for a, b in zip(lr, lr[1:])) and lr[-1]["J"] < 0.04)
    import math
    thin = [r for r in jt if r["Delta/R1"] <= 1e-3]
    check("PHY-T06", "T06: (J_rad/J - 1) / ((delta^2/4) ln(1/delta)) within 10% of 1 for delta <= 1e-3",
          all(abs((r["J_rad/J"] - 1) / (r["Delta/R1"] ** 2 / 4 * math.log(1 / r["Delta/R1"])) - 1) < 0.1 for r in thin))
    vdb = s["vdb_region_IV"]
    check("PHY-P08", "Q8: Van Den Broeck region IV = 6.249e29 kg (0.314 solar masses)",
          abs(vdb["universal_lower_bound_kg"] / 6.24866e29 - 1) < 1e-5)

    # ---------------------------------------------------------------- far-crossing stability (E12)
    s = load("E12_far_crossing_stability", "summary.json")
    ins = s["inside_moon"]
    worst = max(ins["A_far_tol_change_rel"]["max"], ins["A_far_tol_change_1e-13_to_3e-14_rel"]["max"],
                ins["B_far_vs_A_far_nu_rel"]["max"], ins["A_far_eig_vs_trace_rel"]["max"])
    check("PHY-C23", "52/52 far-crossing runs (JPL and ours); index reproducible to 1.9e-9; states to 1e-14",
          ins["n"] == 52 and ins["n_A_far_ok"] == 52 and ins["n_B_far_ok"] == 52 and worst <= 1.9e-9
          and max(ins["B_far_vs_A_far_dx"]["max"], ins["B_far_vs_A_far_dvy"]["max"]) <= 1e-14)
    check("PHY-C23", "monodromy entries: listed crossing up to ~1e9, far crossing <= 2.6e3",
          ins["listed_M_max_abs"]["max"] > 9e8 and ins["A_far_M_max_abs"]["max"] <= 2.6e3)
    bins = {tuple(b["range_km"]): b["stats"]["max"] for b in s["jpl_vs_A_far_by_min_distance_km"]}
    check("PHY-C24", "JPL vs far: <= 2.4e-4 inside the Moon; <= 2.1e-5, 4.3e-6, 4.6e-7, 1.3e-8 farther out",
          2.3e-4 < ins["jpl_vs_A_far_rel"]["max"] <= 2.4e-4 and bins[(1737.1, 3000)] <= 2.1e-5
          and bins[(3000, 6000)] <= 4.3e-6 and bins[(6000, 12000)] <= 4.6e-7 and bins[(12000, 1e9)] <= 1.3e-8)
    import math
    rows12 = load("E12_far_crossing_stability", "rows.json")
    xs, ys = [], []
    for r in rows12:
        far = r["A_far"]["1e-13"]["nu_eig"]
        xs.append(math.log10(r["listed_M_max_abs"]))
        ys.append(math.log10(abs(r["jpl_nu"] - far) / far))
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    corr = sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / math.sqrt(
        sum((a - mx) ** 2 for a in xs) * sum((b - my) ** 2 for b in ys))
    check("PHY-C25", f"evidence: log-log correlation of JPL's deviation with |M_listed| = {corr:.2f} >= 0.95; "
          "JPL inside our listed spread for 33/52", corr >= 0.95 and ins["jpl_within_listed_spread"] == 33)

    # ---------------------------------------------------------------- Levi-Civita regularisation (E13)
    s = load("E13_regularization_tests", "summary.json")
    tr = s["transformations"]
    check("PHY-C26", "transformations: round trip <= 1e-14 and K <= 4e-14 at 2000 random states",
          max(tr["k1"]["round_trip_max"], tr["k2"]["round_trip_max"]) <= 1e-14
          and max(tr["k1"]["K_max"], tr["k2"]["K_max"]) <= 4e-14)
    fr = load("E13_regularization_tests", "family_rows.json")
    far = [r for rows in fr.values() for r in rows if min(r["min_r1"], r["min_r2"]) > 0.05]
    check("PHY-C26", f"{len(far)} orbits >= 19,500 km from both primaries: state <= 1.6e-12, STM <= 1.4e-10 vs plain",
          len(far) == 26 and max(r[f"k{k}"]["state_diff"] for r in far for k in (1, 2)) <= 1.6e-12
          and max(r[f"k{k}"]["stm_rel_diff"] for r in far for k in (1, 2)) <= 1.4e-10)
    nc = s["near_collision"]
    check("PHY-C26", "pericentres 390 km .. 0.39 m: dC <= 1.6 ulp(2 Omega), tolerance change <= 7.0e-13, round trip <= 6.6e-14, <= 31 steps",
          len(nc) == 4 and all(abs(r["lc"]["C_end_minus_C"]) <= 1.6 * r["ulp_of_2_Omega"]
                               and max(r["lc"]["tol_change_from_pericentre"], r["lc"]["tol_change_through_pericentre"]) <= 7.0e-13
                               and r["lc"]["round_trip_through_pericentre"] <= 6.6e-14
                               and r["lc"]["steps_through_pericentre"] <= 31 for r in nc))
    check("PHY-C26", "plain DOP853 for comparison: dC 9.5e-2 at 39 m and 1.3e4 at 0.39 m; 39 m pass-through fails",
          abs(nc[2]["plain"]["C_end_minus_C"]) > 0.09 and abs(nc[3]["plain"]["C_end_minus_C"]) > 1e4
          and "through_pericentre_failed" in nc[2]["plain"])
    check("PHY-C26", "exact collision: out and back to 2.8e-17", s["collision"]["return_error"] <= 3e-17)

    # ---------------------------------------------------------------- third method (E14)
    s = load("E14_regularized_stability", "summary.json")
    check("PHY-C27", "52 orbits: regularised vs DOP853 <= 9.0e-10 (JPL data) and 7.4e-10 (ours); three methods within 1.35e-9",
          s["n"] == 52 and s["lc_vs_E12_A_far_rel"]["max"] <= 9.0e-10 and s["lc_vs_E12_B_far_rel"]["max"] <= 7.4e-10
          and s["three_methods_max_rel_spread"] <= 1.35e-9 and s["lc_state_vs_E12_A_far"]["max"] <= 1.8e-14
          and s["lc_tol_change_rel"]["max"] <= 8.4e-11)
    check("PHY-C28", "near-Moon crossing: spread up to 3.2e-3 over four starting states; one ulp moves it 1.9e-5..5.7e-4",
          3.1e-3 <= s["near_spread_rel"]["max"] <= 3.3e-3 and s["one_ulp_change_rel"]["min"] >= 1.9e-5
          and s["one_ulp_change_rel"]["max"] <= 5.7e-4 and s["near_state_ours_minus_jpl_max_abs"]["max"] <= 7.8e-10)
    check("PHY-C07", "settled: E14 JPL-vs-far deviation reproduces E12's (<= 2.4e-4)", s["jpl_vs_lc_far_rel"]["max"] <= 2.4e-4)

    # ---------------------------------------------------------------- Sun-Earth L2 past the stall (E15, E15b)
    s = load("E15_sun_earth_L2_past_stall", "summary.json")
    rows = load("E15_sun_earth_L2_past_stall", "comparison_rows.json")
    c, cont, dg, er = s["comparison"], s["continuation"], s["stall_diagnosis"], s["earth_radius"]
    by = c["by_e04_status"]
    check("PHY-C29", "E15: 332 JPL orbits with C < 2.99975 all matched: T <= 4.3e-11, state <= 2.7e-11, nu <= 2.6e-8 (median 1.9e-9)",
          c["n_jpl_below_2.99975"] == 332 and c["n_converged"] == 332 and c["jpl_lists"]["far"] == 332
          and c["T_rel"]["max"] <= 4.3e-11 and c["state_diff"]["max"] <= 2.7e-11 and c["nu_rel_vs_jpl"]["max"] <= 2.6e-8
          and 1.85e-9 <= c["nu_rel_vs_jpl"]["median"] <= 1.95e-9 and c["nu_lc_vs_plain_rel"]["max"] <= 1.8e-8)
    check("PHY-C29", "E15 family: 459 orbits, C from 2.99976 down to 2.998375, closure <= 5.9e-11; 50 E04 failures and 7 beyond the stall included",
          cont["n_orbits"] == 459 and cont["C_range"][1] > 2.99976 and abs(cont["C_range"][0] - 2.998375) < 5e-7
          and cont["max_closure"] <= 5.9e-11 and by["failed"]["n"] == 50 and by["beyond_stall"]["n"] == 7
          and by["failed"]["n_errors"] == 0 and by["beyond_stall"]["n_errors"] == 0)
    nus = [r["nu_lc"] for r in rows]
    vt = [r["vertical_trace_minus_2"] + 2.0 for r in rows]
    check("PHY-C29", "no bifurcation in range: index 84..553, vertical trace -26.4..-7.9",
          83.5 <= min(nus) and max(nus) <= 553.5 and -26.4 <= min(vt) and max(vt) <= -7.9)
    near, far = dg["near"], dg["far"]

    def near_value(x, v, rel=5e-3):
        return abs(x - v) <= rel * abs(v)
    check("PHY-C30", "stall diagnosis: singular values 2.29e5/1.58e-2 (far), 1.08e5/4.57e-2 (near), 2.24e3/1.62 (corrected); cond 1.06e8, 3.2e7, 4.8e5",
          near_value(far["singular_values_plain_form"][0], 2.29e5) and near_value(far["singular_values_plain_form"][1], 1.58e-2)
          and near_value(near["singular_values"][0], 1.08e5) and near_value(near["singular_values"][1], 4.57e-2)
          and near_value(far["singular_values_timing_corrected"][0], 2.24e3) and near_value(far["singular_values_timing_corrected"][1], 1.62)
          and near_value(far["cond_newton_plain_form"], 1.06e8) and near_value(near["cond_newton"], 3.2e7, 1e-2)
          and near_value(far["cond_newton_timing_corrected"], 4.8e5, 1e-2))
    check("PHY-C31", "JPL's last orbit 6,842 km from the Earth's centre (464 km up); our family reaches 6,378 km at C = 2.998383",
          abs(er["jpl_smallest_C"] - 2.998447) < 5e-7 and abs(er["jpl_smallest_C_near_dist_km"] - 6842) < 0.5
          and abs(er["jpl_smallest_C_altitude_km"] - 464) < 0.5 and abs(er["C_at_radius"] - 2.998383) < 5e-7
          and er["radius_km"] == 6378.0)
    check("PHY-C22", "completed: the L2 part below C = 2.99975 is covered by E15 (PHY-C29)", c["n_converged"] == c["n_jpl_below_2.99975"] == 332)
    s = load("E15b_closest_approach_audit", "summary.json")
    se2, em1, em2, se1 = (s[k] for k in ("E04_lyapunov_sun-earth_L2", "E04_lyapunov_L1", "E04_lyapunov_L2", "E04_lyapunov_sun-earth_L1"))
    check("PHY-X13", "E04 closest approach: Sun-Earth L2 up to 54% too large (10,544 vs 6,842 km); others <= 0.067%; no classification or E12 bin changes",
          0.535 <= se2["max_overestimate_rel"] <= 0.545 and abs(se2["worst"]["e04_km"] - 10544) < 0.5
          and abs(se2["worst"]["refined_km"] - 6842) < 0.5 and em1["max_overestimate_rel"] <= 6.7e-4
          and em2["max_overestimate_rel"] <= 2.7e-9 and se1["max_overestimate_rel"] <= 2.2e-8
          and all(s[k]["n_classification_changes"] == 0 and s[k]["n"] == 200 for k in (
              "E04_lyapunov_sun-earth_L2", "E04_lyapunov_L1", "E04_lyapunov_L2", "E04_lyapunov_sun-earth_L1"))
          and em2["n_inside_radius_refined"] == 52 and s["E12_bin_changes"] == 0)

    # ---------------------------------------------------------------- Earth-Moon transfer benchmarks (E16)
    s = load("E16_transfer_benchmark_checks", "summary.json")
    A, B, Cc, Dq = s["A_hohmann"], s["B_koon_energy_statement"], s["C_bicircular_constants"], s["D_quoted_arithmetic"]
    hs = [v for k, v in A.items() if k.startswith("v_moon")]
    check("PHY-C32", "patched-conic Hohmann: 3139.7 + 821.7..823.9 = 3961.5..3963.6 m/s, 4.98 days; 7.5..9.6 m/s above 3954",
          all(abs(h["dv_tli_ms"] - 3139.7) < 0.05 and abs(h["tof_days"] - 4.98) < 0.005 for h in hs)
          and abs(min(h["dv_loi_ms"] for h in hs) - 821.7) < 0.05 and abs(max(h["dv_loi_ms"] for h in hs) - 823.9) < 0.05
          and abs(A["range_total_ms"][0] - 3961.5) < 0.05 and abs(A["range_total_ms"][1] - 3963.6) < 0.05
          and abs(A["gap_to_quoted_ms"][0] - 7.5) < 0.05 and abs(A["gap_to_quoted_ms"][1] - 9.6) < 0.05)
    em, se, tb = B["earth-moon"], B["sun-earth (Earth only)"], B["two_body_apogee_reading"]
    check("PHY-C33", "Koon's 3150 m/s / +50 m/s: two-body 3115.1, 3144.6, 3200.2 (+55.6); Jacobi 3090.0, 3090.8, 3189.3 (+99)",
          abs(tb["earth-moon L1"]["dv_ms"] - 3115.1) < 0.05 and abs(tb["earth-moon L2"]["dv_ms"] - 3144.6) < 0.05
          and abs(tb["sun-earth L1"]["dv_ms"] - 3200.2) < 0.05 and abs(tb["sun-earth L1 minus earth-moon L2"] - 55.6) < 0.05
          and abs(em["L1"]["dv_min_ms"] - 3090.0) < 0.05 and abs(em["L2"]["dv_min_ms"] - 3090.8) < 0.05
          and abs(se["L1"]["dv_min_ms"] - 3189.3) < 0.05 and abs(se["extra_over_earth_moon_L1_ms"] - 99) < 0.5
          and abs(B["sun-earth (JPL mu, Earth+Moon)"]["L1"]["dv_min_ms"] - 3216.3) < 0.05
          and abs(B["sun-earth (JPL mu, Earth+Moon)"]["extra_over_earth_moon_L1_ms"] - 126) < 0.5)
    check("PHY-C34", "bicircular constants: mu 0.0121506683, m_s 328900.541, a_s 388.811143, omega_s -0.925195985; Kepler 1.5e-10 / 1.6e-9; units differ 0.128 %",
          abs(Cc["mu"] - 0.0121506683) < 5e-11 and abs(Cc["m_s"] - 328900.541) < 5e-4 and abs(Cc["a_s"] - 388.811143) < 5e-7
          and abs(Cc["omega_s"] + 0.925195985) < 5e-10 and abs(Cc["t_unit_days"] - 4.34811305) < 5e-9
          and abs(Cc["kepler_EM_rel"]) <= 1.5e-10
          and abs(Cc["sun_relative_rate_from_kepler"] - Cc["sun_relative_rate_tabulated"]) / abs(Cc["omega_s"]) <= 1.6e-9
          and abs(Cc["v_units_rel_difference"] - 0.00128) < 5e-6 and abs(3900 * Cc["v_units_rel_difference"] - 5.0) < 0.05
          and abs(Cc["v_unit_l_over_t_kms"] - 1.0232328) < 5e-8 and abs(Cc["v_unit_sqrt_GM_over_l_kms_standard_GM"] - 1.0245386) < 5e-8)
    check("PHY-C35", "18 % of the total would be 3242 m/s (< 3726); 18 % off the insertion burn gives 674..676 m/s (Oshima: 676)",
          abs(Dq["total_if_18pct_of_hohmann_total_ms"] - 3242.3) < 0.05 and Dq["total_if_18pct_of_hohmann_total_ms"] < 3726
          and abs(Dq["loi_if_18pct_less_ms"][0] - 674) < 0.5 and abs(Dq["loi_if_18pct_less_ms"][1] - 676) < 0.5
          and abs(Dq["oshima_gain_ms"] - 200.8) < 1e-6)

    # ---------------------------------------------------------------- bicircular model validation (E17)
    s = load("E17_bcr4bp_validation", "summary.json")
    ns, vi, eb, dv, sc = (s["no_sun_vs_cr3bp"], s["vs_inertial_formulation"], s["energy_balance"],
                          s["derivatives_vs_40_digits"], s["scales"])
    c = s["constants"]
    # independent recomputation of the exact near-side tidal value from the constants
    exact = {r: c["m_s"] / c["a_s"] ** 2 * ((1 - r / c["a_s"]) ** -2 - 1) for r in (1.0, 1.5, 3.89)}
    check("PHY-C36", "four-body model: no Sun = CR3BP to 1.2e-9; inertial form 6.8e-10 (47/50); energy balance 5.9e-12 (18/20), x15/decade; derivatives; tidal exact to 3.4e-13",
          ns["n"] == 50 and ns["max_err"] <= 1.2e-9 and ns["median_err"] <= 7.2e-13
          and vi["n"] == 50 and vi["n_outside_bodies"] == 47 and vi["max_err_outside_bodies"] <= 6.8e-10
          and vi["passing_inside_earth_km"] == [2941, 3338, 4080] and vi["max_err_passing_inside"] <= 8.4e-8
          and s["energy_balance_n"] == 20 and s["energy_balance_n_outside_bodies"] == 18
          and eb["1e-13"]["max_outside_bodies"] <= 5.9e-12 and eb["1e-12"]["max_outside_bodies"] <= 8.6e-11
          and eb["1e-11"]["max_outside_bodies"] <= 1.3e-9
          and eb["1e-11"]["max_outside_bodies"] / eb["1e-12"]["max_outside_bodies"] >= 10
          and eb["1e-12"]["max_outside_bodies"] / eb["1e-13"]["max_outside_bodies"] >= 10
          and s["energy_balance_dJ4_range"][0] >= 2.7e-4 and s["energy_balance_dJ4_range"][1] <= 7.4
          and dv["grad"] <= 1.0e-15 and dv["hess"] <= 4.5e-16 and dv["dt_rel"] <= 2.2e-15 and dv["stm_rel"] <= 5.3e-10
          and sc["sun_tidal_accel_max"]["r=0.0"] <= 8.9e-16
          and all(abs(sc["sun_tidal_accel_max"][f"r={r}"] - exact[r]) / exact[r] <= 3.4e-13 for r in exact)
          and sc["tidal_max_rel_diff_vs_exact"] <= 3.4e-13)
    jc = sc["jacobi_change_100_days"]
    acc = 384405e3 / (c.get("t_unit_s", 4.34811305 * 86400)) ** 2        # l/t^2 in m/s^2
    tid1 = sc["sun_tidal_accel_max"]["r=1.0"] * acc
    check("PHY-C37", "Sun changes C: median |dC| 0.040 in 100 days (26/200 kept; 3.2e-4..1.19); no Sun 1.9e-10; two forms agree 4.9e-9; tidal 3.06e-5 m/s^2 = 1.14 %",
          jc["n_started"] == 200 and jc["n_kept"] == 26 and abs(jc["with_sun_median_abs"] - 0.040) < 5e-4
          and jc["with_sun_min_abs"] >= 3.2e-4 and jc["with_sun_max_abs"] <= 1.19
          and jc["without_sun_max_abs"] <= 1.9e-10 and jc["rotating_vs_inertial_max_abs_diff"] <= 4.9e-9
          and abs(tid1 - 3.06e-5) < 5e-8 and abs(tid1 / ((1 - c["mu"]) * acc) - 0.0114) < 5e-5
          and abs((1 - c["mu"]) * acc - 2.69e-3) < 5e-6)

    # ---------------------------------------------------------------- two-impulse Hohmann-like transfers (E18)
    s = load("E18_two_impulse_hohmann", "summary.json")
    A, B, Cl, D, E, F, F2 = (s["A"], s["B"], s["C"]["limit"], s["D"], s["E"], s["F"], s["F_at_published_T_and_phase"])
    u = s["units_ms_per_l_over_t"]
    opts = [A["ccw"]["optimum"], A["cw"]["optimum"], D["ccw"]["minima"][0], D["cw"]["minima"][0]]
    check("PHY-C38", "solver: arrival to 9.8e-14 / 9.0e-11; inertial 7.4e-9, Radau 3.1e-10; burns vs inertial 2.7e-15; tolerances 7.3e-8 m/s",
          all(abs(o["residual"][0]) <= 9.8e-14 and abs(o["residual"][1]) <= 9.0e-11 for o in opts)
          and all(abs(o["min_dist_moon_km"] - 1838.0) < 0.005 and abs(o["min_dist_earth_km"] - 6545.0) < 1e-6 for o in opts)
          and all(abs(o["t_min_dist_moon_days"] - o["T_days"]) < 1e-6 for o in opts)
          and max(e["inertial_state_diff"] for e in E.values()) <= 7.4e-9
          and max(e["radau_state_diff"] for e in E.values()) <= 3.1e-10
          and max(max(abs(e["dv_i_inertial_minus_eq10"]), abs(e["dv_f_inertial_formula_same_state_minus_eq11"])) for e in E.values()) <= 2.7e-15
          and max(e["tolerance_sweep_max_dev_ms"] for e in E.values()) <= 7.3e-8)
    pc, cmp_ = B["patched_conics"], B["optimum_minus_patched_conics"]
    # independent recomputation of patched conics in model units from mu and the radii
    mu, (ri, rf) = 0.0121506683, s["radii"]
    a = (ri + 1) / 2
    tli = math.sqrt((1 - mu) * (2 / ri - 1 / a)) - math.sqrt((1 - mu) / ri)
    vinf = 1 - math.sqrt((1 - mu) * (2 - 1 / a))
    pc_dv = tli + math.sqrt(vinf ** 2 + 2 * mu / rf) - math.sqrt(mu / rf)
    check("PHY-C39", "no Sun: 3.8573025 (3946.918 m/s, 4.575 d) / 3.8622649 (3951.996, 4.768 d); patched conics 3.8686903 (3958.571, 4.984 d); +11.65 / +6.57",
          abs(A["ccw"]["optimum"]["dv"] - 3.8573025) < 5e-8 and abs(A["cw"]["optimum"]["dv"] - 3.8622649) < 5e-8
          and abs(A["ccw"]["optimum"]["dv_ms"]["l_over_t"] - 3946.918) < 5e-4 and abs(A["cw"]["optimum"]["dv_ms"]["l_over_t"] - 3951.996) < 5e-4
          and abs(A["ccw"]["optimum"]["T_days"] - 4.575) < 5e-4 and abs(A["cw"]["optimum"]["T_days"] - 4.768) < 5e-4
          and abs(pc["dv"] - 3.8686903) < 5e-8 and abs(pc_dv - pc["dv"]) < 1e-14 and abs(pc["dv_ms"]["l_over_t"] - 3958.571) < 5e-4
          and abs(pc["tof_days"] - 4.984) < 5e-4 and abs(cmp_["ccw"]["total_minus_pc_ms"]["l_over_t"] + 11.65) < 5e-3
          and abs(cmp_["ccw"]["dv_i_minus_tli_ms"]["l_over_t"] + 1.13) < 5e-3 and abs(cmp_["ccw"]["dv_f_minus_loi_ms"]["l_over_t"] + 10.53) < 5e-3
          and abs(cmp_["cw"]["total_minus_pc_ms"]["l_over_t"] + 6.57) < 5e-3 and abs(u["l_over_t"] - 1023.2328) < 5e-5)
    rows = Cl["rows"]
    check("PHY-C40", "mu -> 0: average - pc from -9.11 to -0.27 m/s, monotone (slope 0.77); half-difference / g from 3.44 to 1.04, monotone",
          [r["factor"] for r in rows] == [1.0, 0.5, 0.25, 0.1, 0.05, 0.025, 0.01]
          and abs(rows[0]["average_minus_pc_ms"] + 9.11) < 5e-3 and abs(rows[-1]["average_minus_pc_ms"] + 0.27) < 5e-3
          and all(abs(rows[i + 1]["average_minus_pc"]) < abs(rows[i]["average_minus_pc"]) for i in range(len(rows) - 1))
          and abs(rows[0]["half_difference_over_g"] - 3.44) < 5e-3 and abs(rows[-1]["half_difference_over_g"] - 1.04) < 5e-3
          and all(abs(rows[i + 1]["half_difference_over_g"] - 1) < abs(rows[i]["half_difference_over_g"] - 1) for i in range(len(rows) - 1))
          and abs(Cl["slope_log_average_vs_log_mu"] - 0.77) < 5e-3)
    mc, mw = D["ccw"]["minima"], D["cw"]["minima"]
    check("PHY-C41", "Sun: ccw 3944.821 at 95.57 deg (4.602 d), 3944.832 at 275.69; cw 3949.724 at 97.10 (4.802 d), 3949.736 at 277.24; Sun lowers by 2.10 / 2.27; ranges 3.94 / 4.24",
          len(mc) == 2 and len(mw) == 2
          and abs(mc[0]["dv_ms"]["l_over_t"] - 3944.821) < 5e-4 and abs(mc[0]["th0_deg"] - 95.57) < 5e-3 and abs(mc[0]["T_days"] - 4.602) < 5e-4
          and abs(mc[1]["dv_ms"]["l_over_t"] - 3944.832) < 5e-4 and abs(mc[1]["th0_deg"] - 275.69) < 5e-3
          and abs(mw[0]["dv_ms"]["l_over_t"] - 3949.724) < 5e-4 and abs(mw[0]["th0_deg"] - 97.10) < 5e-3 and abs(mw[0]["T_days"] - 4.802) < 5e-4
          and abs(mw[1]["dv_ms"]["l_over_t"] - 3949.736) < 5e-4 and abs(mw[1]["th0_deg"] - 277.24) < 5e-3
          and abs(A["ccw"]["optimum"]["dv_ms"]["l_over_t"] - mc[0]["dv_ms"]["l_over_t"] - 2.10) < 5e-3
          and abs(A["cw"]["optimum"]["dv_ms"]["l_over_t"] - mw[0]["dv_ms"]["l_over_t"] - 2.27) < 5e-3
          and abs(D["ccw"]["grid_range_ms"]["l_over_t"] - 3.94) < 5e-3 and abs(D["cw"]["grid_range_ms"]["l_over_t"] - 4.24) < 5e-3
          and D["ccw"]["n_at_T_bound"] == 0 and D["cw"]["n_at_T_bound"] == 0 and not any(m["at_bound"] for m in mc + mw))
    pub = {(r["source"][:22], r["dv_ms"]): r for r in F}
    five = [r for r in F if r["dv_ms"] != 3954.0]
    check("PHY-C42", "published fast transfers reproduced in l/t units within 0.022 m/s (5 values); at their T and phase 3944.8295, 3949.7279, 3946.9211; other unit +5.02..5.06",
          len(five) == 5 and all(abs(r["diff_ms"]["l_over_t"]) <= 0.022 for r in five)
          and all(5.02 <= r["diff_ms"]["sqrt_gm"] <= 5.06 for r in five)
          and all(x["ok"] for x in F2)
          and abs(F2[0]["dv_ms"]["l_over_t"] - 3946.9211) < 5e-5 and abs(F2[1]["dv_ms"]["l_over_t"] - 3944.8295) < 5e-5
          and abs(F2[2]["dv_ms"]["l_over_t"] - 3949.7279) < 5e-5
          and abs(F2[1]["dv_ms"]["l_over_t"] - 3944.83) <= 0.005 and abs(F2[2]["dv_ms"]["l_over_t"] - 3949.73) <= 0.005)

    width = max(len(c[1]) for c in checks)
    for claim, desc, ok in checks:
        print(f"{'PASS' if ok else 'FAIL'}  {claim:8s} {desc}")
    n_fail = sum(not c[2] for c in checks)
    print(f"\n{len(checks) - n_fail}/{len(checks)} checks passed")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
