"""Check that the stored experiment outputs still support the claims in claims/claims.yaml.

Each check reads an output file and tests the number a claim relies on, with the tolerance stated in
the claim.  It does not re-run anything (check.sh --rerun-fast does that for the quick experiments).
Exit code 1 if any check fails.  Usage: python3 -I scripts/verify_results.py
"""
import json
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

    width = max(len(c[1]) for c in checks)
    for claim, desc, ok in checks:
        print(f"{'PASS' if ok else 'FAIL'}  {claim:8s} {desc}")
    n_fail = sum(not c[2] for c in checks)
    print(f"\n{len(checks) - n_fail}/{len(checks)} checks passed")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
