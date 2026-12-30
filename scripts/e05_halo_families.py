"""E05: halo orbit families (Earth-Moon) found from scratch by branch switching at the vertical
bifurcation of our own Lyapunov family, continued by pseudo-arclength, and compared with JPL.
Also: the 9:2 synodic-resonant near-rectilinear halo orbit (NRHO), the orbit class chosen for
NASA's lunar Gateway, located in our L2 southern family by its period alone.

Usage: python3 -I scripts/e05_halo_families.py L1 N   |   python3 -I scripts/e05_halo_families.py L2 S
       add --reuse-family to skip the halo continuation and reload family.csv from a previous run
       (the continuation is deterministic; the L2 S continuation takes about 25 minutes).

Two details that matter when comparing with JPL:
* JPL lists each halo orbit by ONE of its two crossings of y = 0 (for NRHOs the apolune crossing), while
  our continuation follows the crossing it started from (for NRHOs the perilune crossing).  Comparison B
  therefore matches against both crossings of every JPL orbit.  When JPL's crossing is the other one, we
  correct our orbit at our crossing (fixing C, or else the period), then move it half a period and compare
  at JPL's crossing.
* For orbits that pass close to the Moon, anything computed from the perilune crossing (closure of a
  full-period integration, monodromy matrix, stability index) is ill-conditioned.  The "stability" and
  "closure" columns of family.csv are computed at our crossing, so for the L2 S family they are not
  reliable near the Moon end (closure up to 4e-5; stability index wrong by large factors).  The stability
  values in comparison_rows.json and in the NRHO section are computed from the far (apolune) crossing.
* The 9:2 "synodic resonance" fixes the period in DAYS (2/9 of a synodic month).  Its value in CR3BP time
  units, and hence which member of the family it picks out, depends on the dimensional units chosen for
  the CR3BP.  We report it for JPL's units and for the common choice l* = 384,400 km, t* = sqrt(l*^3 / G(M_E + M_M)).
"""
import csv
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.optimize import minimize_scalar  # noqa: E402

from common import dump, load_jpl, out_dir, write_environment  # noqa: E402
from cr3bp import core, periodic as po  # noqa: E402

MU = core.MU["earth-moon"]
SYNODIC_MONTH_DAYS = 29.530589  # mean synodic month (days); conventional value, see report
GM_EARTH_MOON = 398600.435436 + 4902.800066  # km^3/s^2 (JPL DE430-era values; used only for unit set B)


def apsides(X, mu, n=4000):
    """Min and max distance to the Moon over one period (dense output + local refinement)."""
    s0 = po.state0(X, True)
    T = 2 * X[-1]
    sol = solve_ivp(core.eom, (0, T), list(s0), method="DOP853", args=(mu,), rtol=1e-12, atol=1e-12,
                    dense_output=True)
    ts = np.linspace(0, T, n)
    P = sol.sol(ts)
    r = np.sqrt((P[0] - 1 + mu) ** 2 + P[1] ** 2 + P[2] ** 2)
    out = []
    for fn, k in ((np.argmin, 1.0), (np.argmax, -1.0)):
        i = int(fn(r))
        lo, hi = ts[max(i - 1, 0)], ts[min(i + 1, n - 1)]
        g = lambda t: k * np.sqrt((sol.sol(t)[0] - 1 + mu) ** 2 + sol.sol(t)[1] ** 2 + sol.sol(t)[2] ** 2)
        res = minimize_scalar(g, bounds=(lo, hi), method="bounded", options={"xatol": 1e-12})
        out.append(k * res.fun)
    return out[0], out[1]


def far_crossing(X, mu):
    """The same symmetric orbit described from its other crossing of y = 0, half a period later."""
    s = solve_ivp(core.eom, (0, X[-1]), list(po.state0(X, True)), method="DOP853", args=(mu,),
                  rtol=1e-13, atol=1e-13).y[:, -1]
    return np.array([s[0], s[2], s[4], X[-1]])


def main():
    L, branch = sys.argv[1], sys.argv[2]
    d = out_dir(f"E05_halo_{L}_{branch}")
    write_environment(d, sys.argv)
    logf = open(os.path.join(d, "log.txt"), "w")
    log = lambda m: (logf.write(m + "\n"), logf.flush())
    jpl = load_jpl(f"earth-moon_halo_{L}_{branch}.json")
    lunit, tunit = jpl["system"]["lunit"], jpl["system"]["tunit"]
    t0 = time.time()
    # 1. our planar family up to the first sign change of trace(vertical block) - 2
    X0 = po.lyapunov_first(MU, L, 1e-3)
    lyap = po.continue_family(X0, MU, False, n_steps=400, ds0=2e-3, ds_max=5e-3,
                              direction=np.array([-1.0, 0.0, 0.0]),
                              stop=lambda rec, X: rec["vertical_trace_minus_2"] > 0)
    Xb, rb = po.bifurcation_to_halo(lyap, MU)
    data = np.array([[float(v) for v in row] for row in jpl["data"]])
    j0 = int(np.argmin(np.abs(data[:, 2])))  # JPL member with the smallest |z0|: nearest to the bifurcation
    bif = {"C_bifurcation_ours": rb["jacobi"], "period_ours": rb["period"], "x0": Xb[0], "vy0": Xb[1],
           "trace_minus_2": rb["vertical_trace_minus_2"],
           "jpl_member_smallest_abs_z0": {"index": j0, "z0": data[j0, 2], "C": data[j0, 6], "T": data[j0, 7]},
           "C_range_jpl": jpl["limits"]["jacobi"], "T_range_jpl": jpl["limits"]["period"]}
    bif["dC_vs_that_member"] = bif["C_bifurcation_ours"] - data[j0, 6]
    bif["dT_vs_that_member"] = bif["period_ours"] - data[j0, 7]
    log(f"bifurcation: {bif}")
    # 2. branch switching and continuation of the halo family
    # Sign convention.  JPL calls a halo family northern/southern after the sign of z at its crossing of
    # y = 0 FAR from the Moon (the big out-of-plane excursion).  Our state0 sits at x0 = xL - amplitude:
    # for L1 that is the far crossing, for L2 it is the Moon-side crossing (which becomes the perilune of
    # the NRHOs), so for L2 the sign at x0 must be the opposite of the branch sign.  A first run without
    # this flip produced the mirror family (z -> -z, an exact symmetry), detected by comparison B.
    north = branch == "N"
    north_at_x0 = north if L == "L1" else (not north)
    Xh = po.halo_from_bifurcation(Xb, MU, dz=1e-4, north=north_at_x0)
    Tmin = jpl["limits"]["period"][0]
    zdir = np.array([0.0, 1.0 if north_at_x0 else -1.0, 0.0, 0.0])

    def stop(rec, X):
        if L == "L2":
            return rec["period"] < Tmin - 0.01
        return rec["jacobi"] < 2.95 or rec["period"] < Tmin - 0.01

    fam_csv = os.path.join(d, "family.csv")
    reused = "--reuse-family" in sys.argv and os.path.exists(fam_csv)
    if reused:
        fam = []
        with open(fam_csv) as fh:
            for r in csv.DictReader(fh):
                r = {k: float(v) for k, v in r.items()}
                fam.append((np.array([r["x0"], r["z0"], r["vy0"], r["period"] / 2]), r))
        log(f"halo family reloaded from family.csv: {len(fam)} orbits")
    else:
        fam = po.continue_family(Xh, MU, True, n_steps=3000, ds0=2e-3, ds_max=0.01, direction=zdir,
                                 stop=stop, log=log)
        log(f"halo family: {len(fam)} orbits, {time.time() - t0:.0f} s")
        with open(fam_csv, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["x0", "z0", "vy0", "period", "jacobi", "stability", "closure"])
            for X, r in fam:
                w.writerow([repr(float(v)) for v in (X[0], X[1], X[2], r["period"], r["jacobi"], r["stability"], r["closure"])])
    # 3. comparison with JPL inside the range our family covers
    ours = np.array([[X[0], X[1], X[2]] for X, _ in fam])
    Cours = np.array([r["jacobi"] for _, r in fam])
    rows = []
    idx = np.unique(np.linspace(0, len(data) - 1, 240).round().astype(int))
    for i in idx:
        x, y, z, vx, vy, vz, C, T, nu = data[i]
        s0 = np.array([x, y, z, vx, vy, vz])
        sf, M = po.flow_stm(s0, T, MU)
        nuA, _ = po.stability_index(M)
        row = {"jpl_index": int(i), "jpl_C": C, "jpl_T": T, "jpl_nu": nu, "A_closure": float(np.max(np.abs(sf - s0))),
               "A_dC": core.jacobi(s0, MU) - C, "A_nu_rel": abs(nuA - nu) / nu}
        # the other y = 0 crossing of the JPL orbit (half a period later)
        sh = solve_ivp(core.eom, (0, T / 2), list(s0), method="DOP853", args=(MU,), rtol=1e-13, atol=1e-13).y[:, -1]
        reps = [(x, z, vy), (sh[0], sh[2], sh[4])]
        best = None
        for which, (xr, zr, vyr) in enumerate(reps):
            dist = np.sqrt((ours[:, 0] - xr) ** 2 + (ours[:, 1] - zr) ** 2 + (ours[:, 2] - vyr) ** 2)
            k = int(np.argmin(dist))
            if best is None or dist[k] < best[0]:
                best = (float(dist[k]), k, which, (xr, zr, vyr))
        dk, k, which, (xr, zr, vyr) = best
        row["nearest_dist"], row["matched_crossing"] = dk, ["as listed", "half a period later"][which]
        if dk < 0.02 and Cours.min() <= C <= Cours.max():
            # Fix ONE parameter to JPL's value (C first; near the bifurcation C is almost stationary along
            # the family, so fall back to z0 and then x0), correct OUR nearest member, compare the rest.
            # A correction is accepted only if it stays near our family (an internal test that does not
            # look at the JPL answer): distance moved <= 3 * (distance to JPL) + 1e-9.
            Xs = fam[k][0]
            errs = []
            # For a JPL orbit listed at the other crossing only crossing-independent quantities (C, period)
            # are safe to fix: x0 and z0 at our crossing would come from integrating JPL's state through
            # the close lunar passage, which amplifies its last digits.
            hows = ("C", "z0", "x0") if which == 0 else ("C", "T")
            for how in hows:
                try:
                    if how == "C":
                        XB, _ = po.correct_jacobi(Xs, MU, True, C)
                    elif how == "T":
                        Xg = Xs.copy()
                        Xg[-1] = T / 2
                        XB, _ = po.correct_fixed(Xg, MU, True, fix=3)
                    else:
                        fix = 1 if how == "z0" else 0
                        Xg = Xs.copy()
                        Xg[fix] = zr if how == "z0" else xr
                        XB, _ = po.correct_fixed(Xg, MU, True, fix=fix)
                except (RuntimeError, np.linalg.LinAlgError) as e:
                    errs.append(f"{how}: {e}")
                    continue
                moved = float(np.linalg.norm(XB[:3] - Xs[:3]))
                if moved > 3 * dk + 1e-9:
                    errs.append(f"{how}: left the family (moved {moved:.2e})")
                    continue
                if which == 1:
                    # Correct at our crossing (where the corrector converges), compare at JPL's crossing
                    # (where the comparison is well conditioned): move our corrected orbit half a period.
                    # A first version compared at our crossing after integrating JPL's state half a
                    # period, and showed vy0 differences up to 3.4e-6 and stability differences up to
                    # 44x for the orbits passing closest to the Moon; correcting at JPL's crossing
                    # instead fails to converge there (residual stalls at 1e-11..1e-10 at the perilune).
                    XB = far_crossing(XB, MU)
                    xr, zr, vyr = x, z, vy
                recB, _ = po.orbit_record(XB, MU, True)
                row.update({"B_ok": True, "B_fixed": how,
                            "B_compared_at": ["our crossing", "JPL's listed crossing"][which],
                            "B_dx0": XB[0] - xr, "B_dz0": XB[1] - zr,
                            "B_dvy0": XB[2] - vyr, "B_dC": recB["jacobi"] - C,
                            "B_T_rel": abs(recB["period"] - T) / T, "B_nu_rel": abs(recB["stability"] - nu) / nu,
                            "B_closure": recB["closure"]})
                break
            else:
                row.update({"B_ok": False, "B_error": "; ".join(errs)})
        else:
            row["B_ok"] = None  # outside the part of the family we continued
        rows.append(row)
    ok = [r for r in rows if r.get("B_ok")]
    q = lambda key, rs: {"max": float(max(abs(r[key]) for r in rs)), "median": float(np.median([abs(r[key]) for r in rs]))} if rs else None
    summ = {"family": f"earth-moon halo {L}{branch}", "bifurcation": bif, "n_family_orbits": len(fam),
            "C_range_ours": [float(Cours.min()), float(Cours.max())], "C_range_jpl": jpl["limits"]["jacobi"],
            "T_range_ours": [float(min(r["period"] for _, r in fam)), float(max(r["period"] for _, r in fam))],
            "T_range_jpl": jpl["limits"]["period"], "max_closure_ours": float(max(r["closure"] for _, r in fam)),
            "n_compared_A": len(rows), "A_closure": q("A_closure", rows), "A_dC": q("A_dC", rows),
            "A_nu_rel": q("A_nu_rel", rows),
            "n_B_in_range": len([r for r in rows if r.get("B_ok") is not None]), "n_B_converged": len(ok),
            "B_dx0": q("B_dx0", ok), "B_dz0": q("B_dz0", ok), "B_dvy0": q("B_dvy0", ok),
            "B_dC": q("B_dC", ok), "B_T_rel": q("B_T_rel", ok), "B_nu_rel": q("B_nu_rel", ok),
            "B_fixed_parameter_counts": {h: len([r for r in ok if r.get("B_fixed") == h]) for h in ("C", "T", "z0", "x0")},
            "B_closure": q("B_closure", ok)}
    # 4. the 9:2 synodic-resonant NRHO (L2 south only)
    if L == "L2":
        units = {"A_jpl": (lunit, tunit),
                 "B_384400km": (384400.0, float(np.sqrt(384400.0 ** 3 / GM_EARTH_MOON)))}
        summ["nrho_9_2"] = {}
        for uname, (lu, tu) in units.items():
            summ["nrho_9_2"][uname] = nrho_9_2(fam, lu, tu, jpl["system"]["radius_secondary"])
    summ["reused_family_csv"] = reused
    summ["runtime_s"] = round(time.time() - t0, 1)
    dump(d, "comparison_rows.json", rows)
    dump(d, "summary.json", summ)
    log("summary: " + str(summ))
    print(summ)


def nrho_9_2(fam, lunit, tunit, r_moon):
    """Members of the family whose period equals 2/9 synodic month in the given units."""
    Ttarget = 2.0 / 9.0 * SYNODIC_MONTH_DAYS * 86400.0 / tunit
    Ts = np.array([r["period"] for _, r in fam])
    cands = [k for k in range(len(Ts) - 1) if (Ts[k] - Ttarget) * (Ts[k + 1] - Ttarget) <= 0]
    nrhos = []
    for k in cands:
        Xk = fam[k][0].copy()
        Xk[-1] = Ttarget / 2
        Xn, _ = po.correct_fixed(Xk, MU, True, fix=3)
        rec, M = po.orbit_record(Xn, MU, True)
        rp, ra = apsides(Xn, MU)
        ev = np.linalg.eigvals(M)
        # The same orbit seen from its apolune crossing: the monodromy computed from there is far better
        # conditioned (the trivial eigenvalue pair at 1 splits much less), so its stability index is the
        # one we report.
        Xf, _ = po.correct_fixed(far_crossing(Xn, MU), MU, True, fix=3)
        recf, Mf = po.orbit_record(Xf, MU, True)
        evf = np.linalg.eigvals(Mf)
        nrhos.append({"x0": Xn[0], "z0": Xn[1], "vy0": Xn[2], "period_TU": rec["period"],
                      "period_days": rec["period"] * tunit / 86400, "jacobi": rec["jacobi"],
                      "stability_from_perilune": rec["stability"], "perilune_radius_km": rp * lunit,
                      "apolune_radius_km": ra * lunit, "perilune_altitude_km": rp * lunit - r_moon,
                      "perilune_radius_nondim": rp, "apolune_radius_nondim": ra,
                      "monodromy_eigenvalues_from_perilune": [[float(e.real), float(e.imag)] for e in ev],
                      "apolune_crossing": {"x0": Xf[0], "z0": Xf[1], "vy0": Xf[2], "jacobi": recf["jacobi"],
                                           "closure": recf["closure"]},
                      "stability": recf["stability"],
                      "monodromy_eigenvalues": [[float(e.real), float(e.imag)] for e in evf]})
    return {"T_target_TU": Ttarget, "assumed_synodic_month_days": SYNODIC_MONTH_DAYS,
            "lunit_km": lunit, "tunit_s": tunit, "solutions": nrhos}


if __name__ == "__main__":
    main()
