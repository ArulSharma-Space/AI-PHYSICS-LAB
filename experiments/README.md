# Experiment outputs

Each folder holds the stored output of one run: `command.txt` (the exact command), `environment.txt`
(Python and library versions), `log.txt`, `stdout.txt`, `summary.json` and any tables or figures. The
script for experiment Enn is `scripts/enn_*.py`; `scripts/verify_results.py` re-checks the claims in
`claims/claims.yaml` against these files.

| folder | what | run time |
|---|---|---|
| E01_lagrange_points | certified enclosures of L1-L5 for 8 systems, compared with JPL | seconds |
| E02_linear_stability | linear stability of the collinear points (closed form vs eigenvalues) | seconds |
| E03_hill_regions | zero-velocity curves and Hill regions | seconds |
| E04_lyapunov_* | planar Lyapunov families vs JPL (Earth-Moon L1-L3, Sun-Earth L1-L2) | minutes |
| E05_halo_* | halo families from our own bifurcation vs JPL; 9:2 NRHO (L2 S) | 30 s / 27 min |
| E06_heteroclinic_* | Sun-Jupiter L1 -> L2 heteroclinic connections at two energies | 21 / 48 min |
| E06b_orbit_crossings_* | which E06 points lie on the same orbit; cut index along the whole line | seconds |
| E07_transit_test_* | Conley's transit criterion on random states | minutes |
| E08_figure_eight | figure-eight three-body choreography | seconds |
| E09_alcubierre_energy | Alcubierre energy density, NEC sampling, total energy | 1.5 s |
| E10_problem_checks | numerical and symbolic checks for the worked problems Q1-Q10 | 16 s |
| E11_warp_energy_bound | theorem T01: symbolic steps, quadratures, trial shapes, sharpness | 2 s |
| E18_two_impulse_hohmann | Hohmann-like two-impulse Earth-Moon transfers in the benchmark model: both families without the Sun, patched conics and its limit as the Moon's mass goes to zero, the Sun's phase, independent rechecks, published values; figure (PHY-C38..C42) | 11 min |
| E17_bcr4bp_validation | validation of the bicircular four-body model `cr3bp/bcr4bp.py`: Sun-less limit against the CR3BP, an independent non-rotating formulation, energy balance, derivatives against 40 digits, tidal field; how much the Sun changes the Jacobi energy (PHY-C36, C37) | 18 s |
| E16_transfer_benchmark_checks | our own checks of numbers quoted by the Earth-Moon transfer benchmarks: patched-conic Hohmann, Koon et al.'s energy statement, bicircular constants, quoted savings (PHY-C32..C35) | 1 s |
| E15b_closest_approach_audit | E04's sampled closest approaches against refined ones, all four E04 comparison sets, 800 orbits (PHY-X13) | 11 s |
| E15_sun_earth_L2_past_stall | the Sun-Earth L2 Lyapunov family past E04's stall, against all 332 JPL orbits with C < 2.99975; why E04 stalled; figure (PHY-C29..C31) | 5 min |
| E14_regularized_stability | the 52 near-Moon L2 Lyapunov stability indices with the regularised integrator alone (third method), and why the near-Moon crossing cannot give them (PHY-C27, C28) | 40 s |
| E13_regularization_tests | validation of the Levi-Civita integrator: transformations, agreement with the plain integrator, near-collision passes down to 0.39 m, an exact collision (PHY-C26) | 75 s |
| E12_far_crossing_stability | stability index of Earth-Moon L2 Lyapunov orbits from the crossing far from the Moon, vs the listed crossing and JPL (PHY-C23..C25) | 2 min |

## Notes on E05

The halo continuation and the comparison with JPL were run separately. `family.csv` comes from the full
run (`python3 -I scripts/e05_halo_families.py L2 S`, 27 minutes); its log is `log_continuation.txt`.
The last line of that log is the summary of a comparison method we later found to be ill-conditioned
(claim PHY-X05), so ignore that line. `summary.json`, `comparison_rows.json`, `log.txt` and `stdout.txt`
come from the final comparison, `... L2 S --reuse-family`, which reloads `family.csv`. The continuation
is deterministic, so a full run gives the same family. The same split applies to E05_halo_L1_N, whose
results did not change.

In `E05_halo_L2_S/family.csv` the `stability` and `closure` columns are computed at our (perilune)
crossing. For C > 3.08 the orbits pass close to the Moon and these two columns are not reliable
(stability up to 1136 where the true value is about 1.00002). Use the comparison rows, which are
computed at the apolune crossing.
