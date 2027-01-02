# R05. Block 1: orbits that pass close to the Moon or the Earth (E12-E15b)

Date: 2027-01-02. Roadmap days 4-7, done in one day, ahead of schedule, at the maintainer's request.
Block 1 had two jobs, both left open by R01:

1. **PHY-C07.** For the 52 Earth-Moon L2 Lyapunov orbits whose paths pass inside the Moon's radius, our
   stability index agreed with JPL's only to 2.3e-3. Settle it: three methods that agree to 1e-8, or an
   explanation of the disagreement.
2. **PHY-C22.** Our Sun-Earth L2 Lyapunov family stalled at C = 2.998804, 10,640 km from the Earth's
   centre, and 57 of the 200 JPL orbits we sampled could not be reached. Explain the stall.

Both are done. Neither result is new science: the orbits, JPL's data and the methods (regularisation,
computing the monodromy at a well-conditioned point, rewriting ill-conditioned equations) are all known.
What this block adds is a set of checked numbers, a data observation about JPL's listed stability values,
and a record of what went wrong on the way. Labels are those of the README.

## 1. Summary

| claim | statement (short) | status |
|---|---|---|
| PHY-C23 | from the crossing far from the Moon, the index of the 52 orbits is reproducible to 1.9e-9 | EXPERIMENTALLY TESTED |
| PHY-C24 | JPL's listed values differ from that by 2.7e-7 to 2.4e-4; the gap shrinks with the distance from the Moon | EXPERIMENTALLY TESTED |
| PHY-C25 | likely cause: JPL computed those values at the near-Moon crossing | CONJECTURE |
| PHY-C26 | our Levi-Civita integrator is accurate through passes down to 0.39 m from the Moon's centre | EXPERIMENTALLY TESTED |
| PHY-C27 | the regularised integrator alone agrees: three methods within 1.35e-9 for every orbit | EXPERIMENTALLY TESTED |
| PHY-C28 | at the near-Moon crossing a one-ulp change of the state moves the index by up to 5.7e-4 | EXPERIMENTALLY TESTED |
| PHY-C07 | settled: the old disagreement came from the near-Moon crossing, not from the integrator | EXPERIMENTALLY TESTED |
| PHY-C29 | the Sun-Earth L2 family passes the stall and matches all 332 JPL orbits with C < 2.99975 | EXPERIMENTALLY TESTED |
| PHY-C30 | the stall was numerical: nearly parallel periodicity equations at the fast near-Earth crossing | EXPERIMENTALLY TESTED |
| PHY-C31 | JPL's family ends 464 km above the Earth's radius; ours reaches the radius at C = 2.998383 | EXPERIMENTALLY TESTED |
| PHY-X12, X13 | two of our own errors (a misstated distance range; coarsely sampled closest approaches) | INCORRECT (kept on record) |

## 2. Stability of the L2 Lyapunov orbits that pass inside the Moon (E12, E14)

**The problem.** A planar Lyapunov orbit is symmetric about the x-axis and crosses it twice. JPL lists the
large L2 orbits at the crossing next to the Moon, 824 to 1,721 km from its centre. (These orbits pass
inside the Moon's radius, so they are mathematical objects of the restricted problem, not flyable
trajectories.) The stability index is nu = (|lambda_max| + 1/|lambda_max|)/2, from the eigenvalues of the
monodromy matrix M. Started at the near-Moon crossing, M has entries up to 9.7e8. Started at the far
crossing, 158,000 to 184,000 km from the Moon, they are at most 2.6e3. The eigenvalues do not depend on
where the orbit starts, but the rounding and integration errors do.

**Method 1 and 2 (E12).** Carry the state to the far crossing, correct it there by Newton at JPL's Jacobi
constant, and compute M from there with DOP853. Newton needs one change: the residual is evaluated at the
near-Moon crossing, where integration noise keeps it near 1e-11, so the corrector stops on the size of the
step instead. We did this from JPL's listed states (A) and from our own family (B). The two corrected states
agree to 6.7e-15. Across tolerances 1e-12, 1e-13 and 3e-14, the index is reproducible to 1.9e-9, and the
eigenvalue and trace formulas agree to 3.2e-10. The values run from 55.444 to 72.745 (PHY-C23).

**Method 3 (E14).** The Levi-Civita integrator of section 3 alone: JPL's state carried to the far crossing
by the regularised flow, Newton with the regularised state-transition matrix, monodromy from there. It
agrees with E12 to 9.0e-10 (A) and 7.4e-10 (B); the three methods agree to 1.35e-9 for every one of the 52
orbits (PHY-C27). This meets the block's test (1e-8).

**Why the listed crossing cannot work (PHY-C28).** With the regularised integrator, four starting states at
the near-Moon crossing (JPL's; ours, which differs from JPL's by at most 7.8e-10; JPL's with x or vy moved
by one unit in the last place) give indices that spread by up to 3.2e-3 (median 3.6e-4). One unit in the
last place alone moves the index by 1.9e-5 to 5.7e-4. So a double-precision state at that crossing does
not determine the index, with any integrator. This explains PHY-C07: the old 2.3e-3 disagreement came from
the starting point, not from the eigenvalue solver or a bug.

**JPL's listed values (PHY-C24, C25).** Against the far-crossing values, JPL's listed indices for the 52
orbits differ by 2.7e-7 to 2.4e-4 relative (median 4.2e-5; 23 above, 29 below). Over all 200 sampled L2
orbits the gap shrinks with the closest approach to the Moon: at most 2.1e-5 at 1,737-3,000 km, 4.3e-6 at
3,000-6,000 km, 4.6e-7 at 6,000-12,000 km and 1.3e-8 beyond (figure
`experiments/E12_far_crossing_stability/deviation_vs_distance.png`). Our guess is that JPL computed these
values at the listed crossing (the log-log correlation with the size of the listed-crossing monodromy is
0.96, and for 33 of the 52 orbits JPL's value lies inside the spread of our own listed-crossing values).
We have not seen JPL's procedure documented, so this stays a **CONJECTURE**. A gap of 2.4e-4 in a stability
index of about 60 does not matter for mission design; it matters only for anyone who uses these values as
high-precision reference data.

## 3. A regularised integrator (E13)

Close to a primary the equations of motion are singular (1/r^3 forces). The Levi-Civita transformation
(X + iY = u^2, with fictitious time ds = dt/r) removes the singularity for planar motion [S-ITN-31..33,
classical; citations UNVERIFIED, from memory]. `cr3bp/regularize.py` implements it at either primary in
canonical form. The physical time and the Jacobi constant are carried as extra variables, so the physical
state-transition matrix at a fixed physical time comes out as well. All derivatives come from sympy.

Tests at tolerance 1e-13 (Earth-Moon; PHY-C26):

| test | result |
|---|---|
| transformation round trip; K = 0 on 2,000 random states | 1.6e-15; 3.8e-14 |
| 26 JPL L1/L3 orbits that stay 19,500 km or more from both primaries, against plain DOP853 | state 1.6e-12, state-transition matrix 1.4e-10 |
| passes from 390 km down to 0.39 m from the Moon's centre | Jacobi constant kept to 1.6 units in the last place of 2 Omega; at most 31 steps |
| same passes, plain DOP853 | loses the Jacobi constant by 9.5e-2 at 39 m and by 1.3e4 at 0.39 m; fails to pass 39 m |
| an exact collision and back | 2.8e-17 |

## 4. The Sun-Earth L2 family past its stall (E15)

**The problem.** E04 continued this family with the near-Earth crossing as the unknown. At C = 2.998804
that crossing is 10,640 km from the Earth's centre, Newton stopped converging and the step size fell below
its minimum. Of E04's 200 sampled JPL orbits, 50 failed the stay-on-family test and 7 lay beyond the stall.

**First fix, not enough.** Start from the far crossing, with the regularised integrator, as in section 2.
This removes the huge state-transition matrix at the start. The continuation stalled again, at
C = 2.99880297 (that run's log was not kept).

**The real cause (PHY-C30).** The periodicity conditions are y(tau) = 0 and vx(tau) = 0 at the half period
tau. At the fast near-Earth crossing (about 8.8 km/s; |ax| = 603 in these units) both conditions mainly
measure *when* the orbit crosses the axis, so their gradients are almost parallel. For the stall orbit,
started at the far crossing, the 2 x 3 Jacobian has singular values 2.29e5 and 1.58e-2, and the Newton
matrix with the Jacobi constraint has condition number 1.06e8. (From the near crossing, E04's set-up:
1.08e5, 4.57e-2 and 3.2e7.) The fix is to subtract the timing part:

    G1 = y(tau),    G2 = vx(tau) - (ax/vy) y(tau).

G = 0 has exactly the same solutions as y = vx = 0 wherever vy != 0. Its Jacobian has singular values
2.24e3 and 1.62, and the Newton matrix has condition number 4.8e5, about 220 times better. (Using the
crossing itself as a Poincare section, with tau defined by an event, would do the same; the remedy is
elementary and very likely known. We have not searched for it and claim nothing.)

**Result (PHY-C29).** With G, the continuation runs both ways from E04's last orbit: up to C = 2.99976 and
down to C = 2.998375, 459 orbits with closure at most 5.9e-11. It passes through all 332 JPL orbits with
C < 2.99975, including the 57 that E04 could not reach:

| quantity (332 JPL orbits) | max | median |
|---|---|---|
| period, relative | 4.3e-11 | 6.6e-12 |
| state at JPL's listed crossing (the far one, for all 332) | 2.7e-11 | 8.2e-13 |
| stability index against JPL's, relative | 2.6e-8 | 1.9e-9 |
| regularised planar index against plain DOP853 6 x 6 index | 1.8e-8 | 3.4e-10 |

Figure: `experiments/E15_sun_earth_L2_past_stall/family_past_stall.png` (closest approach and agreement
with JPL against C). Over this range the index runs from 84 to 553 and the vertical trace from -26.4 to
-7.9, so no bifurcation lies there; the stall was not a feature of the family. Note the contrast with
section 2: JPL lists these orbits at the well-conditioned far crossing, and its indices agree with ours to
2.6e-8.

**Where JPL's family ends (PHY-C31).** JPL's last orbit (C = 2.998447) passes 6,842 km from the Earth's
centre, 464 km above the Earth's radius as JPL lists it (6,378 km). Our family reaches that radius at
C = 2.998383. We have not seen JPL's stopping rule, so we do not offer the 464 km margin as its reason.

## 5. What went wrong on the way

Recorded, not hidden (the full list is in `contribution_log/2027-01-02.md`):

- **PHY-X12.** R01 and PHY-C07 gave the closest approaches of the 52 orbits as 820-880 km. The data say
  824-1,721 km. PHY-C07 was corrected; R01 stays unchanged as a frozen report.
- **PHY-X13.** E04 took the closest approach as the minimum over 20,000 equally spaced times. For the
  Sun-Earth L2 orbits the samples are about 35 minutes apart and miss the fast pass: for JPL's last orbit
  E04 gives 10,544 km instead of 6,842 km (54% too large). E15b re-checked all 800 orbits of E04's four
  comparison sets: Earth-Moon L1 values are at most 0.067% too large, Earth-Moon L2 and Sun-Earth L1 are
  exact to 2.7e-9 and 2.2e-8, no inside/outside classification changes, and E12's distance bins do not
  change. No claim had used the wrong values.
- **Caught before publishing.** A "mirror" test of the regulariser (integrate forward and backward from a
  symmetric state) passed even for a plain integrator that was off by 1e4: the two runs are mirror images
  bit for bit whatever the error. Newton from the far crossing first stopped on a residual that noise keeps
  near 1e-11. Three stated bounds were first written below the measured values (6.9e-13, 8.9e-10,
  7.3e-10); `verify_results.py` caught each one.

## 6. Lessons for the next blocks

1. Near a primary, compute the monodromy, and compare states, at the crossing **far** from it.
2. Check the conditioning of the equations, not just the size of the state-transition matrix: two
   conditions can both be fine and still measure the same thing.
3. A Jacobi constant near a primary is only defined to about one unit in the last place of 2 Omega;
   judge conservation against that, not against 1e-16.
4. Symmetric forward/backward tests can be blind. Use the Jacobi constant, changes of tolerance, and round
   trips through the pericentre.
5. Sample fast events adaptively (events or refinement), never at fixed times.
6. State every bound rounded **up** from the measured value, and let a script check it.

## 7. What remains open

- PHY-C25 (why JPL's listed indices deviate) needs JPL's own procedure; it stays a CONJECTURE.
- Nothing in block 1 is new science, and nothing here is labelled POTENTIALLY NEW.
- Next: block 2 (days 8-21), cheaper Earth-Moon transfers, starting from the published catalogues
  (Topputo 2013; Oshima, Topputo and Yanao 2019).
