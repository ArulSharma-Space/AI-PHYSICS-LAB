# Earth-Moon transfer benchmarks (roadmap days 8 to 10)

Date: 2027-01-02. Blocks 2 and 3 of the roadmap try to find two-impulse Earth-Moon transfers that are cheaper
than the published ones. This note records, for the four benchmark papers, what each one computed: the
model, the constants, the departure and arrival orbits, the cost, and the best published Δv and flight
time. It also records how far we could open each paper. Grades follow `literature/sources.yaml`: OPENED
(we read the paper itself), LOCATED (only the record or abstract), UNVERIFIED (from memory or from a citing
paper). Our own checks of the quoted numbers are in E16 (`scripts/e16_transfer_benchmark_checks.py`).

## 1. The four papers

| paper | grade | model | from -> to | cost | best published Δv, flight time |
|---|---|---|---|---|---|
| Topputo 2013 [S-ITN-29] | LOCATED (publisher's page: abstract, footnote, references; body paywalled; the Politecnico di Milano copy is restricted) | planar bicircular restricted four-body problem (Sun, Earth, Moon) | 167 km circular Earth orbit -> 100 km circular Moon orbit | two tangential impulses, Δv = Δv_i + Δv_f | not seen in the paper itself. Second-hand: the minimum is close to 3769 m/s at about 83 days (Oshima et al. 2019, Sec. 6.2.1); the fastest two-impulse transfer is 3944.8 m/s in 4.6 days (de Almeida Junior et al. 2021) |
| Oshima, Topputo, Yanao 2019 [S-ITN-30] | OPENED (accepted manuscript) | the same model, "in accordance with Table 3 in Topputo (2013)" | the same orbits | the same cost; flight time up to 200 days | **3753.2 m/s in 182.9 days** (their minimum, Sec. 6.2.4) |
| Belbruno and Miller 1993 [S-ITN-14] | LOCATED (NASA record and abstract) | three-dimensional Earth-Moon-Sun dynamics, ballistic capture at the "weak stability boundary" | Earth orbit -> lunar circular orbit (details not seen) | about 18 % less Δv than a Hohmann transfer "to enter lunar circular orbit" (abstract) | Oshima et al. 2019, Table 1, list it as 3838 m/s and 160 days (full-ephemeris n-body, exterior transfer with lunar gravity assist) |
| Koon, Lo, Marsden, Ross 2001 [S-ITN-15] | OPENED (author's PDF) | designed in two coupled planar restricted three-body problems (Sun-Earth, Earth-Moon) glued on a Poincaré section; the final trajectory integrated in the planar bicircular model | 200 km circular Earth orbit -> ballistic capture at the Moon (zero capture Δv) | a 34 m/s mid-course burn at the patch point; "the amount of on-board fuel ... is lowered by about 20 % compared to a traditional Hohmann transfer" | no total Δv and no flight time given; no mass ratios given |

Details we recorded:

- **Oshima et al. 2019.** Search grid over the departure angle α (373 points), the speed factor β (500, from
  1.4 to 2) and the Sun's initial phase (500). Direct transcription and multiple shooting, MATLAB fmincon,
  constraint tolerance 1e-10, Runge-Kutta 7(8) with tolerances 1e-12; impacts with the Earth or the Moon
  are excluded at the nodes and then checked along the whole trajectory. Pareto-optimal samples with lunar
  gravity assists: (82.7 days, 3769.4 m/s), (92.5, 3764.2), (138.3, 3756.3), (182.9, 3753.2). Without
  lunar gravity assists: (70.0, 3908.0), (80.1, 3856.4), (90.0, 3831.5), (110.0, 3824.5). Lunar gravity
  assists are worth roughly 100 m/s. Their Table 1 collects 47 earlier values (Hohmann 3954 m/s, 5 days;
  Sweetser's 1991 estimate of the minimum, 3726 m/s; Yamakawa 1993 down to 3769 m/s; Belbruno and Miller,
  3838 m/s; and others). Their Ω3 includes the constant μ(1-μ)/2, so their Jacobi constant C = 2Ω3 - v^2 is
  ours plus μ(1-μ), as for Koon et al.'s Sun-Jupiter values (see `research_state.md`).
- **Topputo 2013.** The publisher's page shows the footnote values 3.986e5 and 4.902e3 km^3/s^2 for the
  Earth's and the Moon's gravitational parameters (patched conics). A 2024 follow-up on three-impulse
  transfers (S-ITN-36, seen only through an automated summary) describes Topputo's database as "almost
  280,000" trajectories with flight times under 100 days.
- **Koon et al. 2001.** The Poincaré section is a line of constant x through the Earth in the Sun-Earth
  rotating frame. "Ballistic capture" means entering the Moon's sphere of influence (20,000 km) and making at
  least one revolution. The correction to the JPL ephemeris is left to "a future paper".

## 2. Model constants (needed on day 9)

No paper we could open prints the constants. de Almeida Junior et al. (2021, Table 1; S-ITN-34, OPENED
through ar5iv) print the bicircular-model constants in SI units and attribute them to Simó et al. (1995,
S-ITN-35, not opened). Oshima et al. say their constants are those of Topputo's Table 3, and the 2024
follow-up also attributes its table to Simó et al. So these are very probably the benchmark's constants,
but that is not yet confirmed from Topputo's Table 3. Derived in E16 (part C):

| quantity | value | check |
|---|---|---|
| μ = m_Moon/(m_Earth + m_Moon) | 0.0121506683 | JPL's Earth-Moon value, used in E01-E15, is 0.01215058561: 6.8e-6 smaller, relative |
| m_s (Sun's mass in Earth-Moon units) | 328,900.541 | |
| a_s (Sun's distance in Earth-Moon units) | 388.811143 | |
| ω_s (Sun's angular velocity in the rotating frame) | -0.925195985 | Kepler's third law for the Sun gives -0.92519598653, within 1.6e-9 |
| length unit | 384,405 km | ω^2 l^3 equals the table's G(m_E + m_M) to 1.5e-10 |
| time unit 1/ω | 4.34811305 days | Sun's synodic period 29.53 days |
| Earth and Moon radii | 6,378 km and 1,738 km | |

**An open point that matters at the 5 m/s level.** Two velocity units are in use: l/t = 1.0232328 km/s, and
sqrt(G(m_E + m_M)/l) = 1.0245386 km/s with the standard gravitational parameters. They differ by 0.128 %,
which is 5.0 m/s on a 3,900 m/s transfer. From memory (UNVERIFIED), Topputo's Table 3 lists 1.02454018
km/s, which would be the second kind. If so, the benchmark's Δv values would carry this unit. We cannot
settle it without Table 3 itself (open question OQ-07).

## 3. Our checks of the quoted numbers (E16)

1. **The Hohmann reference (3954 m/s, 5 days).** Quoted by both Oshima et al. (Table 1) and de Almeida
   Junior et al., each citing Topputo 2013. Our patched conics with the footnote's gravitational parameters
   give 3139.7 m/s for the departure burn, 821.7-823.9 m/s for the insertion (three conventions for the
   Moon's speed), 3961.5-3963.6 m/s in total and 4.98 days. So our value is 7.5-9.6 m/s higher. We do not
   know how the quoted value was computed; day 10 compares the Hohmann-like transfer in the four-body model.
2. **Koon et al.'s energy statement** ("approximately 3150 m/s" from a 200 km orbit to reach the Earth-Moon
   L1 and L2; "another 50 m/s" for the Sun-Earth L1 and L2). Read as the two-body burn that raises the
   apogee to the distance of the point: 3115.1 m/s (Earth-Moon L1, 326,381 km), 3144.6 m/s (Earth-Moon L2,
   448,915 km) and 3200.2 m/s (Sun-Earth L1, 1,491,550 km), so 55.6 m/s more. This matches their numbers.
   Read as the burn that brings the Jacobi constant down to that of the point (best point of the circular
   orbit): 3090.0 and 3090.8 m/s for the Earth-Moon L1 and L2, and 3189.3 m/s for the Sun-Earth L1 with the
   Earth's own mass (3216.3 m/s if the Moon's mass is lumped into the Earth), so 99 m/s more (126 m/s). Their
   qualitative point, that both need roughly the same energy, holds either way.
3. **The constants** (section 2): internally consistent to 1.5e-10 (Earth-Moon) and 1.6e-9 (Sun).
4. **The quoted savings.** Oshima et al.'s "about 200 m/s" gain: 3954 - 3753.2 = 200.8 m/s. Belbruno and
   Miller's "18 %" cannot refer to the total: 82 % of 3954 m/s is 3242 m/s, far below every published value
   and below Sweetser's three-body estimate of the minimum (3726 m/s). Applied to our Hohmann insertion burn
   it gives 674-676 m/s, which is the 676 m/s that Oshima et al. add to circularise ballistic-capture
   arrivals at 100 km. So the 18 % most likely refers to the lunar-orbit insertion burn (our reading, not
   the authors' words). Koon et al.'s 20 % likewise refers to on-board fuel, not to the launch burn.

## 4. What this means for blocks 2 and 3

- **The numbers to beat**, in this model, with these orbits and this cost: 3753.2 m/s overall (182.9 days);
  3764.2 m/s under 100 days (92.5 days); 3824.5 m/s without a lunar gravity assist (110 days).
- **Before any claim of a cheaper transfer:** the same model and constants, including the velocity unit
  (section 2); the same orbits with tangential burns; the same impact constraints; two integrators. The
  velocity-unit ambiguity alone (5 m/s) is larger than some of the differences we may find.
- **Still to open:** Topputo 2013's Table 3 and its Pareto front; Belbruno and Miller's full text; papers
  since 2019 (day 20), including the 2024 three-impulse follow-up. Three impulses can beat two, so any
  comparison must say which class it is in.

## 5. Our implementation of the model (day 9, E17)

`cr3bp/bcr4bp.py` implements the planar bicircular restricted four-body problem with the constants of
section 2: the equations of motion, their state-transition matrix, the benchmark's departure and arrival
conditions (Oshima et al. 2019, eqs. 10-14) and both velocity units. Conventions: the Earth-Moon rotating frame
of `cr3bp/core.py`; the Sun at angle θ0 + ω_s t; Ω3 includes μ(1-μ)/2, so the benchmark's C is ours plus
μ(1-μ). C is not conserved; J4 = 2Ω4 - v^2 changes at the rate 2∂Ω4/∂t instead.

How we checked it (E17, `scripts/e17_bcr4bp_validation.py`, 18 s; 10 unit tests in `tests/test_bcr4bp.py`),
each time against a second computation that does not share the code being tested:

| test | against | result |
|---|---|---|
| the Sun's mass set to zero, 50 random trajectories, one sidereal month | the CR3BP integrator of `cr3bp/core.py` (matched to JPL in E01-E15) | 1.2e-9 at worst, median 7.2e-13 |
| with the Sun, 50 random trajectories, one month | the same forces written independently in a non-rotating frame, integrated separately and rotated back | 6.8e-10 on the 47 that stay outside the Earth and the Moon; 8.4e-8 on 3 that pass inside the Earth (2,941-4,080 km from its centre) |
| energy balance, 20 trajectories, one month | dJ4/dt = 2∂Ω4/∂t integrated alongside | 1.3e-9, 8.6e-11, 5.9e-12 at tolerances 1e-11, 1e-12, 1e-13 (18 outside both bodies); J4 itself changes by up to 7.4 |
| gradient, Hessian, ∂Ω4/∂t | 40-digit arithmetic (mpmath) | 1.0e-15, 4.5e-16 absolute; 2.2e-15 relative |
| state-transition matrix | central differences of the flow | 5.3e-10 relative |
| the Sun's net acceleration | zero at the barycentre; exact near-side value (m_s/a_s^2)((1 - r/a_s)^-2 - 1) | 8.9e-16; 3.4e-13 relative at r = 1, 1.5, 3.89 |

The constants give a synodic month of 29.529 days, a sidereal month of 27.320 days and a year of 365.221
days. At one length unit from the barycentre the Sun's tidal acceleration is at most 3.06e-5 m/s^2, 1.14 %
of the Earth's pull there, and on free trajectories it changes C by a median 0.040 in 100 days
(PHY-C37). That the Sun changes the three-body energy, and that low-energy transfers use it, is known
(Belbruno and Miller 1993; Koon et al. 2001); E17 only sizes it in this model.

One weakness found and fixed before publishing: the first version of ∂Ω4/∂t lost up to 1e-10 (relative)
to cancellation (two terms near 2 leave about 0.01, and the naive form also cancels a_s^2 terms). It is now
evaluated without cancellation (see the function's comment); this matters only for the energy-balance
test, not for the equations of motion.

## 6. Hohmann-like two-impulse transfers (day 10, E18)

`cr3bp/transfer2.py` solves the benchmark problem for direct transfers: for a fixed flight time T and Sun
phase θ_i, Newton's method on the departure angle α and speed factor β meets the two arrival conditions
(distance r_f from the Moon, zero radial velocity); the family is continued in T with a tangent predictor
and the total Δv minimised over T. E18 (`scripts/e18_two_impulse_hohmann.py`, 11 min) gives, in the velocity
unit l/t = 1.0232328 km/s:

| case | our least Δv | flight time | published |
|---|---|---|---|
| no Sun, arrival counter-clockwise (prograde) | 3946.918 m/s | 4.575 days | 3946.93 m/s, 4.5625 days (de Almeida Junior et al. 2021) |
| no Sun, arrival clockwise | 3951.996 m/s | 4.768 days | 3952.01 m/s (same) |
| Sun, counter-clockwise, best Sun phase 95.57° | 3944.821 m/s | 4.602 days | 3944.83 m/s, 4.625 days, 95.7° (same); 3944.8 m/s, 4.6 days (Topputo 2013, quoted there) |
| Sun, clockwise, best Sun phase 97.10° | 3949.724 m/s | 4.802 days | 3949.73 m/s, 4.81961 days, 97.3° (same) |
| patched conics, same μ and units | 3958.571 m/s | 4.984 days | "Hohmann" 3954 m/s, 5 days (Topputo 2013, quoted twice) |

- **All five published fast-transfer values are reproduced to 0.022 m/s** (PHY-C42). Re-solved at the published
  flight times and Sun phases, ours are 3946.921, 3944.830 and 3949.728 m/s. With the other velocity unit
  every value would be 5.02-5.06 m/s too high, so these m/s values are in l/t units. For de Almeida Junior et
  al. this follows from their SI constants; for Topputo 2013 it is an inference (OQ-07). Their Sun phases
  used in our convention give their values to within rounding, so the two conventions agree.
- **Against patched conics** (PHY-C39, PHY-C40): the three-body optimum is 11.65 m/s cheaper (counter-clockwise)
  and 6.57 m/s cheaper (clockwise), and 0.2-0.4 days faster. As the Moon's mass ratio is scaled down by 100, the
  average of the two senses converges to patched conics (-9.11 to -0.27 m/s), and half their difference to
  the offset of passing r_f from the Moon's centre (ratio 3.44 to 1.04).
- **The Sun** (PHY-C41): two nearly equal minima about 180° apart in the Sun's phase, as a tidal (quadrupole)
  effect should give; it saves 2.10 m/s (counter-clockwise) at best and costs up to 1.9 m/s at worst (on a 10° grid).
- **Rechecks** (PHY-C38): an independent non-rotating formulation (7.4e-9), a second integrator (3.1e-10),
  both burns from inertial velocities (2.7e-15), a tolerance sweep (7.3e-8 m/s).
- **Still unexplained:** the "Hohmann" 3954 m/s. Patched conics with the model's own constants gives 3958.57 m/s,
  and with the standard gravitational parameters 3961.5-3963.6 m/s (E16).

![Hohmann-like transfers](../experiments/E18_two_impulse_hohmann/hohmann_like_transfers.png)
