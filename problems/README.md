# Problems Q1–Q10: worked solutions

Ten graduate-level questions posed by the maintainer on 2026-12-30, on KAM theory, the restricted three-body
problem and warp-drive energy conditions, with full solutions, numerical checks and sources.

**All ten are KNOWN RESULTS.** They are exercises on published theory, not open problems, and solving them is
not new research. The one place where this work goes beyond the literature is marked separately: theorem T01
in [`../papers/T01_alcubierre_energy_bound/`](../papers/T01_alcubierre_energy_bound/), which grew out of Q5 and
Q7 and is labelled **POTENTIALLY NEW, pending expert review**.

| # | topic | file | checks |
|---|---|---|---|
| Q1 | KAM tori, dimension counting, why Arnold diffusion needs 3 degrees of freedom | [Q01](Q01_KAM_tori_dimension.md) | E10 `Q1`: isoenergetic determinants (sympy) |
| Q2 | Nekhoroshev stability time for $\epsilon=10^{-3}$ | [Q02](Q02_Nekhoroshev_estimate.md) | E10 `Q2`: table of times and drift bounds |
| Q3 | Jacobi constant, zero-velocity surfaces, open and closed necks | [Q03](Q03_Jacobi_zero_velocity.md) | E10 `Q3`: connected components of the Hill region |
| Q4 | Monodromy eigenvalues, manifold tubes, heteroclinic ballistic capture | [Q04](Q04_manifolds_heteroclinic.md) | E10 `Q4`: Sun–Earth $L_1$ orbit; E06, E06b, E07 |
| Q5 | Alcubierre energy density; WEC and NEC violation | [Q05](Q05_Alcubierre_energy_density.md) | E09; E10 `Q5`: $3\rho+\operatorname{tr}S$ in the wall |
| Q6 | Quantum inequalities and the wall thickness | [Q06](Q06_quantum_inequality_wall.md) | E10 `Q6` |
| Q7 | Pfenning–Ford energy of a 100 m bubble | [Q07](Q07_Pfenning_Ford_energy.md) | E10 `Q7`; T01 |
| Q8 | Van Den Broeck's pocket metric | [Q08](Q08_Van_Den_Broeck_pocket.md) | E10 `Q8`; E11 `vdb_region_IV` |
| Q9 | Positive-energy shells (Bobrick–Martire) and the speed of light | [Q09](Q09_Bobrick_Martire_shell.md) | E10 `Q9`: ${}^{(3)}\!R=4m'/r^2$ |
| Q10 | Lentz gradient-shift solitons; horizons | [Q10](Q10_Lentz_solitons.md) | E10 `Q10`: four identities, $\int\rho=0$ |

Each file has the question exactly as posed, a short answer, a full solution, a verdict on the first answer
given in the project chat, and source IDs from [`../literature/sources.yaml`](../literature/sources.yaml).

**Errors found in the first answers:** [`ERRATA_FIRST_ANSWERS.md`](ERRATA_FIRST_ANSWERS.md) (ten entries,
E-01 to E-10; three are invalid reasoning or a false claim, in Q9 and Q10).

**To check the numbers yourself:** `python3 -I scripts/e10_problem_checks.py` (about 16 s) rewrites
`experiments/E10_problem_checks/`, and `./check.sh` compares every stored number against its expected value.

**Units.** Warp-metric formulas use $G=c=1$ unless a formula shows $G$ and $c$. Three-body quantities use the
JPL convention $C = 2\Omega - v^2$; Koon–Lo–Marsden–Ross and Wilczak–Zgliczyński add $\mu(1-\mu)$.
