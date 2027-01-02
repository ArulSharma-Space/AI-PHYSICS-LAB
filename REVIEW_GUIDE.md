# How to review this lab

Everything here is meant to be checked by others: people, other AI tools, and specialists in orbital
mechanics or general relativity. Corrections are welcome and are credited.

## Start here (about an hour)

1. Read the results table in `README.md` (section 1). Each row points to a claim in `claims/claims.yaml`,
   where every claim has a status label, its evidence files and its history.
2. Run the checks:
   ```bash
   pip install -r requirements.txt
   ./check.sh          # 21 unit tests, then re-checks the stored numbers behind the claims (67 checks)
   ```
3. Pick one claim and try to break it: re-derive it, re-run its experiment (the exact command is in
   `experiments/<name>/command.txt`), or compare it with the cited source in `literature/sources.yaml`.

## Claims most worth an expert's time

| claim | what to check | where |
|---|---|---|
| **PHY-T01..T05** | **the one POTENTIALLY NEW result: is the shape-independent warp-energy bound already known, and is the proof (especially the smoothing construction, Lemma 3) airtight?** | [`papers/T01_alcubierre_energy_bound/`](papers/T01_alcubierre_energy_bound/) (start with `ONE_PAGE_SUMMARY.md`) |
| PHY-X07..X11 | errors found in the first answers to questions Q1-Q10; are the corrections right? | `problems/ERRATA_FIRST_ANSWERS.md`, `problems/Q09`, `problems/Q10` |
| PHY-C10 | the 9:2 NRHO (Gateway orbit class) and why its perilune depends on the CR3BP units | `reports/R01_ITN_REPRODUCTION.md` §5 |
| PHY-C09, PHY-X05 | comparing near-Moon halo orbits at the apolune instead of the perilune | R01 §4 |
| PHY-C11 | Conley's transit criterion on 2000 random states | R01 §6, E07 |
| PHY-C13, PHY-X06 | the Sun-Jupiter heteroclinic orbit and the cut-counting convention | R01 §7, E06, E06b |
| PHY-C16, PHY-C17 | the Alcubierre energy density for any shift profile | `proofs/alcubierre_energy.md`, E09 |
| PHY-C07, PHY-C22 | the two former weak points, both settled on 2 Jan 2027 (near-Moon stability: E12, E14; the Sun-Earth L2 stall: E15) | R05 |
| PHY-C30 | why the Sun-Earth L2 continuation stalled: nearly parallel periodicity equations at the fast near-Earth crossing | R05 §4, E15 |
| PHY-C23..C25 | near-Moon stability from the far crossing; JPL's listed values differ by up to 2.4e-4 (a possible data issue, worth checking with JPL's own method) | E12 |

## How to report a correction

Open a GitHub issue with the **Correction** template. Give the claim ID, what is wrong, and your
evidence (a calculation, code, or a reference). A confirmed mistake is never deleted. It is recorded in
`claims/claims.yaml` with the label INCORRECT and the fix, and the reviewer is credited in
`contribution_log/`.

## Notes for AI tools reviewing this repository

- The status labels have strict meanings, defined at the top of `claims/claims.yaml`. The only claims
  labelled POTENTIALLY NEW are PHY-T01..T05 (theorem T01); everything else is reproduction or known.
- Check numbers in the prose against `experiments/*/summary.json`. `scripts/verify_results.py` does this
  automatically for the main claims.
- Literature grades in `literature/sources.yaml`: OPENED (read through an automated fetch-and-summary
  tool), LOCATED (bibliographic record only) and UNVERIFIED. A citation graded LOCATED has not been
  checked against the paper's text.
- Energies for Sun-Jupiter follow Koon-Lo-Marsden-Ross: C_theirs = C_ours + μ(1 - μ).
