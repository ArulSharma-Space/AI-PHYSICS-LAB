# Review packet T01: a shape-independent lower bound on Alcubierre warp-bubble energy

**Label: PROVED here; POTENTIALLY NEW, pending expert review.**

| file | what it is | time to read |
|---|---|---|
| [`ONE_PAGE_SUMMARY.md`](ONE_PAGE_SUMMARY.md) | the result, what it means, what is known | 5 minutes |
| [`PAPER.md`](PAPER.md) | definitions, all statements, full proofs, scope, questions for the reviewer | 30 minutes |
| [`LITERATURE_SEARCH.md`](LITERATURE_SEARCH.md) | queries, papers opened, what each contains, verdict | 10 minutes |
| [`VERIFICATION.md`](VERIFICATION.md) | which computer check covers which proof step, with results | 5 minutes |

Code: [`../../scripts/e11_warp_energy_bound.py`](../../scripts/e11_warp_energy_bound.py). Outputs:
[`../../experiments/E11_warp_energy_bound/`](../../experiments/E11_warp_energy_bound/). Claims PHY-T01 to PHY-T06 in
[`../../claims/claims.yaml`](../../claims/claims.yaml).

**How it arose.** While writing worked solutions to question Q7 (Pfenning–Ford energy) we asked whether the
estimate depends on the round shape of the bubble. It does not, up to a factor $1+O(\Delta/R)$, and this packet
proves that.

**To report an error or prior work:** open an issue in this repository with the "Correction" template, or write
to the maintainer. Confirmed corrections are credited in `contribution_log/`.
