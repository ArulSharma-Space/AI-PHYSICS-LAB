# T01 literature search (done 2026-12-30 and 2027-01-02)

**Goal.** Before calling T01 "potentially new", find any published or preprint result that bounds the Eulerian
energy of Alcubierre-class warp drives from below for **all** shape functions (not only round ones), or that uses
a slice-wise capacity argument for warp energies.

**Result.** Nothing found that states Theorems 1, 2 or 4 or Corollary 6 of `PAPER.md`. The closest works are listed
below with what each does. A search can only show that we did not find something, so the label stays
**POTENTIALLY NEW** until a specialist confirms.

## Queries run (web search engine, 2027-01-02)

1. `Alcubierre warp drive optimal shape function minimum negative energy non-spherical`
2. `warp drive Eulerian energy lower bound capacity variational shape function arbitrary f(x,y,z)`
3. `"Alcubierre" "shape function" energy minimization "thin disk" OR "oblate" warp bubble negative energy reduction`
4. `"warp drive" energy "logarithmic" profile transverse "Dirichlet" minimum Alcubierre non-radial proof`
5. `shape optimization Alcubierre warp bubble negative energy 2024 2025 2026 arXiv minimum energy shape` (extended search)
6. `Alcubierre warp drive total negative energy lower bound all shape functions "Pfenning" sharp optimal profile theorem`

Earlier searches on 2026-12-30, for the gap scan in `reports/R04_CANDIDATE_THEOREMS.md`, found the
Bolívar–Vasilev–Abellán, Abellán et al., Celmaster–Rubin and Santiago–Schuster–Visser papers below. Their exact
query strings were not recorded, so they are not listed here.

## Papers opened and what they contain

| source | what we read | relevant content | overlap with T01 |
|---|---|---|---|
| Pfenning & Ford 1997, gr-qc/9702026 (S-WP-02) | ar5iv HTML, Eqs. 4–5, 8, 23, 25–31 | energy density (Eq. 8), $E=-\frac{v^2}{12}\int f'^2r^2dr$ (Eq. 26), linear wall (Eq. 28), quantum-inequality wall $\Delta\lesssim10^2v\ell_P$ (Eq. 23), $6.2\times10^{65}$ g (Eq. 29) | specific round profiles only; no bound over shapes |
| Bobrick & Martire 2021, arXiv 2102.06824 (S-WP-07) | PDF, Secs. 1, 2.1, 3.1, 4.2, 4.3, 5.2, 5.3, App. A.3 | $E=-\frac{v^2}{16}\int dx\int\varrho\,d\varrho\,(\partial_\varrho f)^2$ for axisymmetric $f$; flattening along $x$ by $\alpha_X$ gives $E\to E/\alpha_X$ (scaling argument, Sec. 4.2); best round profile $\min(r_0/r,1)$ from the Euler–Lagrange equation, about 3 times below the tanh profile (App. A.3); "the energy is optimized by an infinitely thin shape" (App. A.3, stated without proof) | **closest work.** Has the radial optimum (our Theorem 2's $f_{\rm cap}$ with $R_2=\infty$) and the flattening scaling. Has no lower bound for non-round shapes, no slice-wise logarithmic optimum, and no exact infimum |
| Bolívar, Vasilev & Abellán 2026, arXiv 2609.36211 (S-WP-24) | PDF, full text | sharp minimum of the Lobo–Visser functional for **divergence-free** (Natário) shifts, $\sim v^2R^4/(4\Delta^3)$; minimiser tends to $\frac32x^2-x^3$; Stokes-flow analogy. The Alcubierre metric appears only via the Lobo–Visser estimate $\sim v^2R^2/\Delta$. No capacity argument | same *kind* of result for a different class and functional; does not cover the Alcubierre class |
| Lobo & Visser 2004, gr-qc/0406083 (S-WP-05) | abstract page | energy-condition violations; linearised warp drive; net negative energy a significant fraction of the ship's mass | estimates for specific constructions, no bound over shapes |
| Santiago, Schuster & Visser 2022, arXiv 2105.03079 (S-WP-09) | PDF, Secs. 4, 7 | $\int\rho=-\frac{1}{32\pi}\int|\nabla\times\beta|^2$ for the Natário class (Eq. 7.17); $\int\rho=0$ for gradient shifts (Eq. 7.14); NEC violation theorem | identity we use in §4 and Q10; no shape optimisation |
| Jusufi & Lobo 2026, arXiv 2609.05554 | PDF | "quantum-gravity-inspired" Alcubierre geometries; minimum of $|E|$ only within a one-parameter profile family (their Sec. IV.C, in their words "within this one-scale family") | no bound over shapes |
| dos Santos Pereira 2025, PhD thesis, arXiv 2508.20348 | first 100,000 characters | review of energy requirements (Van Den Broeck, Pfenning–Ford, Bobrick–Martire) | no lower bound or optimal shape in the part read; the last 20,000 characters were not read |
| Van Den Broeck 1999 (S-WP-03) | published version | pocket metric; region IV uses the Pfenning–Ford wall | not about shapes |
| Celmaster & Rubin 2025, arXiv 2511.18251 (S-WP-25) | HTML | negative Eulerian energy in Lentz's soliton; total energy diverges | not about shapes |

Also seen in the results but not opened, because the titles and snippets were off-topic: Bobrick–Martire's
companion papers, "Warp drive basics" (arXiv 2103.05610), "The Alcubierre Warp Drive: On the Matter of Matter"
(arXiv 1202.5708), anisotropic-matter papers by Abellán, Bolívar and Vasilev (arXiv 2302.13826, 2305.03736;
opened 2026-12-30, no shape optimisation), f(R)-gravity warp papers, and two non-refereed ResearchGate
"comprehensive guides".

## What a specialist could still know about

- A thesis or lecture note that does the slice-wise capacity argument as an exercise.
- The mathematical literature on *anisotropic* (directional) Dirichlet energies and capacities: the functional
  $\int(f_y^2+f_z^2)$ is a degenerate anisotropic capacity, and results on such capacities may exist without any
  warp-drive context. This is the most likely place for prior art, and we did not search it systematically.

## Verdict

**POTENTIALLY NEW** for the warp-drive statement (Theorems 1, 2, 4; Corollaries 3, 6; Example 5). **KNOWN** for the
radial optimum (Bobrick–Martire 2021) and the ingredients (Lemma 1 is the textbook capacity of an annulus).
