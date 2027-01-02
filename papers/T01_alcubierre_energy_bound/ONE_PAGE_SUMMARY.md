# T01 in five minutes: no shape of Alcubierre bubble beats the Pfenning–Ford energy

**Label: PROVED here; POTENTIALLY NEW, pending expert review.** AI-PHYSICS-LAB, 2 January 2027.
Full proofs: [`PAPER.md`](PAPER.md). Literature search: [`LITERATURE_SEARCH.md`](LITERATURE_SEARCH.md).
Checks: [`VERIFICATION.md`](VERIFICATION.md) (`python3 -I scripts/e11_warp_energy_bound.py`, under 5 s).

**The question.** For the Alcubierre warp metric, Pfenning and Ford (1997) estimated the negative energy for one
particular round bubble: $|E|\approx\frac{v^2}{12}\frac{R^2}{\Delta}$ (units $G=c=1$), about $10^{62}$ kg for a
100 m bubble with a Planck-scale wall. Bobrick and Martire (2021) found the best *round* profile and argued that
flattened bubbles do better. Can a cleverly shaped, non-round bubble need much less?

**The answer.** The Eulerian energy is $E=-\frac{v^2}{32\pi}\int(f_y^2+f_z^2)\,d^3x$: only the gradient of the shape
function *across* the direction of motion costs energy. Cutting space into slices $x=\text{const}$ turns the
problem into a two-dimensional condenser in each slice, whose minimum energy is logarithmic. This gives:

> **Theorem 1.** If the passenger region contains the ball of radius $R_1$ and the warp field vanishes outside the
> concentric ball of radius $R_2$, then for **every** shape function
> $$|E|>\frac{v^2}{8}\,J,\qquad J=\int_{-R_1}^{R_1}\frac{dx}{\ln\frac{R_2^2-x^2}{R_1^2-x^2}},$$
> and this constant is sharp (approached, never reached, by shapes that are logarithmic in each slice).
>
> **Theorem 2.** $\frac{4R_1^3}{3(R_2^2-R_1^2)}<J<\frac23\frac{R_1R_2}{R_2-R_1}$, so every shape has
> $|E|>\frac{v^2}{6}\frac{R_1^3}{R_2^2-R_1^2}$.

**What it means physically.**

1. **Thin walls ($\Delta=R_2-R_1\ll R_1$):** the bound is $\frac{v^2}{12}\frac{R_1^2}{\Delta}(1+O(\Delta/R_1))$, which is
   Pfenning and Ford's number. For $R_1=100$ m and $\Delta=10^2$ Planck lengths, every shape needs more than
   $6.9\times10^{62}$ kg, and the round optimum is within a relative $\frac{\delta^2}{4}\ln\frac1\delta$ of the true
   minimum ($\delta=\Delta/R_1$; checked numerically, not yet proved). **Reshaping cannot help.** The same holds for the
   Alcubierre wall of Van Den Broeck's pocket metric ($6.25\times10^{29}$ kg, which we reproduce).
2. **Flat passenger regions do help, exactly in proportion** (Theorem 4, Example 5): a disc-shaped region of
   thickness $h$ along the motion needs $\approx\frac{3h}{4a}$ of the energy of a ball of the same radius $a$. This
   proves the flattening effect that Bobrick and Martire found by a scaling argument.
3. **Without a bound on the warp region, the infimum is zero** (Corollary 6), but only logarithmically:
   $|E|_{\min}\approx\frac{v^2}{8}\frac{R_1}{\ln(R_2/R_1)}$. Beating the best round bubble by a factor $N$ needs a warp
   field about $e^{1.5N}$ times wider than the ship. The reason is that a disc has zero logarithmic capacity in the
   plane, while a ball has positive capacity in space.

**What is known and what is not.** Known: the energy formula (Alcubierre 1994, Pfenning–Ford 1997), estimates for
specific profiles (Pfenning–Ford 1997, Lobo–Visser 2004), the best round profile and the flattening scaling
(Bobrick–Martire 2021, Sec. 4.2 and App. A.3), and a sharp bound for the *different* Natário class
(Bolívar–Vasilev–Abellán 2026, preprint). Not found in 6 recorded web searches and 9 papers opened: any bound valid for all
non-round Alcubierre shapes, or the exact minimum. The proof is elementary (Cauchy–Schwarz, slicing, mollifying),
so the interest is the shape-independent physical conclusion, not the technique.

**Limits.** $E$ is the Eulerian energy on one time slice (the quantity in all the papers above), not the ADM mass,
which is zero for these metrics. Only the Alcubierre class (shift along the motion) is covered. Nothing here
changes the quantum-inequality or horizon problems.

**What we would like from a reviewer** (about 20 minutes): is Theorem 1 already known somewhere, and is the proof
of Lemma 3 in `PAPER.md` §3 (the smoothing construction) airtight?
