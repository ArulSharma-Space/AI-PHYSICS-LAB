# How much negative energy does an Alcubierre warp bubble of *any* shape need? A sharp lower bound

**Draft for expert review, 2027-01-02.** AI-PHYSICS-LAB, theorem T01 (claims PHY-T01 to PHY-T06).

**Status.** The theorems in §2 are **PROVED** below with complete pen-and-paper proofs. Every algebraic step
and every number is also checked by `scripts/e11_warp_energy_bound.py` (see `VERIFICATION.md`).
**Novelty: POTENTIALLY NEW, pending expert review.** The special case of round (spherically symmetric) bubbles
is known; see §5 and `LITERATURE_SEARCH.md`. The mathematics is elementary: a standard capacity argument applied
slice by slice. What we think is new is the *shape-independent* statement and its exact constant.

---

## 1. Setting

Units $G=c=1$. The Alcubierre class consists of the metrics

$$ds^2=-dt^2+\bigl(dx-v(t)\,F(t,x,y,z)\,dt\bigr)^2+dy^2+dz^2 ,$$

with unit lapse, flat slices $t=\text{const}$, and shift $\beta=-vF\,\partial_x$ parallel to the motion. Fix one
slice and write $f(x,y,z)$ for the shape function in coordinates centred on the bubble. **$f$ need not be
spherically symmetric.**

**Fact (Alcubierre 1994; Pfenning–Ford 1997; checked for arbitrary $F$ by computer algebra in our E09, claim
PHY-C16).** The energy density measured by Eulerian observers is

$$\rho=-\frac{v^2}{32\pi}\left(f_y^2+f_z^2\right).$$

Only the gradient *across* the direction of motion appears; the derivative $f_x$ costs nothing. Hence the
Eulerian energy on the slice (Pfenning and Ford's "total energy") is

$$E[f]=\int_{\mathbb R^3}\rho\,d^3x=-\frac{v^2}{32\pi}\,\mathcal D[f],\qquad
\mathcal D[f]:=\int_{\mathbb R^3}\left(f_y^2+f_z^2\right)d^3x ,$$

the *transverse Dirichlet energy*. In SI units, $|E|/c^2$ in kilograms is $c^2/G = 1.3466\times10^{27}$ kg/m
times the geometric value, with $v$ measured in units of $c$.

**Admissible shape functions.** For $0<R_1<R_2$ let $B(R)$ be the open ball of radius $R$ about the origin and

$$\mathcal A(R_1,R_2)=\bigl\{f:\mathbb R^3\to\mathbb R\ \text{Lipschitz}:\ f=1 \text{ on } \overline{B(R_1)},\ f=0 \text{ outside } B(R_2)\bigr\},$$

and $\mathcal A^\infty=\mathcal A\cap C^\infty$. Physically: the passenger region (where $f=1$ and space-time is
flat and freely falling) contains the ball of radius $R_1$, and the warp field is confined to the ball of radius
$R_2$. Every smooth shape function with these properties is in $\mathcal A^\infty$.

**The key integral.**

$$J(R_1,R_2)=\int_{-R_1}^{R_1}\frac{dx}{\ln\dfrac{R_2^2-x^2}{R_1^2-x^2}} .$$

## 2. Results

**Theorem 1 (sharp bound for all shapes).** For every $f\in\mathcal A(R_1,R_2)$,

$$\mathcal D[f]>4\pi J(R_1,R_2),\qquad\text{equivalently}\qquad E[f]<-\frac{v^2}{8}\,J(R_1,R_2).$$

The constant is sharp: $\inf_{\mathcal A^\infty}\mathcal D=\inf_{\mathcal A}\mathcal D=4\pi J(R_1,R_2)$. The infimum is
not attained by any Lipschitz shape function. Near-optimal shapes have, on each slice $x=\text{const}$, the
two-dimensional logarithmic profile of Lemma 1.

**Theorem 2 (explicit bounds).** With $\Delta=R_2-R_1$ and $\delta=\Delta/R_1$,

$$\frac{4R_1^3}{3(R_2^2-R_1^2)}<J(R_1,R_2)<\frac23\,\frac{R_1R_2}{\Delta},$$

and the ratio of the two sides is $(1+\delta)(2+\delta)/2$. Consequently **every** Alcubierre-class bubble with
passenger ball $\overline{B(R_1)}$ and warp field inside $B(R_2)$ has

$$|E|>\frac{v^2}{6}\,\frac{R_1^3}{R_2^2-R_1^2}. \tag{$*$}$$

The best spherically symmetric shape, $f_{\rm cap}(r)=\frac{R_1R_2}{\Delta}\left(\frac1r-\frac1{R_2}\right)$ on
$[R_1,R_2]$, has $|E|=\frac{v^2}{12}\frac{R_1R_2}{\Delta}$ and is not optimal among all shapes.

**Corollary 3 (thin walls: the Pfenning–Ford energy cannot be beaten by reshaping).** If $\Delta\ll R_1$, then

$$|E|>\frac{v^2}{12}\,\frac{R_1^2}{\Delta}\left(1+\frac{\Delta}{2R_1}\right)^{-1}$$

for every shape. Pfenning and Ford's linear wall and the best round wall both exceed this bound only by the factor
$1+\tfrac32\delta+O(\delta^2)$. For $R_1=100$ m and the quantum-inequality wall $\Delta=10^2\ell_P$ (Q6, Q7), the
bound is $|E|/c^2>6.94\times10^{62}$ kg, and the three numbers agree to a relative $2.4\times10^{-35}$.

**Theorem 4 (general passenger and warp regions).** Let $K\subset\Omega\subset\mathbb R^3$ with $K$ compact and $\Omega$
open and bounded. Suppose that for $x$ in a measurable set $I$ there are $c(x)\in\mathbb R^2$ and $0<a(x)<b(x)$,
measurable in $x$, with

$$\overline{D}(c(x),a(x))\subseteq K_x,\qquad \Omega_x\subseteq D(c(x),b(x)),$$

where $K_x,\Omega_x$ are the slices $\{(y,z):(x,y,z)\in K\ (\text{resp. }\Omega)\}$ and $D(c,a)$ is the open disc in
the $(y,z)$-plane. Then every Lipschitz $f$ with $f=1$ on $K$ and $f=0$ outside $\Omega$ satisfies

$$\mathcal D[f]\ \ge\ 2\pi\int_I\frac{dx}{\ln\bigl(b(x)/a(x)\bigr)} .$$

**Example 5 (a flat passenger region).** For the cylinder $K=[-\tfrac h2,\tfrac h2]\times\overline D(0,a)$ and
$\Omega=(-\tfrac h2-c,\tfrac h2+c)\times D(0,b)$ with any $c>0$,

$$\inf\mathcal D=\frac{2\pi h}{\ln(b/a)},\qquad \inf|E|=\frac{v^2}{16}\,\frac{h}{\ln(b/a)}\approx\frac{v^2}{16}\,\frac{h\,a}{w}\quad(b=a+w,\ w\ll a).$$

Compared with a ball of radius $a$ and wall $w$, this is a factor $\approx 3h/(4a)$: a passenger region that is
flat along the direction of motion needs proportionally less energy. E11 confirms the factor (0.0075 for
$h/a=0.01$). This makes precise Bobrick and Martire's observation that flattening along the direction of motion
by a factor $\alpha$ divides the energy by $\alpha$.

**Corollary 6 (no positive lower bound without confinement).** For $R_2>\sqrt2\,R_1$,
$J(R_1,R_2)\le 2R_1/\ln\frac{R_2^2-R_1^2}{R_1^2}$, so $J\to0$ as $R_2\to\infty$ (asymptotically
$J\sim R_1/\ln(R_2/R_1)$). Hence

$$\inf\bigl\{|E[f]|:\ f \text{ Lipschitz, compact support},\ f=1 \text{ on } \overline{B(R_1)}\bigr\}=0 .$$

For spherically symmetric $f$ the same infimum is $\frac{v^2}{12}R_1$, attained by $\min(R_1/r,1)$ (Bobrick and
Martire 2021, Appendix A.3). The difference is that a ball has positive Newtonian capacity in three dimensions,
while a disc has zero logarithmic capacity relative to the whole plane. The gain is only logarithmic: beating the
round optimum by a factor $N$ needs a warp field reaching out to $R_2/R_1\approx e^{1.5N}$.

**Remark 7 (how close is the round optimum?).** A formal expansion gives
$J=\frac{2R_1}{3\delta}+\frac{2R_1}{3}-\frac{R_1\delta}{6}\ln\frac1\delta+O(R_1\delta)$, hence

$$\frac{|E_{\rm round\ optimum}|}{\inf|E|}=1+\frac{\delta^2}{4}\ln\frac1\delta+O(\delta^2).$$

E11 confirms this numerically: the left side minus 1, divided by $\frac{\delta^2}{4}\ln\frac1\delta$, is 1.065, 1.086 and
1.121 at $\delta=10^{-4},10^{-3},10^{-2}$, consistent with an $O(\delta^2)$ correction of about $0.15\,\delta^2$. We have not written out a rigorous error bound,
so Remark 7 is **EXPERIMENTALLY TESTED**, not proved. For thick walls the round optimum loses more:
$|E_{\rm round}|/\inf|E| = 1.07$ at $\delta=0.5$, 1.16 at $\delta=1$, 3.29 at $\delta=100$.

**Remark 8 (where the energy sits).** For thin transverse walls,
$2\pi/\ln(1+w/a)=2\pi a/w+\pi+O(w/a)$, so $\inf|E|\approx\frac{v^2}{16}\int a(x)/w(x)\,dx$. Only the
*transverse* wall thickness $w(x)$ of each slice matters. The front and back of the bubble cost nothing, as is
already visible in Alcubierre's density $\propto(y^2+z^2)/r_s^2$.

## 3. Proofs

**Lemma 1 (two-dimensional condenser).** Let $0<a<b$ and let $g:\mathbb R^2\to\mathbb R$ be Lipschitz with $g=1$ on
$\overline D(0,a)$ and $g=0$ outside $D(0,b)$. Then

$$\int_{\mathbb R^2}|\nabla g|^2\ \ge\ \frac{2\pi}{\ln(b/a)},$$

with equality if and only if $g=L_{a,b}(|\cdot|)$, where $L_{a,b}(\varrho)=1$ for $\varrho\le a$,
$\ln(b/\varrho)/\ln(b/a)$ for $a\le\varrho\le b$, and $0$ for $\varrho\ge b$.

*Proof.* Use polar coordinates $(\varrho,\varphi)$. For each $\varphi$, $\varrho\mapsto g(\varrho,\varphi)$ is Lipschitz on
$[a,b]$, with $g(a,\varphi)=1$ and $g(b,\varphi)=0$ by continuity. By the Cauchy–Schwarz inequality,

$$1=-\int_a^b\partial_\varrho g\,d\varrho\ \le\ \Bigl(\int_a^b(\partial_\varrho g)^2\varrho\,d\varrho\Bigr)^{1/2}\Bigl(\int_a^b\frac{d\varrho}{\varrho}\Bigr)^{1/2},$$

so $\int_a^b(\partial_\varrho g)^2\varrho\,d\varrho\ge1/\ln(b/a)$. Integrate over $\varphi\in[0,2\pi)$ and use
$|\nabla g|^2\ge(\partial_\varrho g)^2$. Equality forces $\partial_\varphi g=0$ almost everywhere in the annulus and
equality in Cauchy–Schwarz for almost every $\varphi$, that is, $\partial_\varrho g=-\lambda/\varrho$ with $\lambda$ fixed by
the boundary values to be $1/\ln(b/a)$. This gives $g=L_{a,b}$. Conversely, $L_{a,b}$ gives equality (checked
symbolically in E11). $\square$

**Lemma 2 (slicing).** For Lipschitz $f$ on $\mathbb R^3$,
$\mathcal D[f]=\int_{\mathbb R}\mathcal D_2[f(x,\cdot)]\,dx$ with $\mathcal D_2[g]=\int_{\mathbb R^2}|\nabla g|^2$.

*Proof.* By Rademacher's theorem $f$ is differentiable almost everywhere. By Fubini, for almost every $x$ the
slice $f(x,\cdot)$ is Lipschitz and its gradient is $(f_y,f_z)(x,\cdot)$ almost everywhere. Apply Tonelli. $\square$

**Proof of Theorem 1, lower bound.** For $|x|<R_1$ let $a(x)=\sqrt{R_1^2-x^2}$ and $b(x)=\sqrt{R_2^2-x^2}$. The disc
$\{x\}\times\overline D(0,a(x))$ lies in $\overline{B(R_1)}$, so $f(x,\cdot)=1$ there. A point with
$y^2+z^2\ge b(x)^2$ lies outside $B(R_2)$, so $f(x,\cdot)=0$ outside $D(0,b(x))$. By Lemma 1,

$$\mathcal D_2[f(x,\cdot)]\ \ge\ \frac{2\pi}{\ln(b(x)/a(x))}=\frac{4\pi}{\ln\frac{R_2^2-x^2}{R_1^2-x^2}} ,$$

and $\mathcal D_2\ge0$ for $|x|\ge R_1$. Integrating over $x$ (Lemma 2) gives $\mathcal D[f]\ge4\pi J$.

*Strict inequality and non-attainment.* Suppose $\mathcal D[f]=4\pi J$ for some $f\in\mathcal A$. The slice inequality
holds for every $x$ and the integrals agree, so equality holds for almost every $|x|<R_1$. By Lemma 1, for those $x$
the slice is $L_{a(x),b(x)}$, whose slope just outside $\varrho=a(x)$ has modulus $1/\bigl(a(x)\ln(b(x)/a(x))\bigr)$.
This tends to infinity as $|x|\to R_1$ (because $a\ln(b/a)\to0$ as $a\to0$), and there are such $x$ arbitrarily
close to $R_1$. That contradicts the Lipschitz property of $f$. So $\mathcal D[f]>4\pi J$ for every $f\in\mathcal A$. $\square$

**Lemma 3 (sharpness).** There are $f_\varepsilon\in\mathcal A^\infty(R_1,R_2)$ with $\mathcal D[f_\varepsilon]\to4\pi J$ as
$\varepsilon\to0$.

*Proof.* Let $\varepsilon_0=(R_2-R_1)/8$, $0<\varepsilon\le\varepsilon_0$, and $R_1'=R_1+\varepsilon$, $R_2'=R_2-\varepsilon$. For
$|x|\le R_1'+\varepsilon$ set

$$\alpha(x)=\max\Bigl\{\sqrt{(R_1'^2-x^2)_+}\,,\ \varepsilon\Bigr\},\qquad \beta(x)=\sqrt{R_2'^2-x^2},\qquad
\chi(x)=\min\Bigl\{1,\tfrac{R_1'+\varepsilon-|x|}{\varepsilon}\Bigr\},$$

and define $g_\varepsilon(x,y,z)=\chi(x)\,L_{\alpha(x),\beta(x)}\bigl(\sqrt{y^2+z^2}\bigr)$ for $|x|\le R_1'+\varepsilon$, and
$g_\varepsilon=0$ otherwise.

1. *Uniform gap.* $(R_2'^2-x^2)/(R_1'^2-x^2)$ increases with $x^2$, so $\sqrt{R_2'^2-x^2}/\sqrt{R_1'^2-x^2}\ge R_2'/R_1'$;
   and $\beta(x)/\varepsilon\ge\sqrt{(R_2-\varepsilon_0)^2-(R_1+2\varepsilon_0)^2}/\varepsilon_0\ge\sqrt{40}$. Hence
   $\beta/\alpha\ge q_0:=\min\{(R_2-\varepsilon_0)/(R_1+\varepsilon_0),\sqrt{40}\}>1$ for all $\varepsilon\le\varepsilon_0$.
2. *Lipschitz.* $\alpha$ equals the constant $\varepsilon$ near the points where the square root vanishes, and its
   slope is at most $R_1'/\varepsilon$ elsewhere, so $\alpha$ is Lipschitz; $\beta$ is smooth and bounded below by a
   positive constant; $\ln(\beta/\alpha)\ge\ln q_0>0$. Write
   $L_{\alpha(x),\beta(x)}(\varrho)=\min\{1,\max\{0,G(x,\max(\varrho,\varepsilon/2))\}\}$ with
   $G(x,s)=\ln(\beta(x)/s)/\ln(\beta(x)/\alpha(x))$. This is correct because $G\ge1$ exactly when $s\le\alpha(x)$ and
   $\varepsilon/2<\alpha(x)$. $G$ is Lipschitz on $\{s\ge\varepsilon/2\}$, and clamping and $\max$ are 1-Lipschitz, so
   $(x,\varrho)\mapsto L_{\alpha(x),\beta(x)}(\varrho)$ is Lipschitz. So is $\varrho=\sqrt{y^2+z^2}$, and $\chi$ is Lipschitz and
   vanishes at $|x|=R_1'+\varepsilon$; hence $g_\varepsilon$ is Lipschitz on $\mathbb R^3$.
3. *Constraints.* For $|x|\le R_1'$, $\chi=1$ and every point of $\overline{B(R_1')}$ has $\varrho\le\sqrt{R_1'^2-x^2}\le\alpha(x)$,
   so $g_\varepsilon=1$ on $\overline{B(R_1')}$. The support of $g_\varepsilon$ is in $\{\varrho\le\beta(x)\}\subset\overline{B(R_2')}$.
4. *Energy.* $\nabla_\perp g_\varepsilon=\chi\nabla_\perp L$, so by the equality case of Lemma 1,
   $\mathcal D[g_\varepsilon]=\int_{|x|\le R_1'+\varepsilon}\chi(x)^2\,\frac{2\pi}{\ln(\beta(x)/\alpha(x))}\,dx.$
5. *Smoothing.* Let $f_\varepsilon=g_\varepsilon*\phi_{\varepsilon/2}$ with a standard mollifier supported in $B(\varepsilon/2)$. Then
   $f_\varepsilon\in C^\infty$, $f_\varepsilon=1$ on $\overline{B(R_1+\varepsilon/2)}$ and $f_\varepsilon=0$ outside
   $\overline{B(R_2-\varepsilon/2)}$, so $f_\varepsilon\in\mathcal A^\infty$. Since $\partial_yf_\varepsilon=(\partial_yg_\varepsilon)*\phi_{\varepsilon/2}$
   and $\|h*\phi\|_2\le\|h\|_2\|\phi\|_1$ (Young), $\mathcal D[f_\varepsilon]\le\mathcal D[g_\varepsilon]$.
6. *Limit.* For fixed $|x|<R_1$: $\alpha(x)\to a(x)$, $\beta(x)\to b(x)$, and $\chi(x)=1$. The integrand in step 4 is at
   most $2\pi/\ln q_0$. The part $R_1\le|x|\le R_1+2\varepsilon$ contributes at most $8\pi\varepsilon/\ln q_0\to0$. By dominated
   convergence, $\mathcal D[g_\varepsilon]\to\int_{-R_1}^{R_1}\frac{2\pi\,dx}{\ln(b/a)}=4\pi J$.

With step 5 and the lower bound, $4\pi J<\mathcal D[f_\varepsilon]\le\mathcal D[g_\varepsilon]\to4\pi J$. $\square$

This completes Theorem 1: $4\pi J\le\inf_{\mathcal A}\mathcal D\le\inf_{\mathcal A^\infty}\mathcal D\le\lim\mathcal D[f_\varepsilon]=4\pi J$.

**Proof of Theorem 2.** Put $u(x)=(R_2^2-R_1^2)/(R_1^2-x^2)>0$, so the logarithm in $J$ is $\ln(1+u)$.

- *Lower bound.* $\ln(1+u)<u$ for $u>0$, so $1/\ln(1+u)>(R_1^2-x^2)/(R_2^2-R_1^2)$. Integrating,
  $J>\frac{1}{R_2^2-R_1^2}\int_{-R_1}^{R_1}(R_1^2-x^2)\,dx=\frac{4R_1^3}{3(R_2^2-R_1^2)}$.
- *Upper bound.* For spherically symmetric $f$, symmetry gives $\int f_x^2=\int f_y^2=\int f_z^2$, so
  $\mathcal D[f]=\frac23\int|\nabla f|^2=\frac{8\pi}{3}\int f'(r)^2r^2\,dr$. By Cauchy–Schwarz,
  $1=-\int_{R_1}^{R_2}f'\,dr\le\bigl(\int f'^2r^2dr\bigr)^{1/2}\bigl(\int_{R_1}^{R_2}r^{-2}dr\bigr)^{1/2}$, so
  $\int f'^2r^2dr\ge R_1R_2/\Delta$, with equality exactly for $f_{\rm cap}$ (E11 checks both symbolically). Since
  $f_{\rm cap}\in\mathcal A$, Theorem 1 gives $4\pi J<\mathcal D[f_{\rm cap}]=\frac{8\pi}{3}\frac{R_1R_2}{\Delta}$.
- *Ratio and $(*)$.* With $R_2=R_1(1+\delta)$, the ratio of the bounds simplifies to $(1+\delta)(2+\delta)/2$ (sympy in
  E11). $(*)$ is Theorem 1 with the lower bound for $J$, and $|E_{\rm cap}|=\frac{v^2}{32\pi}\cdot\frac{8\pi}{3}\frac{R_1R_2}{\Delta}$. $\square$

(The bound $J<\frac{4R_1^3}{3(R_2^2-R_1^2)}+R_1$, from $\ln(1+u)>2u/(2+u)$, is always weaker than the one above: the
difference is $R_1\Delta/(3(R_1+R_2))$.)

**Proof of Corollary 3.** Insert $R_2^2-R_1^2=\Delta(2R_1+\Delta)$ in $(*)$. The linear wall gives
$\int f'^2r^2dr=(R_1^2+R_1R_2+R_2^2)/(3\Delta)$ (this is Pfenning–Ford's $R^2/\Delta+\Delta/12$ with $R$ the mid-radius;
sympy in E11). Its ratio to $(*)$ is $(1+\delta+\delta^2/3)(1+\delta/2)=1+\frac32\delta+O(\delta^2)$, and the round optimum's
ratio is $(1+\delta)(2+\delta)/2=1+\frac32\delta+\frac12\delta^2$. The numbers are computed at 80-digit precision in E11. $\square$

**Proof of Theorem 4.** Repeat the lower-bound proof of Theorem 1 for $x\in I$, applying Lemma 1 to
$g(w)=f(x,c(x)+w)$ with radii $a(x),b(x)$. $\square$

**Proof of Example 5.** The lower bound is Theorem 4 with $I=[-h/2,h/2]$. For the upper bound take
$g_n(x,y,z)=\chi_n(x)\,L_{a+1/n,\,b-1/n}(\sqrt{y^2+z^2})$, where $\chi_n=1$ on $|x|\le h/2+1/n$ and falls linearly to
$0$ at $|x|=h/2+2/n<h/2+c$. Then $\mathcal D[g_n]\le(h+4/n)\cdot2\pi/\ln\frac{b-1/n}{a+1/n}\to2\pi h/\ln(b/a)$, and mollifying
with radius below $1/(2n)$ keeps the constraints and does not increase $\mathcal D$. $\square$

**Proof of Corollary 6.** For $|x|\le R_1$, $\frac{R_2^2-x^2}{R_1^2-x^2}\ge\frac{R_2^2-R_1^2}{R_1^2}$, which exceeds 1 when
$R_2>\sqrt2R_1$, so $J\le2R_1/\ln\frac{R_2^2-R_1^2}{R_1^2}$. Given any $\epsilon>0$, choose $R_2$ with
$\frac{v^2}{8}J(R_1,R_2)<\epsilon/2$; by Lemma 3 some $f\in\mathcal A^\infty(R_1,R_2)$ has $|E[f]|<\epsilon$. For spherically symmetric $f$ with compact support,
Cauchy–Schwarz on $[R_1,\infty)$ gives $\int f'^2r^2dr\ge R_1$, with the infimum attained by $\min(R_1/r,1)$
(which is Lipschitz but not compactly supported; cut-offs approach it). $\square$

## 4. Scope: what this does and does not say

- $E$ is the Eulerian energy integral on one slice, the quantity Pfenning and Ford, Lobo and Visser, and Bobrick and
  Martire estimate. It depends on the observers and the slicing. It is not the ADM mass, which is zero for all these
  metrics because the slices are exactly flat (Schuster, Santiago and Visser 2023, S-WP-17).
- Only the Alcubierre class is covered (shift parallel to the motion with magnitude $vf$). Natário's zero-expansion
  class behaves differently: Bolívar, Vasilev and Abellán (2026 preprint) find a sharp bound of order
  $v^2R^4/\Delta^3$ for a different functional. For a general shift on flat slices,
  $\int\rho=-\frac{1}{32\pi}\int|\nabla\times\beta|^2$ (Santiago–Schuster–Visser 2022), and the sharp version of our
  bound for that functional is open (candidate T-C in `reports/R04_CANDIDATE_THEOREMS.md`).
- The bound says nothing about the quantum-inequality limit on $\Delta$ (Q6), horizons, or the null energy condition.
  It is a floor on one energy integral, not a construction.
- Corollary 6 is a mathematical statement. The transverse size needed grows exponentially with the desired saving,
  so it has no practical use.

## 5. Relation to the literature (short version; full search in `LITERATURE_SEARCH.md`)

| statement | status before this note |
|---|---|
| $\rho=-\frac{v^2}{32\pi}(f_y^2+f_z^2)$; $E=-\frac{v^2}{12}\int f'^2r^2dr$ for radial $f$ | known: Alcubierre 1994; Pfenning–Ford 1997 Eqs. 8, 26 |
| $\lvert E\rvert\sim v^2R^2/\Delta$ for specific profiles | known: Pfenning–Ford 1997; Lobo–Visser 2004 |
| best radial profile $\min(r_0/r,1)$, about 3 times below Alcubierre's tanh profile | known: Bobrick–Martire 2021, App. A.3 (Euler–Lagrange; numerical comparison) |
| flattening along the motion by $\alpha_X$ divides $E$ by $\alpha_X$; the non-spherical optimum is "an infinitely thin shape" | known as a scaling argument and an unproved statement: Bobrick–Martire 2021, Sec. 4.2 and App. A.3 |
| sharp minimum for Natário's divergence-free class (Lobo–Visser functional) | known (preprint): Bolívar–Vasilev–Abellán 2026 |
| a lower bound valid for **all** Alcubierre shapes; the exact infimum $4\pi J$; Theorems 1, 2, 4; Corollaries 3, 6; Example 5 | **not found** in our search: POTENTIALLY NEW |

## 6. Questions for the reviewer

1. Is Theorem 1 (or the slice-capacity argument for warp energies) already in the literature, perhaps in a thesis,
   a textbook exercise, or the mathematical literature on anisotropic capacities?
2. Is the Eulerian energy on a slice the right quantity to bound, or would you rather see a bound on the negative
   part of $\rho$ for a family of observers?
3. Is the extension to the curl functional $\int|\nabla\times\beta|^2$ for general shifts (candidate T-C) worth doing?
