# Independent scoped review of ETD17 R3–R5 and R10

Date: 2026-12-07. Reviewer: `tensor_relative_round`, separate from the ETD17 author. Repository read at HEAD `aa1ab7f2ee49fe6f4ecc0a6d21b187b2bb4f745b`; the manuscript records its construction baseline `cd345b45b030d20de2c8f64762bc9dc0a29a729c`.

**SCOPED PASS. No blocking mathematical error found in R3–R5 or R10 under their stated finite-dimensional/free-root hypotheses. This review counts as zero new ETD cycles.** A specific Gaussian-to-regularized-proxy conversion must remain explicit in later uses of R4. The proof review does not certify the actual distributional hypotheses needed for a Wilson class comparison.

Read target: `research/convergence-airy-gccr-20261206/ETD17-BINGHAM-HEAT-CLOCK.md`. Its read-file SHA-256 is recorded in the accompanying `REVIEW-MANIFEST.txt`.

No ETD17 author archive or original check script was inspected or replayed. Counts of exact/numerical checks in that manuscript remain the author's execution report. This reviewer independently recomputed the algebra and inequalities below; no new numerical test, external Fable session, Lean replay, or interacting Wilson simulation is claimed. This review does not cover R6–R9's heat-clock theorems.

## 1. Parameter and probability conventions

ETD17 writes

\[
\mathcal B(A)=\int_{S^3}e^{q^TAq}\,dq
=e^{\lambda_0}B(r),\qquad
\lambda_0\ge\lambda_1\ge\lambda_2\ge\lambda_3,
\quad r_i=\lambda_0-\lambda_i.
\]

All `lambda` and `r` already include the physical coupling beta when this is a Wilson tensor exponent. The TR notation instead uses the eigenvalues `kappa_0<=...<=kappa_3` of `K(M)` in `G_beta(M)=int exp(-beta q^T K(M)q)dq`. The translation is

\[
A=-\beta K(M),\qquad \lambda_0=-\beta\kappa_0,
\qquad r_i=\beta(\kappa_i-\kappa_0)
\]

up to ordering of the three positive gaps. The two manuscripts therefore use the same angular integral and probability-Haar normalization. An ordinary determinant-positive rotation of the tensor is free under this integral; a reflection or determinant sign cannot silently be discarded.

## 2. R3: gap means and the regularized logarithmic comparison

### Conditional mean

Under the Bingham law, condition on all squared coordinates except `q0^2,qi^2`. The remaining total `t=q0^2+qi^2` lies in `[0,1]`. The unnormalized conditional density of `y=qi^2/t` is the arcsine beta density multiplied by `exp(-r_i t y)`. The other gaps have become constants. Thus with `x=r_i t/2`,

\[
\mathbb E[y\mid\text{others}]=\frac{1-a(x)}2,
\qquad a(x)=I_1(x)/I_0(x).
\]

The continuous value handles `t=0` or `r_i=0`; no division by zero is required.

### Riccati comparison and constant

The Bessel Riccati equation is `a'=1-a^2-a/x`. With `y0=x/(x+2)`, direct subtraction gives

\[
\left[1-y_0^2-y_0/x\right]-y_0'
=\frac{3x}{(x+2)^2}\ge0.
\]

The singular initial endpoint can be justified without a heuristic ODE crossing argument: `h=a-y0` obeys

\[
h'+(a+y_0+x^{-1})h=\frac{3x}{(x+2)^2},
\]

and multiplication by `x exp(int_0^x(a+y0))`, whose boundary product with h vanishes at zero, gives `h>=0`. Hence

\[
\mathbb E[q_i^2\mid\text{others}]
\le\frac{2t}{r_i t+4}\le\frac2{r_i+4}.
\]

Differentiating the finite positive integral is legitimate and gives
`-partial_i log B=E(q_i^2)`. Integrating this derivative coordinate by coordinate proves the manuscript's coefficient `2` in

\[
\left|\log\mathcal B(A)-\log\mathcal B(A')
 -(\lambda_0-\lambda_0')\right|
\le2\sum_{i=1}^3\left|\log\frac{r_i+4}{r_i'+4}\right|.
\]

The intermediate gap vectors need not stay ordered: B is symmetric in the three gap coordinates and the derivative estimate holds throughout their nonnegative orthant. Degeneracy is allowed. This is a valid distinct pointwise tool; it is not an estimate of how the two sector tensor distributions match.

## 3. R4: all-gap entropy envelope and high-gap error

### All-gap envelope

The projected Haar density `pi^-2(1-|x|^2)^(-1/2)` on the unit ball is correct. The lower rectangular box satisfies both `|x|^2<=1/2` and `sum r_i x_i^2<=1/2`, giving

\[
B(r)\ge\frac{8e^{-1/2}}{6^{3/2}\pi^2}
\prod_i(1+r_i)^{-1/2}>\frac1{50}P(r).
\]

For the upper estimate, the four sets `q_j^2>=1/4` cover the sphere, so overcounting is harmless. Each chart density is at most `2/pi^2`. The inequalities

\[
\int_{-1}^1e^{-rx^2}dx\le\frac3{\sqrt{1+r}},\qquad
\sqrt{1+r}\,e^{-r/4}\le2
\]

give `54 P/pi^2` for the zero-gap chart and at most `108 P/pi^2` for each other chart if the deliberately loose factor 3 is also used in the zero coefficient coordinate. Their sum is exactly `378 P/pi^2<42P`. Thus the factors `1/50` and `42` are valid, including r=0 and arbitrary anisotropy.

For each actual class, positivity then yields `Z_m/Zbar_m in [1/50,42]`. The ratio of these intervals costs `log(2100)`, not twice that value. The manuscript correctly retains `Z_m^0`, its normalized reference law and the outer weights.

### High-gap calculation

On the chart `q0^2>=1/4`, the Gaussian second moment is at most `3/(2R)` and the omitted Gaussian tail outside squared radius `3/4` is at most `2/R`. The density correction bound `((1-s)^(-1/2)-1)<=4s` therefore gives a relative chart error at most `8/R`.

For another chart, division by the complete Gaussian normalizer gives

\[
\frac4{\sqrt\pi}\sqrt{r_j}\,e^{-r_j/4}
\le\frac{16}{R},\qquad r_j\ge R,
\]

as follows by maximizing `r^(3/2)exp(-r/4)` at r=6. Adding three such contributions gives `56/R`; replacing it by `64/R` is safe. For `R>=128`, `|log(B/B_G)|<=128/R` follows from `|B/B_G-1|<=1/2` and the elementary logarithm bound. All constants and inequality directions check.

### Required conversion when using the regularized proxy

The high-gap estimate is relative to

\[
B_G=\pi^{-1/2}\prod_i r_i^{-1/2},
\]

whereas `Zbar` uses `P=prod_i(1+r_i)^(-1/2)`. Precisely,

\[
\frac{B_G}{P}=\pi^{-1/2}
\prod_i\sqrt{1+r_i^{-1}}.
\]

Therefore the useful all-gap-proxy version on `r_i>=R` is

\[
\left|\log\frac{B}{P}+\frac12\log\pi
 -\frac12\sum_i\log(1+r_i^{-1})\right|
\le128/R.
\]

In particular the high-gap limit of `B/P` is `1/sqrt(pi)`, not 1. The statement in R4 does not explicitly claim otherwise, but its closing instruction to use regularized P everywhere must keep this conversion. A common known factor may cancel between classes only after it is handled consistently; exceptions must still be weighted by the actual proxy mass. This is a future-use guard, not a blocking error in the displayed theorem.

## 4. R5: proper Klein-four averaging

For `beta>=0` and `s_i>=0`, the four diagonal sign matrices with product +1 lie in SO(3). Their left action preserves Haar. Writing `x_i=beta s_i O_ii`, their exact average is

\[
\frac14\sum_{\sigma_1\sigma_2\sigma_3=1}
e^{-\sum_i\sigma_i x_i}
=\prod_i\cosh x_i-\prod_i\sinh x_i.
\]

Changing s3 to -s3 reverses only the product of sinh factors. Thus `G+=C-D`, `G-=C+D`, with `C>0`. No assumption on the sign of D is needed. Since `|O_ii|<=1`,

\[
|D|\le C\prod_i\tanh(\beta s_i).
\]

Both claimed inequalities follow, including the factor 2 in the logarithm:

\[
\left|\log\frac{G_+}{G_-}\right|
\le2\operatorname{artanh}\!\left(\prod_i\tanh(\beta s_i)\right)
\le2\beta\min_i s_i.
\]

Any zero singular value gives exact equality. This is a finite orientation-sign control and can be combined with R3/R4, but does not bound all changes of gap shape. In particular, matrix full rank and a simple quaternion maximum are different conditions.

## 5. R10: Schur response and the weighted outer comparison

Let `A` have a simple top eigenvalue with gap gamma; `e=||E||op<gamma/2`. In the splitting `span(v) + v^perp`, the lower block of `A±E` is below `lambda0-gamma+e`, while its top eigenvalue is at least `lambda0-e`. The separation is therefore at least `gamma-2e>0`.

The top eigenvector must have a nonzero v component; otherwise its eigenvalue would lie in the lower block's spectrum. The Schur complement gives

\[
\lambda_\pm-(\lambda_0\pm e_0)
=b^T(\lambda_\pm I-A_\perp\mp E_\perp)^{-1}b
\in\left[0,\frac{\|b\|^2}{\gamma-2e}\right].
\]

The difference of two numbers in this same interval is bounded by its width, so the manuscript correctly uses **one** `||b||^2/(gamma-2e)`, not twice that amount.

Weyl gives each perturbed gap at least `gamma-2e`. Each ordered eigenvalue moves by at most e from its unperturbed value, so corresponding gaps between the plus and minus matrices differ by at most `4e`. Inserting into R3 contributes `2 * 3 * 4e/(gamma-2e+4)`, exactly the claimed `24e/(gamma-2e+4)`. This proves the finite inequality and its stated `e=o(sqrt(gamma))` consequence when `e0=0`.

### Coupling and physical-scale guards

The parameters are exponent parameters: if `A=-beta K(M)` and `E=-beta K(delta M)`, e already contains beta. For a common gap of order beta, the sufficient condition `e=o(sqrt(gamma))` demands an actual tensor difference of order `o(beta^-1/2)` in the corresponding quadratic-form norm. It is not automatic from a fixed small physical tensor difference.

For a coupling Gamma of the correct normalized reference laws,

\[
\mathbb E_{\Gamma_1}e^d\ge A_{\rm mass,0}/A_{\rm mass,1},
\quad
\mathbb E_{\Gamma_0}e^d\ge A_{\rm mass,1}/A_{\rm mass,0},
\]

since the density ratios are the actual `G_m/A_mass,m`. Taking logarithms gives the manuscript's displayed bounds with the correct directions. The original reference class scalar remains separate. A small unweighted expected perturbation does not replace these weighted exponential moments. A fixed endpoint or non-invariant orientation source does not supply a free common Haar root.

## 6. Comparison with the independent TR1–TR3 packet

Both workstreams were constructed from baseline cd345b45 and should retain their separate provenance. ETD17 R3–R5/R10 contain useful tools not subsumed by the TR packet. Their overlap is the same exact Bingham root integral, not an independent proof of a physical gate.

| Topic | ETD17 return | TR return / useful join |
|---|---|---|
| Uniform all-gap envelope | `P/50 <= B <= 42P`, relative uncertainty `log 2100` | TR1 proves `(4/(3 pi e))P <= B <= (4/e)P`, improving uncertainty to `log(3 pi)` |
| Regular high-gap regime | Explicit `64/R` relative Gaussian error | TR2 keeps the first correction `tr(A^-1)/4` and gives finite anisotropic `O(R^-2)` plus exponential remainders; exact filters at R=64 and R=256 |
| Near-degeneracy | R3/R4 remain valid without a simple maximum | TR2 shows a **full-rank** allowed tensor with a double quaternion minimum produces a `sqrt(beta)` relative enhancement at equal classical minimum |
| Orientation sign | Proper Klein-four average with `2 beta min s_i` bound | Complementary to TR gap shape control; no competing determinant-sign shortcut is needed |
| Strong common tensor | R10 controls transverse perturbations through a Schur denominator | Complementary: use R10 where the true coupled exponents satisfy its simple-gap and projected-mean guards; use TR/R3/R4 on failed-guard strata |
| Exceptional outer mass | R4 requests actual proxy-weighted exceptions; R10 retains G-tilted coupling | TR3 supplies a finite two-stratum mass inequality and a rare-wall reference countercontrol showing why unweighted rarity is insufficient |

The TR full-rank wall example is `Mwall=diag(-1,-1/2,1/2)` versus `Mreg=diag(-1/2,-1/2,0)`. Both have minimum K-eigenvalue -1, but their gap triples are `(0,1,3)` and `(1,1,2)` before multiplying by beta. Thus their correction ratio grows as `sqrt(2 pi beta/3)`. These are admissible fixed Wilson conditional tensor values, not proven typical backgrounds or global twist-sector representatives. The associated two-atom probability control is explicitly artificial.

TR1–TR3 were read as the reviewer's own independently prepared work, not counted here as additional retrieval/reattack cycles. Their source mechanisms were actually read from Kent–Ganeiber–Mardia arXiv:1310.8110, Sei–Kume arXiv:1304.7973, and Schillings–Sprungk–Wacker arXiv:1901.03958. This does not upgrade ETD17's separately stated abstract/index-only source scopes; its reviewed inequalities above have self-contained proofs.

## 7. Disposition and main-route preservation

The finite Bingham subclaims can be recorded as **SCOPED REVIEWED** with the source, endpoint and actual-probability restrictions above. Actual G-tilted tensor matching, proxy-class balance, exceptional occupation and physical uniformity remain OPEN. This review neither validates nor rejects R6–R9, which require their separate heat-clock review.

Preserve ETD17's primary route **P1-POSITIVE-HEAT-NETWORK**. The tighter TR envelopes and wall control are supporting tools for relative scalar accounting; they do not replace the positive heat-network construction or prove the four-dimensional shared-face integration step. All-source physical contraction, spectral coverage, spatial-volume extension and continuum matching remain unpaid.
