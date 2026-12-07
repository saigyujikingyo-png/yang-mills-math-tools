# SB2 — Bounded conditional scalar bridge with an explicit source guard

**PROVED-DRAFT + EXACT-FINITE-CERTIFICATE at the displayed conditional stars.** Trigger: SB1 gives an exact ratio but exponential variance before transporting/erasing private fluctuations. Read Bennett (1976), *Efficient Estimation of Free Energy Differences from Monte Carlo Data*, §IIa–IIb, equations (6)–(11), including the common-overlap integral and the explicit need for adequate overlap. We use the bounded bridge identity and prove the source-aware private-integration version below. No sampling efficiency theorem is imported without its independence and overlap assumptions.

## Conditional bridge theorem

Let `w_s(y,u)>0`, s=0,1, be the TWO ORIGINAL common-space weights, including the same actual source (possibly depending on u), all marks, label priors, Jacobians, and scalar terms. Set

\[
 f_s(y)=\int w_s(y,u)\,du,\quad Z_s=\int f_s(y)\,dy,
 \quad L(y)=f_1(y)/f_0(y),\quad r=Z_1/Z_0.
\]

All integration is exact or covered by explicit positive bounds. For any configuration-independent c>0 define

\[
 A_c=\mathbb E_{p_0^Y}\frac{L}{c+L},\qquad
 B_c=\mathbb E_{p_1^Y}\frac{c}{c+L}.
\]

Then

\[
 \boxed{r=cA_c/B_c.}
\]

Proof: both unnormalized numerators are the same integral `integral f0 f1/(c f0+f1)`, with the latter additionally multiplied by c. If positive certified bounds are `a_-<=A_c<=a_+` and `b_-<=B_c<=b_+`, then

\[
 c a_-/b_+\le r\le c a_+/b_-.
\]

All functions inside these expectations lie in [0,1]. This removes the raw exponential range, not the need to determine their expectations under the original endpoint laws. In particular tiny A and B remain a genuine cost.

The original work `w1/w0` obeys

\[
 \mathbb E_0[w_1/w_0\mid Y]=L(Y),\qquad
 \mathbb E_0L^2/r^2-1=\chi^2(p_1^Y\Vert p_0^Y).
\]

Conditional Jensen shows the coarse second moment is no larger than the raw one. This statement keeps the scalar r; small chi-square divergence does not determine r. Multiplying w1 by any positive constant changes r and L but leaves normalized endpoint laws unchanged.

At c=r the two acceptance means are equal to `h/2`, where

\[
 h=\int\frac{2p_0^Yp_1^Y}{p_0^Y+p_1^Y},\qquad
 \operatorname{Aff}(p_0^Y,p_1^Y)^2\le h\le
 \operatorname{Aff}(p_0^Y,p_1^Y).
\]

The upper inequality is pointwise harmonic/geometric mean comparison; the lower follows by Cauchy–Schwarz after inserting `(p0+p1)/2`. The c=r identity is an analysis tool, not an algorithm allowed to assume the unknown r. Any positive c is valid for the interval bracket.

## Exact actual-star acceptance integral

In the literal frozen six-face Wilson star, change one face sign only. Then `w0=e^{6 beta x}`, `w1=e^{4 beta x}`. This local mark need not be a global cocycle; it is an actual conditional-integral calibration. At c=1 the common bridge numerator is

\[
 N_\beta=\int\frac{e^{5\beta x}}{2\cosh(\beta x)}\,dH(x)
 =Z_4(4\beta)-Z_4(2\beta)+\tfrac12.
\]

Use the even Haar law and the exact identity `cosh(5z)/cosh(z)=2cosh(4z)-2cosh(2z)+1`. Thus `A=N/Z4(6 beta)` and `B=N/Z4(4 beta)`. All quantities have rational Bessel-tail enclosures. At beta=1, `A≈.18531021`, `B≈.77649659`, and the bracket returns `r≈.2386490955` with interval width below `10^-35`.

## Adversarial source control

An ordinary positive gauge-invariant source need not be invariant under a center cochain. In SB1's full six-face flip take `W=1+epsilon w_p`, `0<epsilon<1`, for one of the incident plaquettes; after freezing its exterior, `W=1+epsilon x`. Keeping this SAME source at both endpoints yields

\[
 r_W=\frac{Z_4(6\beta)-\epsilon Z_4'(6\beta)}
            {Z_4(6\beta)+\epsilon Z_4'(6\beta)}\ne1.
\]

Under `u -> -u`, the source becomes `1-epsilon x`, so dropping that change would falsely return 1. Its beta→infinity limit is `(1-epsilon)/(1+epsilon)`. Source covariance/invariance is an additional hypothesis, distinct from gauge invariance.

`sb_checks.py` verifies four actual-star brackets and source ratios with exact rational tails; 128 rational finite-fiber systems check arbitrary scalar multipliers and conditional Jensen. The next obstacle is the remaining actual outer-law overlap and source/sampling cost. SB3 obtains higher-moment winding certificates from the actual correlated Haar law instead of a fitted or independent background.
