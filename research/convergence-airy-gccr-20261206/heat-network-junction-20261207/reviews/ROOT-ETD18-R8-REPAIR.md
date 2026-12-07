# ETD18 R8: primary-density correction, with the posterior theorem retained

Reviewer: /root. Date: 2026-12-07. Concurrent manuscript pinned at
941d4fdaa2409a04aa2c63e6762659d6db912440, integrated through
346b015. This is an additive scoped review and repair, **zero new ETD
cycles**. The original manuscript and its author provenance are preserved.
The author's external checker ZIP was not available here and was not
replayed.

## 1. Primary formula actually checked

I reopened Matsumoto–Yor, *Exponential functionals of Brownian motion, I*,
[arXiv:math/0511517](https://arxiv.org/pdf/math/0511517), printed page 316,
equations (2.9)–(2.11). Equation (2.9) has the prefactor

\[
\frac{r}{\sqrt{2\pi^3t}},
\]

not r/sqrt(2 pi^3 t^3). Therefore the stated operation of dropping the
Gaussian in xi and bounding |sin| by one proves

\[
0\le\theta(r,t)
\le\frac{\exp[-r+\pi^2/(2t)]}{\sqrt{2\pi^3t}}.
\tag{R8-corrected-density}
\]

Indeed r integral exp(-r cosh xi) sinh xi dxi=exp(-r).
The first displayed density inequality in ETD18 R8 is unsupported by
that operation and is false in its stated generality.

This is not just a stylistic prefactor issue: equation (2.11) gives
sqrt(2 pi t^3) theta(r,t) -> K_0(r). The original density upper bound
would imply K_0(1)<=exp(-1)/pi. But

\[
K_0(1)=\int_0^\infty e^{-\cosh x}dx
>\int_0^1 e^{-2}dx=e^{-2}>e^{-1}/\pi,
\]

using cosh(1)<2 and pi>e. Hence the original all-t bound cannot be used
as a separate lemma.

## 2. The same posterior tail follows by retaining its exponential tilt

The actual posterior density in ETD18 R8 is correctly normalized:

\[
\frac2\beta e^{-\beta w}H_t(g)e^{-t/2}\theta(\beta,t),
\qquad w=\operatorname{Re}g.
\]

Keep the factor exp(-t/2). Using the corrected density and
H_t(g)<=H_T(I) for t>=T gives

\[
\begin{aligned}
\Pr(T_p\ge T\mid g)
&\le
\frac{2H_T(I)e^{\pi^2/(2T)}}{\beta\sqrt{2\pi^3}}\,
e^{-\beta(1+w)}
\int_T^\infty t^{-1/2}e^{-t/2}dt\\
&\le
\frac{4H_T(I)e^{\pi^2/(2T)}e^{-T/2}}
     {\beta\sqrt{2\pi^3T}}\,
e^{-\beta(1+w)}.
\end{aligned}
\tag{R8-repaired-tail}
\]

The second line uses t^(-1/2)<=T^(-1/2) followed by exact integration
of exp(-t/2). Dropping the additional exp(-T/2)<=1 recovers **precisely
the posterior bound printed in ETD18 R8**.

Thus the false intermediate density bound must be replaced, but the
claimed posterior tail and its downstream constants need not be weakened.

## 3. Consequences that survive, with their original scopes

For fixed T>0, w>=-1 gives C(T)/beta, uniformly in all original links
and labels. Conditional clock independence therefore yields the
specified-set product bound under every fixed clock-independent
nonnegative source. The microscopic fixed-T component consequence
remains valid; its k(a) is of order log(1/a)/log beta.

At T=8/beta, the elementary all-spin bound
H_T(I)<=16 max(1,T^(-3/2)) and beta>=1 imply a prefactor at most
32 beta. On corrected trace w>=3/4 one recovers

\[
\Pr(T_p\ge8/\beta\mid g)
\le32\beta\exp[-(7/4-\pi^2/16)\beta].
\]

The inherited ETD11 bad-face tail then gives exactly the printed
joint bound and components smaller than 200 at the stipulated tuning.
This last annealed strengthening still has ETD11's restricted
untilted coordinate-H and geometry scope; it is not source-uniform.

CL1–CL2 in our packet are an independent parity/antipodal derivation.
Their fixed component sizes 50/64 and upper time 4 pi^2/beta remain
valid on their stated law. The corrected incoming R8 provides a
sharper upper-time constant 8/beta with a larger component threshold
200, and also a fixed-T result with wider source scope. These are
compatible estimates, not separate physical-time mixing theorems.

## Verdict

- Density inequality as originally stated: **REFUTED / CORRECTED**.
- Posterior tail and stated component consequences:
  **PASS AFTER THE EXPLICIT REPAIR ABOVE**, within their inherited scopes.
- Actual heat-collision denominator, source-weighted coarse channel,
  physical P1/P2/P3: **OPEN**.

No source density sampling, production Monte Carlo or external Fable
review is claimed. This review does not certify the author's unseen code.
