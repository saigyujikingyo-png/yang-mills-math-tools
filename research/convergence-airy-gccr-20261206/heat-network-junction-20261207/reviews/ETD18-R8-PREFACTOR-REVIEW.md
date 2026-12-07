# ETD18 R8 Hartman–Watson prefactor correction: scoped review

Date: 2026-12-07. Reviewer: `heat_holonomy_round` (internal agent review).
Cycle count: **0**. No new source retrieval, no repository edits, and no additional physical claim.

## Decision

**The proposed correction is mathematically valid.** The original displayed bound on the Hartman–Watson density has an incorrect power of time. Correcting that bound and retaining the already present posterior factor `exp(-t/2)` recovers the original posterior tail bound, with an additional favorable factor `exp(-T/2)`. Therefore every subsequent R8 estimate that uses that posterior tail bound retains its stated constants and its original source/geometry hypotheses.

The inspected original is `research/convergence-airy-gccr-20261206/ETD18-CORRELATED-HEAT-TOPOLOGY.md`, R8, as received in the ETD18 integration. This review checks the supplied primary Eq. (2.9) and its propagation; it does not claim a fresh retrieval of Matsumoto–Yor or a re-review of the inherited ETD11 probability estimate.

## 1. Correct density bound

Starting from the supplied Eq. (2.9), for `r,t>0`,

\[
\theta(r,t)=\frac{r e^{\pi^2/(2t)}}{\sqrt{2\pi^3t}}
\int_0^\infty e^{-\xi^2/(2t)}e^{-r\cosh\xi}
\sinh\xi\sin(\pi\xi/t)\,d\xi .
\]

Taking the absolute value, using `|sin|<=1`, and dropping the Gaussian factor gives

\[
0\le\theta(r,t)\le
\frac{e^{-r+\pi^2/(2t)}}{\sqrt{2\pi^3t}},
\qquad
r\int_0^\infty e^{-r\cosh\xi}\sinh\xi\,d\xi=e^{-r}.
\tag{1}
\]

The denominator in (1) is proportional to `sqrt(t)`, not `t^(3/2)`.

## 2. The original density bound is false, not merely unproved

The same primary integral proves, by dominated convergence and integration by parts,

\[
\lim_{t\to\infty}t^{3/2}\theta(r,t)
=\frac{K_0(r)}{\sqrt{2\pi}},
\quad K_0(r)=\int_0^\infty e^{-r\cosh\xi}\,d\xi .
\]

For dominated convergence one may use `t |sin(pi xi/t)| <= pi xi`; the resulting integrand is integrable. Integration by parts gives
`r int xi exp(-r cosh xi) sinh xi dxi = K_0(r)`.

Consequently the ratio of the true density to the originally claimed upper bound has large-time limit `pi exp(r) K_0(r)`. At `r=1`,

\[
K_0(1)>\int_0^1e^{-\cosh1}\,d\xi>e^{-2},
\qquad \pi e K_0(1)>\pi/e>1.
\]

Thus the old inequality fails for sufficiently large time. The corrected proof must replace that displayed inequality, rather than preserve it as an alternative estimate.

## 3. Posterior tail and unchanged constants

Keep the exact posterior density stated in R8:

\[
p_\beta(t\mid g)=\frac2\beta e^{-\beta w}
H_t(g)e^{-t/2}\theta(\beta,t),\qquad w=\operatorname{Re}g.
\]

For `t>=T`, use `H_t(g)<=H_T(I)` and
`exp(pi^2/(2t))<=exp(pi^2/(2T))`. Equation (1) then yields

\[
\Pr(T_p\ge T\mid g)
\le\frac{2H_T(I)e^{\pi^2/(2T)}}{\beta\sqrt{2\pi^3}}
e^{-\beta(1+w)}
\int_T^\infty t^{-1/2}e^{-t/2}\,dt.
\]

Since

\[
\int_T^\infty t^{-1/2}e^{-t/2}\,dt
\le 2T^{-1/2}e^{-T/2},
\]

we obtain the stronger valid bound

\[
\boxed{\Pr(T_p\ge T\mid g)\le
\frac{4H_T(I)e^{\pi^2/(2T)}}{\beta\sqrt{2\pi^3T}}
e^{-\beta(1+w)}e^{-T/2}.}
\tag{2}
\]

Discarding `exp(-T/2)<=1` gives exactly the original R8 posterior tail bound. **Under the corrected density bound, the factor `exp(-t/2)` must not be discarded before integration.**

In particular:

- At fixed `T>0`, `w>=-1` still gives the same `C(T)/beta` uniform bound. Clock-independent nonnegative sources on links and labels do not change the conditional posterior or the stated conditional independence, so the fixed-face-set product bound retains its source scope.
- At `T=8/beta`, `w>=3/4`, the stated diagonal heat bound still implies the original deliberately loose coefficient `32 beta` and exponent `7/4-pi^2/16`. Equation (2) also supplies the optional improvement `exp(-4/beta)`.
- The long-component counting and size-200 consequence are unchanged **conditional on the inherited ETD11 law, geometry and joint-error estimate**. This review does not extend the latter claim to arbitrary endpoint sources; only the fixed-positive-`T` estimate has the stated broader source scope.

## Required edit scope

Replace the erroneous `t^(-3/2)` density display and the sentence integrating that power by (1) and the exponentially weighted tail integration above. The posterior tail formula and downstream numerical constants may remain unchanged. No other mandatory mathematical correction was found within this narrowly checked prefactor-propagation scope.
