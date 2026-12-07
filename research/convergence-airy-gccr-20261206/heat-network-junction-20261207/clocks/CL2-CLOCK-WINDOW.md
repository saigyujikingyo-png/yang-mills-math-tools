# CL2 — explicit microscopic clock window with local exceptions

Date: 2026-12-07; same law, normalization and frozen baseline as CL1.
Status: PROVED-DRAFT conditional on inherited ETD11/ETD17 inputs.

## Trigger and source return

CL1 does not allow replacing its fixed `1-R(s)` by a constant at `s=c/beta`. That denominator is exponentially small at the antipode. After recording CL2, read Yu--Zhao, arXiv:1807.05708, equations (1.6), (1.8), (1.9), Theorem 3.1 and proof. Their Laplacian is Delta and surface measure is unnormalized; convert time by `t/2` and measure by `Vol(S3)=2pi^2`. Also inspected Nowak--Sjogren--Szarek, arXiv:1802.09385, Theorem 1, to check the antipodal prefactor rather than use an off-cut-locus Gaussian approximation.

## CL2.1 — an explicit cut-locus inequality

Put `C_t=sqrt(pi/2) exp(t/2) t^(-3/2)`. The exact unit-S3 heat kernel is

`H_t(theta)=C_t/sin(theta) sum_{k in Z}(theta+2pi k) exp[-(theta+2pi k)^2/(2t)]`.

At the removable endpoints,

`H_t(0)=C_t[1+2 sum_{k>=1}(1-4pi^2 k^2/t) exp(-2pi^2 k^2/t)]`,

`H_t(pi)=2 C_t sum_{k>=0}[(2k+1)^2 pi^2/t-1] exp[-(2k+1)^2 pi^2/(2t)]`.

For `0<t<=1`, every nonzero summand in the first correction is negative, and every summand in the second series is positive. Hence

`H_t(0)<=C_t`,

`H_t(pi)>=2 C_t (pi^2/t-1) exp[-pi^2/(2t)]`.

Radial monotonicity means the ratio `H_t(theta)/H_t(pi-theta)` decreases on `[0,pi/2]`. Therefore

`R(t)=[H_t(0)-H_t(pi)]/[H_t(0)+H_t(pi)]`.

Since `H_t(pi)<=H_t(0)`,

`1-R(t) >= H_t(pi)/H_t(0) >= 2 exp[-pi^2/(2t)]`.  (CL2a)

The stronger factor `(pi^2/t-1)` could be retained. The displayed weaker bound is enough and has an explicit constant.

## CL2.2 — actual O(1/beta) upper envelope

Take `s_beta=4pi^2/beta` and `beta>=4pi^2`. With `delta=5/6`, CL1 and CL2a give

`u_beta(delta,s_beta)<=exp(-5 beta/24)`,

`P(T_p>=4pi^2/beta for all p in S) <= q_beta^|S|`,

`q_beta=min(1,[exp(C_beta)+1]exp(-5 beta/24))`.  (CL2b)

The source/geometry conditions remain exactly those of CL1. Under `beta=(b+o(1))log(1/a)`, the connected-support bound gives

`P(max oversized-clock component>=64) <= P_faces 80^63 q_beta^64 -> 0`,

because `64*(5b/24)-4>0` (approximately `0.95348`).

Combine this with the inherited ETD17 all-source small-clock bound

`P(any T_p<1/(16beta))<=P_faces 4(17beta)^3 exp(-20beta)->0`.

Thus, in this admitted original joint law, outside components of fewer than 64 plaquettes, all auxiliary face clocks lie in

`1/(16beta) <= T_p <= 4pi^2/beta`

with probability tending to one. Exceptional components have physical diameter `O(a)`. This is not a sharp concentration theorem for `beta T`; constants are deliberately loose. It supplies a microscopic bad-clock support ledger and rules out obtaining a physical long-time heat prefix merely by exposing single-face clocks. It leaves legal collective clock combination and actual 4D network integration open.

One may not delete all oversized-clock components for free: there may be many such components, and their integration changes the unnormalized class scalar. The bound alone is not a polymer-activity or partition-ratio estimate. Nor can one divide it by an arbitrarily tiny class partition and call the result a classwise theorem.

## Diagnostics

The accompanying script compares the spectral and Poisson formulas at 100-digit precision, including both endpoints, checks CL2a on a grid, and verifies the exact exponent arithmetic. These are numerical diagnostics, not interval certificates. The proof uses convergent series with signed tails, not the floating grid.
