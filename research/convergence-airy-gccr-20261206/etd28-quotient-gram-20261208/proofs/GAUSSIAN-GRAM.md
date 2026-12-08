# ETD28 local Gram audit and Gaussian control

Date: 2026-12-08. Source base: ETD27 at
`09a6e00cb4e0a00bf80f17fb86662e703b468a88`.
Status: PROVED-DRAFT, with ordinary floating-point diagnostics, no Lean or
interval certificate. This is a separately assigned same-team audit and
derivation, not an outside model review or a Wilson Gibbs experiment.

## A. Audit of the inherited local reduction

ETD27 R2/R3 are valid with their written hypotheses: every original plaquette
contains at most one integrated private link; every marked face contains
exactly one; the source has no private-link dependence; and the category sign is measurable in the
retained exterior and labels. Conditional independence is an exact property
of this conditional density, not an independence claim about the exterior.
An internal source requires rederiving the conditional Haar integral, means
and covariance before reusing the displayed F0, R or cumulant formulas;
merely including it in the integral does not preserve those formulas.

For retained variables `z` and `s=s(z)`, the general conditional cumulant
formula is

\[
\kappa(s,S_X,S_Y)
=\kappa(s,\mathbb E[S_X\mid z],\mathbb E[S_Y\mid z])
 +\operatorname{Cov}(s,\operatorname{Cov}(S_X,S_Y\mid z)).
\]

The second term is zero for the stated checkerboard geometry. Since
`E[S_i|z]=4|P_i| A(L_i)-R_i`, the two negative signs cancel in the remaining
mixed cumulant. A source that couples private variables requires restoring
the conditional covariance term and the changed conditional means.

For `H=beta(v1+v2)+lambda(v3+...+v6)`, `h=|H|`,
`L=2 beta+4 lambda`, and `A=I2/I1`, monotonicity and `h<=L` imply
`R=4A(L)-A(h) Hhat·sum_B v >=0`. The inherited
`R<=min(8,8D)` proof is sound, including the analytic continuation at `h=0`.
No correction of ETD27 R2/R3 is required by this audit.

## B. Gaussian action survives vanishing local responses

### B1. Fixed-star tangent limit

Fix bounded `x_j` in R^3 and a bounded interval `0<=t<=T`. For sufficiently
large beta, put

\[
v_j(\beta)=\left(\sqrt{1-|x_j|^2/\beta},x_j/\sqrt\beta\right),
\quad \lambda=t\beta,
\quad \alpha=(1,1,t,t,t,t),\quad C=2+4t,
\quad m_t=C^{-1}\sum_j\alpha_jx_j.
\]

For this deterministic family of admissible unit quaternions,

\[
\begin{aligned}
\psi_\beta(t)&=V_t+O(\beta^{-1}),\\
V_t&=\frac12\sum_j\alpha_j|x_j-m_t|^2
 =\frac1{2C}\sum_{i<j}\alpha_i\alpha_j|x_i-x_j|^2,\\
\beta R_\beta(t)&=\frac12\sum_{j=3}^6|x_j-m_t|^2+O(\beta^{-1}),\\
\beta D_\beta&=\frac12\sum_{i<j}|x_i-x_j|^2+O(\beta^{-1}).
\end{aligned}
\]

Constants are uniform for the stated bounded set of tangent vectors and t.
No probability or typicality under the full Wilson measure is claimed.

**Proof.** Taylor expansion of the square root gives

\[
H=\left(\beta C-\frac12\sum_j\alpha_j|x_j|^2+O(\beta^{-1}),
\sqrt\beta\sum_j\alpha_jx_j\right),
\quad h=\beta C-V_t+O(\beta^{-1}).
\]

The modified Bessel expansion yields
`log F0(h)=h-(3/2)log h+(1/2)log(2/pi)+O(1/h)` and
`A(h)=1-3/(2h)+O(h^-2)`. Subtract at `L=beta C` and `h` to
obtain the first formula. Expanding the exact response formula, or
differentiating the uniform parameter expansion with its derivative
remainder retained, gives the second formula because
`dV_t/dt=(1/2)sum_B|x_j-m_t|^2`. Pairwise expansion proves the third.
The Bessel formulas used here are the fixed-order, positive-real-argument
case of [DLMF 10.40.1](https://dlmf.nist.gov/10.40#E1), actually opened in
this session; derivative recurrences were checked in
[DLMF 10.29](https://dlmf.nist.gov/10.29).

Therefore `D,R ->0` does not imply `exp(-psi)->1`. A beta-long coupling
interpolation can accumulate an order-one action even when every pointwise
response is order `1/beta`.

### B2. Shared-anchor, entirely Abelian hybrid obstruction

Fix `c>0`, beta greater than c^2, and let

\[
n=(1,0,0,0),\qquad
q_\pm=(\sqrt{1-c^2/\beta},\pm c/\sqrt\beta,0,0).
\]

At the isotropic endpoint, take two stars

\[
(n,n,q_+,q_+,q_+,q_+),\qquad
(n,n,q_-,q_-,q_-,q_-).
\]

They share the two longitudinal staple anchors and lie in the same U(1)
subgroup of SU(2). Thus this example does not rely on arbitrary independent
whole-star gauge frames or non-Abelian commutators.

For either original star,

\[
\psi\to\frac{2c^2}{3},\qquad
\beta R\to\frac{2c^2}{9},\qquad \beta D\to4c^2.
\]

Swap exactly two of the transverse staples between the two copies. Each
hybrid has two q-plus and two q-minus transverse staples, and

\[
\psi_{\rm hyb}\to2c^2,\qquad
\frac{f_{\rm hyb,1}f_{\rm hyb,2}}{f_1f_2}
=\exp[-2(\psi_{\rm hyb}-\psi)]
\longrightarrow e^{-8c^2/3},\qquad f=e^{-\psi}.
\]

For an orbit-minimum split that permits this swap, the original state's
conditional activation probability is at least
`1-exp[-2(psi_hyb-psi)]`; its limit is at least `1-e^(-8c^2/3)`.
A third replica left unchanged gives the same comparison for a three-copy
factor split. Fixed large c makes this lower bound close to one, although
the original Gram defects and responses vanish as beta tends to infinity.

Exact finite-beta formulas, with `a=sqrt(1-c^2/beta)`, are

\[
h_{\rm orig}=\beta\sqrt{20+16a},\qquad
h_{\rm hyb}=\beta(2+4a),\qquad L=6\beta.
\]

They prove the claimed limit directly, without differentiating an
asymptotic remainder. All these staple assignments are admissible frozen
six-face star data. This is not a frequency statement under the interacting
four-dimensional Wilson law and not a global lower bound on its exchange
connectivity.

**Failure ticket.** UV-small `D` or `R`, even with a common anchor, cannot
by itself justify a vanishing positive hybrid activity. The surviving
Gaussian interaction must be retained or paid. A purely local positive
estimate of this sort also holds in an Abelian control and therefore does
not distinguish the desired non-Abelian infrared mechanism.

## C. An exact weighted chordal reference (root construction, independently audited)

Let arbitrary nonnegative face coefficients be `gamma_j`, with
`L=sum gamma_j>0`, `H=sum gamma_j v_j`, `h=|H|`, `delta=L-h`, and

\[
Q=\frac{L^2-h^2}{2L}
 =\frac1L\sum_{i<j}\gamma_i\gamma_j(1-v_i\cdot v_j).
\]

For `h>0`, the exact normalized Haar action obeys

\[
Q-\frac32\log(L/h)\le\psi
\le Q+\frac{\delta^2}{2L}.
\]

If `h>=L/2`, this yields

\[
\boxed{-\frac{4Q}{L}\le\psi-Q\le\frac{8Q^2}{9L}.}
\]

The `L=0` case is defined by continuity. The first inequality with logarithm
is not asserted at `h=0`; the second displayed two-sided residual bound is
used only on `h>=L/2`.

**Proof.** Recurrences in DLMF 10.29 imply
`A'=1-A^2-3A/t`. The comparison function `y=1-3/(2t)` has
`f(t,y)-y'=3/(4t^2)>0`, where `f(t,z)=1-z^2-3z/t`.
For `t<=3/2`, `y<=0<=A`; a scalar first-contact argument then gives
`A(t)>=1-3/(2t)` for every positive t. Also `A<=1`.
Since `psi=int_h^L A(t)dt` and
`delta=Q+delta^2/(2L)`, the first display follows (with a deliberately
weaker lower bound after discarding the nonnegative quadratic term).
For `h>=L/2`, `Q>=3delta/4` and `log(L/h)<=2delta/L`.
Substitution gives the boxed bound.

Thus `exp(-Q)` is a gauge-invariant chordal reference that retains the
order-one tangent Gaussian action of B. It is not a normalized independent
replacement of the actual Wilson law. Its error is pointwise small when
Q is bounded and L is large, but a product over many stars sums the errors.
An extensive sum, the probability of `h<L/2`, and its source-relative and
signed costs remain to be controlled before any physical-scale use.

## Actual event/review ledger

- **Local-reduction audit**: read ETD27 R2/R3, derive conditional cumulant
  remainder, check the written hypotheses; valid under contract. This is
  review, **zero ETD cycles**.
- **GAUSSIAN-HYBRID event**: candidate pointwise-UV-smallness argument fails
  to control a beta-long interpolation/hybrid action. Retrieved primary
  DLMF large-argument formula and recurrences; derived B1 and the explicit
  common-U(1), shared-anchor B2 counterexample. This is **one linked
  obstacle/retrieval/reattack return**, not several cycles for its lemmas.
- **Chordal reference**: parent/root proposed C in response to B. Independently
  audited every comparison constant, and retrieved the primary recurrence.
  This file's audit does **not** independently add a cycle to the root's
  construction record.
- Numerical reruns, file writing, source reopens, and publication add **zero**.
  This note alone does not meet the inherited twenty-cycle quota.

## D. Finite response replacement on a strong coupling subwindow

The action bound in C cannot be differentiated as an inequality. A separate
derivative argument is needed to replace the actual signed response by the
chordal response, while retaining its measure and covariance terms.

Return to `gamma=(beta,beta,lambda,lambda,lambda,lambda)`. For `lambda>0`
and `h>=L/2`, define `Q_lambda=partial_lambda Q`. Then

\[
Q=\frac12\min_{x\in\mathbb R^4}\sum_j\gamma_j|v_j-x|^2,
\qquad
Q_\lambda=\frac12\sum_{j=3}^6|v_j-H/L|^2\ge0,
\qquad Q_\lambda\le Q/\lambda.
\]

The minimizer is `H/L`; this is an exact weighted chordal identity and not
a tangent approximation. The last bound keeps only the four nonnegative
transverse terms in the minimized sum.

### D1. Bessel derivative barrier

For every `t>0`,

\[
0\le A'(t)\le\frac{3}{2t^2}.
\]

Nonnegativity is the variance identity for the S^3 exponential tilt.
Differentiate the Riccati equation from DLMF 10.29, and set
`P(t)=t^2 A'(t)`. It satisfies

\[
P'=-(2A+1/t)P+3A.
\]

The small-argument limit `A(t)=t/4+O(t^3)` gives `P(t)->0` at zero.
At a first upward crossing of `P=3/2`, the right side would be
`-3/(2t)<0`, a contradiction. The required small-argument formula was
retrieved from [DLMF 10.30.1](https://dlmf.nist.gov/10.30#E1), and the
recurrences were reopened before this derivative reattack.

### D2. Uniform finite error and its explicit strong-window scale

For `lambda>0` and `h>=L/2`,

\[
\boxed{
-\frac{6Q}{L\lambda}-\frac{32Q^2}{9L^2}
\le R-Q_\lambda
\le \frac{16Q}{L^2}+\frac{8Q^2}{3L\lambda}.}
\]

Consequently for fixed `t0>0` and `t0 beta<=lambda<=beta`,

\[
\boxed{
-\frac1{\beta^2}\left(\frac{3Q}{t_0}+\frac89Q^2\right)
\le R-Q_\lambda
\le\frac1{\beta^2}\left(4Q+\frac{4Q^2}{3t_0}\right).}
\]

These statements are deterministic at every admissible frozen exterior;
they do not import any probability from the isotropic endpoint.

**Proof.** Put `r=h/L`, `d=1-r`, `w=4-Hhat·sum_B v>=0`.
Direct algebra gives

\[
Q_\lambda=r w+2d^2,\qquad
R-Q_\lambda=(d-[1-A(h)])w+4[A(L)-A(h)]-2d^2.
\]

Use `w<=Q/(lambda r)<=2Q/lambda`, `d<=4Q/(3L)`,
`1-A(h)<=3/(2h)<=3/L`, and

\[
0\le A(L)-A(h)\le\frac32(1/h-1/L).
\]

For the lower bound discard the two nonnegative terms `d w` and
`4[A(L)-A(h)]`. For the upper bound discard `-[1-A(h)]w-2d^2`.
The respective remaining terms yield the first boxed formula.
Finally `L>=2 beta` and `lambda>=t0 beta` give the second.

### D3. The weak defect layer cannot be silently included

Take `v1=v2=n` and all four transverse staples `-n`. At `lambda=0`,

\[
Q=0,\qquad Q_\lambda=8,\qquad R=8A(2\beta),
\qquad R-Q_\lambda\sim-6/\beta.
\]

Therefore no bound of order `(Q+Q^2)/beta^2` can hold at that endpoint.
At `lambda=c/beta` with fixed positive c, `Q=8c/beta+O(beta^-3)`
while the same leading residual `-6/beta` survives. This explicitly
excludes uniform extension to a weak reference coupling of order
`1/beta`, even for a fully commuting frozen-star control. Its frequency
under a changing defect law has not been estimated.

The next quantitative task is the actual signed response generated by
`Q_lambda`, plus a source-relative control of the low-alignment set and
the weak defect layer. A bounded-Q single-star response error does not
by itself control the sum over a refining physical band.

**Additional event count.** RESPONSE-REFERENCE is one further linked
obstacle/retrieval/reattack return: the action inequality cannot be
differentiated; the recurrence/zero-argument source provides a derivative
barrier; D1/D2 give the new response estimate; D3 records its sharp scope
obstruction. Do not count D1, D2, D3, its checks, or this note's independent
review separately. This note now contributes two new linked returns in
total, still fewer than the inherited quota.

## Executed diagnostics

`check_gram_control.py` completed with `ALL CHECKS PASS` and saved its
structured output in `gram_control_results.json`. It checks 20,000 random
continuous stars against the inherited Gram and new action inequalities;
10,833 satisfy `h>=L/2` and also pass the exact finite response bounds.
It checks 500 bounded tangent configurations, twelve shared-anchor
Abelian scale points, and eight weak-layer scale points. At beta 200,000
the largest tangent action and rescaled-response discrepancies were
`9.35685e-6` and `1.92068e-5`.

An initial asymptotic-limit-only assertion requested error below `0.001`
for `beta*(R-Q_lambda)` at beta 10,000 in the weak-layer example; its
known first finite-beta correction is about `0.0033`, so it failed. The
diagnostic was extended to beta 100,000 and then met that tolerance
(`-5.99967250` versus limit `-6`). No finite theorem inequality failed,
and no tolerance for a finite theorem inequality was weakened.
