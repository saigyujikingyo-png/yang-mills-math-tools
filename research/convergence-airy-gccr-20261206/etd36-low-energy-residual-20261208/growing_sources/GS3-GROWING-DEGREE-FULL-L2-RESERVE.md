# GS3 — A complete conditional reserve with explicit growing-degree loss

Status: **PROVED-DRAFT**. This controls all L2 test functions of the actual
source-tilted two-link law, not the original physical transfer operator.

Under exactly GS2's law, arbitrary polynomial amplitude and normalization,
with D=L+1 and beta>=256D, let T:L2_0(p^F_v)->L2_0(p^F_u) be conditional
expectation. Then

\[
 \boxed{\|T\|\le\sqrt{1-\kappa_L/4}\le1-\kappa_L/8,
 \qquad\kappa_L=\tfrac3{64}e^{-1200D}48^{-4L}.}           \tag{1}
\]

This replaces JR3's existential degree dependence with a fully explicit
exponential cost and a linear beta threshold. GS1 shows that exponential
loss in growing degree cannot generally be replaced by a positive constant.
No useful numerical size is claimed for the conservative constants here.

## 1. The actual source-conditioned drift

Let P=TT* act on the u marginal: first resample v conditional on u,
then u' conditional on that v. It is positive self-adjoint, Markov,
and reversible for the true normalized source marginal. GS2(3), in both
directions, gives for V(u)=beta|u-u*|²

\[
 PV\le\gamma V+7D,\qquad\gamma=4/81.                    \tag{2}
\]

Indeed the exact additive constant before rounding is
(16/3)(1+2/9)D=176D/27<7D. The bound holds for every legal row, not
merely for rows of large stationary probability.

## 2. Pairwise coupling in the cap; drift outside it

When V(u)+V(u')<=32D, GS2 couples their first v draws to agree with
probability at least kappa_L. On agreement use the same next u draw.
Thus the full-sweep rows also have overlap at least kappa_L.
This does not require a single minorizing measure valid for every row.

Set epsilon=kappa_L/(14D) and use the metric
d(u,u')=0 on the diagonal, otherwise 2+epsilon[V(u)+V(u')].
For S=V(u)+V(u')<=32D the above maximal coupling and (2) yield

\[
 E d(U,U')\le2(1-\kappa_L)+\epsilon(\gamma S+14D)
 =2-\kappa_L+\epsilon\gamma S
 \le(1-\kappa_L/2)(2+\epsilon S).                         \tag{3}
\]

For S>=32D use any coupling and (2). The ratio of its expected cost
to 2+epsilon S is at most

\[
 \frac{2+\epsilon\gamma S+14\epsilon D}{2+\epsilon S}
 \le1-\kappa_L\frac{32(1-\gamma)-14}{28+32\kappa_L}
 \le1-\kappa_L/4.                                       \tag{4}
\]

The ratio decreases with S, and the last bound follows for
0<kappa_L<=1 since 32(1-4/81)-14>15 and 28+32kappa_L<=60.
Equations(3)–(4) give contraction rho=1-kappa_L/4 of the weighted
Lipschitz seminorm. The proof is unchanged on the legal full-measure
state space after zero marginal sections are removed.

## 3. Upgrade to the full L2 spectrum

For each finite beta, V<=4beta on the compact sphere. Iterating the
metric contraction and integrating the other endpoint against the actual
stationary marginal gives, for every bounded centered f,

\[
 \|P^nf\|_\infty\le C_{\beta,L}\rho^n\|f\|_\infty.
\]

The prefactor may depend on beta and L; no refinement-uniform prefactor
is assumed. Only fixed finite beta is used for this spectral upgrade.
For a bounded f the spectral theorem for the positive self-adjoint P
then excludes spectral mass in (rho,1]: such mass would contradict the
displayed exponential bound as n grows. Bounded centered functions are
dense in the full L2_0 marginal. Hence ||P||L2_0<=rho. Since ||P||=||T||²,
this proves (1). Rare test-function modes were not truncated or discarded.

## Primary proof inspected and adaptation

Martin Hairer and Jonathan C. Mattingly, *Yet another look at Harris'
ergodic theorem for Markov chains*, arXiv:0810.2777, original author PDF:
https://www.hairer.org/papers/harris.pdf . Read assumptions1–2,
Lemma2.1's complete weighted-metric proof and the complete Theorem3.1
two-region proof (printed pp.2–5). Its common minorization is used only
to couple a pair. Above we supply that pairwise coupling from GS2,
derive all actual Wilson drift constants, and separately prove the
self-adjoint full-L2 upgrade. The source does not establish (1) for Wilson
models; that is the return proved here.

## Admission boundary

The physical low-energy approximation in ETD35 uses a different operator,
retains all spatial coordinates and divides by the actual Perron vector
when translated to observables. This two-link theorem neither bounds its
rank nor pays its exterior law. At D(a) of order log(1/a), this theorem
offers only a power-sized conditional reserve; it does not establish that
the number or geometry of physical response steps can use that reserve.
