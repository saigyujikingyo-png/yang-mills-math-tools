# ETD28 — retained-orbit detection, Gaussian Gram response, and signed sector weighting

2026-12-08. Continued from the verified live research head
09a6e00cb4e0a00bf80f17fb86662e703b468a88 (ETD27).
The concurrent odd-transfer ETD28 at 81ca4851 was discovered before
publication and preserved. This packet is an additive descendant; see
[concurrent reconciliation](CONCURRENT-INTEGRATION.md).
The later quotient/commutator packet at a7f40c59 was also preserved, with
scoped analytical intake. It is this packet's final publication parent.

**Main result:** the next detector question has a sharp deterministic scale,
actual continuously integrated bands exhibit both exact erasure and coherent
memory, and a positive weighted Gram reference now has explicit action and
response errors. The actual probability of informative/erasing boundaries
and the signed physical class balance remain OPEN.

[中文交接](HANDOFF-ZH.md) · [Orbit proof](proofs/ORBIT-ERASURE.md) ·
[Gram proof](proofs/GAUSSIAN-GRAM.md) · [Non-Abelian diagnostic](proofs/FRICKE-GRAM.md) ·
[Signed comparison](proofs/SIGNED-REMAINDER.md) · [Audit](AUDIT.md) ·
[Concurrent odd-transfer integration](CONCURRENT-INTEGRATION.md) ·
[Event ledger](EVENT-LEDGER.json) · [Replay](REPLAY.json)

## 1. Contract and evidence status

The target remains the original isotropic four-dimensional pure SU(2) Wilson
theory, with the prescribed common twist priors, admissible original source,
Perron normalization, positive physical time, and eventual continuum/phase
matching. The mass gap, P1 signed physical scalar, P2 full source/neutral
spectral coverage, and P3 continuum matching are not established here.

Finite band statements use the original ETD26/27 geometry: periodic transverse
directions, separated seam bands strictly away from the double crossing,
full internal SU(2) Haar integration and retained full endpoint maps. The
explicit examples set the other twist bits to zero; they are deterministic
admissible controls, not probability theorems for the pooled law.
Their band kernels use unit source or a source entirely on the retained
exterior. An internal source must preserve the particular conjugation or
common rotation used in a kernel identity; center-flip invariance alone
does not suffice. The checkerboard Gram formulas likewise require a source
independent of its integrated private links, unless the conditional integral
and responses are rederived.

All new general mathematical statements are PROVED-DRAFT. Separate task agents
checked specified parts of the argument; these are same-team analytical
reviews, not external Fable/Neon/human review. Exact rational regressions and
ordinary floating diagnostics are reported separately. No new Lean run,
interval arithmetic certificate, interacting Wilson Gibbs sampling, or
physical mass-gap claim was made.

The round records **five genuine linked ETD cycles**, with several lemmas and
controls in each. Review, repeated checks, source reopens and publication
count zero. The inherited twenty-cycle quota is **not met**; the unresolved
real-law distribution and relative signed estimates are the blockers.

## 2. ETD28-E1: a sharp erasure/detection threshold

Let I be the sigma-field invariant under the ETD27 center flips. For one band
with w>=2 longitudinal bonds and M transverse sites, consider two completions
of the same retained orbit with opposite relative endpoint signs. At each
transverse site, retain the actual orthogonal longitudinal transports and
remove them by sphere isometries. The endpoint distances of the two chains
are theta and pi-theta. Their summed longitudinal deficit is at least

\[
2Mw\left[1-\cos\frac{\pi}{2w}\right].
\]

It follows that the target label is uniquely determined by the retained orbit
among all configurations satisfying

\[
\max_p(1-W_p)<\delta_*,
\qquad
\delta_*=\min_i\left[1-\cos\frac{\pi}{2w_i}\right].
\tag{E1}
\]

This is a deterministic feasibility classifier, not an assertion that the
good set has high Wilson probability.

The threshold is attained in the original continuous lattice when the
complementary longitudinal length is at least w. Spread a quarter turn across
the erased band and the return quarter turn over its complement. A second
configuration uses the opposite band turn, the prescribed upper-tail center
flip and the opposite target label. The two have the same retained orbit,
the same Wilson action, and maximal deficit exactly the threshold in E1.

Their band endpoints are I and B=i sigma_3. Conjugation by i sigma_1 fixes I,
changes B to -B, and preserves all coherent band interactions and Haar measure.
Consequently

\[
K_i=K_i\circ T_i,\qquad \xi_i=0
\tag{E2}
\]

at every finite beta and every transverse coupling. This is an exact
continuous conditional-erasure example.

At the ETD27 width w~beta log M, E1 requires delta_*=Theta(w^-2), so
beta delta_* tends to zero. The inherited ETD11 tail with exponent
-beta delta/4+O(log beta) is vacuous on this scale. It supplies neither a
high-probability detector nor high-probability erasure for these full bands.
No new probability conclusion relies on that unaudited inherited tail.

## 3. ETD28-E3: coherent stiffness does not settle the growing-band law

For coherent exterior and endpoint maps I,I versus I,-I, the exact difference
of minimum dimensionless deficit energies is

\[
\Delta E_{M,w}=Mw[1-\cos(\pi/w)].
\tag{E3}
\]

Pair averaging of spherical edge angles proves this without an invalid
global convexity assumption on 1-cos. For fixed finite M,w,

\[
-\beta^{-1}\log(K^{+-}/K^{++})\longrightarrow\Delta E_{M,w}.
\]

Writing P=M(3w-2), n=M(w-1), a direct Haar-cap estimate also gives

\[
\left|-\log(K^{+-}/K^{++})-\beta\Delta E_{M,w}\right|
\le2P+n\left[3\log\beta-\log\frac8{3\pi^3}\right].
\tag{E4}
\]

Along M~a^-2 and w~beta log M, the available entropy error is much larger
than the classical action scale beta M/w. The finite-geometry Laplace limit
therefore cannot prove posterior locking on the refinement path.

Together E2 and E3 establish both exact erasure and stiff memory within
admissible actual band kernels. Their occupation under the actual outer
Wilson marginal is the remaining question.

## 4. ETD28-G1: removing gauge frames does not remove Gaussian hybrid activity

For bounded tangent vectors x_j and lambda=t beta, let

\[
v_j=\left(\sqrt{1-|x_j|^2/\beta},x_j/\sqrt\beta\right),
\quad \alpha=(1,1,t,t,t,t),\quad
m_t=\frac{\sum_j\alpha_jx_j}{2+4t}.
\]

The exact Haar action and response satisfy

\[
\psi\longrightarrow\frac12\sum_j\alpha_j|x_j-m_t|^2,\qquad
\beta R\longrightarrow\frac12\sum_{j=3}^6|x_j-m_t|^2,
\]

while D=O(beta^-1). An order-one interaction survives.

More sharply, take two stars with shared longitudinal staples n=1 and four
transverse staples respectively q_+ and q_-, where

\[
q_\pm=(\sqrt{1-c^2/\beta},\ \pm c/\sqrt\beta,\ 0,\ 0).
\]

All lie in one common U(1) subgroup inside SU(2), with the same anchor frame.
Swapping two transverse staples between the copies gives

\[
\frac{f_{\rm hybrid,1}f_{\rm hybrid,2}}{f_1f_2}
\longrightarrow e^{-8c^2/3},\qquad f=e^{-\psi}.
\tag{G1}
\]

For an orbit-minimum split allowing this swap, the activation probability is
at least 1-e^(-8c^2/3) asymptotically. It is about 0.9305 for c=1 and
0.999977 for c=2, although D and R vanish. This is a frozen-star obstruction,
not a Wilson-law frequency estimate or a globally legal exchange algorithm.

## 5. ETD28-G2/G3: retain the weighted Gram action and control its response

Define the new local reference action (distinct from the weak band kernel Q_i)

\[
\mathcal Q_e=\frac{L_e^2-h_e^2}{2L_e}
=\frac1{L_e}\sum_{i<j}\gamma_i\gamma_j(1-v_i\cdot v_j).
\]

It is positive, gauge invariant, and has an exact auxiliary Gaussian integral.
At isotropy it equals beta D_e/6. On h_e>=L_e/2:

\[
\boxed{
-\frac{4\mathcal Q_e}{L_e}
\le\psi_e-\mathcal Q_e
\le\frac{8\mathcal Q_e^2}{9L_e}.}
\tag{G2}
\]

The proof uses the Bessel Riccati equation, the barrier
A(t)>=1-3/(2t), and psi=int_h^L A(t)dt. This is a finite inequality,
not an asymptotic substitution.

The action inequality cannot be differentiated as an inequality. A separate
Riccati argument with P=t^2 A' proves 0<=A'(t)<=3/(2t^2). The exact reference
response is

\[
q_e:=\partial_\lambda\mathcal Q_e
=\frac12\sum_{j=3}^6|v_j-H_e/L_e|^2.
\]

For lambda>0 and h>=L/2:

\[
\boxed{
-\frac{6\mathcal Q}{L\lambda}-\frac{32\mathcal Q^2}{9L^2}
\le R-q
\le\frac{16\mathcal Q}{L^2}+\frac{8\mathcal Q^2}{3L\lambda}.}
\tag{G3}
\]

Thus at fixed t_0>0, lambda in [t_0 beta,beta], the response error is bounded
by explicit constants times (Q+Q^2)/beta^2. It gains one inverse-beta
factor relative to the leading response at bounded Q.

The weak defect layer is excluded for a reason: with longitudinal staples n
and transverse staples -n, lambda=0 gives Q=0, q=8 and R=8A(2beta), so
R-q~ -6/beta. The same leading error remains at lambda=c/beta. This is an
explicit counterexample to extending the strong-window estimate to ETD26's
weak reference endpoint.

## 6. ETD28-N1: local non-Abelian content requires more than D or R

For a triple of staple vectors let G_ijk be its Gram matrix. The Fricke
commutator identity restricted to SU(2) gives

\[
1-\frac12\operatorname{Tr}
 [v_i^{-1}v_j,v_i^{-1}v_k]=2\det G_{ijk}.
\tag{N1}
\]

The right side is invariant under the actual two-sided gauge action and
independent central changes of the staple lifts. The sum of the twenty
three-by-three Gram minors vanishes exactly when all relative staples lie
in one common U(1) subgroup. This is a local statement, not a global
reducibility or confinement criterion.

There are commuting and noncommuting six-staple backgrounds with identical
H, h, F_0(h), psi, R and D for every beta and lambda:

\[
(1,1,a,a^{-1},a,a^{-1}),\qquad
(1,1,a,a^{-1},b,b^{-1}),
\]

where a=cos(theta)+i sin(theta), b=cos(theta)+j sin(theta).
Their full Gram minors differ. Both integrals are SU(2) Haar integrals;
no U(1) Haar measure has been substituted.

## 7. ETD28-N2: same local band stiffness, opposite signed sector contribution

Consider the two full corrected-flat backgrounds

\[
F_0:\ X=Y=I,\ m=0;\qquad
F_1:\ X=i\sigma_1,\ Y=i\sigma_2,\ m=1,
\]

with all nonseam links I. The second is flat because its corner commutator is
-I and the twist correction cancels it. A common Haar rotation within each
separated band proves equality of K_i, K_i circ T_i and both corresponding
weak kernels between these backgrounds. Hence their xi_i and d_i coincide,
but

\[
W(F_1)=-W(F_0),\qquad W=s\prod_i\xi_i.
\tag{N2}
\]

The known twist-eater configuration is classical background; its equal-band-
kernel/opposite-signed-posterior use is the new control here. This does not
pair neighborhoods or their fluctuation weights. It shows why local
stiffness and local corrected Gram data do not settle the signed global
scalar. An actual density comparison on retained physical geometry is needed.

## 8. ETD28-SR: exact signed remainder, no discarded scalar

The [signed comparison proof](proofs/SIGNED-REMAINDER.md) keeps the exact psi
on h<L/2 and uses Q elsewhere, defining Qhat and E=sum(psi-Qhat). On the
fixed finite checkerboard marginal,

\[
d\mu_t\propto e^{-\sum Qhat-tE}\,d\nu,\qquad
\boxed{b_W=b_{Qhat}-\int_0^1\operatorname{Cov}_{\mu_t}(s,E)\,dt.}
\tag{SR}
\]

Every source, twist prior and exterior factor stays in nu. The cutoff is
fixed with respect to t. Both the reference bias and the signed remainder
are unpaid; this reference is not the weak-band reference of ETD26.

An actual-law L2 adapter controls the difference of kappa(s,R_X,R_Y) and
kappa(s,q_X,q_Y) by connected fluctuations of the residual sums. An exact
quotient involution identity specifies the cost of a proposed sign pairing.
Existing center flips leave W invariant and cannot produce a second round
of sign cancellation. Flipping the label alone returns the original corner
density price. If one changes the band kernels along t, the derivative of
the moving observable W_t must also be retained.

## 9. What was checked, and what remains

The four shipped scripts were rerun from this packet. Their actual logs,
JSON outputs, runtime versions and SHA256 manifest are included. The main
checks cover 106,560 original 4D plaquette evaluations on explicit continuous
constructions; 20,000 continuous stars including 10,833 applicable response
tests; exact rational Fricke/gauge/lift checks; exact finite orbit, pairing
and conditional-cumulant identities; and fixed-sign homotopy quadrature.
These counts describe regression evidence, not a proof by sampling.

**Next gate: P1-SIGNED-GRAM-QUOTIENT-REMAINDER.**
The concurrent P1-ACTUAL-ODD-PARITY-FRUSTRATION gate is preserved alongside
it. Its actual odd-norm bound was scoped-reviewed; the full-band relative
log-integral price for inserting our Gram reference is stated in the
reconciliation and remains unpaid.

1. Prove an actual outer-law distribution estimate for full-band boundary
   information, or an actual signed comparison between opposite quotient
   posterior regions. Pointwise erasure/memory examples do not answer it.
2. If using the quadratic Gram reference, control its own signed class
   scalar and the original-law signed residual fluctuations. Keep the
   low-alignment set and the weak defect layer explicitly.
3. Any specifically non-Abelian estimate must involve sufficient relative
   geometry or joint correlations; the scalar D/R alone fails the new control.
4. Retain P2/P3, dense physical sources, electric sectors when required,
   original Perron normalization and the order of limits.

No uniform physical contraction follows from the number of bands, a small
single-star response, flat backgrounds, or the exact identities alone.
