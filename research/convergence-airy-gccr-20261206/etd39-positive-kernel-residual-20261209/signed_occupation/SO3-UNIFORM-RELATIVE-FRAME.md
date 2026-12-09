# SO3 — A relative four-holonomy frame uniform over every gauge alignment

2026-12-09. Baseline `22df1319d068a766aaba15e5e0357a74a13317a3`.
Status **PROVED-DRAFT**. The physical contraction and mass gap are OPEN.

Late concurrent comparison: GI1 proves the sharper one-copy threshold
`p<3` for four original holonomies. That does not imply the result here:
this observable compares TWO actual replicas and minimizes over all three
relative-root rotations as well as the weak axis. SO4 proves the resulting
`p<3/2` threshold is sharp. The bridge/source adapter is inherited at zero
event credit, including the overlapping SO1/GI2 argument.

This card pays an alignment that may be selected after seeing the private
variables. A bound for one externally fixed rotation would not do that.
The one-copy private-link geometry and bounded-field mixture are inherited
from ETD35 TG4 and ETD38 SN3, with zero new event credit.

## 1. The actual relative observable

In each of two complete replicas choose four original spatial plaquette
holonomies, based at a common root by fixed stems. Each plaquette has one
private link. No Wilson plaquette contains two of the private links, and
every other chosen holonomy/stem avoids these private links. Conditional
on all remaining links, each rooted holonomy is `L_i u_i^(±1) R_i`, with
fixed SU(2) factors. This is a Haar-preserving bijection of its own private
variable; the four bijections are independent conditional coordinates.

Write `a_i=Ad(A_i)`, `b_i=Ad(B_i)` for their SO(3) matrices. Define

\[
 \Lambda(A,B)=\min_{O\in SO(3),\ n\in S^2}
  \sum_{i=1}^4|a_i O b_i^{-1}O^T n-n|^2,
 \qquad W(A,B)=\Lambda(A,B)^{-1}.
 \tag{SO3.1}
\]

Use the extended value infinity on the zero set. Equivalently this is the
infimum over relative root alignments of the smallest eigenvalue of the
relative adjoint Gram `sum (I-R_i)(I-R_i)^T`. For an orthogonal `R`,
`|(I-R)n|=|(I-R)^T n|`, which proves the equivalence. Compactness gives
the minimum and measurability. Independent root gauge transformations
`a_i -> G a_i G^-1`, `b_i -> H b_i H^-1` preserve (SO3.1), by replacing
`O,n` with `G O H^-1,Gn`. Exchanging the replicas also preserves the
minimum: with `O'=O^T,n'=O^T n`, the new relative matrix is
`R_i'=O^T R_i^-1 O`, which has the same residual norm. We do not claim
invariance under separately inverting each holonomy. This is a physical
gauge-invariant relative observable.

No choice of a gauge section or measurable optimizing alignment is made.
In particular, an alignment chosen using all four private links is covered.

## 2. Exact Hopf-fiber anti-concentration

Let `U` have normalized continuous SU(2) density
`exp(H·U)/F0(h)`, `h=|H|`, `F0(h)=2I1(h)/h`, relative to Haar.
For fixed `m in S2`, the Haar image `Ad(U)m` is uniform on S2. A fiber is
a great circle in S3, and the normalized conditional circle integral is
`I0(|Proj_fiber H|)`. Thus the pushforward density relative to uniform S2
is at most

\[
 \frac{I_0(h)}{F_0(h)}
 =\frac{hI_0(h)}{2I_1(h)}
 =1+\frac h2\frac{I_2(h)}{I_1(h)}
 \le 1+\frac h2 .
 \tag{SO3.2}
\]

The value at `h=0` is the continuous limit 1. The equality uses the Bessel
recurrence; `I2/I1 <=1` follows from the usual SU(2) first coordinate mean
representation. A chordal ball of radius `r<=2` in S2 has normalized area
`r^2/4`. Therefore, uniformly in `m,n`,

\[
 \Pr(|Ad(U)m-n|\le r)\le(1+h/2)\,r^2/4.
 \tag{SO3.3}
\]

Fixed left/right factors and inversion preserve Haar and rotate the
four-dimensional vMF field. They do not change `h`. These estimates thus
apply directly to the actual rooted private holonomies, with `h<=6 beta`.

## 3. The intrinsic five-dimensional net

For `0<eta<=1`, S2 has a chordal eta-net with at most `16 eta^-2` points:
take a maximal separated set and compare disjoint chordal eta/2 caps,
each of normalized area `eta^2/16`.

S3 has a chordal rho-net with at most `54 rho^-3` points, `rho<=1`.
Indeed a normalized chordal cap of radius `r<=1` has measure at least
`sqrt(2) r^3/(3 pi)` by integrating
`(2/pi) sqrt(1-t^2) dt` from `1-r^2/2` to 1. With `r=rho/2`, disjoint
caps give `24 pi/sqrt(2) rho^-3 <54 rho^-3`.
The adjoint map satisfies
`||Ad(q)-Ad(q')||op <=2|q-q'|`. Taking `rho=eta/2` gives an SO3
operator-norm eta-net with at most `432 eta^-3` points.

The joint net therefore has at most `6912 eta^-5` points. The dimension
five is essential. Applying a generic ambient-dimension net on R3×R4
would spend two unnecessary powers and would not prove the p>1 result.

For `r_i(O,n)=a_i O b_i^-1 O^T n-n`,

\[
 |r_i(O,n)-r_i(O',n')|
 \le 2|n-n'|+2\|O-O'\|_{\rm op}.
 \tag{SO3.4}
\]

If `Lambda<=t`, `0<t<=1`, choose an optimizer and an eta-net point with
`eta=sqrt(t)/4`. Each residual at that net point has norm at most
`2 sqrt(t)`. For a fixed net point the four conditional vMF variables
are genuinely independent, and (SO3.3) bounds this probability by
`[(1+3 beta)t]^4`. A union bound gives

\[
 \boxed{\Pr(\Lambda\le t\mid\text{actual exterior/latent data})
 \le\min\{1,C_0(1+3\beta)^4t^{3/2}\},\quad
 C_0=7,077,888.}
 \tag{SO3.5}
\]

The second replica is held fixed while proving this bound. Thus its four
holonomies may be arbitrary, correlated, or subsequently integrated with
the actual positive law. Only the first replica's stated conditional
private coordinates are used. No first/second-replica physical coupling
has been discarded.

For `0<p<3/2`, integration of the tail gives the explicit uniform bound

\[
 \boxed{\mathbb E[W^p\mid\text{actual exterior/latent data}]
 \le K_{p,\beta}:=
 \frac{3}{3-2p}
 [C_0(1+3\beta)^4]^{2p/3}.}
 \tag{SO3.6}
\]

To check the constant, split the layer-cake integral at
`T=[C0(1+3 beta)^4]^(2/3)`. Above T use `Pr(W>s)<=C0(1+3 beta)^4 s^-3/2`;
below T use 1. There is no finite bound claimed at p=3/2.

## 4. Two actual laws and complete physical source admission

### Interior of a pinned bridge

In a true N-step original Wilson bridge, select the first replica private
links at an interior time `1<=m<=N-1`. Conditional on both endpoints,
all other spatial links and all temporal gauge variables, their fields
have norm at most `6 beta`: four spatial staples and two temporal staples.
SO1 retains this representation and the full original magnetic weights.
Consequently (SO3.5–6) hold for every pair of actual bridge endpoints,
even if the second replica holonomies or the endpoint source select the
alignment after seeing the first replica's private links. The alignment
has already been optimized inside W. Complete endpoint-source Gram
domination follows exactly as in SO1, with constant K_{p,beta}.

### Complete two-copy physical spectral window

Let P be the one-step actual Wilson vacuum Doob operator, with true
stationary `pi=Omega^2 dU`, and let
`H=-a^-1 log P` on the entire physical Hilbert space. Put
`H2=H⊗I+I⊗H`. For a source f in the whole window `1_[0,E](H2)`, set
`g=(P^-1⊗I)f`. The inverse is used only on that window, and
`||g||<=exp(aE)||f||`. Conditional on the entire second replica, the
actual first-replica P row has the bounded-field positive mixture proved
in SN3. Uniformity in B gives `(P⊗I)W^p <= K_{p,beta}` pointwise.
Jensen and reversibility then prove

\[
 \boxed{\int W^p|f|^2\,d\pi^{\otimes2}
 \le e^{2aE}K_{p,\beta}\|f\|_2^2.}
 \tag{SO3.7}
\]

This includes every antisymmetric combination in the window and the R1
difference lift `(F(x1)-F(x2))/sqrt(2)` of every centered physical source
with energy <=E. It includes neutral excitations and all electric sectors.
It is a quadratic-form statement, so all source interference and null
Grams are retained. It is not a pointwise product-source independence
assumption. The abstract tensor-window/Jensen adapter is zero-credit;
the new input is the alignment-uniform actual relative weight.

For a link e in the first replica, SN1's conditional-variance derivative
proof, applied with the second replica fixed, and SN4's threshold argument
give, with `Theta=e^(2aE)`, `delta=Theta-1`,

\[
 \int W|\nabla_e f|^2d\pi^2
 \le\beta^2\{R\delta+\Theta K_{p,\beta}R^{1-p}\}\|f\|^2.
\]

Optimizing R for `1<p<3/2` gives

\[
 \boxed{\int W|\nabla_e f|^2d\pi^2
 \le\beta^2p(p-1)^{1/p-1}
  (\Theta K_{p,\beta})^{1/p}\delta^{1-1/p}\|f\|^2
 =O(\beta^{14/3}a^{1-1/p})\|f\|^2.}
 \tag{SO3.8}
\]

At p=5/4, this is `O(beta^(14/3) a^(1/5)) ->0` along the stipulated
logarithmic coupling path, for fixed physical E. Summing links still pays
their number. This is not a global Poincare bound or a phase-switch theorem.

## 5. Adversarial guards

If both replicas lie in a common embedded U1, choose O aligning their axes.
All relative holonomies then fix one axis, so Lambda=0. The full continuous
SU2 anti-concentration is a substantive hypothesis, and the result cannot
be advertised as an Abelian theorem. If A_i=B_i, O=I also gives Lambda=0;
this exact replica diagonal is Haar-null but explains why a uniform
pointwise finite inverse is impossible. SO4 addresses the sharp moment
threshold in its neighborhoods.

No estimate here bounds the R1 matching posterior J_k or changes its sign.
Interior frames and paired low-energy source derivatives have now been
admitted with their own exact laws. A geometric inequality connecting this
relative frame to the complete signed response is still an actual
dynamical input.

## Source mechanism

Roman Vershynin, *Introduction to the non-asymptotic analysis of random
matrices*, arXiv:1011.3027v7, Section 5.2.2, Lemmas 5.2–5.4 and their proofs:
maximal separated sets, volume packing, and uniformization on a net.
The intrinsic S2/S3 constants, Hopf-fiber law, optimization over relative
gauge alignments, Wilson disintegration and paired-source return are
derived here. No random-matrix independence theorem is imported for the
unconditioned Wilson law.
