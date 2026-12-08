# ETD31B — moving quotient transport, actual toron proposals, and word-map obstructions

Date: 2026-12-08. Parent baseline: `2585ba1ca1a4ca6edbe2f1004f3b335e1f423bc8`.
Internal same-model research, not external review. Finite statements below are
PROVED-DRAFT. Actual Wilson center-sensitive occupation and acceptance,
cutoff-uniform signed cancellation, physical-time/source coverage and continuum
gap conclusions remain OPEN. The sibling local-input chain proves specified
center-even local occupation; that result does not pay the transport inputs here.

## Contract and what is new

Keep the original finite periodic SU(2) Wilson measure, equal prior for the
target `s=(-1)^m`, every actual other-label weight, and all original plaquettes.
An admitted source is nonnegative, independent of `m`, and supported outside the
two complete private seam sets X and Y. We use probability Haar. A slice quotient
is `G_n=SU(2)^n/{simultaneous ±1}`, never `SO(3)^n`. Changes below can move the
projected endpoints; they are not the fixed-endpoint reversals excluded by
ETD30 R5. They need not preserve the finer route observation `(c,u)`.

Four distinct new local obstacle/source/return cycles are recorded in
EVENT-LEDGER.json: QT1, QT2, QT4 and QT5. The initial tally of five was corrected
after reading ETD28B at `34ba90ce7261dc8df2830ec680eb6e3ddeb9eb6d`: QT3 is already
proved there in `STAR-GRAM-REPAIR.md` section SG3 and is inherited/non-cycle here.
Concurrent ETD31 at `0329d83a` independently proves the observation-preserving
label/word entropy chain rule, overlapping part of QT1/QT4. This overlap must be
counted only once in any merged project tally. The scoped integration review
records that credit and the precise compatibility of the constructions.

1. Optimal entropy after genuinely coarsening the retained observation; smooth
   transport existence on the correct global quotient, with its circularity exposed.
2. A deterministic equivariance obstruction at central inputs, followed by an
   explicit augmented-Haar, paired-toron involution on the actual full two seams.
3. The Haar density obstruction for one commutator, and a bounded-density
   stochastic center transport for two, including the exact actual residual.
4. A different obstruction, valid for any number of commutators: no everywhere
   smooth invertible map can implement their exact central reversal. This uses
   the differential and critical-value structure, not their marginal densities.

The rank-four oriented-Gram obstruction in QT3 is retained as an inherited guard
and reproduction check; its determinant identity, conjugation counterexample,
and rank-sensitive SO(4) orbit argument are all already in ETD28B SG3. The extra
global-center covering-degree bookkeeping does not justify another cycle.
There is no separately completed new obstacle/source/return result to replace
the removed cycle; no quota is filled by splitting QT4 or another lemma.

The Bingham/root spectral adapter in Appendix A reuses ETD16/17 machinery and is
**not** an additional cycle. The known double-commutator `1/3` bound and the coherent
single-commutator bias are inherited from ETD28 and not counted as new theorems.
No claim of novelty beyond this project's use of the constructions is made.

## QT1. Moving observations can remove the endpoint obstruction, but not the unknown scalar

### 1.1 Exact optimum at an observation

Let `mu` be an actual probability on `(s,x)`, `s in {+,-}`, and let H be an
observation a proposed transport must preserve. Write its marginal as lambda,
`p_s(h)=Pr(s|H=h)`, `b_H(h)=p_+(h)-p_-(h)`, and conditional internal laws as
`mu_{s,h}`. Assume both conditional classes exist on almost every relevant fiber.
For any Markov transport that preserves H and reverses s exactly, its output nu
has conditional sign probabilities `p_{-s}(h)`. Data processing gives

\[
 \operatorname{TV}(\mu,\nu)\geq\mathbb E_\lambda|b_H|,
 \qquad
 D(\mu\Vert\nu)\geq\mathbb E_\lambda K(b_H),
 \quad K(t)=t\log\frac{1+t}{1-t}.
\tag{QT1.1}
\]

Both bounds are exact optima. From `(s,x,h)`, output `(-s,x',h)` with
`x'~mu_{-s,h}`. Its output on the s fiber is `p_{-s}(h) mu_{s,h}`, so its
Radon–Nikodym derivative relative to mu is exactly `p_{-s}/p_s` there. Direct
integration gives equality in both bounds. This is a stochastic transport, not
an assertion that an efficient conditional sampler has been constructed.
On nonatomic isomorphic fibers the conditional probability isomorphisms can
instead be chosen in inverse pairs, giving a measurable involution.

For a coarser observation J contained in H, conditional Jensen gives

\[
 \mathbb E|\mathbb E[s\mid J]|\leq\mathbb E|b_H|,
 \qquad
 \mathbb E K(\mathbb E[s\mid J])\leq\mathbb E K(b_H),
\tag{QT1.2}
\]

because K is even and convex, `K''(t)=4/(1-t^2)^2`. Thus ETD30's endpoint
obstruction can really decrease when endpoints move. With no observation
retained, the optima are only `|b|` and `K(b)`, where `b=E_mu s` is the desired
physical scalar. Quoting the existence of this optimum therefore does not bound b.

### 1.2 Smooth existence on the correct quotient

At finite beta, a genuine conditional Wilson density obtained by integrating a
finite set of continuous links is positive and smooth in the moved link
variables, provided the source is constant in those variables (or sufficient
source regularity is separately supplied). An arbitrary nonnegative integrable
source depending on those variables does not in general give a positive smooth
density. In the contract used here the source is fixed exterior data and cancels
on every conditional fiber of nonzero source weight, so the restricted
application is valid. When the endpoint data are even under the simultaneous center flip,
the two target-class densities descend to positive smooth densities `p_+,p_-`
on the compact connected manifold `G_n`. Moser's volume-form theorem gives a
smooth diffeomorphism T transporting the **normalized** density p_+ to p_-.

A direct version uses `rho_t=(1-t)p_++t p_-`. Solve
`div Y=p_+-p_-` on G_n, and flow `Y/rho_t`; positivity on the compact manifold
gives a smooth flow for `0<=t<=1`. The continuity equation shows that it
transports the two densities. The construction is homotopic to the identity,
so it lifts to `SU(2)^n` and the lift commutes with its simultaneous central deck
transformation. No independent signs at individual links have been quotiented.
Using T and T^{-1} in the two sign sectors produces a smooth parity-flipping
involution with the optimal *global* costs of QT1.1.

This is an existence result, with no cutoff-uniform derivative/Jacobian bound.
In fact, write unnormalized class weights `w_s` and their masses `Z_s`. The
transport Jacobian satisfies

\[
 J_T(x)=\frac{w_+(x)/Z_+}{w_-(Tx)/Z_-},\qquad
 \log w_-(Tx)-\log w_+(x)+\log J_T(x)=\log(Z_-/Z_+).
\tag{QT1.3}
\]

The unknown class free energy has become the constant mapped action. This is
the precise circularity in importing an optimal transport theorem as a dynamical
estimate. Moser's theorem and Jarzynski's targeted perturbation identity are the
source mechanisms; QT1.1–3 are derived here for this signed contract.

## QT2. A genuine full-seam Haar transport that moves the quotient points

**Concurrent attribution.** ETD30-WORD-FIBER at `907ed433`,
`GEOMETRY-CONTINUATION.md` C5 (WG5), independently uses the same basic collective
proposal `X_2 -> i X_2`, `X_3 -> j X_3` within its full three-seam private region.
It proves the sharp coherent-exterior raw price `2 beta F_4` and gives a generic
arbitrary-exterior bound. The collective twist-eater idea, zero-cost flat
control, and Haar multiplication are therefore shared, not claimed first here.
The additional return retained in QT2 is the explicit retained-tree/common-frame
gauge-covariant augmented involution on arbitrary exteriors, its exact full
transverse-tensor action ledger, and the actual source-compatible signed
rejection identity. Neither packet proves a physical-scale acceptance bound.
No separate cycle is added for the attribution comparison.

### 2.1 Why a deterministic equivariant choice can be stuck

Suppose a map of tuples of SU(2) matrices commutes with simultaneous conjugation.
A tuple whose components are all central is fixed by every conjugation. Its image
must also be fixed by every conjugation, hence every output is central. Such a map
cannot send the completely trivial toron tuple to an anticommuting twist-eater.
This statement also applies when all conditioning exterior data are central.
It is a stabilizer obstruction, not a Wilson-probability statement. Extra
noncentral exterior data can break the stabilizer; one must then pay their law.

### 2.2 An auxiliary common frame removes that obstruction without raw-gauge swapping

Delete the direction-2 and direction-3 wrap seams from the link graph and choose
a fixed spanning tree in the remaining connected graph. All its links belong to
the retained exterior omega. Let `P_x` be tree transport from a root to x and
write tree-frame links as `q_e=P_x U_e P_{x+mu}^{-1}`. Conditional on omega this
coordinate change preserves the product Haar law of all seam links.

Introduce **one auxiliary Haar quaternion h**, independent of the actual Wilson
configuration, and put `a=h i h^{-1}`, `b=h j h^{-1}`. Thus `[a,b]=-1` and
`a^2=b^2=-1`. Define T_h by left multiplication of every X seam link in the
tree frame by a, and every Y seam link by b; all exterior links remain fixed.
Define on the original labelled configuration

\[
 F(s,U,h)=
 \begin{cases}(-1,T_hU,h),&s=+1,\\
 (+1,T_h^{-1}U,h),&s=-1.
 \end{cases}
\tag{QT2.1}
\]

This is an exact involution and preserves the augmented prior (equal sign prior,
product seam Haar, and the one auxiliary Haar variable). It moves all associated
band endpoints. It commutes with simultaneous center flips on whole seam tuples,
so is legal on G_n; it does not identify the relative center signs.

Under a site gauge transformation, `P'_x=g_root P_x g_x^{-1}`. Transform the
auxiliary h to `g_root h`; then a,b conjugate by `g_root`, every tree-frame link
does likewise, and F commutes with the gauge transformation. The randomness is
one common transported frame, not independent raw-link gauge coordinates.

If omega and all seam links are I, s=+ maps to the exact s=- flat twist-eater
with all X=a and all Y=b. All noncorner corrected faces stay I and the bare
corner is -I, cancelled by the target label. Thus this map has zero action cost
on this pair of actual flat configurations. It is not a uniformly cheap map on
their Wilson neighborhoods or on arbitrary flat torons.

### 2.3 Exact physical scalar and full action cost

Use the positive Wilson exponent `S_s(U)=sum_p beta_p sigma_p(s,k) ReTr U_p/2`.
All source factors cancel because they depend only on the fixed exterior. Put

\[
 \Delta(s,U,h)=S_{-s}(T_sU)-S_s(U),\qquad
 A(s,U,h)=\min(1,e^\Delta).
\]

The density of `F_*mu` relative to the actual augmented mu is `e^Delta`.
The measure with density `min(dmu,dF_*mu)` is F-invariant and has odd sign s.
Consequently

\[
 \boxed{\mathbb E_\mu[sA]=0,\qquad
 b=\mathbb E_\mu[s(1-A)],\qquad |b|\leq1-\mathbb E_\mu A.}
\tag{QT2.2}
\]

These are direct actual-scalar identities, including after any admitted source
weight and other-class mixture. They are not the fixed-c,u route loss of ETD30.
No sector mass is divided out in QT2.2. A usable bound requires a high actual
acceptance or cancellation of its signed rejection; neither is proved here.

There is an exact low-dimensional ledger for the action difference. For a
plaquette touching X but not Y, cyclically write its tree-frame word as
`X_i R X_j^{-1} L`, put `C=X_i R X_j^{-1}`, `D=L^{-1}`, and form
`M_X=sum sigma_p(k) beta_p Im(C) Im(D)^T`; define M_Y similarly. Let J be the
M actual double-corner plaquettes and `w_p` their bare half-traces. All other
plaquettes are unchanged. Then, in the isotropic case,

\[
 \Delta=
 \operatorname{tr}[(\operatorname{Ad}_a-I)M_X]
 +\operatorname{tr}[(\operatorname{Ad}_b-I)M_Y]
 -s\beta\sum_{p\in J}[w_p(T_hU)+w_p(U)].
\tag{QT2.3}
\]

The inverse has the same action as T_h, since a^{-1}=-a, b^{-1}=-b and whole-seam
center signs cancel on every plaquette. QT2.3 retains all mixed corner factors.
It is a three-by-three tensor compression plus the complete target corners,
not a claim that either tensor is small. The use of rotor tensors is inherited
from ETD16; its application here is to this new paired-toron signed involution.

Field-dependent rotations require care. A legitimate triangular extension is
`X->A(Y,omega)X`, then `Y->B(X',omega)Y`, since each multiplier depends only on
variables frozen during its step. Each step preserves conditional Haar and is
explicitly invertible. In contrast `x->x^{-1}x=1` demonstrates why an arbitrary
state-dependent rotation is not automatically Haar-preserving.

## QT3. Inherited rank-four Gram orientation guard — not a new cycle

The following identity, basis counterexample and rank-dependent quotient repair
are inherited from ETD28B `34ba90ce7261dc8df2830ec680eb6e3ddeb9eb6d`,
`etd28b-oriented-quotient-20261208/STAR-GRAM-REPAIR.md` section SG3, especially
SG3.1–SG3.2 and its "Minimal real quotient repair" subsection. The previous
description of this section as a new return was incorrect. The computations
below reproduce the older finite control for this transport application; they
do not create another mathematical cycle.

For four quaternions as columns a,b,c,d, direct quaternion multiplication gives

\[
 \operatorname{Re}(a\bar b c\bar d)=
 (a\cdot b)(c\cdot d)-(a\cdot c)(b\cdot d)
 +(a\cdot d)(b\cdot c)-\det[a,b,c,d].
\tag{QT3.1}
\]

All pair Gram entries are unchanged by any common R in O(4), but the determinant
changes by `det R`. In particular quaternion conjugation has determinant -1,
preserves Haar, commutes with simultaneous ±, and changes this Wilson word by
`2 det[a,b,c,d]`. For `(a,b,c,d)=(1,i,j,k)`, the two traces are -1 and +1 with
the same identity Gram matrix: a Wilson exponent can change by `2 beta`.

The two-sided SU(2) action `q->l q r^{-1}` lies in SO(4), and its Lie algebra
has dimension six with zero kernel; thus it covers SO(4). It preserves the
oriented determinant. At rank four, the two orientations with the same Gram
matrix are not in one such gauge orbit. At rank at most three an orthogonal
reflection on the unused complement can correct a determinant sign without
moving the vectors, so this particular ambiguity starts at rank four.

The quotient `G_n -> SO(3)^n` has degree `2^{n-1}`. A single component sign flip
is invisible in SO(3)^n but usually changes pair Gram entries and retained
transverse Wilson factors on G_n. A simultaneous sign flip changes neither the
Gram matrix nor a four-volume. Therefore neither dropping the relative center
fiber nor averaging an O(4) orientation is a cost-free interpretation of G_n.
An integrated one-star factor can be Gram-only, but surviving four-factor Wilson
words need not be. This is a deterministic obstruction to a proposed transport,
not a claim that rank-four events have any given actual probability.

## QT4. Center transport of commutator words: density cost and actual residual

Let `C_g(v)=prod_{j=1}^g [A_j,B_j]` for **reference product Haar** inputs, with
distribution `p_g(c) dc`. The character moment formula in Magee–Puder Theorem
1.1 is classical Frobenius theory. The SU(2) formulas used in ETD28 give, for
character angle `0<theta<pi`,

\[
 p_1(\theta)=\frac{\pi-\theta}{2\sin\theta},\qquad
 p_2(\theta)=\frac{\theta(\pi-\theta)(2\pi-\theta)}{12\sin\theta}.
\tag{QT4.1}
\]

### 4.1 One commutator cannot have a bounded-density exact center shift

Suppose a nonsingular map or Markov transport of the Haar input sends C_1 to
`-C_1` almost surely. The output word density must be `p_1(-c)`. If the output
input-law density were bounded between `K^{-1}` and K relative to product Haar,
conditional expectation would force the same bounds on `p_1(-c)/p_1(c)`. But

\[
 \frac{p_1(\pi-\theta)}{p_1(\theta)}=\frac{\theta}{\pi-\theta}
\]

is unbounded and tends to zero at the opposite end. No finite K exists.
Equivalently the Haar probability of a radius-epsilon word cap at I is
asymptotic to `epsilon^2/2`, whereas at -I it is
`epsilon^3/(3 pi)`. Moving the endpoints does not remove this *reference*
fiber-volume imbalance. It is not an assertion about an actual Wilson marginal.

### 4.2 Two commutators admit a bounded-density stochastic transport

Disintegrate reference Haar as `p_g(c) dc H_c(dv)`. Define the Markov kernel
`K(v,dv')=H_{-C_g(v)}(dv')`. It reverses C_g exactly and its output law has density

\[
 \frac{d(HK)}{dH}(v)=\frac{p_g(-C_g(v))}{p_g(C_g(v))}.
\tag{QT4.2}
\]

For g=2 this ratio is `(pi+theta)/(2 pi-theta)` and lies in `[1/2,2]`.
The kernel is stochastic: its square resamples within the original word fiber;
it is not a deterministic involution. Together with s->-s it preserves the
corrected word `u=s C_g(v)`. For a reference density `W(u)` this realizes the
known ETD28 `1/3` signed channel by actual transport rather than just a density
formula. That known numerical constant is not a new result here.

### 4.3 The exact price under the actual law

If actual original variables have been put in such coordinates, write their
**entire** density as `W(z,s C_g(v)) R_s(z,v) dnu(z) dH(v)`, with R including
every remaining original interaction. Let

\[
 r_s(z,u)=\mathbb E_H[R_s(z,v)\mid C_g(v)=s u].
\]

Then the exact signed scalar is

\[
 b=\frac{\int W(z,u)[p_g(u)r_+(z,u)-p_g(-u)r_-(z,u)]\,du\,d\nu(z)}
 {\int W(z,u)[p_g(u)r_+(z,u)+p_g(-u)r_-(z,u)]\,du\,d\nu(z)}.
\tag{QT4.3}
\]

The optimally compressed fiber proposal samples the opposite **actual** fiber
law `R_{-s} H_{-s u}/r_{-s}(z,u)`, not H alone. Its parity-transport entropy is
QT1's K applied to the posterior odds `p_g(u)r_+ / [p_g(-u)r_-]`.
This can remove nuisance fiber fluctuations, but computing/bounding these actual
r_s is precisely the missing dynamic input. Merely choosing four link variables
and defining R by division is a tautological factorization, not an embedding with
a controlled residual. No actual holonomies have been assumed independent Haar.

**Concurrent integration update.** ETD31 at `0329d83a` now constructs a specific
actual conditional joint law of many long bare holonomies whose density lies
between `e^{-Lambda}` and `e^{Lambda}` times product Haar (its R1/R2). Applying
its R4 gives an actual word-reversal shape cost at most
`2 Lambda + 2 atanh(3^{-k})` for `2k` commutators. This supplies a controlled
realization for that specified choice of coordinates, so the preceding warning
must not be read as denying it. The sector masses are still retained, and an
actual *label plus word* reversal also pays `E K(b_{R0})`. Its precise conditional
chain rule overlaps independently with QT1 and the actual-fiber compression
here; it is not a second proof of small physical b. QT2 moves some variables in
its full retained complement R, and therefore is not excluded by its fixed-R
decoder. Sources admitted by QT2 need not be independent of the long-loop
private links; combining the results requires the intersection of source
contracts or that paper's explicitly paid source extension.

## QT5. No smooth exact center-shift diffeomorphism, even with many commutators

QT4's bounded marginal density for g=2 might suggest implementing it by an
everywhere smooth invertible normalizing flow. This is impossible if the flow
must reverse the word pointwise.

**Theorem.** For every integer `g>=1`, no global C^1 diffeomorphism T of
`SU(2)^{2g}` satisfies `C_g(Tv)=-C_g(v)` everywhere, or Haar-almost everywhere.

**Proof of the differential fact.** Put `C_i=[A_i,B_i]`, `D_i=C_1...C_i`.
For left variations of A_i by X and B_i by Y, the right-trivialized derivative
of the full word has blocks

\[
 \operatorname{Ad}_{D_{i-1}}(I-\operatorname{Ad}_{C_iB_i})X,
 \quad
 \operatorname{Ad}_{D_{i-1}}(\operatorname{Ad}_{A_i}-\operatorname{Ad}_{C_i})Y.
\tag{QT5.1}
\]

Let Z annihilate this derivative and put `Z_i=Ad_{D_{i-1}^{-1}} Z`. The two
annihilator equations imply

`Ad_{C_i B_i} Z_i=Z_i`,
`T_i:=Ad_{A_i^{-1}}Z_i=Ad_{C_i^{-1}}Z_i`.

The first equality says B_i fixes T_i. Since `Z_i=Ad_{A_i}T_i=Ad_{C_i}T_i`,
using `C_i=A_i B_i A_i^{-1} B_i^{-1}` and canceling `Ad_{A_i}` shows A_i also
fixes T_i. Thus `Z_i=T_i=Z_{i+1}` and every A_i,B_i fixes the same Z. Conversely
any such common fixed Z annihilates QT5.1. Therefore

\[
 \operatorname{rank}dC_g
 =3-\dim\{Z\in\mathfrak{su}(2):\operatorname{Ad}_{A_i}Z
 =\operatorname{Ad}_{B_i}Z=Z\ \forall i\}.
\tag{QT5.2}
\]

For SU(2), a nonzero common Z forces all inputs into its common U(1) centralizer,
so every commutator is I. Hence all critical values are I. In particular -I is
a regular value. At the all-identity tuple, however, `dC_g=0`. Differentiating
the alleged identity at this tuple, and using invertibility of dT, forces the
derivative at its image (whose word is -I) to vanish, a contradiction. If the
identity only holds almost everywhere, continuity and full support of Haar
extend it everywhere. This proves the theorem.

This differential statement is also the SU(2) instance of the moment-map image/
stabilizer relation in Alekseev–Malkin–Meinrenken, Proposition 4.1(3), with the
internally fused double and fusion product; the proof above is elementary and
does not require importing their symplectic machinery.

The theorem is distinct from QT4's density obstruction: that obstruction vanishes
at g=2, while this smoothness obstruction remains for all g. It does not rule out
the stochastic conditional kernel, measurable maps, maps with singular seams,
or smooth maps that change the corrected word and explicitly pay that change
in the actual Wilson weight. The paired toron proposal QT2 is of the last type:
it is smooth in the link variables for fixed h, but is not an exact central
word reversal away from the displayed flat control.

## Appendix A. Actual whole-seam root integration — inherited adapter, no new cycle

Choose one X seam link as an anchor in the tree frame. Set `g=q_anchor`,
`V_j=g^{-1}q_j`, with the anchor V equal to I. This is an exact Haar coordinate
factorization `prod_j dq_j=dg prod_{j!=anchor} dV_j`. Conditional on the complete
exterior, all V, and all Y, each plaquette contains zero or two X links. Its
dependence on g is therefore quadratic in the four real components of g.
Constants can be included as multiples of `|g|^2`. The full action is exactly
`g^T H_s g`, for a real symmetric four-by-four matrix, and the actual root factor
is the Bingham integral `B(H_s)=int_{S3} exp(g^T H_s g) dg`.

This reuses the existing ETD16/17 free-root theory, not a fixed-endpoint shortcut.
In particular, if `H_+ - R^T H_- R=c I`, the root log ratio is exactly c.
More generally it is bounded in absolute value by
`min_R ||H_+-R^T H_-R||op=max_j |lambda_j(H_+)-lambda_j(H_-)|`, with ordered
eigenvalues. A matching R can be chosen in SO(4). Because R depends on the frozen
shapes and Y, not on g, `g->R g` is genuinely conditional-Haar-preserving; its
nonlinear expression back in the original X links does not invalidate this.

In the coherent identity exterior with every X=g and every Y=h, the only
nonconstant action is `s t Re[g,h]`, `t=beta M`. If `h=cos(phi)+n sin(phi)`, its
matrix has eigenvalues `(1,1,cos(2phi),cos(2phi))`, and

\[
 \int dg\,e^{s t\operatorname{Re}[g,h]}
 =e^{s t\cos^2\phi}\frac{\sinh(t\sin^2\phi)}{t\sin^2\phi}.
\]

Thus its exact conditional root log ratio is `2t cos^2(phi)`. Integrating h
recovers the ETD28 reference bias `(cosh t-I_0(t))/sinh t`, tending to one.
This audit explains why moving one root, or having equal classical minima, is
not by itself a uniform unsigned comparison. It does not assign a probability
to coherent shapes under the interacting exterior law.

## Routing and evidentiary limits

The concrete new actual-law candidate is **P1-ACTUAL-PAIRED-TORON-SIGNED-REJECTION**:
bound `E[s(1-A)]` in QT2 under the actual source/label mixture, or obtain enough
actual acceptance to meet the required finite physical bias. QT2.3 identifies
the exact surviving transverse tensors and target-corner costs. Alternatively,
construct a less expensive triangular/shape-conditioned transport and keep its
Jacobian and complete mixed factors. QT1 excludes using existence alone as the
estimate; QT3–5 specify additional quotient, orientation, density and smoothness
requirements for such an attempt.

The executable checks validate finite algebra, quaternion/lattice geometry,
transport identities and derivative ranks. They are not interacting Gibbs
samples, interval proofs, continuum estimates, Lean proofs or external review.
The four new cycles and the inherited QT3 guard provide finite constructions
and negative controls; none proves
the nonperturbative occupation or signed cancellation required by P1.
