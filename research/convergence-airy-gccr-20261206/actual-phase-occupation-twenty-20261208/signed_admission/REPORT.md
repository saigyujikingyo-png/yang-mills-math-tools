# Full-target star integration and signed admission

Baseline: `10e058e3b34d2b09ab4b1ede226e79eb94182a45`. Date: 2026-12-08.
Gate: `P1-ACTUAL-WORD-FIBER-SIGNED-CAPACITY`, feeding actual phase occupation.
Author scope: the `signed_admission` stream; no outside-model review, Lean
certificate, interval enclosure, or Wilson Gibbs sampling is asserted.

## Status and exact scope

SA1--SA5 below are **PROVED-DRAFT**, with the inherited actual energy
theorem and all displayed source/geometry hypotheses retained. Their
initial retained variable contains
the actual SU(2) link lifts and every other twist label. The construction
is invariant under ordinary vertex gauge transformations. It is not
automatically a function of the separate SO(3) projection of every link.
Summing those remaining center lifts is a further integration, treated
explicitly in later returns. Strong conditional class identification
does not imply a large unconditional class bias: two exterior posterior
islands can have equal mass. The actual physical signed capacity, phase
occupation and continuum mass gap remain open.

The new geometry differs from ETD27's independent stars inside bands
away from crossings and from WG4's fully covering but interacting
three-seam region. It independently integrates a link from **every**
canonical target face, including the crossing positions. No Wilson
interaction is deleted.

## SA1 — a complete target stack with independent private stars

### Hypotheses and incidence

Work on the rectangular periodic four-dimensional lattice with all
periods `N_mu >= 4`, and `N_0,N_1` even. Set `M=N_0 N_1`. The canonical
target cocycle `t_23` consists of the orientation-(2,3) faces with lower
coordinates `x_2=N_2-1, x_3=N_3-1`, one at each
`y=(x_0,x_1)`. The target sign is `s=(-1)^m`.

For each `y`, choose the positive direction-2 link starting at

\[
 x_2=N_2-1,\qquad
 x_3=\begin{cases}N_3-1,&x_0+x_1\equiv0\pmod2,\\
                   0,&x_0+x_1\equiv1\pmod2.
       \end{cases}
\tag{SA1.1}
\]

Call this set `P`. Every target face has direction-2 edges at the two
listed values of `x_3`; exactly one is selected. A face can have two
private links only when both are direction-2 links. For a (0,2) or
(1,2) face, its two candidate links have opposite transverse parity,
so they are selected at different `x_3` levels. For a (2,3) face at
fixed `y`, only one direction-2 link in the entire `x_3` circle is
selected. Other orientations contain no private link. Thus:

1. Every target face contains exactly one private link.
2. Every original face contains at most one private link.
3. Each private link belongs to exactly six faces, and these incident
   face sets are disjoint for distinct private links. Their union `I(P)`
   has `6M` faces.

Evenness of `N_0,N_1` is needed at the periodic parity join. No evenness
of `N_2,N_3` is needed for this construction.

### Exact common law, sources and retained information

Retain

\[
 R=(\{U_e:e\notin P\},k),
\]

where `k` denotes **all** other twist labels, not only the labels of
faces adjacent to `P`. Assume the bare target prior is equal at every
fixed `k`: `pi(k,+)=pi(k,-)`. A nonnegative source `g(R)` is permitted
in SA1. It must be independent of `s` and of every private link;
otherwise it stays inside the corresponding integral and the product
formula below need not hold. A cap depending on private links is not
discarded. The source-free energy statement in SA2 has narrower scope.

After moving each private link to a fixed orientation, its action is

\[
 u_e\cdot H_{e,s},\qquad H_{e,s}=B_e+s\beta v_e,
 \quad B_e=\beta\sum_{j=1}^{5}v_{ej},
 \quad |u_e|=|v_e|=|v_{ej}|=1.
\tag{SA1.2}
\]

All signs from `k` and all boundary transporters are included in the
five corrected staples and the target staple. Each original term is
present exactly once. Since no face contains two private links, their
integrals are truly conditionally independent. Normalized Haar gives

\[
 F_0(h)=\int_{S^3}e^{h u_0}\,du=\frac{2I_1(h)}h,
 \quad F_0(0)=1,\quad \phi(h)=\log F_0(h).
\tag{SA1.3}
\]

This is the fundamental Wilson single-link formula; its conditional
staple law is explicit in Bazavov--Berg--Heller, hep-lat/0510108, Sec. II,
and its one-dimensional integral follows from DLMF 10.32.2 at `nu=1`.

Let `dnu(R)` include the original outside Haar measure, all other-label
priors, `g(R)` and every face outside `I(P)`. Since all target faces are
covered, that outside action is independent of `s`. With the common
normalizer defined by the displayed integral,

\[
 d\mu(s,R)=Z_{\rm sum}^{-1}K_s(R)\,d\nu(R),\qquad
 K_s(R)=\prod_{e\in P}F_0(h_{e,s}),\qquad
 Z_{\rm sum}=\int(K_++K_-)\,d\nu.
\tag{SA1.4}
\]

An equal factor `1/2` in the target prior can be included in `dnu` and
then cancels in this normalization. There is no classwise renormalization.

Define

\[
 \ell_e(R)=\tfrac12[\phi(h_{e,+})-\phi(h_{e,-})],\quad
 L(R)=\sum_{e\in P}\ell_e(R),\quad
 C(R)=\prod_e\sqrt{F_0(h_{e,+})F_0(h_{e,-})}.
\tag{SA1.5}
\]

Then `K_s=C exp(sL)` and the **actual** retained marginal is

\[
 d\mu_R=\frac{2C(R)\cosh L(R)}{Z_{\rm sum}}\,d\nu(R).
\]

Consequently,

\[
 \boxed{\mathbb E[s\mid R]=\tanh L(R),\qquad
 b=\mathbb E_{\mu_R}\tanh L.}
\tag{SA1.6}
\]

For any finite retained source family `f_a(R)`, its exact signed and
unsigned matrices are

\[
 A_{ab}=\mathbb E_{\mu_R}[\tanh L\,\overline{f_a}f_b],\qquad
 B_{ab}=\mathbb E_{\mu_R}[\overline{f_a}f_b].
\tag{SA1.7}
\]

This preserves the scalar channel `f=1` and does not assert a small
source-compressed norm. Private-dependent source families require their
own unnormalized Haar integrals.

The derivative `phi'(h)=I_2(h)/I_1(h)=A(h)` lies in `[0,1]`, by the
positive tilted-sphere representation. Hence

\[
 |\ell_e|\le\beta,\qquad |L|\le\beta M.
\tag{SA1.8}
\]

Indeed `|h_{e,+}-h_{e,-}|<=2 beta`. Also `sign ell_e=sign(B_e dot v_e)`
because `h_+^2-h_-^2=4 beta B_e dot v_e` and `phi` is strictly increasing
away from zero. These Gram quantities are ordinary gauge invariants.

## SA2 — actual mean energy gives nearly maximal reverse-label information

SA1 alone provides no distributional estimate. A large KL divergence
alone does not force a small bounded overlap (the ASR20 RT1 example is
retained). The new step is a pointwise likelihood lower bound coupled
with the already available **bounded** maximum work `2 beta M`.

### A geometric inequality

Let `v_1,...,v_5,t` be unit vectors, `B=sum_j v_j`, and
`D=sum_j(1-v_j dot t)=5-B dot t`. Then

\[
 |B+t|-|B-t|\ge 2-D.
\tag{SA2.1}
\]

Put `b=B dot t` and `r^2=|B|^2-b^2<=25-b^2`.
If `b<=1`, the right side `b-3` is at most `-2`, while the norm
difference is at least `-2`. If `1<=b<=3`, the difference is nonnegative
and `b-3<=0`. If `3<=b<=5`, the difference decreases as `r^2` increases,
so it is at least

\[
 f(b)=\sqrt{26+2b}-\sqrt{26-2b}.
\]

Here `f(5)=2` and `f'(b)<=1/6+1/4<1` on `[3,5]`, so
`f(b)>=b-3`. This proves (SA2.1).

For six unit staples `w_i`, any unit `u`, and
`E=sum_i(1-u dot w_i)`,

\[
 D_{\rm all}:=\sum_{i<j}(1-w_i\cdot w_j)\le6E,
 \qquad 6E-D_{\rm all}=\tfrac12|\sum_iw_i-6u|^2.
\tag{SA2.2}
\]

Use `w=(v_1,...,v_5,t)`. The `D` in (SA2.1) is a subset of the
nonnegative terms of `D_all`. It follows that

\[
 \beta|B+t|-\beta|B-t|\ge2\beta-6\beta E.
\tag{SA2.3}
\]

### A Bessel inequality, with proof

DLMF 10.29.1--2 gives

\[
 A'=1-A^2-3A/h,\qquad A(h)=I_2(h)/I_1(h).
\]

For all `h>0`,

\[
 0\le A(h)\le1,\qquad A(h)\ge1-\frac{3}{2h}.
\tag{SA2.4}
\]

The latter bound is automatic for `h<=3/2`. For larger `h`, compare
with `y(h)=1-3/(2h)`. At a possible first downward crossing `A=y`,
the Riccati equation gives `A'-y'=3/(4h^2)>0`, preventing that
crossing. Since `A(3/2)>0=y(3/2)`, the bound follows. The upper and
nonnegative bounds follow from the tilted-sphere expectation.

### Uniform true-class log-likelihood bound

For the original realized private link `u_e` and true label `s`, put
`t=s v_e` and let

\[
 E_e=\sum_{p\ni e}\delta_p
 =\sum_{j=1}^5(1-u_e\cdot v_{ej})+(1-u_e\cdot t),
 \quad \delta_p=1-\tfrac12\operatorname{Tr}(\eta_{k,s,p}U_p).
\]

Then, for every configuration and every `beta>0`,

\[
 \boxed{s\ell_e\ge\beta-3\beta E_e-c_0,
 \qquad c_0=\tfrac34\log2.}
\tag{SA2.5}
\]

To prove this, first suppose `E_e<=1`. The true resultant has projection
`beta(6-E_e)` onto `u_e`; the false resultant has projection
`beta(4-E_e+2 delta_target)`. Their norms therefore lie between
`3 beta` and `6 beta`. If the true norm exceeds the false norm,
integrating (SA2.4) costs at most `(3/2)log2` relative to their norm
difference. If the order is reversed, the upper bound `A<=1` gives
the stronger lower bound by the norm difference itself. Apply (SA2.3)
and divide by two. If `E_e>1`, (SA1.8) gives `s ell_e>=-beta`, which
is stronger than the claimed right side. This covers all cases,
including vanishing resultants.

Since the six-face stars are disjoint,

\[
 \boxed{sL\ge\beta M-3\beta\sum_{p\in I(P)}\delta_p-c_0 M.}
\tag{SA2.6}
\]

### Original-law averaging; no reflection positivity

Now remove the source and assume the fixed common twist prior has
positive untwisted mass and equal target priors at fixed other labels.
Use an actual-law energy estimate

\[
 \mathbb E_\mu\delta_p\le C_E(\beta,V)/\beta
\tag{SA2.7}
\]

for every orientation. In particular the inherited
`etd30-signed-transport-20261208/root/R1-PERIODIC-TREE-ENERGY.md`,
R1.3--R1.5, proves this without reflection positivity, with

\[
 C_E=96+3\log(16/\pi)-6\log c
 +\frac{12\log\beta-3\log(16/\pi)-2\log c-2\log\pi_0}{V},
 \qquad c=\frac8{3\pi^3},\quad\beta\ge1.
\tag{SA2.8}
\]

The orientation-safe denominator is `V`, not the number of faces.
The result is not silently extended to a source-tilted law or every
frozen exterior. On the specified refinement path `C_E=O(1)`.

Let `C_0=18C_E+c_0`. Averaging (SA2.6) in the original same law gives

\[
 \mathbb E_\mu[sL]\ge\beta M-C_0M.
\tag{SA2.9}
\]

All expectations of functions of `(s,R)` agree with the exact marginal
(SA1.4); no ratio of rare class masses has entered this step.

Define label reversal `J(s,R)=(-s,R)`. Then

\[
 \boxed{D(\mu_{s,R}\Vert J_*\mu_{s,R})
 =2\mathbb E_\mu[sL]\in[2\beta M-2C_0M,\ 2\beta M].}
\tag{SA2.10}
\]

The lower endpoint may be replaced by zero if negative. Thus this
relative entropy is asymptotically its maximal possible value on any
path with `C_E=O(1)` and `beta->infinity`. This is an integrated
likelihood statement, not a raw-link action difference.

### Bounded overlaps and admission obstruction (corollaries, zero new cycles)

For `0<theta<1`, Markov's inequality applied to the nonnegative
variable `beta M-sL` yields

\[
 \Pr_\mu\{sL\le(1-\theta)\beta M\}
 \le\min\{1,C_0/(\theta\beta)\}=:q_\theta.
\tag{SA2.11}
\]

The event `|L|<=(1-theta)beta M` is included in this event independently
of the label. Therefore the actual harmonic and common overlaps obey

\[
 \begin{aligned}
 U&:=\mathbb E_{\mu_R}\operatorname{sech}^2L
 \le q_\theta+4e^{-2(1-\theta)\beta M},\\
 1-\operatorname{TV}(\mu,J_*\mu)
 &=\mathbb E_{\mu_R}(1-|\tanh L|)
 \le q_\theta+2e^{-2(1-\theta)\beta M}.
 \end{aligned}
\tag{SA2.12}
\]

Both may be capped at one. The optimum prediction error for `s` from
`R` is one half the second expression. The exact normalizer in (SA1.4)
is used throughout. The reason this conclusion escapes the RT1
counterexample is that (SA2.9) is close to a *uniform maximum*, not
merely a statement that KL diverges.

Any exact class-flipping lift that fixes this entire `R` has marginal
law `J_*mu`; data processing hence pays at least (SA2.10). Resampling
the private conditional law can attain that marginal cost, but cannot
erase retained information. This is a new quantitative application of
ASR20's fixed-retained-map entropy principle, not a new principle or
a separately counted cycle.

None of these statements implies `|b|` is close to one. For instance
equal masses near `L=+beta M` and `L=-beta M` have strong class
predictability and zero signed mean. The remaining research problem is
precisely the weight and signed cancellation between those islands,
or an integration/transport that genuinely removes their record.

## SA3 — one fixed-degree, label-independent Wilson source still locks

The next obstruction concerns a genuinely narrower gate. SA2's optimal
nonlinear predictor might require an uncontrolled source cutoff. It
therefore does not by itself obstruct a *specified finite* source
space. The representation mechanism retrieved from Baez,
`gr-qc/9411007`, Sec. 2 and Lemmas 1--3, is that a traced fundamental
loop is a finite gauge-invariant matrix-coefficient contraction. The
following actual-law construction needs no representation tail.

### An explicit source independent of every twist label

Use the private link at
`x=(0,0,N_2-1,N_3-1)`, in direction 2. Its target face `p_t` is the
canonical (2,3) wrap face. Choose the adjacent (0,2) pivot face `p_0`
with lower coordinate `x_0=0`. That face is **not** in `t_02`, whose
canonical lower coordinate would be `N_0-1`, and it is in no other
orientation's stack. Thus its corrected sign is one for every `k,m`.
The target face has sign `s` and no other-label sign.

Orient both three-link staples to the private link convention and write
them `v_t(R),v_0(R)`. Define

\[
 G(R)=v_t(R)\cdot v_0(R)
 =\tfrac12\operatorname{Tr}U_{\partial(p_t\cup p_0)}.
\tag{SA3.1}
\]

The union is a bent two-face disk. Its boundary has six distinct retained
links; the shared private link cancels. The orientation of the trace can
be chosen either way because SU(2) traces are real. All these retained
links are outside `P`, by SA1's incidence result. Hence `G` is:

* the same function at the same `R` for both target labels;
* independent of every other twist label `k`;
* invariant under ordinary vertex gauge transformations;
* a fixed six-link fundamental Wilson loop, with link representation
  degree at most one and no omitted Peter--Weyl tail;
* bounded by `|G|<=1`.

For the original private link `u`, put `t=s v_t`. The triangle inequality
in Euclidean quaternion coordinates gives the pointwise estimate

\[
 \boxed{0\le1-sG=\tfrac12|t-v_0|^2
 \le |t-u|^2+|u-v_0|^2
 =2(\delta_{p_t}+\delta_{p_0}).}
\tag{SA3.2}
\]

Using only the actual source-free energy bound (SA2.7),

\[
 \boxed{c:=\mathbb E[sG]\ge1-4C_E/\beta.}
\tag{SA3.3}
\]

This uses the same common normalizer as SA1, without separately dividing
by either class mass. It is not a frozen-exterior estimate or a Haar
reference expectation.

### Actual finite-source compression

Let `V=span{1,G}` as a subspace of the actual `L^2(mu_R)` and let
`T_V=P_V M_{tanh L} P_V`, the compression of the true conditional sign
operator. Equivalently, in any basis use the exact matrices
`A_ab=E[s conjugate(f_a)f_b]` and `B_ab=E[conjugate(f_a)f_b]`, with
the inverse on the support of `B`. Cauchy--Schwarz for the operator norm
gives, whenever `c>0`,

\[
 \boxed{\|T_V\|\ge\frac{|\langle1,T_VG\rangle|}
 {\|1\|_2\|G\|_2}
 =\frac{c}{\sqrt{\mathbb E G^2}}
 \ge1-4C_E/\beta.}
\tag{SA3.4}
\]

If the right side is negative the trivial lower bound zero applies.
This is an **actual finite-source obstruction**, not an arbitrarily
chosen countermodel. It persists even if the scalar `b=E s` is small;
the off-diagonal `E[sG]` carries the information.

The two nonnegative square sources `|1+G|^2` and `|1-G|^2` give another
explicit formulation. With `A_+-A_-=4c` and
`B_++B_-=2(1+E G^2)`, at least one nonzero square source has

\[
 \frac{|A_\pm|}{B_\pm}
 \ge\frac{2c}{1+\mathbb E G^2}\ge c.
\tag{SA3.5}
\]

No lower bound on the smaller individual class or source mass is used.

### What this does and does not exclude

Any claimed signed admission theorem uniform over a finite lattice
source family containing these two functions fails to have a contraction
bounded away from one along `C_E=O(1), beta->infinity`, while retaining
this entire microscopic complement. It cannot be rescued merely by a
fixed representation cutoff or by improving the source Gram normalizer.

The source is microscopic and attached to the canonical defect stack.
This calculation does **not** prove that it belongs to every previously
prescribed renormalized continuum source family, a source family kept
away from the stack, or a source space already quotiented by independent
center changes on retained links. Those are different contracts. In
particular its ordinary gauge invariance does not make it linkwise
SO(3)-measurable. The next return must audit that quotient, rather than
quietly discarding this exact source component.

## SA4 — an erased scalar can leave an order-one signed matrix fiber

SA3's witness is not a function of separate projective links. This does
not license deleting the source when passing to that quotient. We
retrieved the conditional orthogonal-projection/module mechanism in
Tao's original 247A lecture notes, Sec. 3, pp. 6--7. The new return is
the quantitative defect below for the **actual** source constructed in
SA3, not the general tower identity itself.

### Exact center-fiber message

Let `Q=(pi(U_e):e notin P,k)`, where `pi:SU(2)->SO(3)` is the
individual link quotient. Choose measurable lifts `u_e(Q)` and write
each retained link as `epsilon_e u_e(Q)`. The original retained Haar
law disintegrates as projective Haar times the **uniform reference**
sum over center lifts. Its posterior is not uniform: by (SA1.4),

\[
 p(s,\epsilon\mid Q)\ \propto\
 e^{S_{\rm out}(\epsilon u(Q),k)}\,
 K_s(\epsilon u(Q),k),
\tag{SA4.1}
\]

with any permitted original source included if present. All finite
center sums and all label weights use one common normalizer. No
center-dependent term is averaged independently of this weight.

Let `A` be the six retained edges of SA3's loop and

\[
 X=\prod_{e\in A}\epsilon_e,\qquad
 g_0(Q)=G(u(Q)),\qquad G=g_0(Q)X.
\]

Define under the actual posterior

\[
 b_Q=\mathbb E[s\mid Q],\quad
 c_Q=\mathbb E[X\mid Q],\quad
 d_Q=\mathbb E[sX\mid Q].
\]

The exact two-source messages for `f=(1,G)` are

\[
 C(Q)=\mathbb E[ff^{\mathsf T}\mid Q]
 =\begin{pmatrix}1&g_0c_Q\\g_0c_Q&g_0^2\end{pmatrix},\quad
 D(Q)=\mathbb E[sff^{\mathsf T}\mid Q]
 =\begin{pmatrix}b_Q&g_0d_Q\\g_0d_Q&b_Qg_0^2\end{pmatrix}.
\tag{SA4.2}
\]

In particular their scalarized difference is exactly

\[
 N(Q):=D(Q)-b_QC(Q)
 =\begin{pmatrix}0&g_0(d_Q-b_Qc_Q)\\
                  g_0(d_Q-b_Qc_Q)&0\end{pmatrix}.
\tag{SA4.3}
\]

On a fiber with `g_0!=0`, the generalized eigenvalues of `(D,C)` are

\[
 \frac{b_Q+d_Q}{1+c_Q},\qquad
 \frac{b_Q-d_Q}{1-c_Q}.
\tag{SA4.4}
\]

These are the two exact posteriors `E[s|Q,X=+1]` and
`E[s|Q,X=-1]`; a zero-probability branch is removed rather than
divided by zero. At finite beta and a source-free full-support law,
both center branches have positive probability. Formula (SA4.4)
identifies the residual information as a **single loop-center bit**,
with the remaining variables already marginalized in their actual law.

Changing the measurable lift section changes `g_0` and `X` by the same
sign and changes `c_Q,d_Q` accordingly. Both matrices, their generalized
eigenvalues and the defect are unchanged. Uniformly summing the bare
character `X` would give zero, but doing so in (SA4.1) would be a change
of measure, not this quotient.

### Quantitative matrix loss if the coarse scalar is small

Set `epsilon=4C_E/beta`, `a=E|b_Q|`, and `B=E C`. Under the same
source-free law as SA3,

\[
 \mathbb E N_{01}
 =\mathbb E[sG]-\mathbb E[b_Q\,\mathbb E(G\mid Q)]
 \ge1-\epsilon-a.
\tag{SA4.5}
\]

Therefore, whenever the right side is positive,

\[
 \boxed{\big\|B^{-1/2}(\mathbb E D-\mathbb E[b_QC])B^{-1/2}\big\|
 \ge\frac{1-\epsilon-a}{\sqrt{\mathbb E G^2}}
 \ge1-\epsilon-a.}
\tag{SA4.6}
\]

The inverse is on the support of `B`. This follows by testing the
bilinear form on the original source vectors `1,G`; no lower bound
on a rare class mass or a small Gram eigenvalue is needed. Thus even
a successful proof `E|b_Q|=o(1)` cannot replace the full signed source
message by the coarse scalar times the even message: the error in the
original source normalization then tends to at least one.

There is also a genuine actual-fiber occupation conclusion. Put

\[
 n(Q)=\|C(Q)^{-1/2}N(Q)C(Q)^{-1/2}\|
\]

on the support, with `n=0` when the source space is zero. Since
`-C<=D<=C`, one has `n<=1+|b_Q|<=2`; and by a bilinear test,
`|N_01|<=n sqrt(C_00 C_11)<=n`. Hence

\[
 \mathbb E n\ge1-\epsilon-a,\qquad
 \boxed{\Pr\{n>t\}\ge
 \max\{0,(1-\epsilon-a-t)/(2-t)\},\quad0<t<2.}
\tag{SA4.7}
\]

For example, if the coarse scalar is erased asymptotically, fibers with
signed-message defect greater than `1/2` have limiting lower mass at
least `1/3`. This is an occupation statement under the original
interacting marginal, not an independent-fiber model. Its role is an
obstruction to **scalarizing** the fixed source problem; it is not the
desired favorable phase-occupation estimate.

Finally `G^2` is projective-measurable and

\[
 \mathbb E(s-G)^2\le2\epsilon.
\]

The estimator `sign(g_0)X` misclassifies only if `1-sG>=1`, so its
actual error is at most `epsilon`. Removing the local center bit can
erase a scalar statistic while retaining almost all class information
in the source fiber. A valid subsequent admission proof must specify
which source bits are excluded, transported, or retained as matrices.

## SA5 — exact source-current homology separates the two-face detector

SA4 does not tell us which *specified* source classes can avoid that
microscopic center bit. We retrieved Alexandru--Haymaker,
`hep-lat/0002031v1`, Sec. 2 (finite center-character constraints),
Sec. 5 (Wilson surface factors), and Appendix C (twist cosets). The
global constraint is essential on a torus. The following adaptation
keeps the original source and label sum and is valid before or after
the private continuous integration by finite-volume Fubini.

### A complete, signed source-current formula

For this calculation only, disintegrate **all** original links into
projective coordinates `q_e` and center signs `epsilon_e`. Choose
measurable lifts `u_e(q)` and write

\[
 U_e=\epsilon_e u_e(q),\quad
 \tau_p(q)=\tfrac12\operatorname{Tr}u_{\partial p}(q),\quad
 z_p(q)=\tanh(\beta\tau_p(q)),\quad
 H_\beta(q)=\prod_p\cosh(\beta\tau_p(q)).
\tag{SA5.1}
\]

The original Haar measure is projective Haar times the normalized
finite center sum. Other labels `k` have their original prior `pi_k`;
their canonical cocycle is `c_k`. The target prior is `1/2` at fixed
`k`. No source is placed into the base law in the formulas below;
source products appear explicitly in the numerators.

First consider source components with a single center character,

\[
 f_a(s,\epsilon u(q),k)
   =s^{r_a}\epsilon_{A_a}g_a(q,k),\qquad
 \epsilon_A=\prod_{e\in A}\epsilon_e,\quad r_a\in\{0,1\}.
\tag{SA5.2}
\]

The original target-independent contract has `r_a=0`. Fixed-representation
spin networks have such center characters; finite sums are handled by
expanding every pair of components. This operation is exact and does
not discard cross terms. General sources need their complete finite
center Fourier expansion and any separate continuous representation
approximation bound; no tail control is asserted here.

Let `N_ab^(j)` denote the unnormalized integral with insertion
`s^j conjugate(f_a) f_b`, `j=0,1`. A face set `F` is a binary two-chain,
its boundary `partial F` is the set of edges occurring an odd number of
times, and angle brackets denote binary cochain pairing. Expanding
each original Boltzmann factor and summing **all** center links and
the actual target label gives

\[
 \boxed{
 N_{ab}^{(j)}=
 \sum_k\pi_k\int dq\,H_\beta(q)\,\overline{g_a(q,k)}g_b(q,k)
 \sum_{\substack{\partial F=A_a\triangle A_b\\
          \langle t,F\rangle=j+r_a+r_b}}
 (-1)^{\langle c_k,F\rangle}\prod_{p\in F}z_p(q).
 }
\tag{SA5.3}
\]

Every parity on the right is modulo two. To prove it, use

\[
 e^{\beta(-1)^{c_{k,p}}s^{t_p}\epsilon_{\partial p}\tau_p}
 =\cosh(\beta\tau_p)
 [1+(-1)^{c_{k,p}}s^{t_p}\epsilon_{\partial p}z_p].
\]

For a chosen face set `F`, the center sum is zero unless
`partial F=A_a triangle A_b`; the target sum is zero unless its
remaining exponent `j+r_a+r_b+<t,F>` is even. In the surviving case
each normalized sum equals one. This proves all normalization factors
in (SA5.3).

With `f_0=1`, the full original partition function is
`Z_sum=N_00^(0)`, and

\[
 B_{ab}=N_{ab}^{(0)}/Z_{\rm sum},\quad
 A_{ab}=N_{ab}^{(1)}/Z_{\rm sum},\quad
 b=N_{00}^{(1)}/N_{00}^{(0)}.
\tag{SA5.4}
\]

An overall equal-prior convention changes both numerator and denominator
by the same factor. The positive scalar `Z_sum` is not replaced by a
character coefficient or a sourcewise normalizer. Importantly `tau_p`,
and hence `z_p`, can have either sign. This is **not** a positive
polymer probability after freezing projective links. The true positive
law remains the original integral from which it was derived.

### Exact relative-homology selection for an admissible source subclass

Suppose each specified center character has a specified binary filling
`B_a` such that

\[
 \partial B_a=A_a,\qquad |B_a|\le r,\qquad
 \langle t,B_a\rangle=0,\qquad r_a=0.
\tag{SA5.5}
\]

This is an explicit subclass of the **unchanged target-independent**
source contract. Small contractible Wilson loops with chosen fillings
away from the target stack are examples. Noncontractible electric
currents have no such filling and require a different argument; their
coverage is not claimed.

For every term in a signed matrix entry, set

\[
 C=F\triangle B_a\triangle B_b.
\]

Then `partial C=0` and `<t,C>=1`. Any such closed surface obeys

\[
 |C|\ge d_{23}:=N_2N_3.
\tag{SA5.6}
\]

Here is an elementary proof avoiding a hidden topology assumption.
Translate the canonical target cochain to the `(2,3)` face stack at
each possible pair `(x_2,x_3)`. All these `N_2N_3` cochains are
cohomologous: shifting a stack one step is the coboundary of the
intervening seam-link cochain. They therefore all pair once with the
closed `C`. Their supports are disjoint and contain only (2,3) faces,
so `C` contains at least one face from each. This proves (SA5.6).
Consequently every signed term in (SA5.3) satisfies

\[
 \boxed{|F|\ge N_2N_3-|B_a|-|B_b|\ge N_2N_3-2r.}
\tag{SA5.7}
\]

Thus the full scalar is retained, and every signed entry for this
finite source subclass has a nontrivial closed-surface remainder.
This is the precise invariant information that a successful signed
occupation proof has to cancel. It cannot be replaced by independent
local center marginals.

### A genuine but restricted actual-law admission estimate

For a fixed finite geometry and bounded, beta-independent sources
satisfying (SA5.5), `z_p=O(beta)` uniformly in `q`, while
`H_beta=1+O(beta^2)` and `Z_sum(0)=1`. The finite exact expansion gives

\[
 A_{ab}(\beta)=O_{\Lambda,f}(\beta^{N_2N_3-|B_a|-|B_b|})
 \quad(\beta\downarrow0).
\tag{SA5.8}
\]

More precisely every derivative of smaller order at zero vanishes.
If the fixed finite family is linearly independent in the zero-coupling
`L^2` law (product Haar times the **same original other-label prior**
and equal target prior, on that prior's actual support), its
zero-coupling Gram matrix is positive definite. Zero-prior `k` labels
cannot be added to that support to manufacture independence.
Continuity then gives the actual
finite-source estimate

\[
 \boxed{\|B(\beta)^{-1/2}A(\beta)B(\beta)^{-1/2}\|
 =O_{\Lambda,f}(\beta^{N_2N_3-2r})}
\tag{SA5.9}
\]

when the exponent is positive. This is a fixed-geometry, small-beta
admission result for a genuine interacting conditional-free Wilson
law, not for an independent Haar surrogate. The constants are not
uniform in growing geometry. It is a source-resolved application of
standard center-expansion mechanisms, not a new general strong-coupling
theory and not a result on the physical high-beta refinement path.

### Why SA3 survives, and why label dressing is a different contract

For the bare SA3 ribbon choose `B_G={p_t,p_0}`. Then
`partial B_G=A_G`, but `<t,B_G>=1`. In the signed `(1,G)` entry the
face set `F=B_G` is allowed: it is the microscopic two-face channel
which (SA5.5) excludes. In fact the original Haar integral gives

\[
 N_{0G}^{(1)}(\beta)=\beta^2/16+O_\Lambda(\beta^3).
\tag{SA5.10}
\]

Only those two faces can fill that six-edge boundary at order two.
Gauge-tree coordinates on the two-face disk leave independent Haar
holonomies `u,v`; the coefficient is
`E[(Re u)(Re v)Re(uv)]=1/16`, using `E u_0^2=1/4` and zero mixed
coordinates. Both target and pivot signs cancel against the inserted
`s`; other twist labels do not occur on those faces.

For completeness, if one **changes** the source to
`s^{<t,B_a>}f_a`, then the signed condition also forces
`F triangle B_a triangle B_b` to be target-odd. This is a useful
background-covariant identity, but it is a different label-dependent
source protocol. It does not repair the original bare source by fiat.
In a diagonal square source the extra sign squares to one, and only
the off-diagonal source interference can change. The admissible
original-contract result remains precisely (SA5.5).

### New remaining gate

At high beta the surface-selection rule (SA5.7) remains exact, but
`|tanh(beta tau_p)|` is not a small parameter and the surface terms can
have signs. No uniform signed contraction follows. A valid next
attack must prove source-compatible cancellation or occupation for
the actual target-odd closed-surface remainder, preserve all matrix
cross terms and `Z_sum`, and pay the required electric/continuum source
coverage. The center algebra also exists in Abelian controls; it does
not distinguish confinement from a Coulomb phase by itself.

## Verification and remaining returns

The runnable checks and exact/numerical scope are recorded separately.
Five genuine triggered returns have now been derived. Geometry,
matrix-message, center-current and continuous tests are evidence for
their stated finite scopes, not extra cycles. The unresolved task is
the high-beta actual target-odd surface/source cancellation, with full
physical source and spectrum matching.
