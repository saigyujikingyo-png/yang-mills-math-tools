# ETD33-FC — Actual conditional regularity and complete source certificates

2026-12-08. Initial live integration head supplied by the coordinator:
`a2ab6fc7dd543155b6affefe624bcf6f0e9583b8`.

**Status: PROVED-DRAFT**, except where a finite certificate or a conditional
application is explicitly identified. This packet completes five substantive
returns frozen in `TRIGGERS.md`. It builds on ETD30 DS4–DS5 and W4–W5, without
recounting their results. The actual four-dimensional Wilson mass gap remains
**OPEN**.

The main positive result is a full L2 completion theorem. Actual conditional
score bounds provide operator output tails; two endpoint tails complete a
finite matrix estimate. A second theorem combines a preceding regularizing
channel with an actual row-reserve inequality and the finite-frame mass of
its exceptional set. This latter theorem removes the bounded-terminal-source
restriction from the *abstract composition*, provided all three quantitative
inputs are paid in the actual law.

The principal obstruction is also quantitative. A strictly positive smooth
continuous channel can have mean conditional Fisher information at most one,
yet have center-odd eigenvalues approaching one at arbitrarily high frequency.
The construction works on U(1), and a rare-component version of the inherited
smooth SU(2) countermodel has the same property. An average Ward identity is
therefore insufficient for a uniform all-source tail bound.

## 0. Actual-law, symmetry, source, and normalization contract

Let X and Y be compact Riemannian manifolds, finite disjoint unions of them,
or finite products of compact groups with specified metrics. Write dx and dy
for their reference volume measures, including any finite label weights.
Let p(x,y) be a strictly positive smooth probability density. Its marginals
are p_X and p_Y, and

\[
 d\pi_X=p_Xdx,\qquad d\pi_Y=p_Ydy,\qquad
 Pf(x)=\mathbb E[f(Y)\mid X=x].                    \tag{FC0.1}
\]

The law p must be the actual normalized common law under study. It may include
all original center labels, sector priors, twists, exterior weights, endpoint
caps, and already chosen source weights. The scalar normalizer and both actual
marginals are retained. A source or cap depending on a differentiated variable
contributes its derivative to the score. Strict positivity is an explicit
assumption of the displayed smooth formulas; extension to vanishing weights
requires a closability/approximation argument with uniform estimates.
The channel P is fixed before the test amplitude f is varied. If a family of
background source weights changes p, the claimed family conclusion requires
the constants to hold uniformly over that family; keeping one background
fixed is not a proof for all background sources.

P is a contraction from L2(pi_Y) to L2(pi_X). For a signed channel T, the
application below is to the restriction of such a positive lifted P to the
required odd subspaces under measure-preserving involutions. The actual law
and the chosen projectors must respect those involutions. This avoids
differentiating an arbitrary discontinuous sign factor. Alternatively, one
must prove the corresponding derivative identity for a signed kernel itself.

A full positive Markov channel preserves the constant function. Consequently
strict norm inequalities in this packet concern an odd or otherwise specified
physical subspace. On a centered subspace the actual vacuum must be removed
exactly; after half-density conjugation it is sqrt(p_X), not the Haar constant.
Haar spectral projectors do not in general preserve that centered subspace.
Parity gives a clean invariant setting when available.

If there is a retained exterior z and arbitrary sources may adapt to z, all
claims below are fiberwise in the actual conditional law, with uniform or
essential-supremum constants in z. An averaged matrix or derivative budget
controls only the corresponding nonadaptive source class. A projector of
finite rank in each fiber need not have finite rank on the full direct
integral. This distinction is part of the certificate, not a convention that
can be omitted.

The smooth compact setting makes the derivations immediate on a dense domain.
The bounded operator estimates then extend by closure whenever their stated
right-hand sides are finite. Complex sources are allowed; squared gradient
norms and conditional Cauchy–Schwarz are interpreted sesquilinearly.

## 1. FC1 — What average conditional Fisher information actually proves

### Trigger and retrieved mechanism

ETD30 DS5 hides an odd slow mode from every prescribed finite source frame.
W5 requires an actual source-tail estimate before taking a dense-source
limit. The attempted repair “a mean Fisher bound makes all sources regular”
has a quantifier problem. Pollard's arXiv:1107.3797v2, Theorem 7 and its §5
proof, identify the marginal score as the conditional expectation of the
original score. We apply that projection identity directly to the actual
pair law, retaining its conditional variance.

Define the x-scores

\[
 a(x,y)=\nabla_x\log p(x,y),\quad
 m(x)=\nabla_x\log p_X(x),\quad c(x,y)=a(x,y)-m(x).
                                                        \tag{FC1.1}
\]

Differentiation under the integral gives

\[
 m=\mathbb E[a\mid X],\qquad \mathbb E[c\mid X]=0,\qquad
 \nabla Pf=\mathbb E[f(Y)c(X,Y)\mid X].                 \tag{FC1.2}
\]

Let

\[
 I(x)=\mathbb E[|c|^2\mid X=x],\qquad \bar I=\mathbb E I(X).
                                                        \tag{FC1.3}
\]

**Theorem FC1.** For every bounded source amplitude f,

\[
 \int |\nabla Pf|^2d\pi_X\le\|f\|_\infty^2\bar I.       \tag{FC1.4}
\]

Let L_X be the nonnegative self-adjoint operator of the actual weighted
Dirichlet form E_X(g)=int |grad g|² d pi_X. Let Pi_X include every spectral
mode below Lambda>0, so that L_X >= Lambda on its orthogonal complement.
Then

\[
 \|(1-\Pi_X)Pf\|_{L^2(\pi_X)}
 \le\|f\|_\infty\sqrt{\bar I/\Lambda}.                \tag{FC1.5}
\]

**Proof.** Conditional Cauchy–Schwarz in (FC1.2) yields

\[
 |\nabla Pf(x)|^2\le I(x)\,\mathbb E[|f(Y)|^2\mid X=x].
                                                        \tag{FC1.6}
\]

For bounded f the second factor is at most ||f||_infinity². Integrating proves
(FC1.4). The spectral theorem applied to the weighted Dirichlet form proves
(FC1.5). Include all zero modes, one for each disconnected component where
appropriate. \(\square\)

The right-hand side is controlled by the amplitude before any source
renormalization. A sequence with ||f||_2=1 but ||f||_infinity tending to
infinity is not covered by a fixed constant in (FC1.5). This theorem gives
regular output for a bounded source family; it does not complete the L2 unit
ball.

## 2. FC2 — Reverse conditional budgets, and a bounded-mean counterexample

### A usable all-source theorem

Integrating (FC1.6) without discarding the conditional second moment gives

\[
 E_X(Pf)\le\int |f(y)|^2J(y)d\pi_Y(y),\qquad
 J(y)=\mathbb E[I(X)\mid Y=y].                         \tag{FC2.1}
\]

Direct conditional Jensen in (FC1.2) gives another sufficient budget,

\[
 E_X(Pf)\le\int |f(y)|^2R(y)d\pi_Y(y),\qquad
 R(y)=\mathbb E[|c(X,Y)|^2\mid Y=y].                   \tag{FC2.2}
\]

Put C_X=min(||J||_infinity,||R||_infinity). Either finite bound suffices.

**Theorem FC2.** The full operator tail satisfies

\[
 \|L_X^{1/2}P\|^2\le C_X,\qquad
 \|(1-\Pi_X)P\|\le\sqrt{C_X/\Lambda}.                 \tag{FC2.3}
\]

Both integrals int J d pi_Y and int R d pi_Y equal bar I. Their essential
suprema are not bounded by that common mean. Moreover J is a two-leg
quantity: it first averages the score over Y' conditional on X, and then
averages X conditional on a fixed Y. A one-leg identity conditional on Y
does not control this independently redrawn Y'. This is the precise failure
of replacing C_X by an O(beta) mean Ward estimate without further work.

### Quantitative smooth U(1) countermodel

The renewed obstacle is whether finite mean derivative budget might still
prevent *arbitrarily slow high-frequency modes*. DLMF 10.29.3 and 10.40.1
provide the Bessel derivative and large-argument mechanisms for the explicit
construction below. The actual source completion in ETD30 DS5 remains the
countermodel template; the new step is to keep its mean Fisher budget bounded.

Take state (a,theta) in {0,1} times U(1), with stationary law
pi={1-p,p} times probability Haar. For 0<delta<1, eta>0, and odd n, set

\[
 h_0(\theta,\phi)=1,\qquad
 h_1(\theta,\phi)=\frac{e^{\eta\cos(n(\theta-\phi))}}{I_0(\eta)},
\]
\[
 k((a,\theta),(b,\phi))=
 \delta+(1-\delta)\frac{\mathbf1_{a=b}}{p_a}h_a(\theta,\phi),
 \quad p_0=1-p,\ p_1=p.                              \tag{FC2.4}
\]

This is a smooth, strictly positive, reversible Markov density relative to
the *true* pi times pi. Every marginal is pi. The center action adds pi to
the angle, and k is invariant under simultaneous center action.
The unit odd source f=sqrt(2/p) 1_{a=1} cos(n theta) has eigenvalue

\[
 \lambda_n=(1-\delta)A(\eta),\qquad A(\eta)=I_1(\eta)/I_0(\eta).
                                                        \tag{FC2.5}
\]

The conditional Fisher information is zero on flag zero. On flag one,
using the lower bound k >= (1-delta)h_1/p in the nonzero derivative term,

\[
 I(1,\theta)\le(1-\delta)\int\frac{|\partial_\theta h_1|^2}{h_1}\,d\phi
 =(1-\delta)n^2\eta A(\eta).                         \tag{FC2.6}
\]

For the equality, integrate the derivative of
sin t exp(eta cos t) over the circle: eta E_h sin²t=E_h cos t=A(eta).
Consequently

\[
 \bar I\le p(1-\delta)n^2\eta A(\eta).                \tag{FC2.7}
\]

Choose eta=n², p=n^(-4), delta=1/n for odd n>=3. Then

\[
 \boxed{\bar I\le1,\qquad \lambda_n\longrightarrow1,
 \qquad E_X(Pf)=n^2\lambda_n^2\longrightarrow\infty.}  \tag{FC2.8}
\]

The convergence uses A(eta)->1. Every angular cutoff below n misses this
unit source and its entire image. Its amplitude sqrt(2/p) diverges, exactly
as allowed by the distinction in FC1. This is a continuous positive
probability countermodel, not a Wilson law or a U(1) Coulomb calculation.

### The same mean-budget failure on continuous SU(2)

This extension avoids interpreting the circle example as an Abelian-only
artifact. For u=(z_1,z_2) on S3 choose odd N above a prescribed polynomial
cutoff d and let

\[
 w_K(u)=\tanh(K\operatorname{Re}(z_1^N)),\qquad
 h_1(u,v)=1+\alpha w_K(u)w_K(v),\quad0<\alpha<1.       \tag{FC2.9}
\]

As proved in ETD30 DS5, w_K is smooth, center-odd, orthogonal to every
coordinate polynomial of degree <=d, and ||w_K||_2² -> 1 as K -> infinity.
For completeness, at fixed |z_1| it has only nonzero odd multiples of N
in the phase of z_1, whereas such a polynomial has phase frequency at most
d. The zero set of Re(z_1^N) has Haar measure zero, giving the last limit
by dominated convergence. Lazarev–Lieb's original introduction explicitly
does not supply a derivative estimate for smooth annihilators; its complex
phase theorem is not used to assert real kernel positivity here.

Replace h_1 in (FC2.4) by (FC2.9), with Haar measure on SU(2). The rare odd
mode has eigenvalue

\[
 \lambda=(1-\delta)\alpha\|w_K\|_2^2,
\quad
 \bar I\le p\frac{(1-\delta)\alpha^2\|w_K\|_2^2}
 {1-\alpha}\int|\nabla w_K|^2du.                    \tag{FC2.10}
\]

The bound follows by the same positive denominator estimate and
h_1>=1-alpha. The factor multiplying p is finite at every finite K,N,
alpha,delta. Choose p positive and at most its reciprocal (and at most
1/2). Then bar I<=1. Sending K to infinity, alpha to one, and delta to
zero gives lambda->1 while the chosen finite frame remains exactly blind.
N can increase along any prescribed sequence of polynomial cutoffs. This
new rare-component modification supplies the bounded mean derivative
budget absent from the earlier example. No Wilson dynamics is asserted.

## 3. FC3 — Haar source cutoffs require exact half-density conjugation

### Trigger and source mechanism

The weighted operator L_X in FC1 is determined by the actual marginal.
Its eigenfunctions are generally not Haar Peter–Weyl coefficients. Gross,
*Invariance of intrinsic hypercontractivity under perturbation of Schrödinger
operators*, §6.1, Lemma 6.1 and proof, uses an exact unitary change of measure.
The following adaptation retains both true marginals and their score terms;
it does not compare their maximum and minimum densities.

Define the exact unitaries

\[
 U_Xg=\sqrt{p_X}g,\quad U_Yf=\sqrt{p_Y}f,\qquad
 \widetilde P=U_X P U_Y^{-1}.
\]

The integral kernel of tilde P from L2(dy) to L2(dx) is

\[
 k_H(x,y)=\frac{p(x,y)}{\sqrt{p_X(x)p_Y(y)}}.          \tag{FC3.1}
\]

For g=U_Y f, differentiation gives

\[
 \nabla\widetilde P g
 =\sqrt{p_X}\,\mathbb E[f(Y)(a-m/2)\mid X].          \tag{FC3.2}
\]

Its row budget is

\[
 I_H(x)=\mathbb E[|a-m/2|^2\mid X=x]
 =I(x)+|m(x)|^2/4
 =\mathbb E[|a|^2\mid X=x]-3|m(x)|^2/4.              \tag{FC3.3}
\]

Define J_H(y)=E[I_H(X)|Y=y] and
R_H(y)=E[|a-m/2|²|Y=y], and C_H=min(||J_H||_infinity,
||R_H||_infinity). The two applications of Cauchy–Schwarz/Jensen from FC2
give

\[
 \|\nabla\widetilde P\|^2\le C_H.                   \tag{FC3.4}
\]

If Pi_H is a reference Laplace spectral cutoff whose omitted eigenvalues
are at least Lambda, then

\[
 \boxed{\|(1-\Pi_H)\widetilde P\|\le\sqrt{C_H/\Lambda}.}
                                                        \tag{FC3.5}
\]

This is a genuine full-source Haar/Peter–Weyl output tail. In the actual
space, its finite frame is {psi_j/sqrt(p_X)}, where psi_j is reference
orthonormal. Actual matrix entries still require the true marginal. The
unitary transformation changes coordinates; it does not make the physical
integration or the matrix entries inexpensive.

For bounded physical f, the weaker mean estimate is

\[
 \|\nabla(U_XPf)\|_2^2\le\|f\|_\infty^2\mathbb E I_H.
                                                        \tag{FC3.6}
\]

In particular, it is ||f||_infinity, not ||U_Y f||_infinity, that appears.

### A polynomial-cost raw-Wilson specialization

Suppose x consists of q original links, all still Haar-integrated, and every
external cap/source is independent of those differentiated links. Each
link is incident to six plaquettes in the usual four-dimensional geometry,
with no plaquette repeating an individual differentiated link.
On the unit S3 metric, a normalized real fundamental plaquette trace has
gradient norm at most one. The original exponent therefore has block score
norm at most 6 beta per link. Integrating additional variables projects this
score conditionally, so the actual joint marginal obeys

\[
 |a(x,y)|^2\le36\beta^2q.                            \tag{FC3.7}
\]

Equation (FC3.3) gives I_H(x)<=36 beta²q pointwise, without an exponential
comparison of marginal densities. Thus

\[
 \boxed{\|(1-\Pi_H)\widetilde P\|
 \le6\beta\sqrt{q/\Lambda}.}                        \tag{FC3.8}
\]

The coordinator's sharper integrated Ward identity gives E|a|²<=18 beta q
under its stated source-independent original-link hypotheses. It improves
the bounded-source mean in (FC3.6), not automatically C_H. A fixed-Y Ward
bound on E[|a|²|Y] does not control the reverse expectation of |m(X)|²
appearing in R_H, or the redrawn Y' in J_H. The earlier attempted O(beta)
operator substitution was withdrawn during this task.

If an additional positive weight w depends on x, its score grad log w must
be added in (FC3.7), or a separate finite actual J_H/R_H estimate must be
proved. Wilson link bounds do not automatically apply to arbitrary composite
coordinates or moving seam deformations. The winding-loop derivative theorem
in the parallel seam packet is an alternative geometric input, with its
source derivative price retained.

For SU(2)=S3 the reference degree-l Laplace eigenvalue is l(l+2). In a
product one sums the factor eigenvalues. This fixes the cutoff convention;
on a finite set of labels the corresponding finite multiplicity is retained.

### Weighted and unweighted Laplacians are not interchangeable

If L_X=-p_X^(-1) div(p_X grad), direct differentiation gives

\[
 U_XL_XU_X^{-1}=-\Delta+
 \frac14|\nabla\log p_X|^2+\frac12\Delta\log p_X.     \tag{FC3.9}
\]

Thus a weighted spectral basis conjugates to a Schrödinger basis with this
potential, not to the Haar Laplace basis. Formula (FC3.5) instead follows
from the derivative of the *channel kernel*. No logarithmic Sobolev or
hypercontractive conclusion is imported from Gross without its hypotheses.

## 4. FC4 — Two endpoint tails complete a finite actual matrix

### Trigger and source mechanism

An output tail alone does not rule out a high-frequency input sent into the
retained output frame. Halko–Martinsson–Tropp, arXiv:0909.4061v2 §8.1–8.2,
especially the projection and positive block estimates in Propositions
8.1–8.5 and their proofs, provides the block-operator mechanism. The return
is deterministic and uses certified actual tails, not randomized testing.

**Theorem FC4.** Let T:H_Y -> H_X be a contraction on the required physical
Hilbert spaces. Let P_X,P_Y be orthogonal projectors. Suppose

\[
 q=\|P_XTP_Y\|,\quad
 \epsilon_X=\|(1-P_X)T\|,\quad
 \epsilon_Y=\|T(1-P_Y)\|=\|(1-P_Y)T^*\|.
\]

Then

\[
 \boxed{\|T\|^2\le
 \min\{1,q^2+\epsilon_X^2+\epsilon_Y^2\}.}           \tag{FC4.1}
\]

**Proof.** Decompose f=g+h, g=P_Y f, h=(1-P_Y)f. Orthogonality at the
output yields
||Tg||²=||P_XTg||²+||(1-P_X)Tg||²
<= (q²+epsilon_X²)||g||², whereas ||Th||<=epsilon_Y||h||.
The triangle inequality and the scalar two-term Cauchy–Schwarz inequality
bound ||Tf|| by sqrt(q²+epsilon_X²+epsilon_Y²)||f||. \(\square\)

The bound may use an upper certificate q0 for q. For example, if an
orthonormal-frame matrix A is enclosed by Ahat with ||A-Ahat||<=e_A,
and qhat² I-Ahat* Ahat is certified positive semidefinite, take
q0=qhat+e_A. If the raw frame is not orthonormal, use its actual Gram forms
and pay whitening or generalized-eigenvalue errors as in ETD30 DS4. No
sampled matrix is declared certified without an actual enclosure.

Applying FC2 or FC3 to T and its adjoint provides epsilon_X and epsilon_Y
with their correct endpoint laws. For the raw-link half-density bounds,

\[
 \|T\|^2\le\min\left\{1,q_0^2+
 \frac{36\beta^2q_X}{\Lambda_X}+
 \frac{36\beta^2q_Y}{\Lambda_Y}\right\},             \tag{FC4.2}
\]

provided both original-link/source hypotheses hold. This completes all
sources at a fixed actual finite law when the right-hand side is below
one. The low-block estimate q0<1 with enough margin, a feasible cutoff,
uniform refinement control, physical time, and spectral matching remain
separate tasks.

### Exact one-sided counterexample

On U(1) times U(1), use the strictly positive joint density

\[
 p(x,y)=1+\alpha\cos x\cos(ny),\quad0<|\alpha|<1,
 \quad n>1\text{ odd}.                              \tag{FC4.3}
\]

Both marginals are Haar and simultaneous center action preserves p.
On the odd subspaces, T has the rank-one action
T(sqrt(2)cos(ny))=(alpha/2)sqrt(2)cos x.
Choose output cutoff containing cos x and input cutoff below n. Then
q=0, epsilon_X=0, but ||T||=epsilon_Y=|alpha|/2>0. Therefore neither
an exact finite core nor perfect output regularity alone can complete an
arbitrary input source ball. Self-adjoint symmetric channels may identify
the two tails; a nonstationary channel cannot do so by convention.

## 5. FC5 — A regularizer converts actual row reserve to a full L2 contraction

### Trigger and retrieved mechanism

ASR20's actual four-cycle theorem supplies a multiplication-form row loss,
but its occupation result for bounded terminal markers retains a rare-row
floor. Arbitrary L2 sources can concentrate there. Riegler–Bölcskei,
arXiv:1811.03996v4 §1.3.2–1.3.3, Lemmas 1.4 and 1.6 and their proofs,
relate concentration on two subspaces to projection overlap. We adapt that
mechanism to the actual bad-row projection and an actual finite source
frame reached by a preceding channel. The elementary proof below does not
assume Fourier incoherence or a Wilson occupation theorem.

Let T:H_0 -> H_1 and S:H_1 -> H_2 be compatible contractions. H_1 uses
one and the same actual interface marginal for both operators. Let B be
a measurable exceptional set, with multiplication projection E=1_B.
On a restricted symmetry subspace require B to be symmetry invariant so
that E is a projection there, or explicitly use the ambient-space
projection and compressed reserve forms.
Suppose a genuine quadratic-form reserve holds:

\[
 I-S^*S\succeq\lambda(1-E),\qquad0\le\lambda\le1.   \tag{FC5.1}
\]

This can be supplied conditionally by ASR20's proved-draft row reserve
ell=d+kappa_4/8 if ell>=lambda off B. This packet reads the ASR20 overview
and treats that reserve as an external input. It neither recounts its
proof nor independently audits its cycle normalization.

Let P be an orthogonal finite-frame projector in H_1, and assume

\[
 \|(1-P)T\|\le\delta,\qquad
 \theta=\|EP\|^2\le1.                              \tag{FC5.2}
\]

Define

\[
 c(\theta,\delta)=
 \begin{cases}
 \sqrt\theta\sqrt{1-\delta^2}+\sqrt{1-\theta}\,\delta,
 &0\le\delta\le\sqrt{1-\theta},\\
 1,&\sqrt{1-\theta}<\delta\le1.
 \end{cases}                                       \tag{FC5.3}
\]

**Theorem FC5.** On the stated full source Hilbert space,

\[
 \boxed{\|ET\|\le c(\theta,\delta),\qquad
 \|ST\|^2\le1-\lambda[1-c(\theta,\delta)^2].}        \tag{FC5.4}
\]

In particular lambda>0 and delta<sqrt(1-theta) give a strict norm
contraction, with no a priori L-infinity bound on the input source.

**Proof of the projection estimate.** Let ||u||<=1 and
||(1-P)u||=t<=delta. For every unit v in the range of E, put r=||Pv||.
Since ||PE||=||EP||, r<=sqrt(theta). Orthogonal splitting gives

\[
 |\langle v,u\rangle|
 \le r\sqrt{1-t^2}+\sqrt{1-r^2}\,t.                 \tag{FC5.5}
\]

When delta<=sqrt(1-theta), the expression increases with r for
r<=sqrt(theta) and with t for t<=delta: both derivative conditions are
r²+t²<=1. Its maximum is (FC5.3). Supremizing in v proves ||Eu||<=c.
For delta above the threshold use ||Eu||<=1. Apply this with u=Tf.

From (FC5.1),

\[
 \|STf\|^2\le(1-\lambda)\|Tf\|^2+\lambda\|ETf\|^2
 \le[1-\lambda+\lambda c^2]\|f\|^2.
\]

This proves (FC5.4). \(\square\)

### How to certify the exceptional-set frame mass

If U:C^d -> H_1 is an isometry onto the frame, then

\[
 \theta=\lambda_{\max}(U^*EU),\qquad
 (U^*EU)_{ij}=\int_B\overline{\phi_i}\phi_j,d\pi.   \tag{FC5.6}
\]

This is an actual bad-set Gram matrix. Its trace gives the sufficient bound
theta<=int_B sum_j |phi_j|² d pi, and a bounded leverage function gives
theta<=||sum_j |phi_j|²||_infinity pi(B), capped at one. A small pi(B)
alone says nothing: a frame vector supported in B makes theta=1.
With a nonorthonormal frame use its full actual Gram B_full and the
generalized inequality B_bad<=theta B_full. This is the precise finite
occupation task compatible with ETD30 W4, now composed with an all-source
regularizer rather than imposed on the incoming source itself.

For the exact half-density Haar frame phi_j=psi_j/sqrt(p_X), its bad Gram
is int_B conjugate(psi_i) psi_j dx. Its leverage in the actual space
contains 1/p_X. Therefore a set of small actual pi_X mass need not have
small frame overlap. The half-density theorem avoids a gratuitous density
comparison in the tail estimate; it does not erase this distinct actual
occupation price. The parallel positive actual-message construction may
provide a more adapted frame, but its bad Gram still has to be paid.

The root packet's normalized four-cycle stability theorem can, conditional
on its own hypotheses, transfer an approximate reserve and the actual-frame
theta to (FC5.1)–(FC5.2). That is a separate contribution, not a counted
event here. A matrix error must leave strict slack in (FC5.3); ordinary
probability accuracy is not a replacement for the form inequality.

### A strictly positive exact lifted-chain certificate

This finite construction checks compatibility, signs, rare rows, and the
full L2 conclusion simultaneously. It is not a Wilson sample.

Use physical states b,g with

\[
 \pi_b=(40/401)^2=1600/160801,\qquad
 \pi_g=(399/401)^2=159201/160801.
\]

Attach an independent sign sigma in {+1,-1}; the actual invariant law is
pi times the uniform sign. Restrict to odd functions sigma f(x).
Let a=99/100, delta=40/401, t=delta/a, and

\[
 Q_T=(1-t)\Pi_\pi+tI,
\quad
 P_T((x,\sigma),(y,\tau))
 =Q_T(x,y)(1+a\sigma\tau)/2.                        \tag{FC5.7}
\]

All transition entries are strictly positive. The odd channel is a Q_T.
In half-density coordinates put v=(40/401,399/401), P=vv^T; then
T=a[P+t(1-P)] and ||(1-P)T||=delta.

For the second channel use

\[
 Q_S=(I+\Pi_\pi)/2,
\quad
 P_S((x,\sigma),(y,\tau))
 =[Q_S(x,y)+\sigma\tau R(x,y)]/2,
\quad R=\operatorname{diag}(49/100,1/10).            \tag{FC5.8}
\]

Off-diagonal entries are positive and each diagonal Q_S(x,x)>1/2 exceeds
its R entry. The same actual pi times uniform sign is invariant; both
lifted chains are reversible and strictly positive. On the odd space,
S=R. With B={b}, the reserve (FC5.1) holds with lambda=99/100, because
1-(1/10)²=99/100 on g.

Here theta=(40/401)² and

\[
 c=\frac{2\cdot40\cdot399}{401^2}=\frac{31920}{160801},
 \quad\|ST\|^2\le\frac1{100}+\frac{99}{100}c^2
 <(9/40)^2.                                        \tag{FC5.9}
\]

The executable certificate checks all four-state row sums, stationary
marginals, detailed balance and entry positivity with exact fractions.
It separately checks the rational 2-by-2 positive-semidefinite form
(9/40)²I-(ST)^T(ST). Thus the strict all-odd-source norm conclusion is an
**EXACT-FINITE-CERTIFICATE** for this actual finite lifted pair, with no
floating-point eigenvalue needed for the proof.

## 6. Controls, evidence scope, and the remaining physical gate

The accompanying executable separates rational certificates from floating
continuous diagnostics. The continuous tests use a nonuniform circle pair
law proportional to exp(a cos x+b cos y+c cos(x-y)); they retain both actual
marginals and check the conditional and half-density score formulas,
operator budget inequalities, and two endpoint tails. They are deterministic
quadrature diagnostics, not rigorous interval enclosures or Wilson Gibbs
sampling. The rare-mode Bessel computation is likewise a diagnostic of the
analytically proved countermodel.

A massive Gaussian control is exact at the operator level. For a standard
bivariate Gaussian of correlation rho, the conditional expectation channel
has Hermite eigenvalues rho^n. The weighted Gaussian Dirichlet operator has
eigenvalues n and I(x)=rho²/(1-rho²), constant. The estimate
n rho^(2n)<=rho²/(1-rho²) follows from
n t^(n-1)(1-t)<=1 for t=rho², by comparison with a geometric sum. The
certificate checks rational t values exactly. As rho approaches one the
budget diverges, and the low-mode contraction also approaches one. The
regularity theorem does not assert a uniform mass gap in that limit.
For the channel eigenvalues, condition the generating function
exp(tY-t²/2): its conditional expectation is
exp(rho t X-rho²t²/2), and compare Hermite coefficients. Thus this control
uses the actual Gaussian conditional channel, not an independent surrogate.

The new actual-law inputs are arranged as follows:

| Input | Proven abstract use | Remaining Wilson task |
| --- | --- | --- |
| Mean score Fisher | Bounded-source output tail | Keep source derivative terms and refinement constants |
| Reverse conditional score supremum or uniform raw score | Full operator tail | Make the cutoff physically feasible; keep actual exterior dependence |
| Exact half-density transform | Haar/Peter–Weyl tail with actual norm | Compute/enclose actual matrix and marginal factors |
| Two endpoint tails plus finite actual core | Full required-L2 contraction | Prove low-core slack uniformly at positive physical time |
| Actual reserve, finite-frame bad Gram, preceding tail | Full-L2 product contraction | Prove lambda, theta, delta with nonzero uniform slack |

The finite-dimensional high-mode price can now be explicit, rather than an
unnamed source-coverage assumption. Neither FC4 nor FC5 proves the required
low-gap/occupation input for the interacting isotropic model. Original
class scalars, all relevant sectors, full local-source coverage, physical
vacuum/spectral matching, volume order and the continuum limit remain in
the research gate. No external independent model review, Lean run, interval
certification, or full Wilson Gibbs simulation is claimed.

## 7. Artifacts

* `TRIGGERS.md`: the five frozen failure points.
* `SOURCES.md` and `EVENTS.json`: exact primary read scope, discovery and
  failed retrievals, adaptations, and distinct returns.
* `checks.py`, `checks.json`, `checks.log`: executable exact certificates and
  continuous diagnostics, with the actual run record.

Parent and parallel-agent results are attributed at their interfaces; their
events, laboratory refreshes, and review work are not counted again here.
