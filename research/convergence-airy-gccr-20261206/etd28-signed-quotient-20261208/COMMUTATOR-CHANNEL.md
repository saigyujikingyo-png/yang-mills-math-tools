# ETD28-C: continuous commutator entropy and a non-Abelian reference channel

2026-12-08. Baseline `09a6e00cb4e0a00bf80f17fb86662e703b468a88`.
**PROVED-DRAFT** for the stated group integrals; **CONDITIONAL / OPEN** for
their realization under the original Wilson law. Wilson-induced holonomies
are not assumed independent Haar. Classical group-integral facts are
attributed explicitly; no claim of external mathematical novelty is made.

## C1. One commutator: equal minima, unequal Haar mass

Let P,Q be independent probability-Haar SU(2) variables, and
`c=Re(P Q P^-1 Q^-1)`. Quaternion multiplication gives
`c=1-2|Im(P) cross Im(Q)|^2`. Put R=|Im(P)|^2. Its density on [0,1] is
`(2/pi)sqrt(R/(1-R))`. The squared length V of Q's two imaginary coordinates
perpendicular to Im(P) is independent uniform [0,1]. Thus `(1-c)/2=RV`, and

\[
f_{RV}(z)=\frac2\pi\int_z^1\frac{dr}{\sqrt{r(1-r)}}
=\frac4\pi\arccos\sqrt z,
\qquad \boxed{f_c(c)=1-\frac{\arccos c}{\pi}.}                 \tag{C1}
\]

This is a density with respect to dc, not group Haar measure. It integrates
to one, has mean 1/4, and satisfies `f_c(c)+f_c(-c)=1`.

Give m=0,1 equal prior, s=(-1)^m, and weight by exp(t s c), t>=0. For the
corrected trace x=s c the actual pooled density and posterior are

\[
p_t(x)=\frac{t e^{tx}}{2\sinh t},\qquad
\boxed{\mathbb E_t[s\mid x]=\frac2\pi\arcsin x.}              \tag{C2}
\]

At t=0 the density is 1/2. Integration by parts gives

\[
K_+(t)=\frac{e^t-I_0(t)}t,\quad K_-(t)=\frac{I_0(t)-e^{-t}}t,
\qquad
\boxed{b_1(t)=\frac{\cosh t-I_0(t)}{\sinh t}.}                 \tag{C3}
\]

The K values tend to one at zero and `b_1(t)=t/4+O(t^3)`. Laplace asymptotics
of the displayed I0 integral yield

\[
b_1(t)=1-\sqrt{2/(\pi t)}+O(t^{-3/2}),\quad
K_-(t)/K_+(t)\sim(2\pi t)^{-1/2}.                              \tag{C4}
\]

Commuting pairs and anticommuting pairs both attain zero corrected classical
deficit, in their respective classes. Their neighborhoods have different
Haar volume. This refines the reduced two-holonomy control in ETD25 R8; (C3)
is not asserted for the full four-dimensional conditional integral.

At fixed x, the largest stationary label-flip mass is
`2 min(P(s=1|x),P(s=-1|x))=1-|2 arcsin(x)/pi|`. Its pooled expectation tends
to zero like sqrt(2/(pi t)). Preserving the classical action does not remove
the Haar Jacobian or conditional proposal cost.

## C2. Two independent commutators: a sharp centre-odd bound

Put `C_g=prod_(j=1)^g [P_j,Q_j]` for 2g independent probability-Haar inputs.
For an irreducible representation of dimension n, first averaging P and then
Q gives `E rho([P,Q])=I/n^2` by Schur averaging and character orthogonality.
Hence `E chi_n(C_g)=n^(1-2g)`. This is the classical Frobenius surface-word
formula, not a new general theorem.

For g>=2 the density with respect to group Haar measure is

\[
p_g(U)=\sum_{n\ge1}n^{1-2g}\chi_n(U).                         \tag{C5}
\]

The series converges uniformly absolutely since |chi_n|<=n; its uniform tail
beyond N is at most `N^(3-2g)/(2g-3)`. Positivity follows from the actual
convolution law identified by its character moments, not termwise positivity.
For U with eigenangle theta in (0,pi), the elementary sine-series identity

\[
\sum_{n\ge1}\frac{\sin(n\theta)}{n^3}
=\frac{\theta(\pi-\theta)(2\pi-\theta)}{12}
\]

gives

\[
p_2(U)=\frac{\theta(\pi-\theta)(2\pi-\theta)}{12\sin\theta},
\quad
p_2(-U)=\frac{\theta(\pi-\theta)(\pi+\theta)}{12\sin\theta}.
\]

The sine-series identity follows by twice integrating the sawtooth series,
with endpoint values fixing the affine ambiguity. Endpoint limits are
`p_2(I)=pi^2/6`, `p_2(-I)=pi^2/12`. Therefore

\[
\boxed{\frac{p_2(U)-p_2(-U)}{p_2(U)+p_2(-U)}
=\frac{\pi-2\theta}{3\pi},\qquad |\cdot|\le\frac13.}         \tag{C6}
\]

The constant is sharp at the centre. For ANY common nonnegative measurable
terminal weight W with finite nonzero total mass,

\[
Z_m=\int W(U)p_2((-1)^mU)\,dU
\quad\Longrightarrow\quad
\boxed{|(Z_0-Z_1)/(Z_0+Z_1)|\le1/3.}                          \tag{C7}
\]

W need not be small, bounded, central, or perturbative. It must be the same
function of the corrected terminal element in both classes. A common
positive mixture over exterior variables preserves this conditional bound.

## C3. Repetition and the exact price of a Wilson embedding

For centre-even/odd functions, mixed convolution vanishes, while odd*odd
remains odd. Thus `(f*g)^+=f^+*g^+`, `(f*g)^-=f^-*g^-`. Positivity of
convolution and (C6), grouping 2k independent commutators into k pairs, give

\[
|p_{2k}^-|\le3^{-k}p_{2k}^+.                                  \tag{C8}
\]

This counts auxiliary group factors, not physical time.

Suppose a genuine change of variables and integration in the original model
produces

\[
Z_m=\int W_z(U)p_{2k}((-1)^mU)r_m(z,U)\,dU\,d\nu(z),
\]

where W_z>=0 and nu are common, every original source and twist is retained,
and r_m>0 is the actual residual marginal. The condition
`|log(r_0/r_1)|<=Delta` then gives, pointwise and after common integration,

\[
\boxed{|b|\le\tanh\bigl(\operatorname{arctanh}(3^{-k})
                               +\Delta/2\bigr).}              \tag{C9}
\]

On an exceptional set of ACTUAL POOLED mass epsilon, the bound is
`|b| <= epsilon + (1-epsilon)*tanh(atanh(3^-k)+Delta/2)`.
A reference-law probability
cannot substitute for that actual exceptional mass. A growing k does not
cancel a fixed arbitrary residual Delta: the limiting bound is
tanh(Delta/2). No Wilson realization or such residual estimate has been
proved in this round.

## C4. Haar marginals are not enough: an exact correlated failure

Take P,Q independent Haar, but set `(P1,Q1)=(P,Q)` and `(P2,Q2)=(Q,P)`.
Each pair separately has the correct Haar-product law, yet

\[
[P_1,Q_1][P_2,Q_2]=[P,Q][Q,P]=I
\]

identically. Under the same terminal weight W(U)=exp(t Re U), the two class
masses are e^t and e^-t, and the bias is tanh(t). It can approach one.
Arbitrarily many cancelling pairs preserve this failure. Correct one-pair
marginals and a count of loops therefore do not imply (C7).

In U(1), every commutator is I even for independent inputs. Equations
(C6)-(C8) distinguish a real non-Abelian group mechanism. They become a
physical confinement or gap argument only after the original-law embedding,
relative weights, sources, spectrum and continuum limits are all paid.

## Sources and evidence scope

Magee and Puder, *Surface Words are Determined by Word Measures on Groups*,
arXiv:1902.04873v2, Theorem 1.1 and introduction:
<https://arxiv.org/pdf/1902.04873>.
SciSpace discovery:
<https://scispace.com/papers/surface-words-are-determined-by-word-measures-on-groups-48p3aiy5vk>.
The general moment formula is classical; (C6)-(C9) are elementary
specializations and an explicit contract for this research gate.

The centre-twist context is de Forcrand and Jahn,
<https://arxiv.org/pdf/hep-lat/0211004>. ETD25 R8 supplies the original
Wilson fixed-exterior comparison, with its lattice-dependent constants.

`checks.py` compares direct continuous Haar quadrature, the trace density
and closed forms, and preserves the correlated-input failure. These are
floating diagnostics, not interval certificates. The untruncated statements
are proved above. `ALGEBRA-AUDIT.md` records same-model cross-review; no
external model or Lean execution is claimed.
