# A1-A3: conjugacy reflection, pairwise-Haar failure, and directional sources

2026-12-08. Baseline `e3581554d0722292821d91de3c0fea03be494dde`.
Status: PROVED-DRAFT for the displayed finite continuous-group statements.
These are admission tests for a genuine Wilson word marginal, not an asserted
representation of the original four-dimensional Wilson law.

All Haar measures below have mass one. Put
`W(P,Q,R)=[P,Q][P,R]`, with `[P,Q]=PQP^{-1}Q^{-1}`.
For a law mu of W and a common nonnegative measurable terminal function F,
write `Z_s=integral F(sU) dmu(U)`, `s=+1,-1`, and
`b_F=(Z_+-Z_-)/(Z_++Z_-)`, requiring `0<Z_++Z_-<infinity`.
Integrability relative to Haar alone need not imply this weighted condition.
The same internal law is used for both signs. Class-dependent internal
remainders require a separate paid comparison.

## A1. Haar P can be replaced by a large reflection-even conjugacy weight

### A1.1 Precise law and theorem

Write `P=cos(alpha)+n sin(alpha)`, alpha in [0,pi], and

\[
x=\operatorname{Re}(P^2)=2(\operatorname{Re}P)^2-1=\cos(2\alpha).
\]

Let P have nonnegative conjugation-invariant density `a(x)` relative to Haar,
with `0<Z_a=integral a dP<infinity`. Conditional on P, require the two images
`QP^{-1}Q^{-1}` and `RP^{-1}R^{-1}` to be independent uniform points of
the conjugacy class of P^{-1}. Full Haar Q,R are sufficient but unnecessary;
correlation in their unused centralizer fibers is permitted if it leaves
this conditional joint image law intact. See WEIGHTED-WORD-CHANNEL.md.

If `a(x)=a(-x)` almost everywhere, then the full output measure satisfies

\[
\boxed{\mu_a(E)=\mu_a(-E)\quad\hbox{for every Borel set }E.}
\tag{A1}
\]

Consequently `b_F=0` for every common terminal F, including noncentral F.
Conjugation invariance of P is essential to this all-F assertion; A3 shows
why merely checking central characters would otherwise miss a response.

The reflection here is x -> -x. It is NOT the center change P -> -P, which
leaves x unchanged. Thus center-evenness of an input action alone does not
imply the hypothesis.

### A1.2 Proof using the complete character family

Let chi_n be the irreducible SU(2) character of dimension n. Two conditional
Schur integrations give

\[
\mathbb E[\chi_n(W)\mid P]
=\frac{\chi_n(P)^2\chi_n(P^2)}{n^2}.
\tag{A2}
\]

The pushforward of Haar P to x is

\[
d\nu(x)=\frac{1-x}{\pi\sqrt{1-x^2}}\,dx.
\tag{A3}
\]

For n=2m, the elementary Chebyshev character identity gives

\[
\chi_{2m}(P)^2=2(1+x)U_{m-1}(x)^2,
\qquad \chi_{2m}(P^2)=U_{2m-1}(x).
\]

Therefore

\[
\mathbb E_a\chi_{2m}(W)
=\frac{2}{\pi Z_a(2m)^2}
\int_{-1}^1 a(x)\sqrt{1-x^2}\,
U_{m-1}(x)^2 U_{2m-1}(x)\,dx=0.
\tag{A4}
\]

The last integrand is odd when a is even. The output is conjugation invariant,
because the P law and both orbital image laws are equivariant. The full
irreducible characters determine a finite central measure, and exactly the
even-dimensional characters change sign under U -> -U. Hence all its center
odd Fourier components vanish. No representation truncation is involved.

### A1.3 A relative bound independent of the large even input action

Suppose a>0 and

\[
\left|\log\frac{a(x)}{a(-x)}\right|\le\Delta.
\tag{A5}
\]

Set `a_ev=(a(x)+a(-x))/2` and `delta=tanh(Delta/2)`. Pointwise,
`(1-delta)a_ev<=a<=(1+delta)a_ev`. Positive pushforward preserves these
inequalities for the UNNORMALIZED word measures. The a_ev output is exactly
center even by A1. Thus, as an inequality between measures,

\[
|\mu_a-(-1)_*\mu_a|
\le\delta\,[\mu_a+(-1)_*\mu_a],
\qquad
\boxed{|b_F|\le\tanh(\Delta/2).}
\tag{A6}
\]

The common total mass cancels; do not silently identify the normalizers of
a and a_ev. Equivalently their common-factor difference is harmless for the
ratio in A6.

Example: `a(x)=exp(K x^2+kappa x)`, with arbitrary finite real K, has
Delta=2|kappa|. Hence `|b_F|<=tanh|kappa|`, independent of K. At kappa=0 the
output is exactly center even although P can be very far from Haar.
The input weight proportional to `1+epsilon chi_3(P)` has a sharper special
answer |epsilon| in WEIGHTED-WORD-CHANNEL.md; A6 is a general sufficient bound,
not a claim of optimality for that special family.

### A1.4 Independent positive orbital quadrature

For conditional scalar checks put `theta=acos x`, `c=Re W=cos phi`.
Multiplying two independent conjugacy-class elements gives a scalar
`z` uniform on [x,1]; its axis is uniform. Therefore

\[
c=xz-\sqrt{1-x^2}\sqrt{1-z^2}\,v,
\quad z\sim\operatorname{Unif}[x,1],\quad
v\sim\operatorname{Unif}[-1,1].
\tag{A7}
\]

The conditional density relative to dc, for -1<x<1, is

\[
f(c\mid x)=
\frac{[\min\{\theta,2\pi-\theta-\phi\}-|\theta-\phi|]_+}
{2(1-x)\sqrt{1-x^2}}.
\tag{A8}
\]

This follows by integrating `dz/sqrt(1-z^2)` over the triangle-compatible
interval. The check script compares this positive density with A7 and the
character moments, rather than relying on a single truncated Fourier fit.

## A2. A positive three-variable coupling defeats every pairwise Haar test

Let P,Q be independent Haar and E independent with Wilson density
`p_eta(E)=exp(eta Re E)/F0(eta)`, eta>=0. Set

\[
R=P Q E.
\tag{A9}
\]

The joint law of (P,Q,R) relative to Haar cubed is the strictly positive,
smooth density `p_eta(Q^{-1}P^{-1}R)`. Each of the three two-variable
marginals is EXACT Haar squared: integrate the missing Haar variable, using
left and right invariance. Thus P,Q,R are pairwise independent Haar at every
finite eta, but need not be jointly independent. This dependence has the
form of one positive Wilson word factor; it is not a claim that a specified
four-dimensional private region has only that factor.

For eta -> infinity, E tends to I, so R=PQ in the limiting diagnostic.
Directly,

\[
\operatorname{Re} W(P,Q,PQ)
=\operatorname{Re}(P^2 Q P^{-2}Q^{-1})
=x^2+(1-x^2)v,
\quad v\sim\operatorname{Unif}[-1,1].
\tag{A10}
\]

Integrating the Haar x law A3 gives

\[
\boxed{f_{\rm corr}(c)=\frac1\pi
\sqrt{\frac{1+c}{1-c}},\quad -1<c<1.}
\tag{A11}
\]

Indeed the admissible x interval is
`[-sqrt((1+c)/2),sqrt((1+c)/2)]`; the odd x contribution integrates out and
the antiderivative of `(1-x^2)^(-3/2)` is `x/sqrt(1-x^2)`.
The full central law is that of `-H^2`, H Haar. It is not the center-even
law of three jointly independent inputs.

For the common terminal F_t(U)=exp(t Re U),

\[
Z_+=I_0(t)+I_1(t),\quad Z_-=I_0(t)-I_1(t),\qquad
\boxed{b_{F_t}=I_1(t)/I_0(t)\longrightarrow1.}
\tag{A12}
\]

At finite eta the fundamental moment is already explicit:

\[
\boxed{\mathbb E\operatorname{Re}W
=\frac{I_3(\eta)}{2I_1(\eta)}.}
\tag{A13}
\]

At eta=0 the ratio has its continuous value zero. To prove A13, the
conjugation channel of E on the imaginary quaternions is multiplication by
`t_eta=I3(eta)/I1(eta)`. Averaging E in W leaves t_eta times the E=I term,
plus `(1-t_eta) cos(alpha) C P`, where `C=[P,Q]`. Its Q-averaged real part
is `(1-t_eta) cos(alpha)^2 cos(2alpha)`. Haar P makes this latter mean zero,
whereas `E x^2=1/2`. Thus A13 follows. For the positive linear terminal
`1+lambda Re U`, |lambda|<1, the exact finite-eta bias is
`lambda I3(eta)/(2 I1(eta))`.

Dominated convergence at fixed t transfers A12 from the singular limit to
strictly positive finite-eta laws. Consequently no universal strict class
contraction can follow from all three pairwise Haar marginals. The
conditional JOINT orbital law, or a quantitatively paid remainder, is
essential.

## A3. Scalar character agreement can miss an actual covariant source

Let N be a unit imaginary vector, initially fixed. Take independent Haar Q,R
and put a strictly positive density on P,

\[
a_\kappa(P,N)=1+\kappa\,\operatorname{Im}(P^2)\cdot N,
\qquad |\kappa|<1.
\tag{A14}
\]

Its integral is one. It is center even in P and, when parametrized by
`P^2=x+sqrt(1-x^2) omega`, is also even under x -> -x at fixed omega.
It is not conjugation invariant for fixed N.

All scalar character moments of W agree with the independent-Haar law:
conditional A2 is a class function of P, so its product with the N-direction
term integrates to zero over the P axis. In particular all center-odd
characters still have zero expectation. However the fundamental matrix
conditional expectation is

\[
\mathbb E[W\mid P]=(\operatorname{Re}P)^2 P^2.
\tag{A15}
\]

Using `E_Haar (Re P)^4=1/8`, `E_Haar (Re P)^6=5/64` and spherical
`E n_i n_j=delta_ij/3`, one obtains

\[
\mathbb E_\kappa\operatorname{Re}W=0,\qquad
\mathbb E_\kappa\operatorname{Im}W=\frac{\kappa}{16}N.
\tag{A16}
\]

Thus the common strictly positive terminal
`F_lambda(U,N)=1+lambda Im(U).N`, |lambda|<1, has

\[
\boxed{b_{F_\lambda}=\kappa\lambda/16.}
\tag{A17}
\]

Now average N uniformly and rotate it together with every group variable.
The full (N,P,Q,R) law and F are jointly conjugation invariant, and the
unconditional W law is exactly the center-even Haar-reference output.
Nevertheless A17 is unchanged because F uses the SAME retained N. This is
a continuous covariant counterexample to replacing an actual source-relative
joint law by its unweighted, rotationally averaged word marginal.

The repair is to retain N/exterior and use full matrix coefficients, the
source-compressed Hermitian operator, or an all-U conditional residual
bound. An invariant joint law alone does not justify an independent twirl
of only one factor. No claim of a counterexample to the physical Yang-Mills
gap is made.

## Sources and actual research scope

- Magee-Puder, *Surface Words are Determined by Word Measures on Groups*,
  arXiv:1902.04873v2, Theorem 1.1 and section 2: Schur integration, full
  character distinction for central word measures, and independent-variable
  convolution. Read the actual PDF; the shared-variable and weighted
  deductions here are not stated as their theorem.
- NIST DLMF 18.5.2: the exact Chebyshev-U trigonometric formula used in A4.
  <https://dlmf.nist.gov/18.5.E2>.
- R. I. Jewett, *Spaces with an Abstract Convolution of Measures*, Advances in
  Mathematics 18 (1975), section 15.4(C)-(E): the actual SU(2) conjugacy-class
  convolution, Haar marginal and normalized characters. The displayed
  primary formulas were read at
  <https://www.sciencedirect.com/science/article/pii/000187087590002X/pdf>.
- Convolution-of-orbital-measures primary definitions were checked at
  <https://doi.org/10.1017/S0004972710002017>, section 2: conditional
  conjugacy-orbit measures are singular, and full Haar input is a sufficient
  construction rather than the definition of the relevant image law.

A1, A2 and A3 are three linked root retrieval-and-reattack events recorded in
ROOT-LEDGER.md. Orbital quadrature, internal reviews and source reopens are
not extra events. In the Wilson application, preserve original target
center charge, every outside label, true conditional orbital law, source
dependence, and all remaining action factors. None has been paid by the
reference constructions alone.
