# Independent review: the untruncated three-loop odd-gap obstruction

2026-12-06. Independent analytic review of sections 3a--3e of the concurrent
`NEON-III-CENTER-BALANCE.md`, received on the research branch through
`d1b5740`. The argument belongs to that upstream contribution; this note
checks it and supplies two explicit details. No numerical spectrum, Lean
verification, or outside model session is used in this review. Section 3f
is not covered by the complete audit below.

**Verdict:** the stated asymptotic upper bound is valid for the exact,
untwisted, one-vertex three-loop Wilson transfer specified below. No
substantive gap was found in the tube estimate, weighted Schur localization
of the actual Perron function, or the physical odd trial source. This is
not a statement about an increasing spatial lattice or a four-dimensional
continuum family.

## 1. Exact model and the physical Perron function

Let X=(S^3)^3 with normalized product Haar measure, identify each SU(2)
link with x_e=(a_e,u_e), and use the unit-radius spherical metric. The
normalized electric kernel is

\[
K_\beta(x,y)=\prod_{e=0,1,3}\frac{e^{\beta x_e\cdot y_e}}{Z_4(\beta)},
\qquad Z_4(\beta)=\int_{S^3}e^{\beta x\cdot y}\,d\mu(y).
\]

It is a self-adjoint Markov contraction and a positive semidefinite
operator. Positivity also follows directly by expanding the positive
definite kernel exp(beta x.y) in tensor powers of x.y. Set

\[
M(x)=e^{-\beta\sum_{i<j}|u_i\times u_j|^2},\qquad A=MKM.
\]

Since Tr([U_i,U_j])/2=1-2|u_i cross u_j|^2, this is the ordinary
three-commutator Wilson transfer multiplied by the common scalar
exp(-3 beta). Spectral ratios are unchanged. The kernel of A is continuous
and strictly positive on the compact raw space. Its top eigenvalue
lambda_+ is simple, with a positive normalized eigenfunction psi.
Simultaneous gauge conjugation and each link-center flip commute with A;
uniqueness makes psi gauge invariant and even under all center flips.
Consequently the raw top equals the physical top. All later trial sources
are gauge invariant, so raw-space kernel estimates legitimately control
the physical problem.

## 2. Ground-state lower bound, including the Bessel step

Use the normalized product of radial tents (1-theta/r)_+ around identity,
0<r<=1. On each S^3,

\[
\frac{\|\nabla f_e\|_2^2}{\|f_e\|_2^2}\le\frac{40}{r^2}.
\]

Indeed sin(theta)<=theta bounds the derivative numerator by r/3;
sin(theta)>=theta/2 bounds the denominator below by r^3/120. Translation
along a geodesic gives the electric Dirichlet bound

\[
\langle f,(I-K_e)f\rangle
\le\tfrac12\mathbb E(\theta^2)\|\nabla_e f\|_2^2.
\]

The required Bessel estimate can be closed without referring to a prior
AIRY lemma. Recurrence and positivity give

\[
I_1-I_3=4I_2/\beta,\qquad
\frac{I_2}{I_1}=\frac{\beta}{4+\beta I_3/I_2}
\ge\frac{\beta}{\beta+4}.
\]

Here I_3/I_2<=1 follows from the positive spherical integral for
beta^(-2) I_2(beta): its logarithmic derivative is I_3/I_2, the expectation
of a coordinate in [-1,1] under a tilted S^5 Haar law. On S^3,
E cos(theta)=I_2/I_1, so

\[
\mathbb E\theta^2
\le\frac{\pi^2}{2}(1-I_2/I_1)\le\frac{2\pi^2}{\beta}.
\]

The commuting positive electric factors satisfy I-product K_e<=sum(I-K_e).
On the support of the product tent, 1-M<=3 beta r^4. The contraction norm
of K then gives

\[
\lambda_+\ge1-\frac{120\pi^2}{\beta r^2}-6\beta r^4
\ge1-C_{\rm tr}\beta^{-1/3},\qquad C_{\rm tr}=120\pi^2+6,
\]

after r=beta^(-1/3). The trial need not be center-even because the actual
global Perron eigenvalue is already known to lie in the even sector.

## 3. Uniform tube estimate and the equatorial spectral loss

Let B={|a_3|<=3/4}. For y_3 in B, |u_3|>=1/2. Let E be the imaginary
two-plane perpendicular to u_3. Under the raw product electric kernel,
y_1 remains independently tilted Haar when x,y_3 are fixed. Haar
projection of S^3 to E has uniform disk density. After writing the field
as (a,b), |a|^2+|b|^2=beta^2, the tilted projected density is exactly

\[
\frac{e^{a\cdot z}I_0(|b|\sqrt{1-|z|^2})}{\pi Z_4(\beta)}.
\]

The cap of radius (1+beta)^(-1/2) gives

\[
Z_4(\beta)\ge
\frac{e^{\beta-1/2}}{24(1+\beta)^{3/2}}.
\]

For |z|<=1/4 use I_0(s)<=2e^s/sqrt(1+s). If |b|>=beta/2, its argument
is at least beta/4 and the combined exponential is at most e^beta.
Thus pi times the density is at most
96 exp(1/2)(1+beta)<200(1+beta). If |b|<beta/2, the combined exponent
is at most 3 beta/4; the same bound follows from
sqrt(1+beta) exp(-beta/4)<=2. Therefore

\[
\Pr(|\Pi_Ey_1|\le h)\le200(1+\beta)h^2,\qquad h\le1/4.
\]

Taking h=1/[20 sqrt(1+beta)] leaves probability at least 1/2 outside
the tube. There beta |u_1 cross u_3|^2>=1/3200 for beta>=1. Hence the
conditional magnetic mean is at most 1-delta, where

\[
\delta=\frac{1-e^{-1/3200}}2>0.
\]

Integration over the remaining links and the symmetric Schur bound yield
||1_B A 1_B||<=1-delta. No positive classical barrier along the commuting
flat valley was assumed. The penalty comes from transverse fluctuations.

## 4. Localization of the actual Perron measure

Set phi=max(0,3/4-|a_3|), s=alpha sqrt(beta), and A_s=e^(s phi)Ae^(-s phi).
The function phi is 1-Lipschitz and vanishes on B-complement. With theta
the third-link geodesic displacement,

\[
|A_s-A|(x,y)\le K(x,y)(e^{\alpha\sqrt\beta\theta}-1).
\]

For beta>=1 and 0<=alpha<=1, the angular integral gives

\[
\mathbb E(e^{\alpha\sqrt\beta\theta}-1)\le C_m\alpha,
\quad C_m=12e^{1/2}\int_0^\infty z^3e^{z-2z^2/\pi^2}\,dz<\infty.
\]

The denominator is bounded below by e^(-1/2)/(12 beta^(3/2)); the numerator
is bounded above by alpha beta^(-3/2) times the displayed integral.
The row and column bounds coincide, so Schur gives ||A_s-A||<=C_m alpha.
Choose alpha=min(1,delta/(4C_m)) and explicitly take

\[
\beta_0\ge\max\left\{1,(4C_{\rm tr}/\delta)^3\right\}.
\]

Then lambda_+>=1-delta/4 and ||1_B A_s 1_B||<=1-3delta/4. Splitting the
ACTUAL ground equation across B and its complement, its inverse exists
by a Neumann series even though A_s is not self-adjoint. It gives

\[
\|e^{s\phi}\psi_B\|_2\le C_\delta,
\qquad C_\delta=\frac2\delta(1+\delta/4).
\]

On D={|a_3|<=1/2}, phi>=1/4. Thus, for the actual stationary measure
pi=psi^2 dHaar,

\[
\pi(D)\le C_\delta^2e^{-\alpha\sqrt\beta/2}.
\]

This proves ground-measure localization, not merely localization of a
chosen test function. All exponential conjugation weights are bounded
for each finite beta.

## 5. Physical odd trial and the gap upper bound

The source w=sign(a_3) is gauge invariant, C_3-odd, C_0/C_1-even, centered,
and has unit L2(pi) norm. Its discontinuity set is Haar-null and pi-null;
no Sobolev assumption is required for the bounded integral transfer.
For the true Perron transform P=psi^(-1)A psi/lambda_+,

\[
1-\lambda_-/\lambda_+
\le\langle w,(I-P)w\rangle
=2\Pr(\text{the stationary endpoints have different signs}).
\]

Different signs imply that an endpoint lies in D or that the third-link
chord displacement is at least 1. The large-jump kernel is symmetric;
its Schur bound and the cap normalization give

\[
1-\lambda_-/\lambda_+
\le4C_\delta^2e^{-\alpha\sqrt\beta/2}
+\frac{48e^{1/2}(1+\beta)^{3/2}e^{-\beta/2}}{\lambda_+}.
\]

This is <=C exp(-c sqrt(beta)) for fixed positive c,C and sufficiently
large beta. Strict positivity of the gap follows from the simple Perron
root. Independently, center pairing of the raw kernel gives the compatible
lower bound 1-lambda_-/lambda_+>=1-tanh(beta).

## 6. Interpretation and audit limits

The constants are extremely conservative; beta_0 and the localization
prefactors are not useful for the beta=1--16 truncated diagnostics. The
result is an asymptotic upper bound, with no matching tunneling lower
asymptotic or coefficient. It excludes eventual positive-power lower
bounds c_0 beta^(-1) and c_0 beta^(-1/3) in THIS untruncated three-loop
model. It does not exclude a collective mechanism at a physical coarse
scale on growing four-dimensional lattices. No conclusion about section
3f's other static backgrounds is included in this completed audit.
