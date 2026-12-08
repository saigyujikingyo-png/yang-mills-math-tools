# ETD28 algebra audit of ETD27

Date: 2026-12-08. Target supplied by the coordinator: ETD27 at
`09a6e00cb4e0a00bf80f17fb86662e703b468a88`.

This is a separate subagent derivation within the same assistant/model family,
not an external-model review, Lean verification, or Wilson Gibbs experiment.
The target ETD27, ETD26, ETD25B and the applicable research protocol were read.
The local material supplied to this reviewer is a file snapshot, not a Git
checkout; the coordinator owns live-HEAD reconciliation. The finite algebra
below is **PROVED-DRAFT**. The inherited ETD11 probability envelope and its
reflection-positivity argument are **not independently certified here**.

## 1. Scope and audit result

The following ETD27 identities survive direct algebraic checking, under the
source and geometry restrictions explicitly stated in its contract:

1. The pooled derivatives are `Cov(s,S_X)` and `kappa(s,S_X,S_Y)`.
2. Checkerboard integration gives independent conditional private-link Haar
   integrals, provided the stated plaquette-incidence property holds and no
   omitted source couples private links.
3. The two-band cumulant becomes `kappa(s,R_X,R_Y)` under the actual reduced law.
4. The commuting-flip orbit formula uses the correct single common
   normalization.
5. The three-copy difference identity and its connected-support cancellation
   are exact, including the case where the marker and first probe share a
   component but the second probe is separate.

Two finite inequalities can be improved. The Gram coefficient `8` can be
replaced by the **optimal universal coefficient `4/5`**. The weak-band Möbius
error has an exact sharp envelope without a denominator diverging at eta=1.
Neither improvement supplies long-distance dynamics or class balance.

## 2. ETD28-A1: sharp six-staple Gram response

### Statement

Let `v_1,...,v_6` be arbitrary unit vectors in R^4; let beta,lambda >= 0. Put

\[
X=v_1+v_2,\quad Y=\sum_{j=3}^{6}v_j,\quad
H=\beta X+\lambda Y,\quad h=|H|,\quad L=2\beta+4\lambda,
\]

\[
A(t)=I_2(t)/I_1(t),\quad A(0)=0,\qquad
R=4A(L)-\frac{A(h)}h\,H\cdot Y,
\]

where `A(h)/h` has its continuous value 1/4 at h=0. Define

\[
D=\sum_{i<j}(1-v_i\cdot v_j)
  =18-\tfrac12|X+Y|^2.
\]

Then

\[
\boxed{0\le R\le \min\{8,\tfrac45D\}.}
\]

The constant 4/5 cannot be reduced if the estimate is required uniformly over
all six unit staples and all nonnegative beta,lambda.

### Preliminary scalar fact: A(t)/t decreases

For z=t^2/4 and `a_k=1/[k!(k+1)!]`, the defining Bessel series give

\[
\frac{A(t)}t
=\frac12\,
\frac{\sum_{k\ge0}a_k z^k/(k+2)}{\sum_{k\ge0}a_k z^k}.
\]

The last ratio is the expectation of the decreasing sequence `1/(k+2)` under
probabilities proportional to `a_k z^k`. Its derivative with respect to log z
is `Cov(k,1/(k+2)) <= 0`, by the two-independent-copies covariance identity.
The series converge absolutely at every finite t, so differentiation is legal.
Consequently `A(h) >= (h/L) A(L)` for 0 <= h <= L; equivalently,
`A(h)/h >= A(L)/L` when L>0, including h=0 by continuity. Also A is increasing
and lies in [0,1): it is the mean scalar coordinate under the tilted S^3 Haar
law, and its derivative is the variance of that coordinate.

### Nonnegativity and the bound 8

We have h<=L and `|Y|<=4`. Hence

\[
R\ge4A(L)-4A(h)\ge0,\qquad
R\le4A(L)+4A(h)\le8.
\]

For L=0, R=0. Assume L>0 below.

### Case 1: H dot Y is nonnegative

Let `a=beta/L`, `b=lambda/L`, and
`m=H/L=a(v_1+v_2)+b sum_{3..6}v_j`. Using the decreasing ratio just proved,

\[
R\le A(L)(4-m\cdot Y).
\]

The exact expansion is

\[
4-m\cdot Y
=a\sum_{i=1}^{2}\sum_{j=3}^{6}(1-v_i\cdot v_j)
 +2b\sum_{3\le i<j\le6}(1-v_i\cdot v_j).
\]

Since a<=1/2 and 2b<=1/2, and every summand is nonnegative,

\[
R\le D/2.
\]

This also covers h=0 by the analytic extension above.

### Case 2: H dot Y is negative

Necessarily beta>0 and x=|X|>0. Write y=|Y|<=4 and
`t=X dot Y/x`; then -4<=t<0. Adding a nonnegative multiple of Y to beta X
can only increase its normalized projection onto Y:

\[
\frac{d}{dq}\frac{(\beta X+qY)\cdot Y}{|\beta X+qY|}
=\frac{|Y|^2|\beta X+qY|^2-[(\beta X+qY)\cdot Y]^2}
       {|\beta X+qY|^3}\ge0.
\]

Along the interval before the given negative projection no zero vector is
crossed, so `H dot Y/h >= t`. Thus

\[
R\le4-H\cdot Y/h\le4-t.
\]

Because x is in [0,2], the convex quadratic `x^2+2xt` attains its maximum over
that interval at an endpoint. Therefore

\[
D=18-\tfrac12(x^2+y^2+2xt)
 \ge\min\{10,8-2t\}.
\]

For -1<=t<0, this gives `(4-t)/D<=1/2`. For -4<=t<=-1,
it gives `(4-t)/D<=8/10`. This proves R<=4D/5 in the second case and completes
the proof.

### Sharpness

Fix a unit vector e0, choose `Y=4e0` and unit v1,v2 with
`X=-x e0`, for x>0 tending to zero. Such v1,v2 exist: their first coordinates
are -x/2 and their other components are opposite. Take lambda=0 and beta
such that beta*x tends to infinity. Then

\[
R=4A(2\beta)+4A(\beta x)\longrightarrow8,
\qquad D=10+4x-x^2/2\longrightarrow10.
\]

Thus R/D tends to 4/5. This is a worst-case frozen-star construction, not a
statement about its frequency under the true Wilson law.

### A useful energy corollary

For any actual private link u in S^3, put `W_i=u dot v_i` and
`T=sum_i(1-W_i)`. The exact identity

\[
D=6T-\tfrac12\left|\sum_i v_i-6u\right|^2
\]

gives D<=6T. In particular,

\[
R\le\tfrac{24}{5}\sum_{i=1}^{6}(1-W_i),
\]

improving ETD27's loose coefficient 80 without any probabilistic hypothesis.
Any upper-corner expectation bound still requires the actual Wilson mean
deficit estimate; no interpolation-uniform expectation estimate follows.

## 3. ETD28-A2: sharp weak-reference Möbius error

For `d,rho` in [-1,1], |rho|<1, and

\[
\xi=\frac{d+\rho}{1+d\rho},
\]

the denominator is positive and

\[
|\xi-d|=\frac{|\rho|(1-d^2)}{1+d\rho}
\le\delta(|\rho|),\qquad
\boxed{\delta(\eta)=\frac{2\eta}{1+\sqrt{1-\eta^2}}.}
\]

This bound is sharp. For rho>0 let
`a=rho/(1+sqrt(1-rho^2))`, so rho=2a/(1+a^2). The inequality follows from

\[
2a(1+\rho d)-\rho(1-d^2)=\rho(d+a)^2\ge0,
\]

with equality at d=-a. Negative rho follows by replacing d,rho with -d,-rho.
Since delta is increasing, |rho_i|<=eta_i gives the revised valid product
budget

\[
\left|b_{\rm iso}-\mathbb E_{\mu_{\rm ev}}
           \left[s\prod_i d_i\right]\right|
\le\sum_i\delta(\eta_i).
\]

The product inequality is the ordinary telescoping estimate on [-1,1]; no
independent band observations or separate class normalizers are introduced.
For small eta, delta(eta)=eta+O(eta^3). The old bound remains correct, but is
looser. This coefficient improvement does not change the missing dynamical
occupation estimate.

## 4. Pooled response and conditional integration: necessary hypotheses

For a finite positive family with density proportional to
`exp(lambda_X S_X + lambda_Y S_Y)` times an integrable coupling-independent
base weight, the boundedness of the finite Wilson sums permits direct
differentiation. Thus

\[
\partial_X b=\operatorname{Cov}(s,S_X),\qquad
\partial_Y\partial_X b=\kappa(s,S_X,S_Y).
\]

Let Z denote all retained variables, including the class labels. If s is
Z-measurable and the disjoint X and Y private link sets are conditionally
independent given Z, then

\[
\mathbb E[S_XS_Y\mid Z]
=\mathbb E[S_X\mid Z]\mathbb E[S_Y\mid Z].
\]

The same substitution holds in every term of the third cumulant, with or
without the additional s. Since

\[
\mathbb E[S_i\mid Z]=4|P_i|A(L_i)-R_i,
\]

constants disappear from cumulants and the two minus signs cancel. This
proves precisely

\[
\kappa(s,S_X,S_Y)=\kappa_{\rm reduced}(s,R_X,R_Y).
\]

The argument fails without amendment if an omitted source depends on private
links, if a varied plaquette includes two private links, if s is not retained,
or if other varied action terms are omitted. The parity geometry in ETD27 R2
is intended to exclude those cases. This audit checks the implication from
that geometry, not an exhaustive fresh four-dimensional incidence enumeration.

## 5. Exact orbit normalization and the decoder obstruction

Suppose the commuting involutions T_i satisfy all of the following:

- dnu is invariant under each T_i, including the label prior and source;
- `s(T_i z)=-s(z)`;
- `K_j(T_i z)=K_j(z)` for j different from i;
- `K_i^+` is invariant and xi_i is odd under T_i.

The uniform finite-group average of `prod K_i` is `prod K_i^+`; its average
after multiplication by s is `s prod K_i^+ xi_i`. Integrating against dnu
proves the ETD27 numerator and denominator identities with the **same**
normalization. More generally, for the invariant sigma-field I,

\[
c=\mathbb E_{\rm original}[s\mid I]=s\prod_i\xi_i.
\]

The last expression is invariant. Original and even-law expectations agree
on every invariant observable, including |c|. For any I-measurable detector
`d_hat` in {-1,1} with original-law error epsilon,

\[
1-2\varepsilon
=\mathbb E[d_{\rm hat}s]
\le\mathbb E|c|
=\mathbb E_{\mu_{\rm ev}}\prod_i|\xi_i|.
\]

With the weak-reference budget Delta=sum_i delta(eta_i), this further gives

\[
\mathbb E_{\mu_{\rm ev}}\prod_i|d_i|
\ge1-2\varepsilon-\Delta.
\]

Consequently, for `q=tanh(L_*/2)<1`, the event G that at least k bands have
`|log(A_i/A_i')|<=L_*` obeys

\[
\boxed{\Pr_{\mu_{\rm ev}}(G)
\le\frac{2\varepsilon+\Delta}{1-q^k}.}
\]

This is a conditional obstruction, not a new proof that the required
detector exists after whole-band erasure. A concrete decoder must be
constructed using precisely the retained invariant observation; the earlier
ETD25B raw-relative-coordinate observation cannot simply be reused.

## 6. Three-copy identity and connected-support cancellation

For three independent copies of the same joint law, direct expansion gives

\[
\begin{aligned}
&\mathbb E[(s_1-s_2)(A_1-A_2)(B_1-B_3)]\\
&=\mathbb E[sAB]-\mathbb E[sA]\mathbb E[B]
 -\mathbb E[sB]\mathbb E[A]-\mathbb E[s]\mathbb E[AB]
 +2\mathbb E[s]\mathbb E[A]\mathbb E[B].
\end{aligned}
\]

This is the third joint cumulant, without any factor 1/2 or 1/3.

In the augmented permutation construction, each active factor is invariant
under simultaneous permutation of all colors on its support. Each inactive
factor minimum is invariant under separate permutations at each variable.
Thus a global color permutation on a connected active component preserves the
augmented density, even conditional on the base triples and activity graph.

Force each composite probe's **entire** variable and label support into one
component. When the three marked supports are not all in one component:

- If s is separate from both A and B, exchange colors 1 and 2 at s's component.
- If A is separate from both s and B, exchange colors 1 and 2 at A's component.
- The remaining case has s and A together while B is separate; exchange
  colors 1 and 3 at B's component.

Each is a measure-preserving involution and reverses exactly one difference in
the displayed product. These cases exhaust all partitions of three marked
supports other than the single-component partition. Therefore the
nonconnected contribution has expectation zero. A nonfactorable source or
correlated label prior must be included as an actual support hyperedge; it may
make the connectivity estimate useless but cannot be dropped to improve it.

For `R_e` in [0,8], the ETD27 bound 128 times the all-connected probability is
correct. The sharper pointwise response permits the amplitude-aware bound

\[
|\kappa(s,R_e,R_f)|
\le2\,\mathbb E\left[
 \min\{8,\tfrac45\max(D_e^{(1)},D_e^{(2)})\}
 \min\{8,\tfrac45\max(D_f^{(1)},D_f^{(3)})\}
 \mathbf1_{\rm all\ connected}\right].
\]

Every expectation here is under the true augmented three-copy reduced law.
The active graph itself still needs a paid gauge-covariant construction; this
formula does not cure the raw-gauge-lock obstruction.

## 7. Remaining limitations

No finite algebra error was found in the audited identities under their
displayed restrictions. This does not validate ETD11's joint probability
tail, the planar giant-component geometry imported in ETD27 R6, complete
source coverage, physical transfer/spectral matching, or any continuum limit.
The sharp frozen-star bounds do not establish their prevalence or decorrelation
under the Wilson law. The physical mass gap remains **OPEN**.

## 8. ETD28-A3: independent check of the Haar commutator core

This section reviews the coordinator's proposed continuous non-Abelian core.
It is an exact two-Haar-variable control, **not** a derived four-dimensional
Wilson effective kernel. The parameter t is its dimensionless tilt strength,
not physical time. The proposed density, posterior and leading asymptotic all
have the correct factors. In fact the signed scalar admits a closed Bessel
formula.

Let P,Q be independent probability-Haar SU(2) variables and

\[
c=\tfrac12\operatorname{ReTr}(PQP^{-1}Q^{-1})\in[-1,1].
\]

Write P=(p0,p), Q=(q0,q) as unit quaternions. Direct multiplication gives

\[
c=1-2|p\times q|^2.
\]

Under S^3 Haar, `R=|p|^2` has Beta(3/2,1/2) density
`(2/pi) r^(1/2)(1-r)^(-1/2)`. Conditional on the direction of p, the squared
norm U of the two components of q perpendicular to p is uniform on [0,1].
Rotational invariance makes that conditional distribution independent of P.
Therefore z=(1-c)/2=RU, with R and U independent. For 0<z<1,

\[
f_z(z)=\int_z^1\frac{f_R(r)}r\,dr
=\frac2\pi\int_z^1\frac{dr}{\sqrt{r(1-r)}}
=2-\frac4\pi\arcsin\sqrt z.
\]

The Jacobian |dz/dc|=1/2 gives

\[
\boxed{f_c(c)=1-\frac{\arccos c}{\pi}
=\frac12+\frac{\arcsin c}{\pi}.}
\]

In particular `f_c(c)+f_c(-c)=1`, its integral on [-1,1] is 1, and
`E c=1/4`. These are useful normalization checks.

Now give s=(-1)^m the two equal **prior** weights and tilt by exp(t*s*c).
For x=s*c, the pooled unnormalized density is

\[
\tfrac12 e^{tx}[f_c(x)+f_c(-x)]=\tfrac12e^{tx}.
\]

The common normalizer is sinh(t)/t, interpreted as 1 at t=0. Thus

\[
\boxed{p_t(x)=\frac{t e^{tx}}{2\sinh t},\qquad
\mathbb E[s\mid x]=\frac2\pi\arcsin x.}
\]

The posterior formula is independent of t because the tilt is common after
conditioning on the corrected x. It does not mean the two post-action class
weights remain equal.

For t>0 integration by parts and the S^1 Haar representation of I0 give

\[
\int_{-1}^{1}e^{tx}\arcsin x\,dx
=\frac{\pi}{t}\,[\cosh t-I_0(t)].
\]

Hence the stronger exact identities are

\[
\boxed{b_{\rm core}(t)=\frac{\cosh t-I_0(t)}{\sinh t},}
\]

\[
K_+(t)=\mathbb E e^{tc}=\frac{e^t-I_0(t)}t,
\qquad
K_-(t)=\mathbb E e^{-tc}=\frac{I_0(t)-e^{-t}}t.
\]

At t=0, K_+=K_-=1 and b_core=0 by continuity; at small t,
`b_core=t/4+O(t^3)`, agreeing with E c=1/4. At large t,

\[
b_{\rm core}(t)
=1-\sqrt{\frac{2}{\pi t}}+O(t^{-3/2}),\qquad
\frac{K_-(t)}{K_+(t)}\sim\frac1{\sqrt{2\pi t}}.
\]

The leading constant can also be checked without relying on a quoted Bessel
asymptotic: y=t(1-x) has truncated exponential density
`e^(-y)/(1-e^(-2t))` on [0,2t], and
`arccos(1-y/t)~sqrt(2y/t)`.
Dominated convergence, with `arccos(1-z)<=pi*sqrt(z/2)` for z in [0,2], gives
the coefficient `(2/pi)*sqrt(2)*Gamma(3/2)=sqrt(2/pi)`.

Both signs have the same maximum corrected trace 1: commuting pairs attain
c=1, while perpendicular pure imaginary unit quaternions attain c=-1. The
unequal Laplace powers therefore exhibit a genuine finite-core entropy
difference despite equal classical extrema. Transferring this conclusion to
the physical Wilson class scalar would require the actual induced P,Q law,
all residual action and source factors, and uniform moving-cutoff estimates;
none is supplied by this control.

## 9. ETD28-A4: two independent commutators and the independence obstruction

The proposed two-commutator reference, its 1/3 bound, the grouped convolution
bound and the residual-odds estimate are all correct under the stated product
Haar hypothesis. This section independently derives the normalization and
checks the correlation counterexample. Status: **PROVED-DRAFT** for this
reference mechanism; **OPEN** for an embedding in the original Wilson law.

### 9.1 Classical character input and its actual scope

The primary source actually opened in this review is Michael Magee and Doron
Puder, *Surface Words are Determined by Word Measures on Groups*,
[arXiv:1902.04873v2](https://arxiv.org/abs/1902.04873v2), Theorem 1.1 on printed
page 2 and the proof discussion in Section 2 on printed page 6. That theorem
is explicitly attributed to Frobenius and Frobenius-Schur. Its surface word
uses distinct letters, evaluated at independent probability-Haar variables.
It is not a theorem about arbitrarily correlated commutators or Wilson
holonomies. The cited pages, not the full paper's converse theorem, were read.

Let rho_n be the n-dimensional irreducible unitary representation of SU(2)
and chi_n its character, for n=1,2,... . Schur averaging gives

\[
\int\rho_n(P)\rho_n(Q)\rho_n(P)^{-1}\,dP
=\frac{\chi_n(Q)}n I_n.
\]

Matrix-coefficient orthogonality then gives

\[
\mathbb E\rho_n([P,Q])
=\frac1n\int\chi_n(Q)\rho_n(Q)^{-1}\,dQ
=n^{-2}I_n.
\]

For `C_g=prod_{j=1}^g[P_j,Q_j]` with all 2g group variables independent Haar,
independence allows multiplication of these matrix expectations. Thus

\[
\mathbb E\chi_n(C_g)=n^{1-2g}.
\]

For g>=2 the resulting density with respect to probability Haar is

\[
p_g(U)=\sum_{n\ge1}n^{1-2g}\chi_n(U).
\]

Indeed the series converges absolutely and uniformly since
`|chi_n(U)|<=n` and `sum n^(2-2g)<infinity`. Character orthogonality gives the
stated coefficients and normalization, and uniqueness for central finite
measures identifies the series with the pushforward law. No extra dimension
factor belongs in this density.

### 9.2 Exact g=2 density and its center ratio

At eigenangle theta in (0,pi), `chi_n(U)=sin(n theta)/sin(theta)`. The ordinary
sine series, obtained by integrating the cosine series for `sum cos(n theta)/n^2`,
is

\[
\sum_{n\ge1}\frac{\sin(n\theta)}{n^3}
=\frac{\theta(\pi-\theta)(2\pi-\theta)}{12}.
\]

Consequently

\[
\boxed{p_2(U)=
\frac{\theta(\pi-\theta)(2\pi-\theta)}{12\sin\theta}.}
\]

The endpoint limits are positive:

\[
p_2(I)=\pi^2/6,\qquad p_2(-I)=\pi^2/12.
\]

The formula is a density relative to group Haar, not the density of the
angle itself. Since -U has eigenangle pi-theta, the common factor
`theta*(pi-theta)/(12 sin(theta))` cancels in the ratio, giving

\[
\boxed{\xi_2(U)=\frac{p_2(U)-p_2(-U)}{p_2(U)+p_2(-U)}
=\frac{\pi-2\theta}{3\pi},\qquad |\xi_2|\le\frac13.}
\]

The pointwise constant 1/3 is sharp at U=I and U=-I, including the endpoint
limits. Both endpoint densities are finite and strictly positive. For one
commutator the Haar density is `(pi-theta)/(2 sin(theta))`: it diverges at I
and tends to 1/2 at -I, so its center-translated ratio is not uniformly
controlled. This is consistent with Section 8's trace-density calculation.

For any measurable common W>=0 for which the two masses are finite and their
sum is positive, define

\[
Z_m=\int W(U)p_2((-1)^mU)\,dU.
\]

The pointwise inequality
`|p_2(U)-p_2(-U)| <= [p_2(U)+p_2(-U)]/3` integrates against W directly. Therefore

\[
\left|\frac{Z_0-Z_1}{Z_0+Z_1}\right|\le\frac13.
\]

W may be arbitrarily strong and need not be a class function. The two class
integrals must use the same corrected variable U and the same W; that common
weight condition is essential.

### 9.3 Grouped convolution: the parity algebra

Put `E=(p_2(U)+p_2(-U))/2` and `O=(p_2(U)-p_2(-U))/2`. Then E>=0 and
`|O|<=E/3`. For Haar convolution, center parity behaves differently from
pointwise multiplication:

\[
E*O=O*E=0,\qquad
E*E\text{ is even},\qquad O*O\text{ is odd}.
\]

For example, in the integral defining E*O, the substitution V -> -V preserves
E(V) and reverses the sign of O(V^{-1}U), so the integral vanishes. A center
shift of the output of O*O can be put into either one factor, and hence
reverses its sign. These observations also follow from the disjoint even and
odd representation channels.

For 2k independent commutators, grouping them in independent pairs gives

\[
p_{2k}=p_2^{*k}=E^{*k}+O^{*k}.
\]

Positivity of convolution yields

\[
|O^{*k}|\le |O|^{*k}\le3^{-k}E^{*k}.
\]

Hence

\[
\boxed{
\left|\frac{p_{2k}(U)-p_{2k}(-U)}{p_{2k}(U)+p_{2k}(-U)}\right|
\le3^{-k}.}
\]

The same common-W integration argument gives the class-bias bound 3^(-k).
Sharpness is claimed only for the g=2 constant; the grouped bound need not be
optimal for k>1.

### 9.4 Residual comparison with the correct factor one-half

Let q=3^(-k), and suppose the actual unnormalized class densities in the same
corrected variable are

\[
a_m(U)=W(U)p_{2k}((-1)^m U)r_m(U),\qquad r_m(U)>0,
\]

with `|log(r_0(U)/r_1(U))|<=Delta` pointwise on the common support. The reference
bound is equivalent to

\[
\left|\log\frac{p_{2k}(U)}{p_{2k}(-U)}\right|
\le2\operatorname{arctanh}q.
\]

Adding the residual log ratio and converting odds to bias gives

\[
\left|\frac{a_0(U)-a_1(U)}{a_0(U)+a_1(U)}\right|
\le\tanh\left(\operatorname{arctanh}(3^{-k})+\Delta/2\right).
\]

Integrating the positive common mass proves the same bound on the total bias.
The argument also permits an arbitrary retained exterior variable z and a
common measure dnu(z), provided the displayed bound is uniform in (U,z), all
class-dependent priors and source factors are included in r_m, and all common
factors remain in W. An average residual bound or a bound under a different
source law would require a separate argument.

### 9.5 Mandatory correlation counterexample

Take P,Q independent Haar and set

\[
(P_1,Q_1)=(P,Q),\qquad (P_2,Q_2)=(Q,P).
\]

Each ordered pair separately has exactly the probability-Haar product law,
but the pairs are perfectly correlated. Since

\[
[Q,P]=[P,Q]^{-1},
\]

their product C_2 is identically I. Its law is a point mass, not p_2 dU. For the
same positive continuous weight `W(U)=exp(t ReTr(U)/2)`, its two translated
class masses are e^t and e^(-t); their bias is tanh(t), which tends to one and
violates the 1/3 reference bound. Thus even exact Haar-product marginals for
each pair, together with the presence of two commutators, do not replace
independence between the pairs.

This is also a useful abelian control: in U(1), every commutator equals the
identity even when all generators are independent Haar. The analogous
translated point masses and common weight exp(t Re U) again give tanh(t).
The SU(2) smoothing here therefore uses genuine noncommutative group
integration; it is not a raw-gauge-coordinate connectivity effect.

### 9.6 What this pays and what remains unpaid

The reference theorem pays the complete continuous group integration and
arbitrary **common** strong reweighting of the product commutator. It does not
establish that actual neighboring Wilson bands contain independent Haar
commutator factors, or that their induced residual r_0/r_1 has bounded
logarithm. Those are quantitative hypotheses to prove for the actual source
and retained exterior, not consequences of drawing a two-handle diagram or
of one-pair marginal Haar invariance. The correlated inverse-pair example
must be retained as a regression control for any such embedding.
