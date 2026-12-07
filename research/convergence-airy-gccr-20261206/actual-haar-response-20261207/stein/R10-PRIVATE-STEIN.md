# R10 — original-Wilson private Stein controls certify an upper observed response

Date 2026-12-07. Base `5cf5d30cb3be4117c765938f6e792a708ee44cdf`.
Gate: `P1-COARSE-MARKED-IR-BUDGET`, original-score branch.
General statements: PROVED-DRAFT. The displayed open-star calculation has
an EXACT-FINITE-CERTIFICATE, not a global twist or physical mass-gap result.

## 1. Trigger and source return

FR3 of the preceding packet legitimizes a positive Wilson approximation,
but its observed response still contains the fiber integral M1(y)^2/M0(y).
A regression on finitely many observed functions only approximates the
conditional expectation from below in L2. It cannot certify a small upper
response. Full-score variance pays no private integration refund.

Retrieved and read Assaraf–Caffarel, *Zero-variance principle for Monte Carlo
algorithms*, arXiv:cond-mat/9911396v1, equations (5)–(12), pages 2–4;
Mira–Solgi–Imparato, *Zero Variance Markov Chain Monte Carlo for Bayesian
Estimators*, arXiv:1012.2983v2, sections 3–5, equation (8), Propositions 1–2
and the boundary counterexample. Their mean-preserving differential
controls motivate the return. They prove neither the present conditional
Wilson certificate nor a gauge spectral gap. We replace sampled variance
fitting by a deterministic, positive quadratic certificate.

Primary sources:
- https://arxiv.org/pdf/cond-mat/9911396
- https://arxiv.org/pdf/1012.2983

## 2. Actual-law contract and conditional centering

Let p_t(dy,du) be the normalized finite original Wilson law with all fixed
or summed center labels, actual scalar factors and a fixed nonnegative
retained-measurable source. The private coordinates u are a product of
SU(2) link variables. Write its unnormalized weight as w_t(y,u). Keep Y
fixed; Y may be a function of the retained variables y. Take the ORIGINAL
score S_t=partial_t log w_t. A t-dependent scalar is part of S_t and of the
endpoint masses, even when its centered contribution vanishes.

Use the product unit-S3 metric in the private coordinates, and define

    L_t f = Delta_u f + <grad_u log w_t, grad_u f>.

For a C2 function f, compact-group integration by parts gives

    E_t[L_t f | y]=0,
    E_t[g L_t f]=-E_t<grad_u g,grad_u f>.

The source has zero private derivative and cancels in the conditional
identity; differentiability of that retained source is unnecessary.
Consequently H_j=L_t f_j obeys E_t[H_j|Y]=0. Private fields must preserve
the retained observation and all conditioned labels. If an internal source
is used, its private logarithmic derivative must be included. If a hard
internal restriction is used, its boundary flux must be paid. No Faddeev–
Popov quotient or singular-fiber boundary is being silently introduced.

## 3. Upper certificate, in the correct direction

For an arbitrary real CONSTANT m and coefficients a_j (only the a_j are
also allowed to be Y-measurable when integrable), conditional Jensen gives

    I_Y(t) = Var_t(E_t[S_t|Y])
           <= E_t[(S_t-m-sum_j a_j H_j)^2].                 (R10.1)

For constant coefficients define V=Var_t S_t, c_j=E_t[S_t H_j] and
G_ij=E_t[H_i H_j]. Then

    I_Y(t) <= V-c^T G^dagger c.                            (R10.2)

Here c is orthogonal to ker G, because a null linear combination of the
H_j vanishes almost surely. Thus the pseudoinverse expression is legitimate
even for redundant controls. It is an upper bound, not an assertion that
the finite controls span the full private subspace. The cross moments are
the ordinary original-law gradient moments

    c_j=-E_t<grad_u S_t,grad_u f_j>.

For rigorous arithmetic use (R10.1) with fixed rational m,a. No numerical
matrix inverse or empirically fitted regression coefficient is accepted
without an outward error certificate. The functions may be proposed
numerically; the resulting residual is checked independently.

## 4. Positive all-spin approximation: no derivative of a surrogate

Suppose the previous SW3 positive factor construction gives pointwise

    kappa_t w_t <= w_J,t <= w_t,   0<kappa_t<=1.

The controls H_j remain those of the ORIGINAL w_t, not w_J,t. For any
nonnegative residual square, normalization and positivity imply

    E_t R_t^2 <= kappa_t^(-1) E_J,t R_t^2.

Combining with (R10.1),

    I_Y(t) <= kappa_t^(-1)
              E_J,t[(S_t-m-sum_j a_j H_j)^2].              (R10.3)

This pays the approximation by a multiplicative positive moment price;
the earlier additive osc(S)(1-kappa) response price is unnecessary for this
specific certificate. The right side is an ordinary positive polynomial
moment when the original Wilson score and chosen f_j are polynomials in
quaternions. No division by a small M0(y), no differentiation of w_J, and
no derivative of a moving decoder occur. Arbitrary retained source remains
inside the moment; the inequality does not compute an unknown source law.
Large residual size, certificate complexity and physical source eligibility
are still real costs.

## 5. A paid original six-plaquette container

Use the SAME open Wilson star as the OM chain. Private u∈S3, retained
v∈S3, four frozen staples I, one retained staple V and target staple s I:

    dmu_s(u,v) = Z_s^(-1) exp{beta[(4+s)u0+u·v]} du dv,
    -1<=s<=1,   Y=v,   X=partial_s log w_s=beta u0.          (R10.4)

All six original Wilson factors incident to the private link are retained.
The domain is the six-face link-star cell complex with open exterior, not
a complete rectangular four-dimensional box. This is an open-container
conditional Wilson integral, with source h(v)=1 for the following numbers.
The general conditional-centering theorem permits arbitrary nonnegative
h(v), but those other-source moments have not been computed here. The
single local sign is not a closed global magnetic twist. In a larger
Wilson box, every extra face involving the retained boundary variable V
belongs to h(v) and cannot be discarded. Only the general conditional
formula, not the printed h=1 numerical values, transfers to that box.

Put k=(4+s)beta, F(k)=2 I1(k)/k and a(k)=I2(k)/I1(k). Integrating v gives
exactly Z_s=F(beta)F(k) and u marginal exp(k u0)/F(k). For f=u0,

    H_s = -3u0 + k(1-u0²) + beta[v0-(u·v)u0].

Let M_j=E_k[u0^j]. Conditional rotational symmetry of v about u gives

    E[H_s|v]=0,
    c=E[u0 H_s]=-(1-M2),
    G=E[H_s²]
     =9M2-6k(M1-M3)+k²(1-2M2+M4)
       +beta a(beta)(1-M2).                               (R10.5)

Therefore the one-control upper bound is

    I_Y(s)<=beta²[(M2-M1²)-c²/G].                          (R10.6)

The checker uses fixed rational approximations to m=beta M1 and
coefficient beta c/G, then re-evaluates the nonnegative square using exact
rational interval arithmetic; (R10.6) is not trusted as floating subtraction.

### Exact moments and full-path payment

For normalized Haar on S3,

    E_Haar[u0^(2j)]=Catalan(j)/4^j,    odd moments=0.

Expand exp(k u0) to degree72. For k>=0 every integrated term in every
moment used is nonnegative. The missing absolute series is at most

    [k^73/73!]/[1-k/74],  for k<74.

Divide outward intervals for each unnormalized moment by the positive
normalization interval. No representation tail, quadrature error or
Monte Carlo error remains unpriced.

For the path split [-1,1] into64 cells of half-width h=1/64. At cell center
s_i certify q_i=E_i(X-m_i-a_i H_i)^2. For |s-s_i|<=h,

    dmu_s/dmu_i <= exp(2 beta h),
    H_s-H_i = beta(s-s_i)(1-u0²),
    sqrt(I_Y(s))<=exp(beta h)[sqrt(q_i)+|a_i| beta h].

Hence the HALF Fisher length has the rigorous rational upper bound

    L_Y <= sum_i h exp(beta h)[sqrt(q_i)+|a_i| beta h].     (R10.7)

Exponential bounds use a positive Taylor series and geometric tail; square
roots use integer isqrt and an outward rational ceiling. The checker proves
L_Y<1/4 at beta=1/2,1,3/2,2, which is strictly below pi/2. It also certifies
the actual endpoint scalar imbalance

    b=[F(5beta)-F(3beta)]/[F(5beta)+F(3beta)]>1/100

at every one of these values. Thus a successful local response certificate
does not pay a small global center imbalance. The exact decimals, outward
bounds and selected rational coefficients are in STEIN-CERTIFICATE.json.
Normalized endpoint affinity is at least cos L_Y >=1-L_Y²/2. The actual
mixture affinity also pays sqrt(1-b²); the checker prints a conservative
rational lower bound (1-b_upper²)(1-L_upper²/2).

### Full eleven-face environment: no unpaid retained-link field

The open-star example was then embedded into the actual conditional Wilson
law of two parallel free links sharing one plaquette, with every other
link fixed to I. Use periods at least four in the direction separating the
two links, so they share exactly one face. Each free link meets six faces;
their union contains eleven distinct faces. Four U-only faces are unmarked,
one U-only face carries s, the shared face is u·v and all five V-only faces
are retained. The exact weight is

    exp{k u0 + beta u·v + ell v0},
    k=(4+s)beta, ell=5beta.                               (R10.8)

Faces outside this union are fixed constants, common to both local mark
endpoints. Thus ell is not a fitted external field or an omitted boundary
term. This is a genuine eleven-face conditional of the original isotropic
Wilson action. It is still a local mark, not a closed torus twist.

The SAME H_s and conditional-centering argument hold, since ell v0 has no
private-U derivative. A compact form of its second moment is

    E H_s² = E[2+u0²+k(u0-u0³)+beta(u·v)(1-u0²)].          (R10.9)

One derivation is the unit-S3 weighted Bochner identity with
Hess u0=-u0 g and Ric=2g. Equivalently, integrate
E H_s²=-E<grad u0,grad H_s> and subtract E L_s(u0²)/2=0;
this produces (R10.9) with no appeal to a quotient-curvature estimate.

Integrate v using z=ell²+beta²+2ell beta u0:

    Z_s=int exp(k u0) F(sqrt(z)) du,
    int (u·v) exp(ell v0+beta u·v) dv
       =2(beta+ell u0) d_z F(sqrt(z)).

Both F and d_z F have positive power series in z. Expanding z^j gives
nonnegative polynomial coefficients because ell,beta>=0. After multiplying
the exp(k u0) series and using Haar moments, all retained terms in the
moment integrals used here are nonnegative. The checker truncates F at
degree32 in z and exp at degree64; each missing series is bounded by its
first omitted term divided by one minus a decreasing ratio. Uniformly
z<=(ell+beta)². The joint remainder is bounded by the sum of the exponential
tail times the full F bound and the F tail times the full exponential
bound. The derivative series uses the corresponding positive derivative
tail. Every normalizer is bounded from below before division.

With32 path cells, `stein_environment.py` certifies:

| beta | Half Fisher length, outward rounded upper bound | Normalized affinity, safe lower bound | Actual scalar imbalance, approximately |
|---|---:|---:|---:|
| 1/2 | 0.052660 | 0.998613 | 0.230398 |
| 1 | 0.064913 | 0.997893 | 0.603137 |
| 3/2 | 0.056629 | 0.998396 | 0.831155 |
| 2 | 0.052057 | 0.998645 | 0.934105 |

The exact accepted inequalities remain L<1/4 and b>1/100; the JSON contains
the rational length upper and interval-arithmetic computation. The
corresponding OM2 direct fiber calculation, independently implemented,
encloses the beta1 imbalance in [.5961521162,.6100238485], containing our
positive-series value. This comparison checks a common quantity; it does
not turn either local mark into a global magnetic sector.

The eleven-face extension belongs to the same R10 return, not an eleventh
ETD cycle. It strengthens the paid source/environment scope of the finite
calibration. A larger dynamical exterior, arbitrary physical source and a
global admissible detector remain additional inputs.

## 6. Adversarial controls and remaining input

1. S=Y2 on two independent fair observed bits: regression only on Y1 gives
   zero, while actual observed Fisher is1. Regression is a lower diagnostic.
2. S=Y and H=Y on one fair bit: E H=0 globally, but subtracting H gives zero
   residual although observed Fisher is1. Conditional centering is essential.
   Likewise m is a scalar constant: allowing m(Y)=Y in the same example
   would incorrectly erase the entire observed score.
3. Omit an internal source exp(lambda u0) from L_k: then
   E[L_k u0]=-lambda E(1-u0²), not0. The checker verifies the nonzero sign
   with exact intervals. Source changes cannot be hidden in a fit.
4. The construction works on U(1) as well. It is a computational certificate
   adapter, not the missing non-Abelian physical distinction. The latter
   must enter the actual coarse moment values and topology/source geometry.
5. Local derivative controls cannot remove a score component already
   measurable in Y. In particular they do not erase a recoverable center
   detector collar or a pure mark-dependent scalar. Keep P2 and P3 separate.

Paid edge: observed upper response can now be certified from ordinary
positive original-score moments; the displayed full paths in the six-face
open star and the full eleven-face Dirichlet Wilson conditional are paid.
Unpaid edge: obtain a small
residual and the correct prior on an admissible physical block, uniformly
over the required original source law, and couple it to all global labels.
