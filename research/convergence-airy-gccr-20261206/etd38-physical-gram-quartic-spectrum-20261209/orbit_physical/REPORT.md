# OP — Exact orbit sampling, spatial source loss and its degree dependence

2026-12-09. Baseline `fec2cdf76673dd65e90b7c738928c70026acb23c`.
All analytical claims below are **PROVED-DRAFT**. This is a linked attack
on `P1-ACTUAL-ORBIT-ALIGNED-SOURCE-PARITY-BUDGET` with a sharply delimited
physical-source obstruction. No claim of a physical mass gap is made.

The sixth linked return, [OP6-CENTERED-NEUTRAL-GRAM.md](OP6-CENTERED-NEUTRAL-GRAM.md),
then pays the exact conditional vacuum-removal constraint omitted by the
uncentered OP2 frame. Its neutral exponent and growing-degree range are
different and must be used when that constraint is required.

## 0. Law, source orientation and inherited material

Use the original periodic four-dimensional SU(2) Wilson law, periods at
least four, normalized link Haar, equal bare prior for the target `t23`
label `s=+/-1`, all other twists zero. Choose transfer time 2. Thus a
direction-3 spatial winding loop on the initial time slice is an admitted
spatial observable. All original plaquettes remain in every conditional
below.

ETD35-ST2 supplies exact collective coordinates `X_i=P r_i`, `Y_j=Q t_j`
on the full direction-2 and direction-3 wrapping seams. Shapes and all
other links form `z`; their prior Jacobian is one. Conditional on `(Q,z,s)`,
the root P is a four-dimensional Bingham variable. That coordinate theorem,
ST3 eigenframe alignment, and the old ETD28 coherent commutator scalar
bias are inherited, count zero, and are not asserted as new discoveries.

At the coherent exterior `z0`, every shape and non-seam link is I. The
complete action is

    S_s(P,Q;z0)=C+t s Re[P,Q],       t=beta N0 N1.

The spatial winding loop at the chosen initial slice has holonomy Q;
write `x=Re Q`. Every polynomial `f(x)` is a label-independent,
gauge-invariant spatial source. `f(-x)=(-1)^L f(x)` specifies a fixed
electric parity when only powers of the parity of L are admitted.
These are conditional periodic trace/source statements. The physically
matched open-center gluing operator has a different joint law; no result
below identifies its norm with a worst diagonal posterior or with this
conditional source matrix.

## OP1. Field-uniform exact root simulation and an actual scalar estimator

### Obstacle and source return

The 100-coordinate exact score still leaves large Bingham parameters;
raw Haar rejection can have a vanishing acceptance. Read Kent, Ganeiber
and Mardia (2018), accepted manuscript, pp.7–9, Eqs.(3.1)–(3.6), including
the angular Gaussian envelope derivation. A recent Sam Power (2026)
uniform-complexity preprint was discovered, but its full proof was not
retrievable; none of its claimed constants is used. The following weaker
dimension-four uniform constant is proved directly.

For a real symmetric M put `m=max eig(M)`, `A=m I-M>=0`, with one zero
eigenvalue, and `Omega=I+A`. An angular central Gaussian proposal obtained
by normalizing a Gaussian with covariance `Omega^-1` has Haar density

    q_A(p)=sqrt(det Omega)/(1+p^T A p)^2.

If `y=p^T A p`, then `e^-y(1+y)^2<=4/e`. Accept this proposal with

    a(p)=(e/4) exp(-y) (1+y)^2.                         (OP1.1)

Every accepted root has exactly the original conditional Bingham law.
This is global rejection sampling, not a local diffusion and not a Gibbs
sampling claim for the whole four-dimensional model.

Let `Z_A=int exp(-p^T A p) dp` and let alpha be proposal acceptance. Then

    alpha=(e/4) Z_A sqrt(det(I+A))
          >= alpha0:=2/(3 sqrt(3) pi^2)>0.              (OP1.2)

**Proof of the uniform lower bound.** Diagonalize A with its first
eigenvalue zero and write the two hemispheres as
`p=(+/-sqrt(1-|u|^2),u)`. Their combined normalized S3 measure is
`pi^-2 (1-|u|^2)^-1/2 du`. The cube `|u_j|<=1/sqrt(3)` lies in the ball.
For each nonzero eigenvalue a,

    int_(-1/sqrt(3))^(1/sqrt(3)) exp(-a u^2)du
      >= [2 exp(-1/3)/sqrt(3)]/sqrt(1+a),

by changing to `v=sqrt(1+a)u`, restricting to the original interval and
using `a/(1+a)<=1`. Multiply these three inequalities, discard the
Jacobian factor which is at least one, and multiply by `e/4`. This proves
(OP1.2), including every degeneracy of M. The expected number of proposals
is at most `3 sqrt(3) pi^2/2`, independent of beta, lattice volume or
frozen exterior. No Poincare inequality is inferred.

The same proposal gives a uniformly controlled estimator of the actual
unnormalized scalar:

    log Z(M)=m+log(4/e)-0.5 log det(I+A)+log alpha.     (OP1.3)

For two actual class matrices M+ and M-, all large shifts and determinants
are retained. Independent proposal accept/reject indicators estimate
alpha+ and alpha-; they do not sample a fictitious equalized class law.
For ideal exact arithmetic, with `d=alpha0(1-exp(-epsilon/2))`, n proposals
per class and `4 exp(-2 n d^2)<=delta`, the two empirical acceptances give
the log class ratio with error at most epsilon and probability at least
`1-delta`. Indeed Hoeffding's bounded Bernoulli estimate gives absolute
error at most d in each alpha, hence log error at most epsilon/2. This is
a mathematical confidence guarantee; the executable floating diagnostic
is not advertised as interval-exact sampling. Neither (OP1.2) nor the
estimator bounds the class scalar under the outer Wilson law.

## OP2. The whole spatial source Gram has a sharp Hermite loss

### Exact source-preserving class transport

For fixed Q with real part x, split R4 into the plane spanned by 1 and
`Im Q` and its orthogonal plane. The squared P component in either plane
is uniform on `[0,1]` under Haar. If r is the component in the second plane,

    c(P,Q):=Re[P,Q]=1-2(1-x^2)r.

Exchange the two planes by an orthogonal involution `O_Q`. Then
`c(O_Q P,Q)=2x^2-c(P,Q)`. The map `(s,P,Q)->(-s,O_Q P,Q)` is an involution
with Haar Jacobian one, and it leaves every spatial source `f(Q)` fixed.
Choose the transverse plane basis measurably, with an auxiliary Haar frame
if gauge covariance is desired; degeneracies `Q=+/-I` are harmless.

The two actual root integrals are

    Z_s(x)=exp(s t x^2) sinh(t(1-x^2))/(t(1-x^2)),     (OP2.1)

with their continuous endpoint values. In particular
`Z_+/Z_-=exp(2t x^2)`. The accepted mass conditional on Q is exactly
`2/(1+exp(2t x^2))`; it saturates the upper bound given by the smaller
actual class mass. This scalar identity is a specialization/reconstruction
of inherited ST3 and ETD28 and has zero separate event count. Its use here
is to preserve an entire genuinely spatial source algebra.

Put `d sigma(x)=dx/sqrt(1-x^2)` on `(-1,1)`. Common positive factors cancel
from all source generalized eigenvalues. Define

    D_t(f)=int |f|^2 (1-exp(-2t(1-x^2)))
                         (1+exp(-2t x^2)) d sigma,
    N_t(f)=int |f|^2 (exp(-2t x^2)-exp(-2t)) d sigma.

The common source Gram is proportional to D_t and its accepted part is
proportional to `2 N_t`. The complete source reserve on the polynomial
space `P_L={degree<=L}` is therefore

    rho_L(t)=inf_(0!=f in P_L) 2 N_t(f)/D_t(f).        (OP2.2)

This is a generalized matrix eigenvalue, includes every interference
term and permits coefficients depending on t. Since the conditional
signed posterior is nonnegative, the signed Gram norm is exactly
`1-rho_L(t)`. Restricting to the parity of L gives the same leading result.

**Theorem OP2.** For each fixed nonnegative integer L,

    rho_L(t) ~ c_L t^(-L-1/2),
    c_L=sqrt(2) (L!)^3/[sqrt(pi) (2L)!].               (OP2.3)

An asymptotically minimizing monic source is

    g_(L,t)(x)=H_L(sqrt(2t)x)/(2 sqrt(2t))^L.          (OP2.4)

The leading source is a scaled Hermite polynomial, not in general `x^L`.
For example `g_(2,t)=x^2-1/(4t)`: the interference with the constant source
changes the leading constant. These sources lie in a fixed electric
parity, so mixing two electric sectors is not the explanation.

**Proof.** Let `G_t(f)=int_R exp(-2t x^2)|f|^2 dx` and
`D_0(f)=int_(-1)^1 |f|^2 d sigma`. On any fixed finite-degree space,
`D_t/D_0->1` and `N_t/G_t->1` uniformly as quadratic forms; the explicit
uniform proof is OP3 below. The monic Hermite polynomials (OP2.4) are
orthogonal for G_t, with

    G_t(g_(j,t))=sqrt(pi) j! / [(4t)^j sqrt(2t)].

Rodrigues' formula and j integrations by parts prove this orthogonality
and norm directly. Also `g_(j,t)->x^j` coefficientwise and
`D_0(x^j)=pi (2j)!/(4^j(j!)^2)`. In the G_t-orthonormal Hermite basis,
the largest eigenvalue of D_0 is bounded below by its last diagonal and
above by its trace. The other diagonals are lower powers of t, hence

    lambda_max(D_0 relative to G_t)
      ~ a_L(t):=sqrt(pi) (2L)! t^L sqrt(2t)/(L!)^3.

Thus `rho_L~2/a_L`, giving (OP2.3). The trace argument also proves that
the displayed trial source is asymptotically optimal for the whole span.
The fixed-parity subspace contains degree L and omits some smaller
diagonals, so the same proof applies. DLMF18.3 fixes the Hermite/Chebyshev
normalizations; the extremal/matrix argument here is derived explicitly.

## OP3. The result remains sharp for increasing physical source degree

The fixed-degree theorem alone cannot be used for increasing source
degree, which may be required when a physical cutoff is approximated.
Polynomial degree alone does not certify physical-energy admission.
A new uniform comparison pays the degree step for this source family.
The only additional source mechanism is the positive Mehler sum, read in
Foata (1978), complete proof §§2–6, and DLMF18.18.28.

For `t>1`, define

    d_L=sqrt(2L+1) [exp(L^2/(8t))-1],
    e_L=(2L+1)[sqrt(pi/(2t))+exp(-2t)],
    u_L=(1+d_L)^2 a_L/(1-L/(2t)),
    r^2=[(L+1)log 3+2log t]/t,
    C=3^(L+1) sqrt(t)/(2 sqrt(pi)),
    n_-=1-C exp(-t)/t-exp(-2t)u_L,
    n_+=(1-r^2)^(-1/2)+sqrt(pi)/(2t^(3/2)).

Assume `L<2t`, `d_L<1`, `e_L<1`, `r^2<1` and `n_->0`. Then

    [2/a_L] n_- (1-L/(2t))/[(1+e_L)(1+d_L)^2]
       <= rho_L(t)
       <= [2/a_L] n_+/[(1-e_L)(1-d_L)^2].             (OP3.1)

These are finite-t inequalities on the entire source span, not a
large-t extrapolation of quadrature.

**Hermite/arcsine comparison.** The explicit polynomial expansion is

    g_(j,t)=sum_(k=0)^floor(j/2)
        (-1)^k j! x^(j-2k)/[k!(j-2k)!(8t)^k].

The central binomial bound `D_0(x^j)>=pi/(2j+1)` and
`D_0(x^(j-2k))<=pi` show
`||g_(j,t)-x^j||_(D0)<=d_L ||x^j||_(D0)` for j<=L.
Consequently each diagonal of D_0 in the G_t-orthonormal basis lies
between `(1-d_L)^2 a_j` and `(1+d_L)^2 a_j`. Moreover

    a_(j-1)/a_j=j^2/[2(2j-1)t]<=L/(2t).

The last-diagonal/trace bounds therefore put `inf G_t/D_0` between
`(1-L/(2t))/[(1+d_L)^2 a_L]` and
`1/[(1-d_L)^2 a_L]`.

**Actual common Gram.** The Chebyshev reproducing bound is
`|f(x)|^2<=(2L+1)D_0(f)/pi`, since `1,sqrt(2)T_j` are orthonormal for
`d sigma/pi` and `|T_j|<=1`. The two endpoint integrals of
`exp(-2t x^2)` and `exp(-2t(1-x^2))` against `d sigma/pi` both equal
`exp(-t) I0(t)`. From `1-cos theta>=2theta^2/pi^2` on `[0,pi]`,
`exp(-t)I0(t)<=sqrt(pi)/(2sqrt(2t))`. Expanding D_t gives

    (1-e_L)D_0<=D_t<=(1+e_L)D_0.                     (OP3.2)

**Actual minority Gram.** Mehler with parameter 1/3 bounds the
G_t-reproducing kernel by `C exp(t x^2)`. Hence
`|f(x)|^2<=C exp(t x^2) G_t(f)` for every real x. Discarding the positive
arcsine Jacobian and paying the Gaussian tail outside `[-1,1]` yields

    N_t>=G_t-C exp(-t)G_t/t-exp(-2t)D_0>=n_- G_t.

For the upper bound split at `|x|=r`. The inside Jacobian is at most
`(1-r^2)^(-1/2)` and the outside integral is at most
`pi C exp(-t r^2)G_t=sqrt(pi)G_t/(2t^(3/2))`.
Therefore `N_t<=n_+G_t`. Combining gives (OP3.1).

In particular, for any integer sequence `L=o(t^(2/5))`, all displayed
relative errors tend to zero, so (OP2.3) holds uniformly along that
sequence. This covers `L=O(log(1/a))` when
`t=beta N0N1` has the stipulated physical geometry and logarithmic beta.
Stirling then gives

    log rho_L(t)=-L log(4 e t/L)-0.5 log t+O(log(L+1))+o(1),

for L tending to infinity within this regime. This is a concrete failure
of a degree-independent worst-exterior source reserve. It is not a bound
on how frequently the coherent exterior occurs in the physical law.

## OP4. A quadratic, source-uniform neighborhood theorem

Pointwise score Lipschitz comparison pays a linear error. The coherent
root measure and class-function sources have extra symmetry which removes
that linear term after the actual continuous integral.

Keep the physical spatial winding source path protected. Perturb any
other retained link or seam-shape variable from I to `exp(A_e)`, where
`A_e` is imaginary quaternion and `theta_e=|A_e|`. Interpolate with
`exp(u A_e)`, u in `[0,1]`. This leaves the definition of Q as the
protected spatial loop holonomy unchanged. In every original face let
`b_p=sum_(e in p) theta_e`, with zero for unperturbed links, and set

    B1=beta sum_p b_p,       B2=(beta/2) sum_p b_p^2,
    Delta=2 B2+B1^2/2.                                    (OP4.1)

All faces, including faces entirely in the frozen exterior, are present
in these sums. The same formula applies to actual shape coordinates,
because each shape occurs in one original link and has Haar Jacobian one.
The elementary seam-root factorization can be used directly before any
optional tree gauge fixing. If a tree gauge is imposed, only coordinates
retained by that gauge are perturbed.

Let `G_s^z(f)=int |f(Re Q)|^2 exp(S_s(P,Q;z))dP dQ` be an unnormalized
class source quadratic form. For every f for which the integrals exist,

    exp(-B2) G_s^0 <= G_s^z
                     <= exp(B2+B1^2/2) G_s^0.           (OP4.2)

The inequalities are Loewner inequalities on every finite source span,
with no degree or small-class denominator.

**Proof.** Differentiate the product of four unit-quaternion factors in
each plaquette. The first derivative of its real part is bounded by b_p;
the second by b_p^2. Thus the score difference is `V+R`, with
`|V|<=B1`, `|R|<=B2`. Under the coherent source-weighted class probability,
the expectation of V is zero. Indeed V is linear in the fixed imaginary
A_e, and simultaneous conjugation of P,Q preserves Haar, the coherent
score and `|f(Re Q)|^2`. Averaging this conjugation sends every A_e to
zero. This argument works for each class and every whole-source linear
combination. Jensen gives the lower bound in (OP4.2). For the upper,
if a real V has mean zero and `|V|<=B1`, its log-mgf at one is at most
`B1^2/2`: along exponential tilts the second derivative of the log-mgf is
a variance at most B1^2, and integrate twice from zero. This is the
bounded-variable mechanism of Hoeffding, with a self-contained proof here.

Define the one-sided minority source reserve at z by
`rho_L(z)=inf_(f in P_L) 2G_-^z(f)/(G_+^z(f)+G_-^z(f))`. Then

    exp(-Delta) rho_L(z0) <= rho_L(z)
                         <= exp(Delta) rho_L(z0).      (OP4.3)

The normalized signed Gram has largest eigenvalue `1-rho_L(z)`, whether
or not its other eigenvalues are positive. Thus the near-locking upper
bound on rho survives this open neighborhood, provided Delta is paid.
No statement that such neighborhoods have substantial Wilson probability
is made. The bound is quadratic in the perturbation angles but can have
an extensive `B1^2` price; discarding that price is forbidden.

The absence of a first-order invariant Lie-algebra functional uses the
non-Abelian root conjugation representation. A scalar U(1) conjugation
average does not justify the same cancellation for arbitrary perturbed
source/exterior configurations. This local cancellation is nevertheless
not a confinement criterion.

## OP5. Moving the spatial holonomy has a nonvanishing source cost

The remaining alternative is to transport Q as well as P. This can match
normalized class shapes, but Q is now a physical spatial source variable.
We calculate a coupling-independent cost, keeping original class masses
separate throughout.

The actual normalized class x-marginals from (OP2.1) are

    d nu_+(x) proportional [1-exp(-2t(1-x^2))] d sigma(x),
    d nu_-(x) proportional [exp(-2t x^2)-exp(-2t)] d sigma(x).  (OP5.1)

These are separate conditional distributions given s; replacing their
original prior masses by 1/2 would change the Wilson law. Their second
moments, with `E_j=exp(-t) I_j(t)` and `h=exp(-2t)`, are exactly

    v_+(t)=[1-E_0-E_1]/[2(1-E_0)],
    v_-(t)=[E_0-E_1-h]/[2(E_0-h)].                     (OP5.2)

They satisfy `v_+->1/2`, `v_-~1/(4t)`. More generally `nu_+` converges to
the normalized arcsine law; `sqrt(2t)x` under `nu_-` converges with every
fixed moment to the density `exp(-y^2)/sqrt(pi)`. Dominated Gaussian
rescaling and the explicit exponentially small subtraction prove this.
Equivalently, OP3's quadratic-form comparison applied to each fixed
monomial pays the endpoint tails and gives the same moment limits.

For *every* coupling Pi of the normalized full `(P,Q)` class laws,
including nonlinear, randomized and auxiliary-frame transports,

    E_Pi |Re Q_+-Re Q_-|^2
      >= (sqrt(v_+)-sqrt(v_-))^2.                     (OP5.3)

This follows by Cauchy–Schwarz on the cross term, not from an unverified
transport theorem. Conversely any coupling has cross term tending zero,
since its absolute value is at most `sqrt(v_+v_-)`. Consequently

    inf_Pi E |x_+-x_-|^2 -> 1/2.                     (OP5.4)

For the genuinely center-neutral physical source `f=x^2`, the same
argument with fourth moments gives

    inf_Pi E |x_+^2-x_-^2|^2 -> 3/8.                 (OP5.5)

The result is not an odd-source artefact. The scalar moments are enough
to force it for every full coupling. A monotone quantile map of the
continuous x-laws, followed by their genuine conditional angular/P laws,
supplies a coupling; its normalization is precisely (OP5.1). The
disintegration mechanism was read in Carlier–Galichon–Santambrogio (2009),
§1 and Theorem2.1 proof. Its general higher-dimensional theorem is not
needed for these one-dimensional inequalities.

Thus keeping the spatial sources fixed gives the sharp OP2/OP3 reserve
loss. Moving the full spatial root between normalized classes instead
has an order-one cost already for simple spatial sources. No choice of
transport erases the original unequal class masses. This is a scoped
obstruction to a free orbit/source adapter, not a no-go for an actual
physical open-center kernel or for a transport which also changes the
retained Wilson exterior at a separately paid cost.

## 6. Controls, novelty boundary and next input

- OP1 concerns an auxiliary exact conditional simulator. A simulator gap
  or uniform acceptance is not a Hamiltonian spectral gap.
- The scalar coherent commutator law and its `t^-1/2` zero-source overlap
  were already ETD28; the new OP2 quantity is the complete growing spatial
  source Gram with Hermite interference. OP3 pays increasing degree.
- Incoming SMA20 SM3 retains a rare pooled one-link mixture and moment
  blow-up. It does not contain this full collective source-matrix
  asymptotic. ST5's elementary face was temporal for time2; the present Q
  and Q^2 sources are spatial for time2.
- The coherent model is an exact disintegration of original Wilson
  variables at a specified exterior. It has not been assigned a typical
  exterior probability, nor identified with the full physical open law.
- In U(1), the coherent commutator equals one identically: the two root
  laws coincide and the class imbalance is `tanh t`, while the normalized
  spatial-root transport cost is zero. Thus the source-displacement
  mechanism distinguishes this SU(2) conditional geometry, without proving
  four-dimensional confinement. Massive Gaussian models can have
  different normalized means/covariances with nonzero transport cost, so
  nonzero cost alone is not a gap obstruction either.
- Rare-mode/source concentration is handled explicitly by the whole
  generalized Gram, not by an averaged accepted fraction. OP3 shows its
  dependence on increasing degree rather than assuming a fixed source.

The actual next quantity is an open-center, source-admitted accepted-flux
or signed propagation estimate under the actual capped/Perron pair law,
allowing retained shapes to vary and paying their normalization. These
results do not estimate that quantity, the neutral physical norm, spatial
extension or the continuum limit. All remain **OPEN**.

**Late intake correction of the open-input map:** ETD38 now pays actual
physical-window derivative, local inverse occupation, mixed-response and
short-flow budgets. See `LATE-INTAKE.md`. What remains unpaid here is
the comparison between the coherent conditional extremal sources and
that actual capped/Perron law, not the existence of those general source
budgets. This intake does not change OP1–OP6's theorem scopes or counts.

