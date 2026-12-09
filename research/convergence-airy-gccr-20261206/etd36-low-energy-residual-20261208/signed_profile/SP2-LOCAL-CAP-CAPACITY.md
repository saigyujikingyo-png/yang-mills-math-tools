# SP2 — Signed capacity pays local cap row excess

Status: PROVED-DRAFT at the actual-kernel interface. Base
59566bd0a01a4edcf7ea95d2c4be81c0e2a95921. No Wilson capacity bound is
asserted. All sectors in this file are nontrivial real center characters;
the neutral vacuum complement has a separate obligation.

## 1. The exact physical normalization identity

Let L=A^N be the positive, selfadjoint, center-invariant physical transfer
block on the gauge-invariant Haar Hilbert space. All spatial Wilson
weights and the Gauss projection remain in L. Let u>0 be an admissible
neutral cap, r=Lu/u, Z=<u,Lu>, and

    d pi = u Lu dU / Z.

At fixed lattice spacing the usual strictly positive continuous kernels
and continuous positive caps make the multiplication inverses below
bounded. More general versions require the corresponding quadratic-form
domains; they are not silently used here. The cap Markov kernel is

    C_u f(x) = (Lu(x))^(-1) integral L(x,y) u(y) f(y) dU(y).

The isometry J:f -> u sqrt(r/Z) f maps L2(pi) to Haar space and obeys

    J C_u J^(-1) = r^(-1/2) L r^(-1/2) =: B.

All multipliers commute with the center action. After the actual positive
center lift, its character chi is the signed kernel of SP1. Write its
true signed form as E_chi(f)=<f,(I-C_{u,chi})f>_pi. For any x>0,

    x I - L_chi
      = r^(1/2) [I-B_chi + M_(x/r-1)] r^(1/2).       (SP2.1)

Put V_x=(1-x/r)_+. Therefore the all-source inequality

    integral V_x |f|^2 d pi <= c E_chi(f),  c<1,      (SP2.2)

implies L_chi <= x I. An actual neutral Rayleigh lower bound ell_0>x
then gives ||L_chi||/lambda_0(L)<=x/ell_0<1. If L=A^N is a physical
N-step block, this yields a sector energy lower bound
log(ell_0/x)/(Na), with the convention A=exp(-aH) up to its scalar.
PSD is used: a top-eigenvalue estimate alone would not bound a general
signed operator norm.

This pays excess only where r>x. The inherited worst-row comparison
instead uses a global ratio such as inf r/sup r. Equation (SP2.2) is not
an average potential estimate: every source, including a source supported
on a rare high-row set, is covered.

## 2. Capacity retaining the source phase

For a measurable set S define

    Cap_chi(S) = inf { E_chi(g): g real in L2(pi), |g|>=1 on S }.

Let nu=V pi, with V>=0, and define

    K(V) = sup_S nu(S)/Cap_chi(S),
    Lambda(V) = sup_f integral V |f|^2 d pi / E_chi(f).

Zero denominators have the usual convention: a positive numerator gives
infinity; 0/0 is zero. Taking an infimum over admissible g shows

    K(V) <= Lambda(V).                               (SP2.3)

The useful converse, with a deliberately nonoptimal explicit constant,
is

    Lambda(V) <= 12 K(V).                            (SP2.4)

Here capacity is not the unsigned capacity of the reference Q. In the
unsigned neutral form, constants have zero energy and every nonempty
set has zero unconstrained capacity. Replacing the signed form by that
one destroys the mechanism.

### Complete dyadic proof

For j in Z put

    F_j(t)=sgn(t) min{ (|t|-2^j)_+, 2^j }.

For a>=0, the nonnegative pieces F_j(a) sum to a. For a>=b>=0,
F_j(a)-F_j(b)>=0 and these differences sum to a-b. Hence for any real
t,s and sigma in {+1,-1}, using equal or opposite transported signs,

    sum_j |F_j(t)-sigma F_j(s)|^2 <= |t-sigma s|^2.

Integrate this pointwise inequality against the actual W_sigma to get

    sum_j E_chi(F_j(f)) <= E_chi(f).                  (SP2.5)

Set S_j={|f|>=2^j}. On S_(j+1), 2^(-j)|F_j(f)|=1, so

    Cap_chi(S_(j+1)) <= 4^(-j) E_chi(F_j(f)).

The elementary dyadic layer bound f^2<=3 sum_j 4^j 1_(S_j) and Tonelli
give

    integral V f^2 d pi
      <= 3 sum_j 4^j nu(S_j)
      <= 3 K(V) sum_j 4^j Cap_chi(S_j)
      <= 12 K(V) sum_j E_chi(F_j(f))
      <= 12 K(V) E_chi(f).

The countable sum causes no hidden finiteness assumption: first apply
the pointwise nonnegative inequalities, then Tonelli. Each F_j(f) is in
L2. Complex sources follow by applying the real inequality separately
to real and imaginary parts. This proves (SP2.4).

Consequently the concrete signed set-capacity condition

    12 sup_S [ integral_S (1-x/r)_+ d pi / Cap_chi(S) ] < 1            (SP2.6)

is sufficient for the actual physical threshold x. Its entire input is
the actual cap law, its full signed kernel, and the true row multiplier.
No independent thin bands or assumed target mass gap enter the proof.

## 3. Neutral and approximation guards

The neutral C_u has eigenvector 1, so unconstrained capacity is zero.
One cannot center each truncation F_j(f) and preserve (SP2.5). Thus this
theorem by itself does not certify the neutral complement or the full
Yang--Mills gap. A separate neutral inertia or residual certificate must
exclude its single vacuum and cover every remaining source. Likewise,
the condition (SP2.6) remains to be established along the refining Wilson
path; positive finite-lattice irreducibility gives no uniform constants.

A positive lifted approximation must be priced before Fourier signs are
summed. If gamma W<=W_tilde<=W, then the corresponding unnormalized
energies and masses imply lambda_cap>=gamma lambda_tilde. This routine
relative-measure adapter is inherited/zero-count. An additive signed
numerator error does not furnish this comparison, and a computed signed
matrix without tail control does not furnish (SP2.6).

## 4. Primary mechanism read and exact difference

Vladimir Maz'ya, *Conductor inequalities and criteria for Sobolev type
two-weight imbeddings*, author-hosted full text, section2 Proposition1
and its complete proof, and section3 Lemma1 and its complete proof,
PDF pp.3--5. The mechanism is level-set capacitary strong type control
followed by a measure embedding. The source treats local Sobolev forms;
its optimal p=2 constant4 is not imported to this signed nonlocal form.
The sigma-equivariant dyadic proof above establishes its own constant12.

https://users.mai.liu.se/vlama82/pdf/Dpaper.pdf

Costea--Maz'ya arXiv:0804.3051v1 was also retrieved; only its introduction
was inspected. It is discovery/context, not a fully read proof source.
SciSpace returned candidate trace/capacity papers and was discovery only.

The new return is the combination of the actual cap congruence (SP2.1)
with a phase-retaining nonlocal set-capacity certificate (SP2.6). Generic
Schur complements, old grounded/killed capacities, or a separately
assumed unsigned Poincare constant are not counted again.
