# MR5 — Center-complete cycle pinning can create an artificial slow mode

Status: **PROVED-DRAFT / scoped comparison obstruction**. This is an
exact continuous SU(2) Wilson cycle control, with original Haar law,
Gauss projection and both electric-center sectors. It is not the
interacting four-dimensional model and is not a mass-gap no-go.

The obstruction after MR4 is whether recovering every center action
also recovers the original physical spectral rate. The theorem below
answers no, quantitatively: cycle pinning can turn an inverse-polynomial
gap into an exponentially small one even after its own Perron root is
used correctly. PT6's high-spin alias calculation alone did not show
this normalized low-spectrum effect.

## 1. The original continuous physical cycle

Let Gamma be a cycle of fixed length ell>=1, with probability Haar on
each SU(2) link and exact gauge invariance at every vertex. For an
ordinary simple-graph control choose ell>=3, in particular ell=4. There
are no spatial plaquettes, so the spatial magnetic weight is constant.
The normalized Wilson kinetic factor is

    k_beta(g)=exp(beta Re(g))/F0(beta),
    F0(beta)=integral_SU2 exp(beta Re(g)) dg
            =2 I_1(beta)/beta.

The physical Hilbert space is the space of class functions of the
cycle holonomy. Its orthonormal character basis chi_n has kinetic
eigenvalues c_n(beta)^ell, c_n=I_(n+1)(beta)/I_1(beta), n>=0. This follows
by integrating the intermediate gauge vertices or multiplying the
central convolution eigenvalues along the cycle. The original Perron
root is1. The inherited monotonicity of c_n gives

    q_original=c_1(beta)^ell,
    gamma_original=1-q_original.                    (MR5.1)

The center acts on chi_n by (-1)^n, so this calculation includes the
nontrivial electric sector, as well as all neutral excited harmonics.

## 2. Exactly normalized two-fiber pin operator

Gauge fix a maximal forest, then pin the remaining holonomy to I or -I,
with probability1/2 on each fiber. This is MR4's minimal center-complete
orbit. Put

    a_beta=k_beta^(*ell)(I),
    b_beta=k_beta^(*ell)(-I)>0.

The restricted integral operator is the matrix

    (1/2) [[a_beta,b_beta],[b_beta,a_beta]].

Its Perron root is (a_beta+b_beta)/2; its other eigenvalue is
(a_beta-b_beta)/2>=0. The latter nonnegativity follows from the
nonnegative character expansion, or from positive-definite restriction.
Thus the exact pinned normalized ratio and gap are

    q_pin=(a_beta-b_beta)/(a_beta+b_beta),
    gamma_pin=2*b_beta/(a_beta+b_beta).              (MR5.2)

Both center sectors are present. The missing neutral excited space is
not being silently reconstructed. In (MR5.2) the actual pinned Perron
denominator, including its large diagonal growth, has been paid.

## 3. A nonasymptotic exponential upper bound on the pin gap

Use geodesic angle theta(g)=arccos Re(g) in [0,pi]. The bi-invariant
triangle inequality implies that any ell increments with product -I
have sum theta_i>=pi. Since

    1-cos theta >= 2 theta^2/pi^2,

Cauchy--Schwarz gives sum_i (1-Re U_i)>=2/ell. The actual convolution
integral, over ell-1 independent Haar increments with the last increment
fixed by their product, therefore satisfies

    b_beta <=F0(beta)^(-ell)*exp(beta*(ell-2/ell)).   (MR5.3)

For the identity endpoint take each of the ell-1 free increments in
the angle ball r=1/(ell*sqrt(beta)), beta>=1. The last increment then
has angle at most(ell-1)r. Using 1-cos theta<=theta^2/2 gives total
Wilson action deficit at most

    [ell*(ell-1)*r^2]/2 <=1/(2beta).

The SU(2) ball probability is

    p(r)=(2/pi) integral_0^r sin^2(theta)dtheta
         >=8r^3/(3pi^3),

because r<=1<pi/2. It follows that

    a_beta >=F0(beta)^(-ell)*exp(beta*ell-1/2)
                *[8/(3pi^3*ell^3*beta^(3/2))]^(ell-1).

Combining with (MR5.2)--(MR5.3),

    gamma_pin <= min(1,
      2 exp(1/2)*[3pi^3*ell^3*beta^(3/2)/8]^(ell-1)
                     *exp(-2beta/ell)).             (MR5.4)

The common convolution scalar F0(beta)^(-ell) cancels exactly. Every
integral here is an actual continuous Haar integral; no independent
surrogate for a dependent physical background has been introduced.
For ell=1 the empty product convention makes the same bound valid.

## 4. The original gap is only inverse-polynomial

The original one-link coefficient c_1 equals the mean Re(U) under the
probability density k_beta. With y=beta*(1-Re(U)), cancellation of the
common Haar constants gives

    beta*(1-c_1(beta))=
      [integral_0^(2beta) y^(3/2)*(2-y/beta)^(1/2)*exp(-y)dy]
      /[integral_0^(2beta) y^(1/2)*(2-y/beta)^(1/2)*exp(-y)dy].

Both numerator and denominator converge by dominated convergence;
their integrands are bounded by sqrt(2)*y^alpha*exp(-y), alpha=3/2
or1/2. Their limiting ratio is Gamma(5/2)/Gamma(3/2)=3/2. Therefore,
at fixed ell,

    gamma_original ~ 3ell/(2beta),
    gamma_pin/gamma_original ->0.                  (MR5.5)

This elementary proof uses the endpoint rescaling mechanism of the
read primary Laplace proof, with its remainder justified explicitly.
No asymptotic uniformity for ell growing with beta is claimed.

For two exactly solvable checks (ell=1 permits a loop edge and ell=2
permits a two-edge cycle),

    ell=1: q_pin=tanh(beta),
    ell=2: q_pin=[F0(2beta)-1]/[F0(2beta)+1].         (MR5.6)

Indeed k_beta*k_beta(I)=F0(2beta)/F0(beta)^2 and
k_beta*k_beta(-I)=1/F0(beta)^2. Watson endpoint expansion, or the same
rescaling, gives F0(2beta)~exp(2beta)/(2sqrt(pi)*beta^(3/2)); hence the
two-edge pin gap is asymptotic to
4sqrt(pi)*beta^(3/2)*exp(-2beta), while its original gap is asymptotic
to3/beta. The theorem (MR5.4)--(MR5.5) also covers ell=4 simple cycles.

## 5. A fixed physical-time mismatch in the rotor scaling

As a control choose time spacing a_time=1/beta, keep ell fixed, and
take N_beta/beta ->t>0 through integers. Then

    q_original^N_beta ->exp(-3ell*t/2)<1,
    q_pin^N_beta ->1.                               (MR5.7)

The second limit follows because N_beta*gamma_pin->0 by (MR5.4).
Thus there is no vanishing full-rate comparison error justified solely
by center completeness and the pin heat-tail estimate. This is the
electric-rotor scaling, not the target four-dimensional logarithmic
running-coupling refinement path.

The direction of the no-go matters: (MR5.5) refutes a universal lower
bound gamma_pin>=c*gamma_original with c>0, and refutes automatic
two-sided rate matching. It does **not** refute a separately proved
one-sided inequality gamma_original>=c*gamma_pin. A slow pinned
operator might still give a valid but impractically weak lower bound.
It does not refute a special legal skeleton comparison with additional
paid hypotheses. Forest pins remain exact by MR3.

## 6. Primary proof actually read

G. N. Watson, *The Harmonic Functions Associated with the Parabolic
Cylinder*, Proceedings of the London Mathematical Society, series2,
17(1918), pp.116--148, DOI10.1112/plms/s2-17.1.116. The complete lemma
and proof in section11, printed p.133, were read in the original
facsimile. Its header records the1916 presentation; publication is1918.
The proof subtracts finitely many endpoint powers and integrates an
explicit exponentially bounded remainder to obtain Gamma-function
coefficients. The compact real Haar endpoint calculation above verifies
its own endpoint and domination assumptions.

https://zenodo.org/records/1433505/files/article.pdf?download=1

The web PDF open failed; the public facsimile was downloaded, text
extracted, and p.133 rendered and visually read. Zenodo lists the article
MD5 f3da81c76a5a3ffbb759ab20a9d17199. Temme's arXiv:1308.1547v1 was
opened for discovery; its general Watson-lemma proof is referred to
Olver and is not represented as a fully read substitute for Watson.

This is one new normalized-spectrum obstruction. Its exact formulas,
physical-time corollary, four-cycle numerical integrations, and source
audit add no further ETD events.

Late concurrent credit: SMA20 JB3 already proves exponential local
center locking in an actual continuously integrated21-face block and
gives an Abelian control. That local barrier mechanism is not counted
again. The retained MR5 return is the original-versus-orbit-pinned
physical spectral comparison, with separate true Perron normalizations
and the fixed rotor-time mismatch. See
[LATE-CONCURRENT-REVIEW.md](LATE-CONCURRENT-REVIEW.md).
