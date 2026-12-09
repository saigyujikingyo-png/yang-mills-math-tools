# BD — a constructive charged vacuum on the actual two-face theta graph

Public companion to ETD41-THERMAL-BOUNDARY-COHERENCE, 2026-12-09.
Analytic statements: **PROVED-DRAFT**. Section 5's three executed arithmetic
acceptances: **EXACT-FINITE-CERTIFICATE** on the stated finite graph. Floating
tables: **NUMERICAL-DIAGNOSTIC**. The four-dimensional physical gap is **OPEN**.

## 0. Contract and attribution

The graph consists of two original four-edge square faces sharing one edge.
The resulting three paths between the common vertices have lengths 3, 3 and 1.
All seven original spatial links, both magnetic plaquettes, every temporal
Wilson factor and full Gauss projection remain. This is a continuous SU(2)
finite cell complex. It is not a deletion comparison with a four-dimensional
torus. The filled complex has no noncontractible electric winding sectors.

Write the path holonomies A,B,C with the same orientation and set
U=A C^{-1}, V=B C^{-1}. Exact tree gauge and bivalent Gauss integration give
the complete physical Hilbert space L2(SU(2)^2) under simultaneous conjugation.
Use probability Haar and temporal convolution p_beta(g)=exp(beta Re g)/F0(beta),
where F0(beta)=2 I1(beta)/beta. The one-link kinetic eigenvalue at doubled spin n
is c_n=I_(n+1)(beta)/I1(beta). Define

    (D_beta f)(U,V)=integral p_beta(g) f(Ug,Vg) dg,
    K=K_U^3 K_V^3 D_beta,
    M=exp[-beta((1-Re U)+(1-Re V))/2],
    A=M K M,                  G=K^(1/2) M^2 K^(1/2).

These operators have the same nonzero spectrum and the same true Perron root.
This exact reduction, its path-spin eigenvalues c_n^3 c_m^3 c_l, the fixed-graph
cold limit and the limiting full physical ratio are **inherited** from the
prior SC5/SC6 reports and ETD38 c7e803a2 SK1. They are not new event credit. The theta basis
keeps every allowed l=|n-m|,|n-m|+2,...,n+m, not just products of class functions.

ETD39 supplies the actual warning about independently neutral trials. Incoming
ETD40-PKR's one-face magnetic interval certificate is separately preserved and
not counted here. Our new returns are an explicit positive coherent theta
trial, a complete continuous shared-edge computational realization, and its
actual full-spectrum interval acceptance at beta=4,8,16.

## 1. BD1 — explicit positive dressing repairs the theta vacuum denominator

Let

    gamma_3=2/sqrt(21),  gamma_5=2/sqrt(45),
    tau=gamma_5,
    upsilon=(gamma_3-gamma_5)/2 > 0.

The outer six-edge loop has holonomy UV^{-1}=A B^{-1}. Define the positive,
globally smooth gauge-invariant trial in the kinetic-Gram Hilbert space

    w_beta(U,V)=exp[-beta tau(2-Re U-Re V)
                     -beta upsilon(1-Re(UV^{-1}))],
    v_beta=w_beta/||w_beta||_2.                         (BD1.1)

The outer loop occurs only in the trial vector. It is not an extra Wilson
factor in the model. No fitting to an unknown Perron vector is used in the
definition. The coefficients are fixed algebraic numbers independent of beta.

**Theorem BD1.** For the actual complete physical theta transfer,

    |<v_beta,Omega_G,beta>|^2 -> 1,
    <v_beta,G v_beta>/lambda0(G) -> 1,
    ||P_(v_beta perp) G P_(v_beta perp)||/<v_beta,G v_beta>
        -> ((5-sqrt(21))/2)^2 = 0.0435607626... .       (BD1.2)

All limits take beta to infinity on this fixed graph. No convergence rate
uniform over growing graphs is asserted. This constructs a charged coherent
trial with a nonvanishing actual denominator; it does not supply an infrared
mechanism on the refining four-dimensional lattice.

### Derivation of the correct kinetic-Gram precision

The inherited actual A cold operator, in U=exp(x/sqrt(beta)),
V=exp(y/sqrt(beta)), is

    A_infty = exp[-(|x|^2+|y|^2)/4] C_C
                exp[-(|x|^2+|y|^2)/4],
    C=[[4,1],[1,4]],

where C_C is Gaussian convolution with covariance C tensor I3. The shared edge
is precisely the off-diagonal entry. Its two normal modes have covariance
mu=3 and 5. A direct one-dimensional Gaussian integral gives the A-ground
precision omega_mu=sqrt(mu+4)/(2 sqrt(mu)). The actual kinetic-Gram ground is
obtained by C_C^(1/2) exp[-(|x|^2+|y|^2)/4] applied to that A-ground. Convolution
with variance mu/2 changes its precision to

    [1/(omega_mu+1/2)+mu/2]^{-1}
       = 1/(mu omega_mu) = gamma_mu.                   (BD1.3)

Thus the G-ground precision matrix is

    Gamma=[[d,o],[o,d]],
    d=(gamma_3+gamma_5)/2,  o=(gamma_5-gamma_3)/2.

Using the A precision directly in a G trial would choose the wrong widths.
The signs depend on the harmless face orientation convention; here the
inherited covariance has positive off-diagonal entry.

Now 1-Re exp(x/sqrt(beta)) = |x|^2/(2 beta)+o(beta^{-1})
and

    1-Re(exp(x/sqrt(beta)) exp(-y/sqrt(beta)))
        = |x-y|^2/(2 beta)+o(beta^{-1}).

Consequently the exponent in (BD1.1) tends to

    -1/2 [d(|x|^2+|y|^2)+2o x dot y],

the exact G Perron Gaussian. The inequality 1-cos t>=2t^2/pi^2, together
with tau>0 and upsilon>0, supplies a uniform Gaussian majorant for the rescaled
normalized trial and its squared norm. Actual Haar Jacobians are included by
the unitary rescaling. Dominated convergence proves L2 convergence of v_beta.

For clarity, we do not assume an unproved transfer of local estimates from A
to G. The rescaled K_beta are contractions and converge strongly on compactly
supported smooth functions to C_C, by the same exact kinetic local limit used
in inherited SK1. Contraction extends this to strong convergence on L2.
Uniform polynomial approximation of sqrt on [0,1] then gives strong
convergence of K_beta^(1/2). The magnetic multipliers converge strongly and
are contractions. The inherited A operator-norm convergence and simplicity of
its limit Perron imply convergence of its normalized Perron vectors. Applying
K_beta^(1/2) M_beta/sqrt(lambda0) therefore proves convergence of the actual
G Perron vectors to (BD1.3). Its scalar normalization stays positive in the
limit. This proves fidelity and Rayleigh convergence in (BD1.2).

At the crossed interface the partial boundary highest weight is the V-path
label m. The trace distance between the two pure states in (BD1.2) tends to
zero, so probabilities of any beta-dependent charge projector differ by at
most sqrt(1-fidelity). Consequently the inherited ETD39 true-vacuum thermal
window transfers to this explicit trial: for any fixed epsilon>0, suitable
0<c<C<infinity give mass at least 1-epsilon in c sqrt(beta)<=m<=C sqrt(beta)
for all sufficiently large beta. This invokes ETD39's vacuum occupation
inputs, not an unproved equality of A and G charge distributions.

Finally the inherited *complete* physical second/Perron ratio tends to q_theta.
For normalized vectors u,v,
||P_(u perp)-P_(v perp)||=sqrt(1-|<u,v>|^2). The difference of the two compressed
G operators has norm at most twice this quantity times ||G||. Comparison to
the exact Perron complement proves the final limit in (BD1.2). This uses the
complete operator theorem, not only a finite collection of Gaussian sources.

### Why the outer loop carries information beyond thermal label widths

A trial with scalar kinetic precision d0=sqrt(gamma_3 gamma_5), and no x dot y
term, has the optimal overlap within equal-width isotropic product Gaussians.
Nevertheless its limiting fidelity is

    product_(mu=3,5) [2 sqrt(d0 gamma_mu)/(d0+gamma_mu)]^3
       = 0.9731796226117... < 1.                       (BD1.4)

For G the one-coordinate Rayleigh value at width h is exactly

    g_G(mu,h)=sqrt{2h/[(1+mu h/2)(1+(2+mu/2)h)]}.

Hence that product trial's actual cold Rayleigh fraction is

    product_(mu=3,5) [g_G(mu,d0)/sqrt(r(mu))]^3
       = 0.9740341050991...,
    r(mu)=(2+mu-sqrt(mu^2+4mu))/2.                    (BD1.5)

These fixed-cell losses are small but strictly positive. They do not prove
any extensive no-go by themselves; the separate infrared stream handles
growing original graphs. On this fixed graph the positive outer-loop trial
removes the entire leading covariance mismatch.

## 2. BD2 — complete continuous theta basis and exact shared-edge kinetic block

Write U=(x,u), V=(y,v) as unit quaternions, and z=(u dot v)/(|u||v|), with
the zero-length cases interpreted by continuity. The exact quotient Haar law
for simultaneous-conjugation invariants is the product

    (2/pi)sqrt(1-x^2) dx * (2/pi)sqrt(1-y^2) dy * dz/2.

This concerns the reference Haar inner product, not independence under the
interacting Wilson/Perron measure. Define

    I_(n,j)=2^(-2j) (n+j+1)! / [(n-j)! (n+1) (j!)^2],
    f_(n,j)(x)=I_(n,j)^(-1/2)(1-x^2)^(j/2)
                         C_(n-j)^(j+1)(x),
    psi_(n,m,j)=f_(n,j)(x) f_(m,j)(y) sqrt(2j+1) P_j(z),
    n,m>=0, 0<=j<=min(n,m).                            (BD2.1)

These are a complete orthonormal physical basis. A degree-n S3 harmonic
decomposes under conjugation into each ordinary angular spin j=0,...,n once.
Pairing the two conjugation spins to a singlet requires equal j and gives the
Legendre addition kernel. The usual orthogonal radial decomposition proves
completeness and the displayed Gegenbauer norm proves normalization. Meremianin
Section II B/C and III B1 supplies the primary harmonic construction; the
probability-Haar constants here were recomputed independently.

In detail, the standard Gegenbauer norm is

    integral_-1^1 (1-x^2)^(alpha-1/2) [C_k^alpha(x)]^2 dx
      = pi 2^(1-2alpha) Gamma(k+2alpha)
          / [k! (k+alpha) Gamma(alpha)^2].

Put alpha=j+1, k=n-j and multiply by 2/pi. The result is precisely I_(n,j),
with no unnormalized sphere area remaining. The entire Meremianin
orthogonality/normalization derivation in Section II C and the four-dimensional
specialization (44)-(45) were read. In addition, 140 finite radial matrix
entries for n,n'<=6 were integrated independently by exact Euler-beta moments;
all norms and off-diagonal zeroes agree. The general basis derivation does not
depend on these finite checks.

The independent path kinetic factors are c_n^3 c_m^3. The shared-edge factor
must remain a nontrivial matrix. At each fixed (n,m), the negative Laplacian
of simultaneous right multiplication has the real symmetric tridiagonal matrix

    L_jj=n(n+2)+m(m+2)-2j(j+1),
    L_(j,j+1)=-2(j+1) sqrt{
      [((n+1)^2-(j+1)^2)((m+1)^2-(j+1)^2)]/
      [(2j+1)(2j+3)]}.                                (BD2.2)

Its eigenvalues are l(l+2), l=|n-m|,|n-m|+2,...,n+m.
The shared convolution is the spectral function taking l(l+2) to c_l.

Here is a direct differential derivation that also fixes every phase. Set
t=u dot v. For simultaneous right multiplication the vector fields satisfy
X_i x=-u_i, X_i y=-v_i, X_i t=x v_i+y u_i. Therefore

    Delta_D = (1-x^2) d_xx + (1-y^2) d_yy + 2t d_xy
      -2[xt+y(1-x^2)] d_xt -2[yt+x(1-y^2)] d_yt
      +[x^2(1-y^2)+y^2(1-x^2)+2xyt] d_tt
      -3x d_x -3y d_y +(6xy-2t) d_t.                 (BD2.3)

Substitute (BD2.1), using
(1-x^2)C_k''-(2alpha+1)x C_k'+k(k+2alpha)C_k=0,
d_x C_k^alpha=2alpha C_(k-1)^(alpha+1), and the Legendre three-term recurrence.
Terms of angular degree greater than j+1 cancel. The remaining coefficient
of psi_j is n(n+2)+m(m+2)-2j(j+1). The coefficient of psi_(j+1), after taking
the ratio of the two displayed I norms, is the negative square root in
(BD2.2). Symmetry in the probability-Haar inner product supplies the lower
coefficient; there is no endpoint boundary term for these polynomial functions.
This proves (BD2.2) on the complete finite-dimensional (n,m) space.

An independent exact recoupling representation is

    U_(l,j)=(-1)^((n+m+l)/2+j) sqrt[(l+1)(2j+1)]
                 { n/2  m/2  l/2 ; m/2  n/2  j },
    U L U^T=diag[l(l+2)].                              (BD2.4)

It follows either by coupling the right representation spins first or by
the finite 6j sum. Both descriptions were independently checked exactly.
Thus K^(1/2) at (n,m) is

    U^T diag[sqrt(c_n^3 c_m^3 c_l)] U.                 (BD2.5)

Magnetic multiplication M^2 preserves j. Its exact matrix is

    B_j(n,n') B_j(m,m'),
    B_j(n,n')=(2/pi)/sqrt(I_(n,j) I_(n',j))
      * integral_-1^1 (1-x^2)^(j+1/2)
          C_(n-j)^(j+1)(x) C_(n'-j)^(j+1)(x)
          exp[beta(x-1)] dx.                           (BD2.6)

Combining (BD2.5) and (BD2.6) gives the actual G, with all shared-edge angular
channels. This is not exp of a finite compressed fundamental multiplication
matrix, which would omit excursions outside the cutoff.

## 3. Floating continuous diagnosis, with its accuracy limits

The seven baseline calculations use beta=1,2,4,8,16,32,64. At beta=64 the
complete retained physical basis has n,m<=58 and dimension 70,210. Repeating
beta=4,16,64 at larger cutoffs and quadrature orders checks the residual
numerical dependence. All underlying groups remain continuous SU(2).

| beta | complete second/Perron ratio | best m=0 Rayleigh fraction | positive outer-loop trial Rayleigh fraction |
|---:|---:|---:|---:|
| 4 | 0.04589670731 | 0.7264437008 | 0.9929856872 |
| 8 | 0.04391387883 | 0.3565448804 | 0.9972252001 |
| 16 | 0.04360424204 | 0.1456679318 | 0.9992769766 |
| 32 | 0.04356454735 | 0.0551599726 | 0.9998221881 |
| 64 | 0.04355950002 | 0.0201662589 | 0.9999560637 |

The best m=0 column is the norm of the *entire* compressed m=0 subspace,
not merely the constant trial. At the two cut vertices the true partial
boundary charge is the V-path highest weight m. The diagnostic therefore
directly implements the crossed-interface neutral obstruction.

The actual Perron vector multiplied by (-1)^m keeps every joint path-label
probability unchanged. Its Rayleigh fractions are approximately 0.2353678104,
0.001968755688 and 4.39815923e-8 at beta=4,8,16. At beta=32 and 64 the raw
computed values enter cancellation/roundoff sensitivity and are retained in
JSON only as diagnostics, not as resolved physical asymptotics. Positive
quadrature-factor evaluation avoids a spurious negative Rayleigh value.
The exact phase no-go belongs to the separate boundary-coherence stream;
this numerical comparison does not claim a new proof of it.

No entries in this table are interval certificates. The next section uses a
different exact acceptance computation.

## 4. BD3 — from floating spectra to an actual all-mode certificate

Let P_R keep n,m<=R and every allowed j, so rank(P_R)=(R+1)(R+2)(2R+3)/6.
Since P_R commutes with K,

    A_R=M K P_R M,       G_R=P_R K^(1/2) M^2 K^(1/2) P_R,
    0<=A-A_R,           ||A-A_R||<=kappa_R=c_(R+1)^3.  (BD3.1)

The last estimate uses monotonicity of c_n and 0<c_n<=1. It covers the whole
omitted physical space at once. A_R and G_R have identical nonzero spectra.
Set B=M K^(1/2) P_R, so A_R=B B* and G_R=B* B.

For any nonzero explicitly specified rational seed w in the finite physical
basis, define

    m1=<w,G_R w>, m2=<w,G_R^2 w>, m3=<w,G_R^3 w>,
    u=B w/sqrt(m1),   mu=m2/m1,
    D=Tr(G_R^2)-2m3/m1+mu^2.                           (BD3.2)

Then ||u||=1, <u,A_R u>=mu, and

    ||P_(u perp) A_R P_(u perp)||_HS^2=D.

The trace identity follows by expanding P=I-|u><u| inside Tr[(P A_R P)^2];
it is valid even though u is not an exact eigenvector. Therefore complete
physical min-max and (BD3.1) give

    lambda1(A)/lambda0(A) <= [sqrt(D)+kappa_R]/mu.       (BD3.3)

The actual infinite-dimensional trial u includes the original magnetic
factor M. It is not identified with a zero-extended finite G vector, and no
unpaid polar-map approximation is made. Every quantity in (BD3.2) is a matrix
moment of exact continuous Haar integrals. Frobenius domination and spectral
perturbation are standard tools; their use is credited to Rump's proof
discussion. The new return is execution on the nonfactorizing original theta
operator, not the general inequality by itself.

### Exact intervals used in the executed computation

The certificate program uses only integer arithmetic, Fractions and exact
symbolic 6j values in the acceptance calculation. Interval endpoints are
dyadics with denominator 2^130; division rounds down/up with integer floor and
ceiling, and square root uses integer isqrt with an explicit upper increment.
Execution time is excluded from certificate JSON so exact replays can be
compared byte for byte.

For integer nu, beta, positive Bessel series

    I_nu(beta)=sum_(k>=0) (beta/2)^(2k+nu)/[k!(k+nu)!]

are truncated after k=90. The first omitted term is bounded by a geometric
tail with ratio (beta/2)^2/[(92)(92+nu)]. Exact interval division encloses c_n.

For the magnetic integrals, expand exp(beta x) through degree 90, multiply
by an enclosed exp(-beta), and integrate each polynomial coefficient exactly.
The necessary even moments are

    (2/pi) integral_-1^1 x^(2r)(1-x^2)^(j+1/2) dx
      = 2(2r)!(2j+2)! / [4^(r+j+1) r! (j+1)! (r+j+1)!],

and odd moments vanish. Exp(-beta) is enclosed by inverting a positive
rational exponential-series enclosure. The uniform remainder for
exp[beta(x-1)] is at most beta^91/91!. Cauchy–Schwarz in the orthonormal
radial basis gives that same absolute error for every radial matrix entry.
The outward intervals then propagate through both radial factors, the exact
6j transformations, every matrix product, all moments and the full tail.

The seeds are explicit rational files, obtained by rounding coefficients of
(BD1.1) to denominator 2^40. Their generation used floating arithmetic, but
their values define legal exact trial vectors; no claim that they enclose an
ideal vector is needed. The certificate does not call a floating eigensolver,
special function, quadrature or an unknown vacuum.

## 5. Three actual continuous full-spectrum acceptances

The executed script asserts the rational target q<1/10 in each case.
The displayed stronger upper values below are rounded upward.

| beta | R | complete retained dimension | certified full physical ratio upper bound |
|---:|---:|---:|---:|
| 4 | 6 | 140 | 0.062762388 |
| 8 | 8 | 285 | 0.059440290 |
| 16 | 12 | 819 | 0.058242877 |

These are **EXACT-FINITE-CERTIFICATE** acceptances for the continuous filled
theta graph: all retained radial and angular channels, all original magnetic
factors, all high-spin tails, the same true Perron normalization, and every
nonvacuum physical vector. There are no winding sectors on this cell complex;
no claim about a torus's seven electric sectors follows. The analytic reduction
and implementation remain available for independent audit and are not Lean
verified. The three parameter runs and their replays do not count as three
new ETD events.

## 6. Controls and remaining dynamical input

The same local covariance construction works for U(1), with one coordinate
per mode. Its fixed-theta cold physical ratio is r(3), whereas SU(2)'s exact
root Gauss constraint selects the first scalar at degree two and gives r(3)^2.
Thus successful local dressing is not a confinement discriminator.

Thermal charge range, correlated amplitudes and correct partial-gauge phases
are necessary ingredients for a useful cut trial. BD1 shows they can be put
into an explicit trial and made quantitatively useful on a shared-face model.
It does not show that a bounded list of such local loops captures a growing
boundary or produces a fixed positive physical-time contraction. The target
requires a coherent many-boundary construction, the original cross magnetic
interactions and multiplicity spaces, all electric sectors, and refinement and
spatial control. Those inputs remain **OPEN**.

## 7. Event accounting

Three linked returns are proposed: BD1 (constructive cold coherent trial),
BD2 (actual complete shared-edge continuous finite-beta realization), BD3
(exact interval all-mode acceptance replacing floating-only evidence).
The inherited theta spectrum, standard Gaussian/6j identities, PKR single-face
certificates, phase-flip theorem, multiple beta runs, checks, source refresh,
review and publication each add zero. See EVENTS.json for exact source scope.
