# Same-team scoped cold read of IG2–IG4

2026-12-09. Reviewer: `/root/dressed_vacuum40`, same model/team. Requested
after the DV packet was frozen. **Zero new research events.** This is not an
outside independent model review, human peer review or formal verification.
The earlier DV manifest is deliberately unchanged; this is an additional
review artifact for the parent round to include in its final manifest.

## Read scope and result

Read in full IG2-INTEGRATED-SLAB-DEPTH.md, IG3-LOCALITY-PRICE.md and
IG4-COMPLETE-MAXWELL-SECTORS.md, and reopened IG1-COHERENT-FULL-MODE-VACUUM.md
for the noncommuting fidelity/Rayleigh determinant and heat-factor proof.
Checked the algebra and limiting arguments below directly. No new numerical
run was needed or performed. No material mathematical defect was found in
the stated scopes; the claims retain PROVED-DRAFT status and their explicit
Gaussian/free-theory hypotheses.

## 1. IG2: exact discrete transfer and all-mode normalization

For the displayed nearest-time kernel, epsilon=2 asinh(a omega/2) gives
cosh(epsilon)=1+a^2 omega^2/2 and sinh(epsilon)=a Gamma. The standard Mehler
prefactor sqrt(Gamma/(2 pi sinh(epsilon))) is therefore exactly
(2 pi a)^(-1/2), and its endpoint quadratic coefficient is
1/(2a)+a omega^2/4. Thus the asserted eigenvalues
exp[-epsilon(j+1/2)] and vacuum width Gamma match the actual displayed
operator. Gamma is not confused with E=epsilon/a.

Integrating or evaluating the N-step kernel gives Gamma tanh(N epsilon)
and Gamma coth(N epsilon), respectively. The fidelity squared in one real
mode is sqrt(1-exp(-4N epsilon)); the additional M-step Rayleigh quotient
has denominator sqrt(1-exp(-(4N+2M)epsilon)). Hence both factors of two in
the heat-product ratios Z(4ell)^(-1/2) and
[Z(4ell+2t)/Z(4ell)]^(1/2) are correct. The product uses all real modes,
including the massive k=0 mode. The seeds themselves are not L2; the text
appropriately defines their already integrated normalizable images instead
of applying a bounded-operator convergence theorem directly to them.

The fixed-box heat domination is sufficient for positive fixed-depth
fidelity and Rayleigh. For shrinking depth, the coefficient
pi^2 L^3/(11520 ell^3) is consistent with one real scalar's
log Z(s)~(pi^2/90)L^3/s^3 and the extra one-half at s=4ell. The split between
bounded N and N growing with a/ell tending zero pays the temporal-dispersion
issue. The massive large-volume asymptotic also has the correct Gaussian
momentum prefactor V[m/(8 pi ell)]^(3/2)exp(-4m ell), in the stated regime.

### Consistency with DV2

DV2's A-mode has increment variance mu and magnetic endpoint coefficient
1/4. It corresponds to IG2's parameters a=mu, omega^2=1/mu, giving
Gamma=gamma_mu and epsilon=2 asinh(sqrt(mu)/2). Its G companion has a
different width, 2/sqrt(mu(mu+4)), but the same epsilon and Perron root.
The constant-seed G image therefore has the same tanh/fidelity/Rayleigh
products. DV2 pays the original compact seed by
G^n1=V A^(n-1)M1; it does not assume a positive Wilson square-root kernel.
Its exponent 3/2 accounts for three coordinate integrals of an invariant
trial. Both manuscripts correctly warn that this product is not the
physical invariant-subspace heat trace. No normalization mismatch was found.

## 2. IG1 dependency: noncommuting trials and the heat budget

The relative precision C and Cayley matrix Z are symmetric even without
commutation with E. In whitened oscillator coordinates, applying P_(t/2)
to the squeezed state transforms Z to Q_t^(1/2)ZQ_t^(1/2), establishing the
determinant ratio without discarding off-diagonal mode couplings. The
independent coordinate determinant has the correct one-dimensional limit
and keeps the Perron scalar.

For the upper fidelity/Rayleigh comparison, Schatten Holder gives
tr(Z_t^(2r))<=tr(Q_t^(2r)); summing the positive logarithmic determinant
series yields the factor Z(2t)^(1/2). This is a paid heat budget, not a
volume-uniform statement. IG3 uses it only at fixed L,m,t where IG2 proves
its cutoff-uniform finiteness. IG4 explicitly explains why it cannot be
reused uniformly as the physical volume grows.

## 3. IG3: fixed-range precision compactness

The scaled symbol gamma_mu agrees with the exact IG2 vacuum precision.
A fixed lattice range leaves a genuinely finite-dimensional space of
trigonometric polynomials; arbitrarily cutoff-dependent coefficients do
not evade the proof.

The bounded-cost compactness argument is sound. If coefficient norms
diverge, normalization gives a nonzero limit polynomial. Positivity only
on the increasingly fine physical grids already suffices to make that
limit nonnegative, since normalized coefficients converge uniformly. It
is positive on some open set. On a compact subset, the ratio to the
bounded target tends to infinity, making the grid-average cost diverge.
For bounded coefficients, a zero limiting polynomial is separately
excluded on a positive-measure region away from q=0, where the ratio
tends uniformly to zero. This exclusion is essential and is present.

Away from the zero sets of the nonzero limit polynomial and gamma_0,
uniform convergence permits ordinary grid Riemann sums. Exhaustion and
nonnegativity give lower semicontinuity. A zero limiting infimum would
force equality with gamma_0 almost everywhere, then everywhere by
continuity. The cusp gamma_0(q)=2 pi |q|+o(|q|) cannot be a smooth
trigonometric polynomial. Thus the positive cost per mode follows in
the precise fixed-lattice-range class. No assertion about fixed physical
range, growing range, or arbitrary non-Gaussian trial is smuggled in.

## 4. IG3: finite-depth Gaussian circuits and Rayleigh O(a^(1/4))

Centered Gaussian product inputs and strictly bounded-support quadratic
unitary gates imply exact finite covariance range by their finite backward
neighborhoods. This is different from a finite-range precision, and the
manuscript preserves that distinction. It also excludes continuous-time
local evolution with nonzero tails and nonunitary slab integration.

For a fixed displacement h outside that covariance range, the true
covariance entry is a kappa_h+o(a). The integrable 1/|q| singularity in
three dimensions is harmless: the scaled massive zero term is O(n^-2),
and a small nonzero-mode ball has uniformly O(delta^2) contribution.
The positive Laplace representation of 1/sqrt(S(1+S)) has strictly
positive Bessel-product Fourier coefficients, giving kappa_h>0 for
every fixed h. Counting all translations then yields the stated
L^3 kappa_h^2/a lower bound on squared Hilbert–Schmidt covariance error.

The relative covariance inequality follows from
Sigma'-Sigma=Sigma^(1/2)(C-I)Sigma^(1/2) and
||Sigma||<=1/(2m). For g(lambda)=log cosh((log lambda)/2),

    (lambda-1)^2=lambda(lambda+lambda^-1-2)
       <=16 exp(2g(lambda))(exp(2g(lambda))-1).

Summing and using product_j[1+x_j]>=1+sum_j x_j proves
D<=16 exp(2S)(exp(2S)-1)<=16 exp(4S). Hence the squared classical
Gaussian affinity is O(a^(1/4)). The precision and covariance versions
of g have inverse eigenvalues, which give the same g, so the affinity
normalization agrees with IG1.

For a complex centered Gaussian trial, its modulus has the same position
covariance, the quantum fidelity is bounded by the squared classical
affinity, and positivity of the *scalar* Mehler kernel bounds the trial
Rayleigh by that of its modulus. IG1 with the finite fixed-box heat budget
then proves the claimed O(a^(1/4)) Rayleigh bound. No positivity assertion
about an SU2 Wilson spectral square root enters this argument.

## 5. IG4: compact Maxwell sectors and full normalization

Under S=(4e^2)^(-1)int F^2 and theta_i=L A_i^harm, the harmonic kinetic
Lagrangian is L dot(theta)^2/(2e^2). Periodic angles have integer momenta,
so the electric energies e^2|n|^2/(2L) are correct. Quantized magnetic
field 2 pi b/L^2 contributes 2 pi^2|b|^2/(e^2 L). The two transverse
polarizations at every nonzero momentum have frequencies 2 pi |k|/L.
Counting k and -k separately is appropriate: it is equivalent to the
real sine/cosine oscillator coordinates, not a double count of a single
real mode.

The explicit direct sum over magnetic bundles and periodic toron Hilbert
space produce one full ground state in b=0, n=0, with radiative vacuum.
Subtracting the regulated oscillator vacuum energy is consistent across
bundles in this free Abelian theory. Magnetic sectors are correctly
treated as superselection sectors which still contribute to the full
operator norm, without claiming local transitions between bundles.
The minimum in the complete gap and all three factors in the full
finite-time trace therefore match this explicitly chosen Hilbert space.

The toron heat preparation has Fourier coefficients exp(-ell kappa|n|^2)
in probability-Haar normalization, so its norm square is Z_el(2ell).
The fidelity 1/Z_el(2ell), the Rayleigh ratio Z_el(2ell+t)/Z_el(2ell),
and the Poisson large-L powers all follow exactly. A positive toron
Rayleigh limit with vanishing vacuum fidelity is consistent because
the relevant heat budget is not bounded as L grows. The radiative
preparation excludes only the zero radiative oscillator, which is
replaced by the separately quantized torons; no missing noncompact
zero-mode vacuum is assumed.

This is a complete control for the stated free compact continuum
Maxwell theory. It is explicitly not the compact U1 Wilson lattice
theory and does not compare to SU2. That boundary of applicability is
essential and is correctly retained.

## Disposition

Accept the reviewed arguments as internally consistent PROVED-DRAFT
statements at their declared scopes. The review does not provide a
Wilson covariance comparison, a refinement-uniform non-Abelian mass,
an independent audit of inherited results, or additional research
events. No changes to the frozen DV proofs, data or old manifest were
made during this review.
