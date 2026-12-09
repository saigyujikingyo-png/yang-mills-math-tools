# Independent task review of TC1--TC5

Reviewer:signed_profile36. Date:2026-12-09UTC.
Scope:complete local TC1--TC5 proofs; direct algebraic cold review and
the separately executed rigorous continuous SU(2) cycle control for
TC3--TC4. This is same-model internal review, not external independent
model, human peer review, or Lean. Zero ETD events.

No blocking defect was found within the stated finite-lattice contracts.

## TC1 — physical energy and spatial action

On the full physical Gauss space, M preserves gauge invariance, K<=I
gives A=MKM<=M^2=B, and inverse order for A+epsilon+t versus
B+epsilon+t gives log(A+epsilon)<=log(B+epsilon). The lower bound for B
at each finite lattice and the stated form-domain limit handle the
possibly unbounded negative log A. Rearranging indeed gives

    beta<Delta_s> <= a<H> + beta P_s-log lambda0.

The Perron trial calculation is consistent: r=1/(2sqrt(beta)), the Haar
ball probability is at least1/(3pi^3 beta^(3/2)), each four-edge face
has1-W_p<=8r^2=2/beta, and each normalized kinetic factor is at least
exp(-1/2). Squaring the link-ball mass for the two time slices yields
the stated3E_s log beta term and the remaining constants. The assertion
is a whole-volume average; no pointwise patch estimate is inferred.

For four unit staples, the exact identity

    4 sum_i(1-u dot v_i)-sum_(i<j)(1-v_i dot v_j)
       = 1/2 |sum_i v_i-4u|^2

checks the factor4. Face-edge counting gives16 Delta_s, not a bound on
the six-staple spacetime star. No four-dimensional sample was produced.

## TC2 — the genuine thermal diagonal

The spectral-window Cauchy--Schwarz proof controls every linear
combination, rather than separately selected eigenfunctions. The
diagonal series is justified by the even integer factorization
P^N=P^mP^m and Parseval; it is not inferred from an arbitrary kernel
order. The law nu_t is the periodic thermal slice law, not the vacuum
law. The exact e^(tE) Z_t source price remains. Nonphysical gauge
directions contribute zero and are not interpreted as low-energy states.
The mean-energy-only extension is not included in this review.

## TC3 and TC4 — complete residual and all sectors

See also ../signed_profile/REVIEW-THERMAL.md for the original detailed
cold review. Checked norm/covariance of the actual midpoint feature,
the center-average factor1/8, and the union of all eight Gram spectra.
The mixed residual trace is A^(2N)(x,x)/(Tr A^N A^N(x,x)), as follows
from A^m A^N A^m=A^(2N). Deterministic acceptance needs no independent
sampling premise after the true residual has been enclosed.

The continuous-cycle computation in this folder independently computes
the residual both from TC4's two-circumference formula and by summing
nonnegative squared operator entries in the full character basis,
including an analytic bound on every omitted representation. The
enclosures intersect in all seven tests. It is a one-center-cycle
control, not a test of the actual eight-sector four-dimensional field.

## TC5 — exact radiative Gaussian control

For the displayed Gaussian kernel, put b=1/a,
alpha=1/a+a omega^2/2, gamma=sqrt(alpha^2-b^2), and
cosh epsilon=alpha/b. Then gamma=b sinh epsilon. The Mehler kernel
with eigenvalues exp[-epsilon(j+1/2)] has prefactor
sqrt(gamma/(2pi sinh epsilon))=sqrt(b/(2pi)), exactly the stated
prefactor. Thus normalizing by its true ground eigenvalue gives
exp(-epsilon j), and

    E_a=(2/a) asinh(sqrt(sum_i sin^2(pi k_i/n)))

is the correct discrete transfer energy. Replacing it by omega_a would
have changed the finite-spacing model; TC5 does not do that.

The product over every nonzero Brillouin representative with multiplicity
two correctly counts the real transverse degrees of freedom: opposite
momenta encode real sine/cosine modes, while the self-conjugate Nyquist
representatives have two real transverse coordinates. Removal of the
harmonic k=0 modes is essential and explicit. No compact toron factor
or divergent noncompact free-particle trace is silently discarded.

The bound sin(pi|k_i|/n)>=2|k_i|/n and monotonicity of asinh(z)/z on
[0,sqrt3] give c|k|/L<=E_a<=2pi|k|/L with the stated c. A max-norm
shell has(2j+1)^3-(2j-1)^3=24j^2+2 points. Hence its summed logarithmic
bound is exactly

    48q(1+q)/(1-q)^4 + 4q/(1-q)^2.

This summable majorant justifies the fixed-box continuum product with
t_a>=t and t_a tending to t. The smallest nonzero mode tends to2pi/L;
the subsequent L-to-infinity limit is gapless. The thermodynamic
coefficient follows from two polarizations, momentum density
(L/(2pi))^3 and integral_0^infinity r^2[-log(1-e^-r)]dr=2zeta(4),
giving pi^2 L^3/(45t^3). The omitted origin has only an integrable
logarithmic singularity for this Riemann sum.

Thus fixed-box refinement-uniform finite heat trace does not already
assume an infrared mass. TC5's zero-mode and ordered-limit qualifications
are necessary and are retained. This review is analytic; no separate
Gaussian quadrature or refinement numerical experiment is claimed here.

## Additional cross-review

MR2-POSITIVE-RESIDUAL-GRAM.md was cold-read after the continuous checker
was established. Its positive-series ratio proof, first-omitted-link
PSD assembly, pointwise-to-norm domination and positive residual Gram
compression were checked with no blocker. The use of the GLOBAL bound
||E||<=tau is essential when taking absolute values of charged sources.
The explicit prohibition on inferring a pointwise relative FORM lower
bound is correct. Findings were sent to the magnetic_residual task.
