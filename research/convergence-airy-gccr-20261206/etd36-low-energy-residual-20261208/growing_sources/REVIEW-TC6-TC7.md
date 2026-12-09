# Zero-count cold review: TC6, TC7, and late source-admission intake

Reviewer: growing_sources36, same team and same model. Date: 2026-12-09 UTC.
This is a scoped analytic review, not external independent validation, a new
research event, or a numerical replay. The GS event count stays five.

## Read scope and outcome

Read TC6 and TC7 completely, with their TC2--TC4 interfaces. Read the
Mueller-Hermes--Reeb primary proof of separable-space relative-entropy
monotonicity, and Minsker's primary proof of the trace-exponential Bernstein
bound and finite-section extension. The outcome is a **scoped pass** for
the stated finite-volume physical contracts, subject to retaining the
normalization and admission distinctions below. Three small presentation
repairs were sent to the parent author; none changes a theorem's rate.

## TC6: mean physical energy gives entropy admission

The physical Hilbert space is separable. At fixed finite lattice and
positive beta, the kinetic multipliers are strictly positive, and the
magnetic multiplier is positive and invertible. Thus the physical thermal
state is injective. For a normalized vector in the energy form domain,

\[
D(|\psi\rangle\langle\psi|\Vert e^{-tH}/Z_t)
=t\langle\psi,H\psi\rangle+\log Z_t
\]

is a finite, well-defined relative entropy; the argument does not subtract
two undefined infinities or require a bounded Hamiltonian.

For every finite Borel partition, the effects
\(E_i=G M_{1_{D_i}}G|_{\mathcal H_{\rm phys}}\) are positive and sum to the
physical identity. They are a valid POVM even when they are not projections
and do not commute with the Hamiltonian. The resulting measurement map is
positive and trace preserving (indeed completely positive). Its two
output laws are exactly the source configuration probabilities and the
original physical thermal diagonal probabilities. Applying the
separable-space theorem and then taking the supremum over finite
partitions proves TC6.2. No raw-link substitute for the Gauss space enters.

The binary entropy estimate and exponential-tilt estimate then follow
with the stated constants. The added truncation convention for unbounded
real observables is adequate; the intended nonnegative defect observables
use monotone truncation directly. Uniform admission of a subspace requires
the energy inequality for every normalized vector in that subspace, not
only for some separately chosen spanning vectors.

The positive two-state example correctly separates bounded mean energy
from a strict spectral window: an energy-L component with squared
amplitude \(\bar E/L\) can put order \(1/L\) mass on a thermally
exponentially rare coordinate. This does not contradict the entropy
bound. To keep the example inside the inherited positive-even-N time
convention, use \(a=1/2\) and nonvacuum eigenvalue \(e^{-L/2}\) for A;
then H still has eigenvalues 0,L and t=1 corresponds to N=2. This is the
time-convention repair requested from the author. The example is an
abstract positive-transfer control, not a Wilson counterexample.

## TC7: the complete operator budget is linear in the physical heat trace

The actual midpoint feature and its center average satisfy
\(0\le X\le I\), \(\operatorname{Tr}X=1\), and \(EX=C\). Thus, with
\(Y=X-C\),

\[
\|Y\|\le1,\qquad EY^2=EX^2-C^2\preceq C.
\]

For finite compression Q, \((QYQ)^2\preceq QY^2Q\), so the variance proxy
is \(nQCQ\). The logarithmic moment estimate and iterated Lieb argument
are applicable. Inserting that proxy inside the trace exponential is
valid: trace exponential is monotone in positive-semidefinite order in
finite dimension. Operator exponential monotonicity and effective-rank
monotonicity are neither needed nor asserted.

The scalar secant estimate on the spectrum of \(QCQ\), together with
\(\|C\|=1/Z_t\) and \(\operatorname{Tr}QCQ\le1\), gives the stated
prefactor Z_t before Markov's inequality. The event inclusion using
\(\operatorname{Tr}\varphi\) is valid without identifying its largest
eigenvalue with \(\varphi(\lambda_{\max})\). For \(\theta s\ge2\),
\(\varphi(\theta s)\ge e^{\theta s}/2\). The chosen
\(\theta=\eta/(1+\eta/3)\) yields the stated one-sided bound; the two
signs of Y give prefactor 4.

For the infinite-dimensional extension, use the **same strict threshold**:
compactness gives \(Q_dSQ_d\to S\) in operator norm and

\[
1_{\{\|S\|>s\}}\le\liminf_d1_{\{\|Q_dSQ_d\|>s\}}.
\]

Fatou passes the dimension-free probability bound to the limit. Replacing
the threshold by a slightly smaller one is unnecessary and can leave the
stated range at the boundary \(\theta s=2\); this wording repair was sent
to the author.

The proposed sample budget also pays the threshold condition. Indeed,
for \(n\ge3Z_*\eta^{-2}\log(4Z_*/\delta)\),

\[
\frac{n\eta^2}{Z_t(1+\eta/3)}
\ge\frac94\log(4/\delta)>2,
\]

and the probability exponent is at least
\(\frac98(Z_*/Z_t)\log(4Z_*/\delta)\). Thus the failure probability is
at most delta with the stated constants.

The neutral second eigenvalue and the tops of all seven charged sectors
must all enter v. With that definition, Weyl comparison gives
\(q_{\rm phys}(t)\le Z_tv+\eta\), while the neutral empirical top gives
\(Z_t\le(1+\eta)/\ell\). TC7.5 is correct. No charged sector or unknown
Perron factor has been dropped. The kernel feature and Gram normalizations
cancel the Perron scalar; a certified upper bound Z_* is still an
additional physical input. The broad normalization sentence should be
read, and was requested to be narrowed, accordingly.

### Nonduplication and deterministic scope

TC3's elementary Hilbert--Schmidt estimate supplies a quadratic heat-trace
sampling guarantee. TC7 uses the actual operator variance to prove a
linear heat-trace guarantee, up to logarithms, for complete operator-norm
discovery. This is a substantive quantitative improvement, although the
finite center Gram algebra is inherited and earns no separate event.

TC4 remains an exact deterministic Hilbert--Schmidt residual test. The
linear probabilistic operator bound **does not imply a linear deterministic
certification budget**: the known guarantee for making that HS residual
small remains quadratic. This is not a universal lower bound on every
optimized deterministic representation. Exact independent samples of
whole configurations, actual kernel access, and a certified physical heat
budget are assumptions, not delivered algorithms or a physical mass gap.

## Late head fec2cdf: scoped GS1--GS5 deduplication

Read the supplied SMA20 main report and late-integration note completely;
read the kinetic-tilt packet's contract and R1--R2 source-admission results.
This is not a full audit of all underlying SMA20 stream proofs or of its
checks. The following distinctions survive this intake:

| Result | Incoming mechanism credited | Retained distinct claim |
|---|---|---|
| GS1 | SMA20 SM4's actual eleven-face block and JB3's local exponential center locking are inherited. | A growing polynomial source with L=o(beta) locks the **internal ordinary conditional norm**, with the quantitative sign-error rate in L and a legal spatial-source realization. No new claim is made merely for local center locking. |
| GS2 | SM1/SM4 provide fixed-degree all-coefficient moment controls, with degree-dependent constants. | Explicit thermal-cap overlap of order exp[-O(L)] for every complex source section, including zeros and beta-dependent coefficients. The quoted fixed-degree moment estimates do not state this rate. |
| GS3 | JR3's full norm reserve and SMA20's fixed-degree block controls remain credited. | A specified threshold beta>=256(L+1) and a specified exponentially degree-dependent **full centered L2 reserve**, obtained by source-conditioned drift and coupling. No quartic-block result is claimed. |
| GS4 | JR5's smooth common-label control and SMA20's warning that fixed-degree bounds do not extend freely are inherited. | Completion by actual finite polynomial amplitudes under every diverging degree ceiling, with bounded conditional entropy and thermal gradient budgets. These budgets are expressly not full physical energy admission. |
| GS5 | ETD35's polynomial approximation of physical Haar wavefunctions is inherited. | The exact reserve price for division by a positive cap, and a degree-four denominator counterexample showing why numerator degree and cap positivity are insufficient. The counterexample denominator is not claimed to be a Wilson Perron vector. |

The incoming kinetic tilt controls representation labels of
\(K^{1/2}GMf/\|K^{1/2}GMf\|\) under an actual Rayleigh lower bound. Its
joint representation budget is an important physical admission result;
it is not a bound on arbitrary bare polynomial amplitudes or on the
prescribed-exterior conditional law of GS1/GS4. Conversely those local
source counterexamples do not refute this physical-energy/kinetic-image
budget. No kinetic truncation, full quartic integration, or source moment
result is re-counted here. The GS count remains five after this scoped
comparison, pending any deeper conflicting proof supplied later.

## Primary proof read scopes

- Alexander Mueller-Hermes and David Reeb, *Monotonicity of the Quantum
  Relative Entropy Under Positive Maps*, arXiv:1512.06117v3,
  <https://arxiv.org/pdf/1512.06117>. Read Theorem 2's proof and Theorem 1's
  finite-dimensional and separable-space extension in section III,
  printed pages 4--6. The finite-partition physical measurement is checked
  here; entropy monotonicity itself is inherited mathematics.
- Stanislav Minsker, *On Some Extensions of Bernstein's Inequality for
  Self-Adjoint Operators*, arXiv:1112.5448v3,
  <https://arxiv.org/pdf/1112.5448>. Read the complete Theorem 3.1 proof,
  equations (3.2)--(3.9), section 3.2's compact-operator extension, and
  Appendix A's Lemma 3.1 proof. TC7's proxy specialization and constant 4
  are rederived, not falsely quoted as the paper's theorem.

No original paper is copied into the publication manifest. No existing
numerical checks were rerun merely to add this review. Four-dimensional
physical contraction, spatial extension and the continuum mass gap remain
OPEN.
