# Root mathematical review

Date: 2026-12-09. Scope: same-team/same-model review of the complete written
arguments, not external independent validation. General results remain
PROVED-DRAFT and retain their inherited hypotheses.

## JC1–JC3

Root read all three proofs in full. Requested corrections were applied:
the scaled Haar measure includes beta^(-3/2); the principal-log isometry is
onto the ball-supported subspace; an actual compact Gaussian trial is
truncated and normalized. Its exponentially small single-face correction
does not alter the relative logarithmic product asymptotic for arbitrary M.

Root independently derived the score moments in SymPy. Writing
h=(z-3)/24 and k=(z-1)/8, the second transported score is
g+2hz f'-h²z/2-h²-k²/2, which simplifies exactly to
(3z³-41z²+65z+105)/640. Chi-square-three moments give Ef=EH=0,
Ef²=1/4, EH²=2721/10240. The source code independently includes these
rational identities. Numerical direct radial integrals are not replaced by
the score expansions.

The exact CDF map has positive Jacobian, is SO(3)-equivariant and transforms
the entire physical planar Hilbert space while retaining the original
shared kinetic kernel. The coarse-holonomy convolution derives from Haar
sewing; the global Riccati bound supplies domination of the full character
series. No obstruction was found within the stated planar magnetic scope.

## NI1–NI3

Root checked original covariant-curl frequencies, generic/center rank counts,
the single simultaneous Weyl identification, the discrete-time oscillator
multiplicity, and the positive winding integral. The Fourier argument
Delta² f=-8pi delta+h gives coefficient -1/(pi²|m|^4), hence the displayed
uniform 1/L scale and winding limit without unproved heat-kernel asymptotics.

Root requested and the author applied three scope repairs: retain residual
U(1)/SU(2) physical projection; use exact center transformations for the
other enhanced strata instead of replacing a by a-pi in the identity
constant-link chart; interpret the smooth-profile cubic/quartic powers as
relative to nonzero quadratic energy only when that energy is fixed and
nonzero. The constant-link pullback remains geometry rather than a
full-space spectral reduction. No blocker was found after those repairs.
NI2 and NI3 are aggregated as one mechanism for counting.

## NI4, including the actual temporal-depth strengthening

Root read the complete inherited SK7 first-moment proof, then all of NI4.
The new result is explicitly conditional on that draft input, not a fresh
independent proof of SK7. The cap exponent choice solves
2-9r=-1/3+r at r=7/30 and gives beta^-1/10 on both sides.

For the new Z upper bound, root checked the full S3 vector density
1/(pi² sqrt(1-r²)), its small-radius bound, the exact uniform-disk
two-coordinate projection, all factors in J_beta(r), and
12+16/(sqrt(3)pi³)<13. The lower tube preserves related axes rather than
assuming magnetic Gibbs independence.

Root checked the explicit F0(beta)<=C_F e^beta beta^-3/2, the actual
small-increment probability and the magnetic loss after each increment.
The bound on change of a cross product is 2d/sqrt(beta) by writing
(a'-a) cross b'+a cross (b'-b), with both vector norms at most one;
an uncontrolled quadratic increment is not omitted. The Rayleigh
numerator is exactly <e^-beta V,K e^-beta V>/Z. Jensen and lambda0<=1
then yield the stated necessary depth with no assumed gap. No blocker found.

## TT2

Root read the complete proof and checked the original incidence factors,
all-mode Gaussian bridge and quadratic scalar excitation. The bridge
center and increment are independent with precisions 2S+u bb^T and
s^-1+v_a+u d²/4. The cross-covariance is 1-zeta-eta while the marginal
variance is 1-zeta+eta; keeping both gives the stated ratio.

The partial K_e strong limit is paid separately using actual compact-group
increments, exact tree regauging, K_e² for norm convergence, and
contraction/density. It is not inferred from convergence of the full A
alone. Root requested explicit zero-extension and compact-parameter
language. The finite-L first invariant excitation is isolated and simple;
its actual eigenvector is exactly orthogonal to the actual vacuum.
The theorem keeps the beta-first limit and does not claim arbitrary
local tomography or convergence of unbounded electric Casimirs.

## T1 and incoming work

[joint_cold/REVIEW-T1.md](joint_cold/REVIEW-T1.md) provides a separate
same-team cold review, including dense-core closedness, compactness,
all-switch preservation and the sharper normalized eigenvalue comparison.
It found no blocker. Its domain explanation supplements T1's displayed
bounded extension without changing the reviewed statement.

The incoming R2/R4 review and its boundaries are recorded separately in
[incoming_review/REVIEW.md](incoming_review/REVIEW.md). The inherited SD5
full-window theorem and the target four-dimensional nonlinear dynamics
have not been independently audited here.

These reviews add zero cycles. Frozen checks test displayed formulae and
diagnostics; they cannot certify the analytic infinite-volume or continuum
claims that remain open.

## Late phase and ETD44 branch review

Root read both complete incoming READMEs, independently reconstructed the
phase determinant ratios and ETD44 R1–R3 localization/tube/cube chain, and
then read both separate reviewer reports in full. The findings and precise
scope are in LATE-INTAKE.md, incoming_review/PHASE43-REVIEW.md and
incoming_review/ETD44-REVIEW.md. No substantive blocker was found conditional
on their stated inherited inputs. The phase matrix terminology and the
neutral-seed versus electric-relaxation distinction are retained as explicit
annotations, without editing the original incoming proof bytes.

## Final PBSD arrival and strict deduplication

Root read the complete incoming main report, PK positive-kernel proof,
open-input file and event ledger at 8cc63fe8/e008ecb3. The exponential-tilt
Laplace transform and Casimir substitution in PK were checked, as were
the actual V=K^(1/2)M Perron bridge marginals and C* C / C C* identities.
The primary Hartman theorem and erratum were inspected at statement scope;
root did not independently reconstruct the complete Green-function and
infinite-divisibility proof. No complete external audit is claimed.

Root read both final same-team deduplication memos in full. BP43 compares
true Perron eigenvectors with heat-character preparations, whereas JC
compares the known magnetic seed and its coarse holonomy. TT2 shares
SL2/SL3's planar eigenbranch and cold spectrum; only its complete original
mixed-probe formula and separate partial-K strong limit are retained as
one new return. The common state and time restatements add zero. Their
different conditional-variance and mixed-observable objects are not silently
identified. No PBSD executable was rerun here. Existing incoming proof
files, their reported checks and their seven-event ledger remain unchanged.

## JS intake: one final count withdrawn

Root fully read the incoming JS main report, open inputs and event ledger,
then the scoped same-team comparison records. The original closed-cube
magnetic law is distinct from NI's torus geometry and one-site transfer
problem. PB0 and T1 are the same already-zero adapter. PB1's full-block use
retains the unknown factor 1-q_t; PB2's fixed-order signed repair is
Hermitian but not generally PSD and cannot silently enter a positive-residual
test. TT2's mixed matrix element and partial-K limit are not supplied by PB.

Root accepted the JC review's substantive-overlap withdrawal: JC1's local
score/calibration and product mechanism already appear in JS-NG1, and the
planar specialization is not an additional mechanism. JC1 final credit is
zero. JC2's first-order jet is also shared with JS-NG2; only its exact CDF
and complete physical unitary conjugation retain one return. The final
public count is six, not the interim seven. Frozen child proofs and check
artifacts are unmodified. No JS numerical replay or external audit is claimed.
