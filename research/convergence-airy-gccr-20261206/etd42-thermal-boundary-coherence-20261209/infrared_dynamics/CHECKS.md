# ETD41-IR — verification record

The final replay is `OPENBLAS_NUM_THREADS=1 python checks.py` from this
directory. `checks.log` and `checks.stderr` contain the frozen final
stdout/stderr; `checks.json` records complete data, package versions and
the exact script SHA256. The manifest covers the final packet files.

## Exact finite algebra

| Assertion class | Count | Meaning |
| --- | ---: | --- |
| Scalar Schur/Riccati relation | 91 | Seven rational r values, 13 depths |
| Scalar overlap squared | 91 | Exact normalized Gaussian algebra |
| Scalar Rayleigh squared | 91 | Direct two-variable integral determinant identity |
| Matrix Schur/overlap/Rayleigh | 36 | Non-diagonal rational 2, 3, 4 mode covariance matrices |
| Global rational inequalities | 7 | Explicit constants in IR3/IR5 and elementary exponential bound |
| **Total** | **316** | Finite exact checks, not a machine-checked proof of all asymptotics |

The scalar identities deliberately square the Gaussian products when
needed, so every operation in this group is rational. Matrix checks use
exact SymPy rationals and equality after symbolic simplification.

## Floating diagnostics

| Diagnostic | Count | Scope |
| --- | ---: | --- |
| Complete cold mode products | 32 | Full L by L spectrum for L=1 through 128 at selected depths |
| Mesoscopic products | 5 | Only recorded low modes evaluated; the rest have explicit upper-bound formulas |
| Massive controls | 12 | Different Gaussian family at fixed lattice mass |
| Relative sinc samples | 11,011 | Sampled scalar errors on stated spectral intervals |
| Complete rational Gaussian trials | 8 | Full cold finite-mode state products and complement bound |
| Independent scalar quadratures | 12 | Square-root integral representation |
| Polynomial precision controls | 24 | Explicit ultraviolet-bounded polynomial trial family |

These counts do not represent interacting four-dimensional Gibbs samples,
finite-beta physical-torus spectra, interval enclosures or independent
research events. The scalar quadrature maximum absolute error in the
final run is about `7.82e-14`; all transcendental evaluations are ordinary
floating point. The analytic relative sinc error theorem is proved in
the report; sampled agreement does not prove its uniformity.

The large-L mesoscopic diagnostic uses L up to 2^28 but does **not**
construct an array with L^2 entries. `evaluated_modes` states the actual
number evaluated. Discarded-mode upper bounds are derived analytically
and evaluated in floating point, so they are not certified intervals.
The very large L values test convergence of the analytically proved
asymptotics, not simulations of enormous Wilson lattices.

## Corrections made during checker development

1. Direct evaluation of a fixed-depth Rayleigh product at larger L
   underflowed to zero and initially caused a division by zero. The
   script now retains its logarithm, records `rayleigh_underflow=true`
   and leaves the unusable quotient fields null. It does not silently
   replace an underflowed fraction with a trustworthy numerical value.
2. An initial diagnostic demanded 3 percent agreement with the leading
   asymptotic at the largest chosen L for N=L^(3/4). Actual finite
   Dirichlet boundary corrections were still about 7.95 percent for
   the overlap exponent and 4.21 percent for the Rayleigh exponent.
   The analytic theorem was not changed. The arbitrary diagnostic was
   corrected to test monotone approach and the actual 10/5 percent
   finite tolerances, with this limitation stated in code and here.
3. Same-model cold review identified that the field `deflation_upper`
   in a truncated large-L diagnostic initially used partial products
   without their discarded-mode tail. It was only a diagnostic and
   unused in the analytic proof, but the name could imply a complete
   bound. The field now pays both tails using
   `O_lower=O_partial exp(-tail_O)` and
   `R_lower=R_partial exp(-tail_R)`. The original value is retained as
   `deflation_upper_partial_diagnostic`. The lower quotient used to
   exhibit IR2's failure was already conservative, because each partial
   product is an upper bound on its full product. This correction does
   not alter the proof, asymptotic constants or exact rational counts.

## Review scope

`BW3-COLD-REVIEW.md` is a cold calculation by this same-model sibling
stream of the root's separate charge-band result. Its symbolic checks
are separate from the 316 count above and add no ETD event. This packet
does not claim an independent human, different-model or Lean review.

The parent read the full report and reported no error in IR2's difference
limits or the IR3/IR5 complete-state constants. A second same-model
boundary-coherence stream reviewed IR3/IR5 and requested an explicit
face-coordinate implementation in IR5.3a, so the phrase "without
diagonalization" does not hide a C^(-1/2) construction cost. This formula
was added by exact commuting-matrix algebra. The theta-dressing sibling
also checked the IR3 constants. These are internal reviews, not new
research events or external verification.
