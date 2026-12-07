# Root integration review — scope and actual checks

Date: 2026-12-07. Base: `381d76408692ff6cf1a804bfe19ef8db49d34b57`.
This is a same-team review of separately authored contributions. It adds **zero** ETD cycles and is not an external Fable audit or a Lean proof.

## JD1–JD3: actual correlated angular gain

The root read the kernel/defect derivation, the full occupation proof, and the rational-certificate primitives. The crucial outer-law point is correct: conditional on all but one white spin, the actual marginal is a positive mixture of original bounded-field tilted Haar laws. Its weights include the partition normalizers. The proof uses a uniform conditional lower bound, not an independent Haar replacement.

The two-wedge integration only requires the other selected groups to be measurable outside the currently integrated coordinate. Shared unselected neighbors do not invalidate it. Two original white neighbors must, however, be distinct. The root requested the explicit even-period-at-least-four guard: aligned period-two parallel edges have identically zero angular loss and cannot receive the strengthened occupation factor. The author retained this exclusion and the necessary `s^(-1/2)` prefactor for circuit lengths congruent to two modulo four.

The root checked the polynomial bounds `x-x^3/3 <= tanh x <= x-x^3/3+2x^5/15`, the sign of the Riccati residual, and the moment/normalizer endpoint directions. An upper B and Z, upper q*, and lower qbar are usable with the checked positivity constraints. The two-color oscillation cost is explicit; arbitrary even or adjoint coupling is not free.

**Verdict:** scoped pass, subject to the displayed geometry, source and inherited GR1/MT1 assumptions. The independent same-team task's more detailed cold review is in `reviews/REVIEW-JD.md`. Final program replay is recorded separately.

## EC1–EC3: signed collision and relative scalar

The root checked the S3 tensor denominator `2^n(n+1)!`, the transported loop trace, and the actual negative coefficient `(-12/5)/4^4=-3/320`. Positivity of the original exponential does not force all its wire coefficients to be positive.

For two four-edge cycles sharing one vertex, the fourth spherical moment has three pairings. Subtracting the product of the individual four-cycle terms gives

`[2 Tr(HK)+2 Tr(HK^T)-TrH TrK]/(3*4^8)`.

At `H=K=diag(1,1,-1,-1)` this is exactly `1/12288`. The all-orders statement retains the uniform distribution of `u^T H u` on `[-1,1]`, the common Z4 factors, and the even/odd character Gram integrals. The later 2+6 embedding has different all-spin values and is labelled separately; its temporal grades add modulo two to the surviving spatial mark.

For EC3 the root checked the original Fernández–Procacci theorem against the weighted rooted derivative used in the proof. The local sufficient condition gives `sum_(gamma' incompatible gamma) mu_gamma' <= |V_gamma|`; thus the neighborhood independent-set polynomial is at most `exp(|V_gamma|)`, proving the displayed FP condition. The doubled-support Euler-walk bound and `107811/150199<1` calibration have the correct constants. This conservative calibration is not a competing improvement of the JD bare window.

One integration correction was requested: if `Delta C` depends on the exterior, it cannot be pulled through the exterior integral as a number. The correct transfer is

`exp(-delta) E_(pi0)[exp Delta C] <= Z1/Z0 <= exp(delta) E_(pi0)[exp Delta C]`,

where pi0 is the actual normalized ordinary-sector exterior mass. Only constant Delta C, or a uniform bound on the complete scalar, yields the simpler scalar statement. The author incorporated this guard, as well as the analytic logarithm and zero-envelope conventions.

**Verdict:** scoped pass after these guards. The FP physical norm is an unpaid hypothesis; an arbitrary internal source can destroy the zero-leaf identity and must enter the full activity ledger. JD's separate-task review of EC2–EC3 is also retained.

## PS1–PS3: physical time and all-source controls

The root independently checked the finite-flow change of variables and unitary slice conjugacy. Invertible common finite-lattice flow cannot reduce full-field information or alter the original normalized transfer spectrum. This is not a statement that its inverse is uniformly controlled in the continuum limit.

The PS2 two-time determinant expands as `C(0) C''(0) h^2+O(h^4)`. For the explicit density proportional to `exp(-p^2)/(1+p^2)`, Cauchy–Schwarz gives the stated moment bounds. Multiplying the fourth-order upper approximants and subtracting the second-order lower square yields

`-h^2/5+(34/3)h^4+(64/9)h^8`,

which at h=1/10 is `-24373/28125000`. The massive Gaussian has the same temporal-smearing obstruction, so the result is correctly scoped to the observable/time interface rather than a statement about confinement. Positive-time algebra preservation is the exact repair condition.

For PS3 the root recomputed the factor from Wick's theorem, `Tr(P_T^2)=2`, radial integration and `E=2k`. This yields `rho_tau(E)=e^4 E^4 exp(-tau E^2)/(256 pi^2)` and the stated finite susceptibility constants. The normalized quadratic soft-mode correlation is `exp(-4 pi ell/L)`. This refutes the shortcut from finite un-tilted neutral energy susceptibility to a volume-uniform gap, while preserving the positive-mass control.

**Verdict:** scoped pass in the displayed finite-flow or free-field domains. It imports neither an interacting compact-U(1) theorem nor an SU(2) spectral result. Source-paper access limits are recorded by the author.

## SB1–SB3 and integration

The root authored these three returns; their cold reviewer was `physical_source_cycles`. The substantive revision was the source/projector condition: the augmented-law Holder estimate is valid as written, but identification with the original single-seam source ratio needs a separate sewing identity. The two-state values `2/5` and `1/4` make the failure of mere global neutrality explicit. See `reviews/REVIEW-SB.md`.

The root reran all four final checker programs from saved source files, with `OPENBLAS_NUM_THREADS=1`. `REPLAY.json` records commands, exits, script/output hashes and byte comparisons. An intermediate EC replay was superseded after the author added its neutral 2+6 control; only the final frozen output is the published acceptance. Replays, this correction, source reopens, packaging and publication add zero cycles.

No production Wilson Monte Carlo, new Lean kernel replay, external Fable session, physical coarse RG certificate, or all-source continuum mass-gap proof was performed. Those are not hidden prerequisites of the finite results, but they remain separate open requirements for the project goal.

The separate EC review produced a fifth independent checker. The root replayed its packaged portable version as well: all six full-spin reenclosures pass and its output is byte-identical. Only the author-directory lookup was changed during packaging; all mathematical code and reviewed EC proof hashes are unchanged.

## Concurrent ETD16: zero-cycle scoped integration

Before publication, the remote advanced from the starting checkpoint to `1064ef31bcd721be5f645cee3dfb1bc98b969216`. The new ten-return author proof at `5adb9fb25e9f6d3a3fb3bfc8f443e54ca209e328` was read in full and preserved. Three actual separate internal tasks reviewed R1–R5, R6/R9/R10 and R7–R8; their signed scopes are retained in `reviews/REVIEW-ETD16-*.md`. The root independently checked the main four-state ladder, quaternion, Haar-tensor, Bessel, relative-scalar and source-composition formulas. No claim is made to have replayed the author's original ZIP.

The chain/decoder review requires three explanatory corrections: search all 64 classes (six bits); use the inherited null-record fixed-class convention for everywhere lift invariance; and restrict CH3 sources to retained or genuinely line/one-site-factorizing factors, otherwise charge their new mixed interactions. The decoder probability remains conditional on the inherited ETD11 joint-law and reflection geometry input.

R9 is averaged under the exact two-class-sum induced common shape/endpoint law. R10's full-ring free common Haar rotation is not an available variable on a fixed-endpoint R9 interval without a separate boundary/source comparison. Nonuniform signed-triplet matching requires G-tilted exponential moments, not an unweighted mean distance. The root derived the displayed source-priced good-block bound from Holder under that same common law; this is interface composition, not an additional ETD return.

The incoming primary gate `P1-PHYSICAL-COLLECTIVE-TENSOR` is preserved. The twelve new returns in this packet, the other author's ten ETD16 returns, and the review/integration work remain separately counted. See `CONCURRENT-ETD16-INTEGRATION.md`.
