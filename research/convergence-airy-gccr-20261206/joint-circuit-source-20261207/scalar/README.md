# SB1–SB3 — Original scalar, bounded bridge and source-priced circuit moments

Date: 2026-12-07. Starting live base: `381d76408692ff6cf1a804bfe19ef8db49d34b57`.
Three new linked ETD returns; replay and separate-task review count zero.

1. **SB1:** exact finite-step work identity and an actual six-face Wilson conditional showing that a zero free-energy move can have exponentially large untransported second moment. A valid center change of variables removes it in this contractible control.
2. **SB2:** exact two-sided bounded bridge retaining the unknown scalar and the source pullback. A one-face Haar bracket is certified with all Bessel tails; a positive gauge-invariant source prevents silently using source-free center invariance.
3. **SB3:** higher winding moments under the actual common slab, including repeated circuit edges; actual MT1 path propagation; an explicit source-moment price. The source-weighted original Wilson identification additionally needs slice-projector compatibility. A rational two-state counterexample prevents replacing this by global neutrality.

Run `OPENBLAS_NUM_THREADS=1 python sb_checks.py > SB-CHECKS.json`.
The program uses only the Python standard library. Rational comparisons, positive series with geometric tail enclosures, and finite sums are acceptance evidence; displayed decimals do not replace them. The 64^4 calibration is an analytic bound, not an ensemble simulation.

The separate internal review in `../reviews/REVIEW-SB.md` checks these scopes and caused the projector/source repair. It is not external Fable review or Lean verification. All fixed-physical RG, all-source spectral and continuum gates remain **OPEN**.
