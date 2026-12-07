# Three linked returns for the positive six-face heat junction

**Frozen base:** `7de8affd7c2d737a21c5365babd26f9e0e21b5d0`.  
**Date:** 2026-12-07.  
**New ETD cycles:** exactly **3**, HJ1 → HJ2 → HJ3.  
**Primary physical gate:** `P1-POSITIVE-HEAT-NETWORK` remains **OPEN**.

This child packet preserves the actual six plaquettes sharing one integrated SU(2) link. It neither replaces them by three independent pair convolutions nor erases the unnormalized center-mark scalar.

## Returned mathematics

| Cycle | New return | Scope |
|---|---|---|
| HJ1 | Full six-terminal Haar projector/source matrix and dimension-five fundamental invariant space; nonzero connected six-endpoint response | Exact conditional kernel and an explicitly auxiliary normalized endpoint calibration |
| HJ2 | \(K_{6,k}/K_{6,0}\sim C_k t^{-1}e^{-\pi^2k(6-k)/(12t)}\), unequal clock-shape extension, whole-spin finite enclosures | Admissible fixed coherent boundaries; not their probability under Wilson |
| HJ3 | Signed Gram defect \(\delta_w^2=2\sum w_i-2\|\sum w_i\sigma_i v_iv_i^T\|_*\); source-priced relative scalar sandwich and actual common-law composition | All six centers/marks retained; favorable occupation, source price, and multi-link sewing remain to be proved |

The source-free favorable HJ3 geometry exists even at full quaternion rank: the plus centers can span three dimensions and the minus centers the orthogonal fourth. Its exact isometry removes the six-factor heat mismatch, but an internal source must still transform. The coherent HJ2 configuration is an explicit unfavorable boundary. Neither is substituted for an actual Wilson occupation theorem.

## Exact and diagnostic evidence

Run:

```bash
python heat_junction_checks.py
python review_cl12.py
```

The main checker fixes `OPENBLAS_NUM_THREADS=1`. Four rational clock parameters \(q=1/2,3/4,7/8,15/16\), with \(t=-2\log q\), give **12 positive full-infinite-character ratio intervals** for \(k=1,2,3\). The integration is integer/rational polynomial arithmetic; a uniform analytic character-tail bound is added before division. It also exactly checks fundamental fusion/cumulants, a full-rank rational Gram match and its non-invariant source guard. One hundred random Procrustes checks and comparisons with leading asymptotics are labeled **NUMERICAL-DIAGNOSTIC**.

At \(q=15/16\), \(t\approx0.129077\), the displayed ratios are approximately
\(2.2005293\times10^{-12}\), \(6.1727755\times10^{-20}\), and \(1.6903282\times10^{-22}\). Rigorous outward-rounded decimal enclosures, rather than these rounded displays, are in `HEAT-JUNCTION-CHECKS.json`.

The main result file SHA-256 is
`b9c5427b07632e5bc25295609e820d45e4cbaa034948e76141b17727eaca64b2`.

## Reviews and count discipline

The other child `/root/heat_holonomy_round` cold-reviewed the HJ proofs. Its two accepted scope clarifications are now included: continuous internal sources in HJ2 give only a relative `1+o(1)` unless more regularity is assumed, and the HJ1 auxiliary cumulant is not a bare log-kernel coefficient. HJ3 also records a positive-time smoothing argument for Hamilton's initial-data hypothesis. This is internal independent-task review, not Fable or Lean verification.

This child separately reviewed the parent's CL1 and CL2 and returned `CL12-INDEPENDENT-REVIEW.md`. Their posterior-tail logic, Poisson endpoint signs, Delta/2 normalization, and fixed component-size refinement exponents pass within their stated ETD11/ETD17 hypotheses. Independent endpoint diagnostics and exact rational exponent checks are in the companion JSON. Both reviews and both checker replays count **zero** additional cycles.

## Delivery selection

`DELIVERY-MANIFEST.json` lists only the intended original deliverables with hashes. The downloaded Procrustes paper, page images, empty PDF extraction, and OCR files are temporary primary-reading intermediates and are explicitly excluded from publication. Keep the original public source links and the actual read-scope record in `SOURCE-LEDGER.md`.

All work here is additive scratch material prepared for root integration. This child has not edited or committed to the shared repository. No physical mass gap, actual-Wilson favorable-boundary probability, production Monte Carlo, external Fable run, or new Lean replay is claimed.
