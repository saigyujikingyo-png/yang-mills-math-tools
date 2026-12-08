# Root replay and evidence scope

All four final research programs were freshly replayed from this packet by
the root coordinator. Every process exited 0, every stderr was empty, and
each script's SHA256 was unchanged during execution. Exact commands,
working directories, runtime versions, output hashes and durations are in
`REPLAY.json`; complete stdout/stderr files are in `replay_logs/`.

| Stream | Meaningful checks | Scope |
|---|---|---|
| PG | 79,872 original four-dimensional faces; 40 exact rational full-action/cap checks; 21,951 rational 4/6/8-cycle states; 12 positive joint-law reweightings with recomputed marginals; six continuous convolution integrals | 6,750 exact checks and 46 floating diagnostics; convolution max discrepancy 2.22e-15. Actual engineered conditionals, not typical Wilson samples. |
| SP | 27 exact rational Cauchy-matrix inverses; 224 high-precision angular Gram cases through degree six; nine fundamental Gram scales; six exact-moment correlated domino matrices; eight internal-source response instances; 9,216 original plaquette traces under full tree gauge on three tori | 90 decimal working precision for radial Gram diagnostics; ordinary floating gauge identities. No interval enclosure or ensemble sampling. |
| BT | 10,752 original faces and 112 legal dominoes; 96 eleven-face continuous reductions; six full 6D Jacobian/inverse/covariance tests; 50 nonlinear messages and 6,400 remainder inequalities; nine information/optimal-affinity quadratures; 32 correlated-outer finite laws | Max original action discrepancy 4.00e-15; numerical log-Jacobian error 1.03e-8; quadrature node-refinement discrepancy 3.39e-14. The asymptotic theorem is analytical, not inferred from these values. |
| SA | 14,352 original faces; 24 full Wilson action decompositions; 6,000 continuous score and 4,000 Bessel cases; 12 Haar integrals; all 64 twist-label pivot checks; 360 six-edge source/gauge/center checks; 400 positive source fibers; 6 times 8,192 exact rational center states; 65,536 exact coordinate-torus surface sets | Four-dimensional incidence and actual conditional formulas are distinguished from finite center-algebra controls. The 2D torus enumeration tests the homology mechanism, not the full 4D continuum theory. |

After replay, the three supplied stream checksum manifests were independently
verified with no failures. The root `SHA256SUMS` additionally covers the
finished complete packet. Re-running `run_checks.py` updates `REPLAY.json`
durations and therefore requires intentionally regenerating that top-level
manifest for the new replay record; it does not change mathematical claims.

No test case, finite state, retrieval, internal review or publication step is
added to the twenty research cycles. There was no Lean kernel run, external
independent model review, interacting Wilson Gibbs chain, or certified
physical-scale heat-trace evaluation. Passing finite diagnostics does not
prove a continuum mass gap or typical signed occupation.
