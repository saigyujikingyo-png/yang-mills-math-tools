# OP verification record and limits

2026-12-09. The complete executable is `checks.py`. Its initial OP1–OP5
run and the subsequent OP6 extension both exited zero. The final replay
log and machine-readable results are `RUN.log` and `CHECKS.json`.

| Check | Executed scope | Result |
|---|---|---|
| Exact polynomial identities | 484 Hermite orthogonality/norm equalities and 101 central-binomial inequalities, all `Fraction` | Pass |
| Exact centered neutral identities | 50 exact centered norm formulas and 50 auxiliary moment inequalities | Pass |
| Conditional Bingham simulator | 8 spectra, 160000 proposals each, independent one-dimensional Hopf normalizers and moments | Pass; 1.28 million auxiliary root proposals, not full Wilson samples |
| Source-preserving root exchange | 1800 continuous SU(2) quaternion inputs | Maximum identity error below 1e-15 |
| Original4D coherent geometry | 16 complete fields, both classes, 61440 original-face evaluations; physical spatial loop retained | Maximum action error below 2.3e-13 |
| Continuous root integrals | 72 independently integrated scaled class-root cases | Maximum absolute error below 3.4e-16 |
| Uncentered complete source Gram | 30 generalized eigenproblems and 30 fixed-parity subproblems, doubled angular quadrature | Maximum relative refinement change below 2.8e-13; same-parity agreement below 8.5e-16 |
| Explicit OP3 inequalities | 24 admissible finite (t,L) parameter choices | All contain the computed eigenvalue |
| Quadratic original-face neighborhood | 36 fields, both classes and four exact global conjugations; 24 affected faces per field | Score remainder obeys B2; first derivative averages below 6.0e-19 |
| Integrated source neighborhood | Both class source Grams, 4096 group-symmetrized continuous nodes and all degree<=3 interference | All relative eigenvalues lie inside the stated Loewner bounds |
| True class spatial moments | 40 continuous moment quadratures against exact Bessel formulas | Maximum second-moment discrepancy below 9.4e-15 |
| Exactly centered neutral Gram | 36 complete constrained eigenproblems and doubled Gaussian-coordinate quadratures | Maximum relative refinement change below 2.5e-14 |
| Centering and independent coordinates | Exact t-dependent constraint; 18 comparisons to original angular quadrature | Normalized centering residual below 9.4e-16; relative quadrature discrepancy below 6.1e-13 |
| Explicit OP6 inequalities | 15 admissible finite (t,L) parameter choices | All contain the computed centered eigenvalue |

There are **685 exact Fraction checks** in the two polynomial sections.
The finite conjugation-average identity is additionally checked directly.
The other computations are floating numerical diagnostics. No floating
result is relabeled as an exact certificate because its residual is small.

At `t=8192`, OP2's complete degree8 reserve is approximately
`1.3958207258e-33`, whose ratio to the asymptotic prediction is about
`1.02509`. This demonstrates why an ordinary average or a scalar overlap
does not describe the whole source span in this engineered conditional.
It is not the probability of such an exterior in the actual model.

The Gaussian-coordinate OP6 quadrature is a diagnostic for large t;
analytic tails are paid in the written OP3/OP6 proof. It is not an interval
integration certificate. The original-angle comparisons use a different
coordinate and quadrature in the overlapping regime.

## Explicitly unverified

No independent external model or human audit, Lean kernel, target-lattice
interval physical spectrum, typical Wilson exterior occupation, full
interacting Wilson Gibbs sampling, physical Perron/source admission or
continuum limit was executed or proved by this stream. Root and sibling
review artifacts, if added, have their own scope and add no ETD cycles.
