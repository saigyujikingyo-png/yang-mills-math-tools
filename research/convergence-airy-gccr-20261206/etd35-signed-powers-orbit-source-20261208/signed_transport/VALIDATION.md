# Execution and validation scope

Executed from `/workspace/scratch/3e5a7983e702`:

```bash
python etd34-work/signed_transport/checks.py > etd34-work/signed_transport/RUN.log 2>&1
```

Both the initial execution and the metadata-clarification rerun exited zero.
The final complete stdout is `RUN.log`; the script writes the same JSON to
`CHECKS.json`. Fixed seed: 2026120834. NumPy 2.3.5, SciPy 1.17.0.

| Scope | Executed evidence | Maximum reported discrepancy |
|---|---:|---:|
| QT2 flat-toron quaternion formula/bound | 5,000 continuous inputs | 2.11e-15 |
| Full 4D flat-toron action | 16 fields | 5.26e-13 |
| Continuous Haar-axis Dawson integral | 12 quadratures | 4.44e-15 |
| Complete seam plaquette incidence | 3,840 faces on two geometries | No incidence failure |
| Actual 100-coordinate orbit tensors | 4 tensors, 480 fresh full-action comparisons | 3.20e-14 |
| Conditional spectral optima | 36 matrix pairs, 720 orthogonal competitors | No optimality violation |
| Independent Hopf/Bingham normalizers | 10 quadratures | 1.34e-15 in log normalizer |
| Aligned move in full original action | 32 moves, inverse and auxiliary gauge checks | 4.62e-14 in action difference |
| Accepted-flux matrix identities | 48 rational models, 1,296 matrix-entry equalities | Exact Fractions |
| Accepted-flux Rayleigh inequality | 768 rational coefficient checks | Exact Fractions |
| Paid Loewner source criterion | 24 finite numerical models | No violation |
| Perfect-acceptance SU2 conditional | 240 original 4D action comparisons | 3.27e-13 |
| Continuous SU2 conditional moments | 8 independent quadratures | 4.45e-16 |
| U1 conditional control | 62 original 4D action comparisons | 2.38e-13 |

The geometry enumeration is finite combinatorial evidence. The rational
section is an exact finite certificate for the displayed universal accepted-
flux identities. Quaternion, matrix, and quadrature sections are ordinary
floating diagnostics. They do not certify infinite-dimensional inequalities
or quadrature error by intervals; those statements rest on their displayed
analytical proofs. All random continuous values are identity-testing inputs,
not interacting Wilson Gibbs samples. No typical-exterior occupation rate,
external-model review, Lean execution, or physical continuum contraction was
run or inferred.

The root's analytical review is in `ROOT-REVIEW.md`. This stream's independent
task reconstruction of root TG1/TG2 and sibling PS4 is in
`REVIEW-TG1-TG2-PS4.md`. These are same-model team reviews with explicit scopes,
not outside independent peer review. They add zero ETD events.

`SHA256SUMS` covers all final files in this directory except itself. The
parent may re-key provisional ETD34 headings to ETD35 during assembly and
must regenerate the package-level hashes after that integration.
