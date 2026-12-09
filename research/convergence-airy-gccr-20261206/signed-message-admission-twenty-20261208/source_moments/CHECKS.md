# SM check record

The author execution of checks.py exited 0, produced PASS, and had empty
checks.stderr. The frozen root replay is separately recorded in the
packet REPLAY.json. Counts below describe cases, not new ETD events.

| Check | Observed result | Scope |
|---|---|---|
| Cauchy inverse identities | 14 exact rational inverses for degrees 1–4 | SymPy rational arithmetic, not a formal kernel |
| Full rescaled angular Gram | 24 field/degree cases through h=10000 | Deterministic continuous quadrature and floating eigenvalues |
| Interfering complex sources | 144 cases | All coefficients retained, not only monomials |
| Private joint sources | 32 cases | Continuous product conditionals, not global independence |
| Class-mixture moments | 10 evaluations, 70 decimal working digits | Degrees 1–2, beta 8–10000; ordinary high precision, not intervals |
| Fixed-prior Wilson embedding | 6144 original faces, 72 full action checks | All target likelihood scalars retained; max absolute action error 1.27e-10 |
| Complete non-Abelian loop frames | 48 frames, 3840 remainder comparisons | Global quaternion comparisons; no positive bound violation |
| Original loop geometry | 11520 face inspections, 48 complete actions | Two genuine periodic 4D geometries; max action error 1.34e-15 |
| Correlated domino normalizers | 4 complete continuous integral comparisons | One variable integrated analytically, remaining S3 quadrature |
| Domino remainder | 400 comparisons | Deterministic geometry diagnostics |

The explicit SM1 L4 constants for degrees 1–4 are approximately
2.19e7, 2.39e13, 1.77e20, 5.99e27. They establish finite uniformity but
are intentionally not advertised as useful fitted constants. The proof
does not infer an all-degree or all-volume bound from these cases.

The class-mixture example has exactly equal bare target priors; its
posterior changes through the frozen original action. Its target
plaquette is temporal in the chosen physical time-2 contract, so the
example is not an admitted initial-slice source counterexample.

None of these checks uses full interacting Wilson Gibbs samples. There
was no Lean invocation, interval enclosure or independent external model.
The source-free occupancy probability is an analytic implication of the
stated inherited mean-energy theorem, not an empirical estimate.
