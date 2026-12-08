# Verification and limits

Project date: 2026-12-08. Baseline: `afbccabc773be13c5164844eda5b67dc888bc015`.

The complete reusable check is `checks.py`. Run it from this directory
with the environment's Python containing NumPy and SciPy:

```sh
python checks.py > checks.log 2> checks.stderr
```

The script writes `CHECKS.json`. The recorded final run exited successfully,
made **22,636 assertions**, and reported `passed: true`. Standard error was
empty. `checks.log` and `CHECKS.json` contain the same final JSON output.

| Scope | Actually executed |
|---|---|
| Rational signed powers | 48 positive colored joint laws; 288 power/source cases using exact `Fraction` arithmetic |
| Full-character formula diagnostics | 567 Bessel order comparisons, full-tail formula and orthogonality quadratures, six continuous likelihood moment quadratures |
| Original Wilson incidence | 12,288 original four-dimensional faces; three private-corridor lengths; real private rectangle face counts |
| Full continuous original action | 36 random continuous quaternion configurations, exact original face action compared to the derived private action; largest discrepancy `1.78e-14` |
| Gauge/staple geometry | 600 continuous Gram and simultaneous gauge controls; largest gauge discrepancy `1.34e-15` |
| Independent Haar integration | 12 one-dimensional spherical quadratures of the exact exponential moment; largest discrepancy `8.89e-16` |
| Interacting remainder bounds | 2,160 non-collinear field cases and 180 radial controls; exact rational three-versus-three cancellation |

Rational checks support algebraic identities and inequalities on their finite
test set. Floating quadrature supports the analytic formulas; it does not
replace the proofs or certify interval enclosures. Character tails are paid
analytically in CP2; the numerical spin truncation is never used as a proof
of their omission. Random quaternion configurations are not Wilson Gibbs
samples. No interacting Gibbs chain, Lean check or independent external-model
verification was run.

Scoped same-model mathematical reviews and the root-requested clarification
are recorded in `RECEIVED-REVIEWS.md`. They are not separate research cycles.
The reviewers' scope is stated there; no approval is generalized to unreviewed
theorems or to the remaining physical gap.

`SHA256SUMS` hashes this directory's proof, provenance, source code, numerical
output and review files, excluding the hash manifest itself.
