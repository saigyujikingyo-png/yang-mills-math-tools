# Executed checks and evidence scope

2026-12-09. The executable checks support finite identities and diagnostic
normalizations in SK1–SK5. The complete operator convergence of SK6 and actual
weighted estimate of SK7 are analytic proofs, not finite numerical spectral
certificates. SK1's checks remain valid provenance after its late new-count-zero
deduplication.

Run from this directory:

```bash
python checks.py > checks.log 2> checks.stderr
```

Observed environment: Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0.
Seed: 274361. The completed run returned exit code 0, final status PASS,
and an empty stderr file. The same JSON data are saved in checks.json and
printed in checks.log. Runtime is approximately two seconds on this environment;
it is not a benchmark claim.

| Check | Executed size | Evidence class |
| --- | --- | --- |
| Radial two-function source Gram and Dirichlet matrix; positive determinant; exact trace bound | One complete 2×2 rational matrix pair | Exact Fraction identities and inequalities |
| Original rectangular face-edge incidence versus dual Dirichlet matrix | 10 connected rectangles | Integer matrix equality; sine eigenvalues additionally checked in floating arithmetic |
| Gaussian integral eigenfunction normalization | 210 values over 6 oscillator parameters, 7 Hermite degrees and 5 points | Deterministic Gauss–Hermite floating diagnostics |
| Actual normalized SU(2) radial moment bounds | 7 beta values from 1 to 1024 | Continuous numerical quadrature and Bessel diagnostics |
| Actual quaternion commutator potential, gauge conjugation and center invariance | 320 configurations, each with 8 center translates | Floating algebra diagnostics; largest potential-identity error about 1.78×10^(−15) |
| Exact potential's quartic scale | 12 fixed probes at 4 beta values | Floating local-potential diagnostics, not operator-spectrum convergence |
| Global S3 square-completion matrix identity | 392 rational entries over 4 t values and 3 polynomial degrees | Exact Fraction identities |
| Quartic fiber coefficient split | Displayed coefficient identity | Elementary exact coefficient ledger, not numerical gap computation |
| Collective spatial soft mode and massive Gaussian control | 9 square sizes, L from 2 to 2048 | Floating formula diagnostics |
| Actual Bessel resolvent bound | 640 pairs of beta and representation order | Floating Bessel diagnostics, not the all-order proof |
| Product kinetic scalar inequality | 64 rational triples | Exact Fraction inequalities |
| Full compact commutator-potential gradient bound | 500 configurations | Floating diagnostics; largest observed ratio about 16.16 versus the proved upper bound 32 |

The exact radial source result is

\[
G=\operatorname{diag}(1,12/169),\qquad
E=\begin{pmatrix}33&-21/13\\-21/13&756/169\end{pmatrix},
\]

with trace bound 96 and Haar correction (96/95)^6. Its displayed decimal
C*=132.1150039830062 is diagnostic; the proof uses the exact expression with pi.

No new checker was added merely to mirror the SK6 proof. Its substantive risk
is functional-analytic rather than a missing finite matrix identity, and it
received a separate same-model cold read. The finite-h noncompact resolvent
and the actual all-sector Perron normalization are explicit in that proof.
The original checker and its saved outputs were not rerun or modified for SK7.
Its consequential risks are the physical/raw-kernel identification, exact Perron
weighted identity and actual increment moments; those received separate cold
analytic reviews. The orbit-physical reviewer supplied a separate small helper,
described below, which does not replace the analytic proof.

## Separate SK7 review helpers

[REVIEW-SK7-OP.md](REVIEW-SK7-OP.md) records a complete same-team cold read.
[ROOT-REVIEW-SK7.md](ROOT-REVIEW-SK7.md) records a second separate analytic
read of the complete proof and its dependencies. Neither found a blocking
defect at the stated scope, and neither is an external or formal audit.
Its separate [helper](REVIEW-SK7-OP-CHECKS.py), saved
[JSON](REVIEW-SK7-OP-CHECKS.json) and [log](REVIEW-SK7-OP-CHECKS.log)
reported PASS and empty stderr. They comprise 98 exact Fraction checks of
the Perron square/cosh identities, 20 one-link continuous radial quadrature
comparisons, and 1000 constructed continuous SU(2) cap/jump geometry cases.
The two-state exact identities are algebra checks, not Wilson experiments.
The continuous checks sample no interacting Perron or Gibbs measure.

The helper also evaluates the proved constants: c is approximately
0.0024036643 and the sufficient beta threshold is approximately
4.96335×10^14. These are floating diagnostics of exact expressions, not
interval certificates or a useful moderate-beta estimate. It records the
logarithm of the tiny bound to avoid interpreting floating underflow as an
exact zero. All review-helper work has zero research-event credit.

## What these checks do not establish

The checker does not independently recompute the incoming finite-beta theta
spectrum, simulate the full compact commutator transfer, evaluate the target
four-dimensional lattice spectrum, perform Gibbs sampling, prove an interval
spectral bound, run Lean, certify a rate for the cold limit, or interchange
spatial and coupling limits. The primary analytic proofs carry those precise
claims that are established, with the remaining gates stated as open.

## Execution and retrieval failures

Documentation patches that failed their context matches changed no file and
were then reapplied with the correct context. The frozen executable's completed
status is stated above. Some source pages failed to reopen or were inaccessible; the exact
replacement and retained scope are recorded in SOURCES.md. These operations
are evidence records and have zero ETD event count.
