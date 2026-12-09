# LC1 checks, failures, and remaining numerical costs

2026-12-09. Final source hashes and output hashes are in `MANIFEST.json`. Both Python outputs include the SHA256 of the script that generated them.

## Commands

From the repository workspace root:

```bash
OPENBLAS_NUM_THREADS=1 python etd43-work-20261209/long_block_compression/check_long_block.py
OPENBLAS_NUM_THREADS=1 python etd43-work-20261209/long_block_compression/check_memory_control.py
```

For a parent replay in a separate directory, copy each script there and execute it by its copied path. Both scripts write JSON beside themselves. Compare their JSON byte-for-byte with the frozen JSON here; the versions and source hashes are included, but no wall-clock timestamp is embedded. The log files record final stdout. No network is used by either program.

## Exact finite rational checks

`check_long_block.py` passed 7 rational operator cases, including dense noncommuting blocks, a complex-phase case, and path matrices with return depths 1 through 4. It checks 52 exact matrix identities and 14 exact norm inequalities. Those include full endpoint moments through \(2m+1\), high-block moments, a raw Gram-pencil reconstruction, and subsequent powers bounded by the complex-contour estimate. The first unmatched moment is explicitly nonzero in the selected controls, preventing an off-by-one overclaim.

A separate rational positive-contraction example has

\[
 PT^3P-(PTP)^3=
 \begin{pmatrix}1/80&1/100\\1/100&3/400\end{pmatrix},
 \qquad\det=-1/160000.
\]

Thus the Loewner extension from a real resolvent to arbitrary powers is false. LC1 uses a norm estimate instead. This is an exact finite regression, not a Wilson counterexample.

`check_memory_control.py` passed 36 rational finite Jacobi parameter/depth cases. It checks the original Perron eigenvalue exactly, the positive Schur complement, the high-block budget, the stationary endpoint weight, the lower missing-root bound, and the moment order. Its 9 long-time and 3 two-sector values are floating illustrations of the proved obstruction; their status is separate from the rational algebra.

## Actual continuous SU(2) diagnostic and representation tail

The four-link single-face physical basis is the full class-character basis \(\chi_n\), with probability Haar measure. Put \(c_n=I_{n+1}(\beta)/I_1(\beta)\), \(k_n=c_n^4\), and retain the actual magnetic multiplier \(M^2=\exp[\beta(W-1)]\). Character fusion gives the **continuous Haar** matrix formula

\[
 G_{n\ell}=c_n^2c_\ell^2\,e^{-\beta}\frac{2I_1(\beta)}\beta
 \sum_{j=|n-\ell|,\,\mathrm{step}\,2}^{n+\ell}(j+1)c_j.
\]

No finite subgroup, discrete quadrature replacement, frozen staple, or independently sampled band is used. The implementation evaluates this formula with scaled floating Bessel functions. A core through \(R=\lceil9\sqrt\beta+24\rceil\) is compared with \(R+8\). The exact analytic omitted electric norm bound is \(\tau_R=c_{R+1}^4\), since \(M^2\le1\); in the Gram space \(Q_RGQ_R\preceq\tau_RQ_R\) follows from \(G\preceq K\).

Since \(\|G\|\le1\),

\[
 \|G-P_RGP_R\|\le\sqrt{\tau_R}+\tau_R.
\]

If \(\lambda_R\) is the core Perron root, a sufficient normalized full-operator error is \(2(\sqrt{\tau_R}+\tau_R)/\lambda_R\), and a sufficient power error is \(N\) times this number. This conservative tail and the core-refinement change are reported in every JSON case. These are formula evaluations in floating arithmetic, not interval enclosures.

The 24 cases use \(\beta=4,16,64\), retained maximum label \(J=0\) or \(\lceil\sqrt\beta\rceil\), and return depth \(m=1,2,3,4\). Each evaluates 5 temporal powers, including \(N=10^6\). At thermal \(J\), the measured norm errors for depth 4 are approximately:

| \(\beta\) | \(J\) | Actual-core second eigenvalue ratio | \(\|PT^{10^6}P-PS_4^{10^6}P\|\) | Plain \((PTP)^{10^6}\) error |
|---:|---:|---:|---:|---:|
| 4 | 2 | 0.0391168691 | \(1.11\times10^{-10}\) | 0.999843 |
| 16 | 4 | 0.0311883988 | \(2.20\times10^{-10}\) | 0.989294 |
| 64 | 8 | 0.0298407828 | \(5.30\times10^{-10}\) | 0.955391 |

The long-time residuals have reached the floating eigenvalue/Gram roundoff floor. Some exact-theorem bounds evaluated with the floating inputs are below that floor; these runs do **not** verify those tiny margins. JSON preserves SVD thresholds, retained/discarded singular values, positivity/contraction clipping, and the actual errors. A clipped floating eigenvalue is not a verified original Perron root. The exact rational tests and analytic proof carry the moment/contour assertions; the continuous-group computation is a scoped diagnostic of the mechanism.

This graph is not a spatial three-torus and does not realize the target four-dimensional dynamics. Its thermal and zero-charge tests do not replace all-source spectrum certification on the original lattice.

## Actual failures and repairs during execution

An exploratory dense 7-dimensional rational/complex test version was interrupted with exit 130 after excessive symbolic computation before producing a result. No mathematical failure or pass is inferred from it. A smaller dense test version completed, and the final script was then simplified to use 5-dimensional real and 4-dimensional complex dense controls plus independent exact path controls for higher return depths. This is a runtime repair, with zero event credit. The final source revision and final JSON match by SHA256.

The principal mathematical failed strategy is preserved in `LC1-CONTROL-FIXED-MEMORY-FAILURE.md`: fixed return depth loses the true normalized long block even for a uniformly gapped positive model. A two-sector control shows that renormalizing the approximate operator internally can also hide its wrong physical-time spectrum. The repair is the paid logarithmic return depth, with original normalization and Gram precision retained.

## Status boundaries

- Analytic statements: **PROVED-DRAFT**, with root same-team checks of the main contour and endpoint proof.
- Rational identities and inequalities: exact finite algebraic checks on their stated matrices.
- Continuous SU(2) and displayed Jacobi long-time values: **NUMERICAL-DIAGNOSTIC**.
- No external independent audit, Lean, interval target spectrum, full Wilson Gibbs simulation, or new massless-Maxwell/Gaussian run in this child branch.
- Actual short-block integration, Gram conditioning, full physical source contraction, spatial extension, continuum construction, and physical mass gap: **OPEN**.
