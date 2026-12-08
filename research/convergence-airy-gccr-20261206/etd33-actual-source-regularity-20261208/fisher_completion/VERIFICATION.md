# ETD33-FC execution and evidence scope

The final script version was actually executed successfully on 2026-12-08.
The precise UTC run time and Python/NumPy/SciPy versions are in `checks.json`.

Command, from the repository root:

```bash
python research/convergence-airy-gccr-20261206/etd33-actual-source-regularity-20261208/fisher_completion/checks.py > research/convergence-airy-gccr-20261206/etd33-actual-source-regularity-20261208/fisher_completion/checks.log 2>&1
```

Exit code: **0**. The actual stdout is retained in `checks.log`; numerical
and exact values are retained in `checks.json`.

## Exact finite arithmetic

* A four-state positive sign lift of each of two compatible channels:
  80 exact positivity, row-sum, stationary-marginal and detailed-balance
  checks, plus the exact tail, reserve and 2-by-2 PSD composition forms.
  The resulting complete odd-channel norm is certified below **9/40**.
* The positive continuous circle one-sided countermodel has exact compressed
  source matrix zero, output tail zero and full odd norm **2/5**. Its
  retained-mode matrix identities are rational.
* **36** rational principal-angle configurations attain FC5's concentration
  constant exactly; this tests the threshold/constant algebra rather than
  only random cases well away from equality.
* **320** rational Gaussian/Hermite comparisons check the analytic Fisher
  tail bound across five squared correlations and 64 mode numbers.

These finite checks do not independently formalize the infinite-dimensional
proofs. They are exact within the explicitly defined finite certificates.

## Continuous and finite floating diagnostics

* Three nonuniform continuous U(1) pair laws, each with 128-point quadrature
  per angle. The checker keeps both actual marginals and validates the
  conditional score, half-density score, two reverse budgets, bounded-source
  energy and nine Haar-cutoff tail comparisons.
* Six rare-mode U(1) channels, using 8192 angular quadrature nodes. At the
  largest displayed n=65, the mean Fisher diagnostic is approximately
  **0.984498855**, the odd eigenvalue is approximately **0.984498855**,
  and normalized output Dirichlet energy is approximately **4095.03053**.
  The analytical construction, rather than those decimal values, proves
  bounded mean Fisher and the limiting obstruction.
* Four smooth SU(2) rare-component diagnostics with 96 radial Gauss nodes
  and 2560 phase nodes. The retained low phase moments vanish to floating
  precision; the full polynomial annihilation and finite derivative budget
  are proved analytically in the report.
* **72** two-endpoint matrix completion diagnostics. Every displayed bound
  is strictly below one; the check does not merely pass via the trivial
  contraction cap. The smallest diagnostic squared-norm slack is about
  0.00025000069.
* **1440** general projection-concentration diagnostics, in addition to
  the exact sharp two-dimensional cases.

These are deterministic numerical diagnostics, not interval certificates,
physical Wilson samples, or an independent external model review. No Lean
kernel or full Wilson Gibbs sampler was executed.

## Recorded repairs and internal audit

The attempted replacement of a reverse two-leg Fisher budget by a fixed-Y
one-leg Ward estimate was rejected before report completion. The report
retains the valid mean O(beta) versus uniform elementary O(beta²) distinction.

The first generic random matrix test often hit the trivial upper cap one.
It was replaced by coupled low-core/high-tail matrices for which all 72
completion bounds are nontrivial. This repair improves the check's relevance;
it adds no ETD count.

The coordinator's separate cycle-stability draft was checked for its r,
r² and four-cycle normalizers. A fixed-row projective-diameter argument is
needed for its stated TV constant; a direct normalized pointwise ratio
has an extra marginal factor. This same-team algebra audit is not an
external independent review and is not a sixth event.

The root R1–R4 proofs were then read through the source ground-state
identity, posterior Fisher decomposition, positive square-root spectral
projection, paid-source TV normalization and auxiliary heat identity.
The coefficients, cutoff multiplicities, actual class scalar and source
guards were checked. No additional mathematical correction was needed.

The parallel HM3–HM4 report was read through its true-marginal sub-Markov
approximation and exact separator-message Gram norm. Modulus domination
gives the asserted 1-kappa error, and partial-isometry polar decomposition
gives the finite Gram norm formula including null directions. Cross-cut
sources, sign separation and arbitrary common exterior reintegration are
explicit obligations in that report. This confirms the stated interface
with FC4/FC5; it does not estimate its actual Wilson Gram entries. This
same-team review also adds zero events.
