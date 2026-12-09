# Signed replica transport: physical spectrum admission and source variance

2026-12-09. Derivation commit fec2cdf76673dd65e90b7c738928c70026acb23c;
final incoming integration commit da43e85e6c456b289f5b06a260bd3ed579876578.
All five analytic returns are **PROVED-DRAFT**, internally checked at the
scopes below. The target
**P1-ACTUAL-TRANSPORTED-POSTERIOR-SOURCE-GRAM** and the physical mass gap
remain **OPEN**.

**Final strict count: 3 new events from 5 executed processes; shortfall 2
against this stream's five-event aim.** EX1 and EX2 duplicate incoming
ETD38 R1 and R3 and have zero event credit. Their derivations and checks
are preserved. EX3–EX5 remain the retained increments; no replacement
events were generated to fill the quota. The
[final late-intake audit](LATE-INTAKE-ETD38.md) supersedes the earlier
five-candidate count.

## Shared physical matching result, retained at zero event credit

There is now an exact signed channel whose norm is the **entire first
nonvacuum physical Wilson spectral ratio**, including centered neutral
excitations. Its sign is the association of two complete physical
replicas; it is honestly different from the magnetic category of ETD27.
For the actual positive compact finite-lattice physical transfer A,
Perron pair (λ0,Ω), and fixed physical propagation length N,

\[
\pi=\Omega^2\,dU,\qquad
P_N=\lambda_0^{-N}\Omega^{-1}A^N\Omega,\qquad
T_N=(P_N\otimes P_N)\Pi_{\rm antisym},
\]
\[
\boxed{\ \|T_N\|=(\lambda_1/\lambda_0)^N,\qquad
J_2f=(f(x_1)-f(x_2))/\sqrt2,\qquad
T_NJ_2=J_2P_N.\ }
\]

The common positive law is the **permanent** of the two fully integrated
slab kernels, with its factor 1/2 and the actual product probability
π⊗π. The mark is their determinant divided by their permanent. Its
Perron factors cancel only in the mark, not in the outer source law.
The admitted source Gram is Cov_π(f_a,f_b), not a raw Haar Gram.

This removes a physical representation/matching debt. It does not bound
that norm at positive physical time uniformly in the cutoff.

## Five recorded returns and their final credits

| Event | Final credit | Recorded obstruction | Return |
|---|---:|---|---|
| [EX1](EX1-EXTERIOR-SQUARE-PHYSICAL-MATCH.md) | 0 | Existing signed channels may omit the centered neutral spectrum | Exact exterior-square physical norm and source theorem; overlaps ETD38 R1 |
| [EX2](EX2-GAPPED-POSTERIOR-SATURATION.md) | 0 | A physically matched posterior might still fail unsigned occupation | Gapped actual matching saturation; main result overlaps ETD38 R3, added controls receive no separate event |
| [EX3](EX3-BLOCKED-CP-SOURCE-VARIANCE.md) | 1 | Squaring edge transport loses complete-bridge and source interference | Exact CP coarsening defect and positive source-variance completion; the Gaussian gap resides in the latter when amplitude loss disappears |
| [EX4](EX4-STANDARD-REPLICA-PHYSICAL-ADMISSION.md) | 1 | Three or more alternating replicas can discard the first mode | Actual standard-representation matrix posterior with exact full physical norm for every r≥2 and an isometric admitted source map |
| [EX5](EX5-ACTUAL-PERMUTATION-DIRECTIONAL-LOSS.md) | 1 | Free matrix ensembles and scalar traces need not represent actual three-slab loss | Necessary six-weight assignment identity, exact directional singular values, support-rank theorem and a trace obstruction realized by genuine positive PSD kernels |

The [event ledger](EVENT-LEDGER.json) retains all five execution histories
and withdraws duplicate credit for EX1/EX2. Numerical checks, adapters,
internal reviews, inherited mechanisms and the present deduplication all
add zero. The parent round owns the final combined count.

## The quantitative target after admission

For the physically admitted scalar or matrix kernel B=D R, let
R_m=B^m/D^m use the **complete** actual powers and

\[
\mathcal C_m(X)(y)=\int D^m(y,z)R_m(y,z)X(z)R_m(y,z)^*\,d\pi(z).
\]

For an admitted source family the exact propagated Gram is

\[
\langle B^mf_a,B^mf_b\rangle
=G_{ab}-L_{ab}-E_{ab},
\]
\[
L_{ab}=\int f_a^*[I-\mathcal C_m(I)]f_b\,d\pi,\qquad E\succeq0,
\]

where E is the full conditional endpoint **source** variance in EX3,
not a count of ambiguous replica assignments. The low-energy source
concentration and physical-time mask adapter in
[L3](../source_occupation/L3-JOINT-COLOR-OCCUPATION.md)
can be used only under its exact spectral and true-law hypotheses. That
adapter is cross-stream reuse with zero additional event count.
The [late-intake note](LATE-INTAKE.md) also gives the zero-count source
envelope needed to apply incoming SP3 to the new complete replica channel.

The unproved task is a quantitative lower bound on L+E (or an equivalent
true transported signed Gram), with complete source coverage, fixed
positive physical time Na→τ, and uniform refinement/volume prices.
Neither a worst-row posterior, a scalar matrix trace nor a generic
interchange-process gap is a replacement for it.

## What was actually checked

Run from the repository root:

    python research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/signed_transport/check_signed_transport.py

The observed successful run exited 0 in about 2.11 seconds, with
[full results](CHECKS.json), [stdout](checks.log), and empty
[final stderr](checks.stderr.log). It contains:

- Six exact rational exterior/source cases; spectral values are separately
  labeled floating diagnostics.
- An exact three-replica invariant projection, physical semigroup,
  covariance source Gram and third-exterior countercontrol.
- Eight exact conditional bridge rows, a full source-variance identity,
  and a noncommuting unitary control with zero one-step CP loss but
  positive blocked loss.
- All 63 nonempty S3 support subsets for the rank theorem, 48 positive
  assignment matrices for the constraint/variance/graph identities, and
  four genuine positive PSD transfer trace controls. The numerical
  singular-value formula discrepancy was at most 3.34×10^-16.
- Four deterministic 60-digit Gaussian quadratures, four exact binary
  association affinities, and six continuous SU(2) Haar controls.

The [check record](CHECK-RECORD.md) preserves the initial adversarial test
failure and its repair: a single SO(3) triangle retains a holonomy axis;
the verified positive directional control uses two independent loop
directions. This is a zero-count test correction, not a new research
event. [Primary sources](SOURCES.md) and the
[scoped IC2 internal review](REVIEW-IC2.md) retain their precise scopes.

No external independent model/human review, Lean run, interval physical
spectrum or interacting Wilson Gibbs simulation was performed. The
continuous controls test formulas; they do not establish typical Wilson
occupation, spatial extension or the continuum mass gap.
