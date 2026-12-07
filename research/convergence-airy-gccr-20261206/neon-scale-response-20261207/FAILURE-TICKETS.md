# Failure tickets — scope the failed inference, retain the valid problem

The incoming broad label `ETD-P1AB-SCALE-MISMATCH` is not accepted as a proved universal UV/IR nonoverlap theorem. The concrete failures below are narrower and independently checkable. Physical P1 remains OPEN.

```yaml
gate_id: ETD-20261207-SCALE-ZERO
base_commit: f9e888ab0687965b25f1b01fd4976a2c72aab90d
claim: Regular toron dimension counting alone yields a finite nonzero g^3 relative-prefactor coefficient.
law_scale_sector: Exact one-vertex four-loop SU2 Wilson micro-model; periodic versus single 23 twist.
dependencies: [SC1, actual Haar measure, quadratic normal rank]
failed_estimate: Replacing the singular zero-mode integral by a finite Gaussian regular-stratum factor.
failure_type: Singular-stratum logarithm; thermal and vacuum limits differ.
minimal_control: Zper >= c beta^-3 log beta and Ztw <= C beta^-9/2.
public_sources: [https://arxiv.org/pdf/2303.01008, https://arxiv.org/pdf/hep-th/0101071]
transplanted_cards: [singular-zero-mode-accounting]
new_proof_or_no_go: Ratio upper bound C beta^-3/2 divided by log beta in this exact micro-model.
verification: Separate-agent scoped proof review and rational quaternion/Hessian/tube controls.
status: REFUTED_AS_GENERAL_COUNTING_INFERENCE
next_gate: Actual fixed-physical-box effective zero-mode integral with nonzero modes and uniform remainder.
```

```yaml
gate_id: ETD-20261207-CUT-PROJECTION
base_commit: f9e888ab0687965b25f1b01fd4976a2c72aab90d
claim: Deleted bare seam plus large full midpoint variance forces observed Fisher-length divergence.
law_scale_sector: Same-source original exponential family; fixed observation along the actual seam path.
dependencies: [R10, FR1, original conditional score]
failed_estimate: Inferring a lower bound on Var(E(score|Y)) from Var(score), or path length from one midpoint.
failure_type: Wrong inequality direction and point-to-integral jump; deleted face remains constrained.
minimal_control: Nontrivial pair-product observation has endpoint affinity one and midpoint observed Fisher zero; Z2 cube deleted face variance is 1-tanh(beta)^10.
public_sources: [https://arxiv.org/pdf/1909.06094, https://doi.org/10.1111/j.2517-6161.1982.tb01203.x]
transplanted_cards: [actual-channel, missing-information, conditional-private-compensation]
new_proof_or_no_go: Exact projected-score and private-compensation identities; actual Wilson projected variance remains unestimated.
verification: Separate-agent review, repaired external-prior factor and exact/rational checks plus labelled high precision.
status: REFUTED_IMPLICATION
next_gate: Source-preserving conditional response or relative private refund throughout the actual path.
```

```yaml
gate_id: ETD-20261207-LOCAL-GAUSSIAN
base_commit: f9e888ab0687965b25f1b01fd4976a2c72aab90d
claim: Smooth local Green difference alone proves uniform Wilson Fisher length and leaves only Polyakov loops.
law_scale_sector: Contractible-window covariance comparison versus actual source-weighted gauge law.
dependencies: [GA1, GA2, GA3]
failed_estimate: Omitting inverse covariance, CM ranges, chosen-path dependence, class priors and cross-window conditionals.
failure_type: Missing operator and actual-law hypotheses; insufficient retained statistic.
minimal_control: Analytic proportional covariance perturbation is singular in infinitely many modes; identical single-window Gaussian marginals can have joint affinity tending to zero.
public_sources: [https://arxiv.org/pdf/1302.6989v4, https://arxiv.org/html/2307.15548v2, https://arxiv.org/pdf/1206.2459]
transplanted_cards: [local-relative-Gaussian, common-kernel-data-processing]
new_proof_or_no_go: Conditional elliptic Gaussian alpha bound and exact finite Wilson collar factorization.
verification: Root scoped review, rational spectral-tail certificate and separately labelled free-scalar diagnostics.
status: CONDITIONAL_REPAIR
next_gate: Actual source-weighted Gaussian comparison, full collar-law overlap and endpoint priors.
```

```yaml
gate_id: ETD-20261207-COARSE-FIT
base_commit: f9e888ab0687965b25f1b01fd4976a2c72aab90d
claim: Adjoint absorption plus a fitted fundamental coupling suffices for a new universal Fisher threshold.
law_scale_sector: Actual coarse joint center/background law, all marks and sources.
dependencies: [FR1, FR2, FR3, CB-Z2.2]
failed_estimate: Dropping background response, induced multi-character interactions or pure mark scalars; differentiating a weight approximation.
failure_type: Unpaid actual background and derivative comparison.
minimal_control: Conditional Dobrushin matrix zero with M^2 background variance; exact star integration yields a negative four-body Walsh term; bounded weight error with unbounded derivative Fisher.
public_sources: [https://arxiv.org/pdf/math/0611635, https://arxiv.org/pdf/1905.03009]
transplanted_cards: [original-score-envelope, two-level-susceptibility]
new_proof_or_no_go: Original-score envelope comparison and explicit tail budget; no actual beta_F threshold certified.
verification: Scoped independent FR3 review and exact rational controls.
status: CONDITIONAL_REPAIR
next_gate: Actual coarse fiber moments/prior or CMH2 marked net budget, not an assigned beta_eff.
```

```yaml
gate_id: ETD-20261207-COMPACT-GAS
base_commit: f9e888ab0687965b25f1b01fd4976a2c72aab90d
claim: Fixed compact twist and isolated fractional saddles alone prove an unconditional interacting infinite-area gap.
law_scale_sector: SU2 R2 x twisted T2 reference; all-multiplicity vortex gas versus actual quantum measure.
dependencies: [SC2, SC3]
failed_estimate: Carrying total 12/4 labels into fixed m=1, truncating particle multiplicity, or assuming convergent stable activity/determinants.
failure_type: Sector restriction and unproved gas representation; widening compactification is additional.
minimal_control: Fixed m=1 slice is 4/4; ideal gas requires all multiplicities at fixed positive activity and large area.
public_sources: [https://arxiv.org/pdf/2201.06166, https://arxiv.org/pdf/math-ph/0304003]
transplanted_cards: [quadratic-heat-density, odd-cluster-parity]
new_proof_or_no_go: Quadratic heat-density theorem and repulsive-gas imbalance <= exp(-8 zeta area/3) when zeta B<=log(2)/2.
verification: Two scoped factor reviews and exact finite sector/gas controls; no Yang-Mills gas determinant certified.
status: CONDITIONAL_REPAIR
next_gate: Actual normalized YM gas comparison, interactions, determinant and decompactification; full spectral coverage remains separate.
```
