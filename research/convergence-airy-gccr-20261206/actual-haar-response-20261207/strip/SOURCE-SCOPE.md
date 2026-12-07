# SE1–SE3 source scope and provenance

Date: 2026-12-07. Research base: `5cf5d30cb3be4117c765938f6e792a708ee44cdf`.

This supplements `EVENT-LEDGER.json`. It records the source portions actually inspected for the three completed SE cycles, the operation taken from each, and the limits of that transfer. Adding this file is documentation, not a fourth cycle. The OM cold review is likewise excluded from the ETD count. No script or certificate output was changed or rerun for this addition.

## SE1 — transfer with twists and certified positive matrix products

### 1. Kastening: boundary-condition transfer matrices

- **Primary URL:** https://arxiv.org/pdf/cond-mat/0209544
- **Version/read scope:** arXiv `cond-mat/0209544v1`; equations 1–8 and 12–18, with their boundary-condition and transfer/projection definitions. The downloaded arXiv rendering was read; no upstream code or complete solution was replayed.
- **Operation borrowed:** keep the periodic/antiperiodic insertion as a distinct operator inside a trace and preserve the common normalization when forming parity-projected ratios.
- **Substantive return:** SE1 constructs its own three-dimensional finite reference-strip matrix, including every period-two parallel bond and both relevant twists, and computes the two projected trace sums on a common scale.
- **Not imported:** the paper's two-dimensional Ising solution is not a solution of the three-dimensional reference model, not an SU(2) kernel identity, and not a continuum theorem. The transfer from the reference ratio to the original Wilson kernel uses the explicitly inherited repository GR1/MT1 hypotheses, not Kastening's result.

### 2. Rump: interval matrix multiplication

- **Primary URL:** https://www.tuhh.de/ti3/paper/rump/Ru11a.pdf
- **Publication/version:** S. M. Rump, *Fast interval matrix multiplication*, Numerical Algorithms 61 (2012), author-hosted PDF. No archival revision hash was captured; the exact file URL identifies the copy inspected.
- **Read scope:** section 1, especially equations 1.1–1.5 and the inclusion/error-accounting setup.
- **Operation borrowed:** an interval calculation must prove inclusion at every matrix product and propagate a common normalization through the final quotient.
- **Substantive return:** SE1 derives a separate integer interval-power algorithm. It bounds every nonnegative dot product, rounds outward after a common rescaling, and finishes with exact rational inequalities. The `256 * (2^27)^2 = 2^62` bound pays the signed-int64 range condition.
- **Not imported:** this is not a call to Rump's implementation, an interval-BLAS replay, or a use of its floating-point error constants. The checker uses the independently derived integer rules in `strip_interval.py`.

## SE2 — connected contour removal with all torus homology classes retained

### 3. Lebowitz–Mazel: Peierls contour decomposition

- **Primary URL:** https://arxiv.org/pdf/cond-mat/9809158
- **Version/read scope:** J. L. Lebowitz and A. E. Mazel, *Improved Peierls Argument for High Dimensional Ising Models*, arXiv `cond-mat/9809158v1`; section 2, PDF pages 3–5, including the connected dual-plaquette contour, compatibility, and removal argument.
- **Operation borrowed:** separate a defect configuration into connected dual-plaquette components and use removal/injection to compare its weighted count to a reference sector.
- **Substantive return:** SE2 derives a torus-specific deletion map removing **all** components with nonzero homology. The remaining object has zero total homology; the removed collection records the original chain. This gives an explicit sum over all nontrivial sectors before taking the target projected ratio. The connected-set constant 48, minimal homology area, and finite-period-two checker are independently supplied in this packet.
- **Not imported:** the source's infinite-lattice/plus-boundary result, its coupling normalization, and its dimensional constants are not silently reused. SE2 is a statement about the **reference Ising envelope**. Its lower bound tending to one is not a lower bound on the actual Wilson imbalance and is not a no-go theorem for the Yang–Mills mass gap.

## SE3 — upper versus lower spin comparison, then an actual Wilson countercontrol

### 4. Madrid–Simon–Wells: change of a priori measure

- **Primary URL:** https://arxiv.org/html/2201.10128v1
- **Version/read scope:** *Comparison of Ising Models under Change of Apriori Measure*, arXiv `2201.10128v1`; sections 2–3, including Corollary 2.6 and Theorem 3.1 with its proof, and section 5, Theorem 5.1.
- **Operation borrowed:** distinguish the support-radius condition controlling an upper comparison from the variance/canonical-radius information entering a lower comparison. For a scalar component of a unit D-vector, the Haar second moment 1/D does not by itself establish a J/D upper envelope.
- **Substantive return:** SE3 tests the tempting factor-four upper comparison against legal SU(2) boundary transports. The explicit pinning construction and finite Haar-cap/rational certificate are independently derived; they show a true projected kernel ratio above 0.93208 while the proposed quarter-coupling reference is at most 81/625.
- **Not imported:** the source comparison theorem assumes its ferromagnetic interaction/measure hypotheses. Arbitrarily transported and conditioned SO(4) Wilson spin interactions do not automatically lie in that positive cone. The source is used to identify the wrong inference, not to certify our hostile transported system. Our counterexample is anisotropic and conditional; no typical thermal-boundary or isotropic conclusion follows.

### 5. Aizenman–Simon: source located, full proof not read

- **Primary identifier:** https://doi.org/10.1016/0375-9601(80)90493-4
- **Actual scope:** bibliographic location and abstract of the plane-rotor comparison paper were inspected. The full original proof was not accessible in this pass.
- **Use:** candidate-method navigation and comparison-scope crosscheck only.
- **Excluded:** no theorem, constant, proof dependency, or independent verification is attributed to this inaccessible full text.

### 6. SciSpace discovery record

- **Record URL:** https://scispace.com/papers/comparison-of-ising-models-under-change-of-apriori-measure-11tnuil3
- **Record ID:** `comparison-of-ising-models-under-change-of-apriori-measure-11tnuil3`.
- **Actual scope/use:** discovery and abstract metadata. The mathematical claims above were checked against the primary arXiv text separately. The SciSpace record is not an additional proof or a fourth cycle. No SciSpace table was created by this agent.

## Reused public OpenAI / Anthropic / Google cards: process and scope only

For these three families, the work reused the pinned provenance and caveats in the repository's `RESEARCH-SOURCES.md`, `RESEARCH-WORKFLOW.md`, and earlier source-intake packets. This file does **not** claim a new full reading of their mathematical proof packages during SE1–SE3. The URLs below are navigation and provenance anchors, not new mathematical dependencies of the SE proofs.

| Public family and pinned pointer | What was reused or checked locally | What was not claimed or transferred |
|---|---|---|
| OpenAI public catalogue: https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68 ; Family 215 scope: https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/215.md | Actual-law comparison discipline, preserving relative scalars and winding/projection bookkeeping; distinction between a manuscript and its narrower formalized scope. | No 2D decay or mass-asymptotic theorem is lifted into 4D. No Family 381 topology theorem, Yang–Mills UV remainder, physical mass gap, private model trace, or new Lean replay is used in SE1–SE3. |
| Anthropic public formal-math record: https://github.com/anthropics/formal-math/tree/6bb031d7ecd6f25331359cd20e5d4333f389da9b | Failure-ledger and dependency discipline: test the first unsupported comparison, preserve a precise counterexample scope, and distinguish proof authorship from formalization. The repository's provenance note attributes the mathematical manuscript to Levent Alpöge and Ralph Furman and the Lean formalization to Claude. | No number-theory theorem or numerical result is a Wilson input. The local provenance note is reused, not presented as a newly independently validated source package. No external Fable session or unpublished Anthropic capability was invoked. |
| Google DeepMind public Aletheia collection: https://github.com/google-deepmind/superhuman/tree/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia ; README: https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/README.md ; paper pointer: https://arxiv.org/abs/2602.10177 | Generator–verifier–reviser process, explicit failure admission, and provenance separation for illustrative outputs which the public README marks as non-Aletheia. | No performance statistic, unrelated theorem, private-model output, or public source-package validation is imported into a mathematical bound. Same-session cross-agent review is not relabeled as an external independent model audit. |

The new mathematical reading for these cycles is exactly the primary transfer, interval, Peierls, and spin-comparison material listed above. All new Wilson adaptations are proved in the SE draft files with separately named finite checkers. A public pointer alone does not certify a theorem or its applicability.

## Evidence boundary

The three outputs remain **PROVED-DRAFT** with their specified **EXACT-FINITE-CERTIFICATE** controls. There is no Monte Carlo evidence, fitted effective coupling, upstream kernel replay, or source-package formal verification in this packet. The actual source-weighted physical coarse law, mixed-action admissibility, original-time neutral spectrum, and continuum-limit inputs remain unpaid.
