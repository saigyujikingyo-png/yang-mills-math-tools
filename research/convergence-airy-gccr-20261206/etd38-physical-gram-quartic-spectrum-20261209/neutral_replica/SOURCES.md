# Source and intake record

2026-12-09. Initial live baseline supplied and read in the shared intake:
`fec2cdf76673dd65e90b7c738928c70026acb23c`. Mid-round live intake:
`1bdbe96df246fdcef722991d5b8fe195329328b1`. This file records reading
scope, rather than treating a search result or theorem name as a proof.
Public outputs below are sources, not new external model invocations.

## Public lab and community refresh

All three pinned lab artifacts below were retrieved through the GitHub
connector and their specified text was read during this active task.
The community page was opened through web retrieval. This refresh and
reuse add zero research events.

| Artifact | Exact version and scope read | Used mechanism and limit |
| --- | --- | --- |
| OpenAI public mathematics | [lean/docs/119.md](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/119.md), full document | Independent discrete-cube noise and binary comparison were a control card for checking actual independence assumptions; no cube theorem is transplanted into the Wilson law. No Lean execution. |
| Anthropic formal mathematics | [README.md](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/README.md), full README | Separate formal artifact/build status from a prose derivation. No external audit or formal verification inferred. |
| Google DeepMind Aletheia | [aletheia/README.md](https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/README.md), full README | Generator, adversarial verification and revision, preserving explicit limitations of published outputs. No model call was made. |
| Community mathematics revision | [community entry](https://mathcommunity.github.io/oai-math-revised/), introduction/navigation and review-status caveat | Treat published revisions as mathematical leads requiring their own proof reading; no claim of complete catalogue audit or peer review. |

## Primary mathematics actually read

### S1 — Karlin and McGregor, determinant signs

[Coincidence probabilities, Pacific Journal of Mathematics 9 (1959),
1141–1164](https://msp.org/pjm/1959/9-4/pjm-v9-n4-p13-s.pdf).
Read the introduction's signed permutation identity and the complete
Theorem 1 first-coincidence proof, including its ordered-path positivity
condition. Relevant retrieval references: `turn936650691view1`,
`turn936650691view2` (also `turn876273855view0`).

Extraction: swapping future path segments at the first coincidence
cancels opposite permutation terms. Positivity needs the additional
one-dimensional ordering fact that uncollided opposite wiring is
impossible. The Wilson configuration quotient lacks that fact.
NR1 instead derives the actual physical-kernel feature metric and its
negative closed triangle. The source does not assert that new Wilson
result. The elementary exterior-spectrum identity is an inherited
adapter, not a separate event.

### S2 — Lüscher, actual positive transfer

[DESY 76/54, Construction of a selfadjoint, strictly positive transfer
matrix for euclidean lattice gauge theories](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf),
later Communications in Mathematical Physics 54 (1977), 283–292.
Read the Hilbert-space/gauge setup and Section II.B, equations 17–23 and
the complete Proposition 1 positivity proof, printed pages 7–9; the
subsequent identification of the physical invariant subspace was read
at the theorem statement. Relevant final retrieval:
`turn194020350view0`.

Extraction: positive invertible magnetic endpoint factors multiply a
product of positive one-link convolution operators; all irreducible
Fourier coefficients are positive. The SU(2) Bessel multipliers and
physical Gauss/Perron conventions used here are also inherited from
the repository. Fermionic reconstruction is not used or audited. The
factorization is not confused with a uniform normalized gap.

### S3 — Ben-David and Blais, finite Hellinger tensorization

[A Tight Composition Theorem for Randomized Query Complexity of Partial
Functions, author manuscript dated 22 September 2020](https://cs.uwaterloo.ca/~eblais/assets/pdf/composition.pdf).
Read Section 2.2.1, complete Claim 11 proof and Claim 12 proof, printed
page 13. Final bounded reopen: `turn380014430view0`.

Extraction: the fidelity of a finite product factors exactly. NR2 writes
the continuous finite-product extension by Tonelli and pays actual
product structure only on observed cactus holonomy channels. It does
not assume that the complete interacting Wilson spatial law is a
product. None of the paper's query-complexity theorems is used.

### S4 — DLMF formulas, distinguished from proof retrieval

- [18.18.28, Mehler formula](https://dlmf.nist.gov/18.18.E28): used as the
  standard Gaussian/Hermite normalization reference. The Gaussian
  binary-test, entropy and transported-source estimates in NR.13–14
  are explicitly derived here. The concurrent SK1 full cold-limit
  theorem is credited to that stream, not inferred from this formula.
- [10.40](https://dlmf.nist.gov/10.40): fixed-order large-argument I-Bessel
  expansion read for rotor controls; no uniform-in-spin expansion used.

### S5 — Bessel Turán guard, zero-count sector adapter

Baricz and Ponnusamy,
[On Turán type inequalities for modified Bessel functions,
arXiv:1010.3346v1](https://arxiv.org/pdf/1010.3346).
Read Section 1, equations 1–3 and the equivalence calculation in
equations 8–14. The positive-I Turán inequality is used only in the
U(1) sector-ordering guard, `I1²>I0 I2`; the K-Bessel sign is different.
This is a stated standard inequality plus its displayed equivalence
argument, not a claim to have audited every cited original proof.
The same inequality can also be obtained from the incoming Bessel
Riccati upper barrier. Relevant retrieval `turn811275152view0`.

## Discovery-only or unavailable sources

SciSpace was explicitly used for exterior powers, positive transfer
operators, antisymmetric replicas and determinant positivity. Its
discovery of totally positive integral-operator literature was a lead;
no abstract was treated as a proved Wilson bound.

Ayanbayev et al., [arXiv:2108.04598v3](https://arxiv.org/pdf/2108.04598),
Appendix A's Kakutani product theorem statement was read as context.
The original Kakutani proof was not accessible and is not claimed read.
Finite tensorization is paid directly above, so no infinite-product
theorem is needed. A first guessed Karlin–McGregor PDF URL opened an
unrelated cohomology paper and was discarded; the correct full paper
was then obtained. Some author/IOP PDF routes failed and were not used.
An opened total-variation product-complexity paper was not used.

## Repository and concurrent mathematics

- Initial shared `AGENTS.md`, relevant workflow Section 8, the source
  atlas, `ETD36-KINETIC-TILT-SPATIAL-CUT.md`, SMA20 open inputs and the
  phase-message report were read/reused at the supplied baseline.
  They preserve the actual-law/source and no-inflated-count rules.
- Incoming [ETD36-LER](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/4c4a477ac42da5f8abee628efcfa9f82d690e17a/research/convergence-airy-gccr-20261206/etd36-low-energy-residual-20261208):
  main report and signed-profile SP1–SP3 full proofs read. Their actual
  coarea, capacity and source-accessible profile inputs are inherited.
  No actual four-dimensional profile is supplied by reapplying them.
- Incoming [ETD37 boundary-charge gluing](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/20f6f7c90592b235c4f5a2546bb31408b2fe8d1e/research/convergence-airy-gccr-20261206/ETD37-BOUNDARY-CHARGE-SPECTRAL-GLUING.md):
  full report read. Its R1/R6 charge-fusion mechanism overlaps our
  independently reconstructed cactus scalar/nonscalar bound. Therefore
  REPORT Section 4 has **zero new event count** and explicit inherited
  credit. The arbitrary-tree exact bridge formula is retained as useful
  detail, not a new source-completion claim.
- Concurrent `spatial_kinetic/REPORT.md` SK1–SK5 including appended
  SK5.7–12 was read in full. A written same-model review is in
  `spatial_kinetic/REVIEW-NEUTRAL.md`. Fixed-graph cold operator convergence
  belongs to that stream. No review or duplicated Gaussian construction
  is counted here.
- Concurrent `orbit_physical/REPORT.md` OP1–OP5 was read in full;
  written scope review in `orbit_physical/REVIEW-NEUTRAL.md`. Its uniform
  growing-degree and all-face perturbation estimates were checked.
  OP6 was outside that review's scope.
- Root `GI6-MEAN-ENERGY-INVERSE-OBSTRUCTION.md` was cold-read in full;
  detailed review is in `root/REVIEW-GI6-NEUTRAL.md`. This review adds
  zero events and is not an independent external audit.
- The later complete new proofs `spatial_kinetic/SK6-EIGHT-CENTER-SPECTRAL-LIMIT.md`
  and `orbit_physical/OP6-CENTERED-NEUTRAL-GRAM.md` were subsequently
  cold-read in full. Detailed addenda were appended to those streams'
  `REVIEW-NEUTRAL.md` files. Their actual compactness/resolvent argument
  and moving constrained-source Gram were checked without a blocker.
  These reviews add zero events to this stream.

No source outside the scopes above is claimed to have been completely
read or independently verified. No email, issue comment, external
researcher message or remote publication was sent by this workstream.

## Late ETD38/PST20 and new depth-return source

The late ETD38 main, R1 physical-exchange, R3 massive matching-lock and
SC5 complete rooted-cell spectrum proofs were read in full at the shared
intake through `da43e85e6c456b289f5b06a260bd3ed579876578`. Their overlap
is explicitly removed from the independent increments in
`DEDUPLICATION.md`. SC5's exact complete rooted cold norm limit is an
inherited input to NR3-D; its proof is not recounted.

For the dedicated NR3-D trigger, read Csiszar–Shields,
[*Information Theory and Statistics: A Tutorial* (2004)](https://www.renyi.hu/~csiszar/Publications/Information_Theory_and_Statistics:_A_Tutorial.pdf),
Section4 equation4.1 and complete Lemma4.1 proof, printed page448. The
subsequent Theorem4.1 proof and its warning on varying small reference
masses were also read. The extracted mechanism is convexity under common
Markov postprocessing. NR3-D proves its continuous conditional-Jensen
version for the actual posterior divergence, with no small-reference-mass
asymptotic. Retrieval `turn936276644view1/2`. Author-hosted Levin–Peres
PDF routes failed; no unseen proof from that book is claimed. The
two-sided spectral smoothing estimate is proved directly in NR3-D.

PST20 main plus signed_transport README/ledger were read at
`78e72c35b4196e35c9c2e6ab08cae549f28554a4`. The complete EX2 and EX3
proofs were then fetched and read:

- [EX2](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/78e72c35b4196e35c9c2e6ab08cae549f28554a4/research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/signed_transport/EX2-GAPPED-POSTERIOR-SATURATION.md):
  Gaussian/compact product matching saturation, already zero-count there.
  Its SU2 product is an unfilled rotor control, not the filled connected
  Wilson cactus with correlated Gauss bridges.
- [EX3](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/78e72c35b4196e35c9c2e6ab08cae549f28554a4/research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/signed_transport/EX3-BLOCKED-CP-SOURCE-VARIANCE.md):
  exact CP coarsening and source-variance completion, with Gaussian
  first-chaos control. Its quantitative Wilson matrix estimate is open.
  NR3-D estimates the actual transported posterior Gram of the specific
  Wilson graph family; it does not claim that inherited variance identity
  or replace the actual variance by posterior ambiguity.

The added same-model GI7 cold review is in
`root/REVIEW-GI7-NEUTRAL.md`; it checked the complete strong partial
Sobolev, cutoff-flux and weak Ward proof and requested one domain-wording
clarification. All reviews, intake and source refresh still count zero.
