# Sources and actual reading scope — ETD31B quotient transport

Recorded 2026-12-08. This file records sources actually retrieved/read in this
task, and separates imported mechanisms from the local finite deductions.
No external model was called. No Lean proof was run. No SciSpace search or
`show_table` call was made in this new mathematical batch; SciSpace work from
earlier ETD27–29 tasks is separately recorded and is not represented as new work
here. Consequently no new SciSpace paper IDs are claimed below.

## S1. Moser: normalized density transport on a compact manifold

- J. Moser, *On the Volume Elements on a Manifold*, Transactions of the American
  Mathematical Society **120** (1965), 286–294.
- DOI: https://doi.org/10.1090/S0002-9947-1965-0182927-5
- Original-paper scan read:
  https://web.ma.utexas.edu/users/dafr/M392C-2018-MorseTheory/Readings/Moser.pdf
- Retrieval references: `turn175989562view0`, `turn809419508view0`.
- Actually read: pp. 286–287 main theorem and identity-homotopy statement;
  pp. 289–291 local proof; part of the alternative proof in section 4.
- Supports: positive smooth equal-total-mass volume densities on a compact
  connected manifold admit a smooth transporting diffeomorphism homotopic to
  the identity. QT1 gives the explicit continuity-equation version and lifts it
  to the simultaneous-center covering.
- Does not support: a cutoff-uniform bound on Wilson action/Jacobian cost, any
  small class free energy, arbitrary nonsmooth source weights, or a constructive
  efficient conditional sampler. The normalization constants remain essential.

## S2. Jarzynski: mapped free-energy identity and its circular optimum

- C. Jarzynski, *Targeted free energy perturbation*, Physical Review E **65**
  (2002), 046122.
- DOI: https://doi.org/10.1103/PhysRevE.65.046122
- Preprint read: https://arxiv.org/pdf/cond-mat/0109461
- Retrieval reference: `turn899980501view0`.
- Actually read: the returned nine-page paper, focusing on equations (3)–(10)
  for map/Jacobian compensation, (15)–(17) for the perfect-map constant work,
  and (18) for the flow mechanism.
- Supports: an invertible change of variables must include its Jacobian; an
  exact transport of normalized ensembles makes the transformed work equal
  to their unknown free-energy difference.
- Does not support: a Yang–Mills mass gap, a uniform Wilson transport cost, or
  a source-uniform extension. QT1.3 is the direct finite-measure specialization.

## S3. Boyda et al.: gauge equivariance and triangular Haar transformations

- D. Boyda, G. Kanwar, S. Racanière, D. J. Rezende, M. S. Albergo, K. Cranmer,
  D. C. Hackett, P. E. Shanahan, *Sampling using SU(N) gauge equivariant flows*,
  Physical Review D **103** (2021), 074504.
- DOI: https://doi.org/10.1103/PhysRevD.103.074504
- Version read: https://arxiv.org/html/2008.05456v2
- Retrieval references: `turn899980501view3`, `turn809419508view1`,
  `turn175989562view4`.
- Actually read: section II.1, equations (2)–(9), frozen-neighbor/triangular
  transformations; section II symmetry/conjugation discussion; section III.2
  SU(2) eigenvalue flows; Appendix B, Algorithm 2 and the Haar-Jacobian issue.
- Supports: the distinction between gauge equivariance and an arbitrary map on
  matrices; conditioning a Haar multiplication on variables held frozen in
  that transformation step. QT2's paired-toron map and stabilizer obstruction
  are derived directly here, not quoted as a theorem from this source.
- Does not support: a four-dimensional continuum mixing theorem, a uniform
  acceptance estimate for QT2, or independence of actual Wilson holonomies.
  The paper's lattice demonstrations are not such theorems.

## S4. Magee–Puder: classical surface-word moments

- M. Magee and D. Puder, *Surface Words are Determined by Word Measures on
  Groups*, Israel Journal of Mathematics **241** (2021), 749–774.
- DOI: https://doi.org/10.1007/s11856-021-2113-5
- Version read: https://arxiv.org/html/1902.04873v2
- Retrieval references: `turn899980501view2`, `turn175989562view2`.
- Actually read: introduction, Theorem 1.1 (classical Frobenius character
  moments), Fact 1.2 about free-group automorphisms preserving word measures,
  and the explanatory proof material in section 2.
- Supports: for product-Haar inputs, the character moment of a genus-g
  orientable surface word is `dim^(1-2g)`. The density inversion gives the
  reference formulas in QT4; their explicit SU(2) versions were already in
  ETD28. The QT4 cap-density obstruction and fiber-kernel calculation are local
  deductions from these reference densities.
- Does not support: replacing the original Wilson exterior by product Haar,
  estimating actual sector masses, or a smooth word-reversal diffeomorphism.

## S5. Alekseev–Malkin–Meinrenken: group-valued moment-map differential

- A. Alekseev, A. Malkin, E. Meinrenken, *Lie Group Valued Moment Maps*.
- Original preprint/version read: https://arxiv.org/pdf/dg-ga/9707021
- Retrieval references: `turn684722725view0`, `turn841540728view0`,
  `turn841540728view1`, `turn841540728view3`.
- Actually read: Proposition 4.1(3), PDF pp. 8–9, the image-annihilator/stabilizer
  relation; section 6, Theorem 6.1 fusion, and the internally fused double
  commutator map near PDF p. 16. No unverified journal DOI is supplied here.
- Supports: the differential-image/stabilizer mechanism for the fused product
  commutator map. QT5 includes a complete elementary SU(2) derivative and
  annihilator proof, so it does not require importing the whole quasi-Hamiltonian
  theory as a black box.
- Does not support: excluding measurable or stochastic conditional-fiber
  transports, or excluding maps that change the corrected word and pay the
  resulting actual action. Those are expressly outside QT5's hypotheses.

## S6. Canonne: a checked inherited information inequality, not a new cycle

- C. L. Canonne, *A short note on an inequality between KL and TV*.
- Version read: https://arxiv.org/html/2202.07198v2
- Retrieval reference: `turn175989562view6`.
- Actually read: Lemma 3, the Bretagnolle–Huber bound and its immediate proof.
- It was checked during source intake; the mechanism was already used in ETD30.
  It is not needed for the sharp binary calculations in QT1 and contributes no
  additional research cycle or claimed new inequality in this packet.

## Project texts actually read and reused

- `ETD30-RELATIVE-REFLECTION-SIGNED-MINCUT.md` from the supplied context, baseline
  `2585ba1ca1a4ca6edbe2f1004f3b335e1f423bc8`: fixed-projected-endpoint entropy
  obstruction and actual signed scalar routing. This is the new task baseline.
- The existing capability-chain record and ETD16/17 root/tensor/Bingham entries:
  used to identify prior rotor-tensor and free-root work, preventing Appendix A
  from being counted again. This intake is not an independent replay of all
  their proofs or scripts.
- Existing ETD28 commutator formulas: explicitly inherited `p1`, `p2`, double-word
  `1/3` bound, and coherent single-word bias. They are not claimed novel here.
- Complete supplied concurrent `ETD31-ACTUAL-LONG-HOLONOMY-TRANSPORT.md`, branch
  `0329d83a`: read and integrated only at the stated text/proof scope. See
  `SCOPED-INTEGRATION-REVIEW.md`. No replay of its absent `/mnt/data` archive,
  no external audit, and no independent certification of ETD11 joint tails.
- Publication-stage deduplication read of ETD28B at the exact commit
  `34ba90ce7261dc8df2830ec680eb6e3ddeb9eb6d`: the main entry,
  `etd28b-oriented-quotient-20261208/README.md`, its `EVENT-LEDGER.json`, and the
  complete `STAR-GRAM-REPAIR.md` were fetched through the GitHub read connector.
  In particular SG3.1, SG3.2 and "Minimal real quotient repair" already prove
  the entire determinant identity, reflected four-path example and rank-four
  versus lower-rank orbit classification reproduced in QT3. QT3 is accordingly
  inherited/non-cycle, correcting the first tally of five to four new local
  cycles. This is a correction, not another return or a replacement cycle.
  Exact original file:
  https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/34ba90ce7261dc8df2830ec680eb6e3ddeb9eb6d/research/convergence-airy-gccr-20261206/etd28b-oriented-quotient-20261208/STAR-GRAM-REPAIR.md
  Retrieved blob SHA: `c1247dba8dc90b0737c86dc30582e33767c99d83`.
- Later scoped concurrent-proposal read: ETD30-WORD-FIBER at `907ed433`, main
  entry `ETD30-ACTUAL-WORD-FIBER-SIGNED-CAPACITY.md` section 4.1 and
  `etd30-word-fiber-signed-capacity-20261208/GEOMETRY-CONTINUATION.md` C5,
  equations C17–C19. The fetched file also contains WG4/WG5 background, but this
  attribution check does not claim a full independent audit of those results.
  Source:
  https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/907ed433/research/convergence-airy-gccr-20261206/etd30-word-fiber-signed-capacity-20261208/GEOMETRY-CONTINUATION.md
  Retrieved blob SHA: `7fe8072f34f7fa69788308f1f3d85339f9858237`.
  The basic collective multiplication proposal overlaps QT2 and is credited.
  The actual tree-frame involution, transverse-tensor ledger and signed
  rejection interface are the specific QT2 additions; no new collective
  strategy or separate attribution cycle is claimed.

## Public AI-method sources and cycle accounting

The parent session already read the OpenAI first-proof submission material,
Anthropic's Fermat formalization account, Google DeepMind's co-scientist account,
and Patrick Massot's Lean blueprint project in its prior method intake. Those
are methodological context, not sources for a mathematical theorem here. This
subtask did not re-read or newly query them and does not turn that previous
method intake into additional mathematical cycles. The four new local cycles
are obstacle-driven finite mathematical returns; inherited QT3 is not counted.
No replacement cycle or count of twenty is claimed
by this subtask and overlapping concurrent returns must be deduplicated.
