# Scoped same-team review

Date: 2026-12-09. These are separate derivations by agents in the same
research session, using the same model family. They are not an outside
independent-model, human, journal or formal-kernel audit. All analytic
labels remain **PROVED-DRAFT**. Each review has zero event credit.

| Work | Reviewer and actual scope | Outcome / repair |
|---|---|---|
| KT1/KT2 | Separate PB agent read both full proofs, recomputed scalar bounds, Gaussian moments, Perron/excitation coefficients and calibration | No substantive blocker. Suggested an explicit large-degree tail; root added `e_n>=n/16` for `n>beta>=2` before freezing. [Record](propagator_band/REVIEW-KT1-KT2.md) |
| PB1/PB2 | Root read full report; separate CC agent checked moment admission, finite-shift floor, Boolean correction, exact negative minor, scope | Scoped pass. Inherited actual moment/curvature premises remain unverified outside their original proof drafts. [Record](closed_cell/REVIEW-PROPAGATOR-BAND.md) |
| NG1–NG3 | Root read full proof; separate PB agent rederived precision localization, six moment coefficients, Newman upper bound and slab-source domination | Scoped pass. Global precision optimization, coordinate-dependent power, non-PSD caveat, source-free interiors and global Perron denominator retained. [Record](propagator_band/REVIEW-NG.md) |
| CC1/CC2 | Root read full proof; separate PB agent checked all face words, Haar transformations, Ward sign, cold covariance, endpoint saddles, centered rare-fiber source | Scoped pass. Author replaced an unnecessary “from above” phrase by the proved `<= target+delta` approximation. [Record](propagator_band/REVIEW-CC.md) |
| CC3/KB1 | Root read full proof and opened Hartman's primary article; author inspected scanned theorem and ID proof; separate PB agent checked exponential tilt, smoothness, exact marginals and E/F spectral windows with additional primary cross-checks | Scoped correctness pass. Initially distinct from ETD17/PCVC, but later PBSD-PK43-1 duplicates the complete return: final credit0, including the window corollary. Primary erratum subsequently read. [Record](propagator_band/REVIEW-KB1.md) |

## Specific remaining proof risks

Late PBSD intake is independently compared in
[PB/CC dedup review](propagator_band/LATE-INTAKE-DEDUP.md) and
[KT/NG dedup review](local_nongaussian/LATE-INTAKE-DEDUP.md).
The earlier scoped novelty observations are preserved as historical reads;
the final central ledger withdraws CC3 credit. No correctness pass is
misrepresented as a claim of novelty or mathematical priority.

- Hartman's theorem is an attributed classical input; this packet does not
  reprove every differential-equation lemma in that paper. Source reading
  scope is explicit in CC3 and its review.
- SD5's original unpinned untwisted dyadic geometry, reflection positivity
  and closing-tree/free-energy status remain conditions of the A-window
  moments. ETD39's G-window first moment is not silently upgraded to third
  moments.
- CC's isolated magnetic cube must not be substituted for the actual
  time-slice vacuum or a larger-lattice conditional kernel with omitted
  connectors.
- KT2's complete tail proof is analytic; its finite floating eigensolves
  do not give an explicit interval-certified beta threshold for the joint
  asymptotic.
- PB's signed repair is not a positive measure; NG's positive coordinate
  kernel comparison is not by itself an operator-PSD assertion.
- The new exact G bridge includes the actual unknown Perron functions.
  Removing that tilt would change the source law and is not justified.

Root frozen-code replay is separately recorded in [REPLAY.json](REPLAY.json).
Replay verifies reproducibility of the stated finite checks, not the whole
infinite-volume proof. The higher-moment attempted extension and its failed
absolute finite-band bound are retained in
[A-TO-G-MOMENT-ATTEMPT.md](closed_cell/A-TO-G-MOMENT-ATTEMPT.md), with zero
new credit and no promoted G-window result.
