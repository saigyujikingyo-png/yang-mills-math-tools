# LC1 source record and inheritance audit

Read date: 2026-12-09. Git baseline: `09b434494a4fb1aa8c26fca410f9e54113dd3ead`; tree `e40e660f9734370304f17de6d4f97c2f279ae981`. No remote mutation was performed by this child agent.

## Public original mathematics actually retrieved

### Golub–Meurant, *Matrices, moments and quadrature* (1994)

<https://web.stanford.edu/class/cme335/sccm93-07.pdf>

Retrieved the 52-page Stanford primary preprint. Read §3.3's block matrix-quadrature construction and moment discussion; the proof of Theorem 3.7; §4.1's scalar Krylov argument; and §4.3's block construction, Proposition 4.3, and Theorem 4.4 with its proof. The latter identifies the block Lanczos polynomial space with the matrix-valued spectral measure. Also inspected the recurrence and breakdown discussion. This record does not claim to have read all 52 pages.

Adopted mechanism: retain a whole starting block and match matrix moments, rather than a chosen vacuum vector or individual scalar matrix element. LC1 proves the needed moment identity directly on closed Hilbert-space spans, allowing exact dependence and breakdown. This removes the need to import a full-rank finite-matrix hypothesis into the original physical space.

### Zimmerling–Druskin–Simoncini, arXiv:2407.21505v3

*Monotonicity, bounds and acceleration of Block Gauss and Gauss–Radau quadrature for computing \(B^T\phi(A)B\)*.

<https://arxiv.org/abs/2407.21505v3> · <https://arxiv.org/pdf/2407.21505>

Read §2's block Krylov/transfer-function formulation, algorithm assumptions, and moment statement; the continued-fraction proof of Proposition 2; and §5.1's Theorem 1 and Proposition 3 with their proofs. Their order bounds concern real positive Stieltjes resolvents and include stated matrix hypotheses. They do not prove the power inequality needed for LC1.

Adopted mechanism: expose the high-space resolvent, match its initial moments, and control the remaining returns. The return to the actual Wilson operator is the explicit complex-circle argument in LC1, including both resolvent norms and the original Perron scale. The rational regression with a negative determinant rejects the tempting unproved Loewner inequality for powers.

No quotation from either source is used. The theorem and estimates in LC1 are self-contained. No global-novelty claim about Krylov approximation is made; the repository return is its quantitative combination with the actual Wilson kinetic tail, full physical sources, and long physical-time error budget.

## Inherited repository proofs read and not recounted

All following links are pinned to the baseline above. Local copies are in `incoming/` for review.

| Proof | What is inherited | Baseline Git blob |
|---|---|---|
| [ETD36](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/09b434494a4fb1aa8c26fca410f9e54113dd3ead/research/convergence-airy-gccr-20261206/ETD36-KINETIC-TILT-SPATIAL-CUT.md) | Actual tilt, joint representation tail, boundary-only versus global rank distinction | `07432cfe52286aae39e2487d46365896adfe3db0` |
| [ETD37](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/09b434494a4fb1aa8c26fca410f9e54113dd3ead/research/convergence-airy-gccr-20261206/ETD37-BOUNDARY-CHARGE-SPECTRAL-GLUING.md) | Complete boundary charges, multiplicities, normalized-spectrum comparison | `7e5d68672ddc558fc7df49984af16fbc00c0f011` |
| [BW2](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/09b434494a4fb1aa8c26fca410f9e54113dd3ead/research/convergence-airy-gccr-20261206/etd42-thermal-boundary-coherence-20261209/root/BW2-POSITIVE-COHERENCE-BAND.md) | Actual charge moments and positive Jackson band | `e35efb566254f6c9cd4d0bf572e7cafecce52aef` |
| [PST20 T1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/09b434494a4fb1aa8c26fca410f9e54113dd3ead/research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/physical_time/T1-ALL-SPIN-KINETIC-CLOCK.md) | Full-spin kinetic clock; no invalid global Casimir lower comparison | `c74b79134b3050016c83cf113a903aaf34269adb` |
| [PST20 T2](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/09b434494a4fb1aa8c26fca410f9e54113dd3ead/research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/physical_time/T2-DIMENSION-FREE-KINETIC-POWER.md) | Kinetic power comparison; does not remove magnetic interleaving | `f6462e91840214b5fa8c7b36ca61f18849e32349` |
| [PT4](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/09b434494a4fb1aa8c26fca410f9e54113dd3ead/research/convergence-airy-gccr-20261206/etd34-physical-message-20261208/physical_transfer/PT4-ACTUAL-MAGNETIC-SCHUR.md) | Actual magnetic Schur function, inertia, all-sector scope | `0b4f49b0d6fb3aa35a61dd7098935e48f1592865` |
| [MR1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/09b434494a4fb1aa8c26fca410f9e54113dd3ead/research/convergence-airy-gccr-20261206/etd36-low-energy-residual-20261208/magnetic_residual/MR1-RELATIVE-POSITIVE-SCHUR.md) | Positive relative Schur completion and its actual scope | `00ccd4fe0d903b642886b0c00a1fff0b3b293172` |

PT4 and MR1 were audited before the new source retrieval to avoid recounting generic Schur algebra. The new claim is the retained return-space construction, logarithmic true-moment length, and complete power-norm comparison, subject to parent-level concurrent deduplication. The all-time Jackson formula is explicitly a zero-credit corollary of BW2.

## Retrieval limits and unavailable evidence

A preliminary attempted BW2 filename ending in `POSITIVE-BAND-APPROXIMATION.md` returned 404; the actual `POSITIVE-COHERENCE-BAND.md` was then read. That failed lookup has no research credit. Web lookup used primary Stanford/arXiv documents rather than search summaries as proof input. Earlier exploratory web results were not treated as new theorems.

This child branch did not complete a fresh three-lab plus community proof search. The parent may provide a shared source-atlas refresh in the whole packet; none is claimed here. No independent external model or human audit, Lean verification, four-dimensional Gibbs sampling, or target four-dimensional physical-spectrum computation was run. Same-team algebra review remains distinctly labeled.
