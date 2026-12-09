# Sources and inherited mechanisms

2026-12-09. Derivation baseline fec2cdf76673dd65e90b7c738928c70026acb23c.
First late integration baseline 1bdbe96; final incoming baseline da43e85e.
This is a primary-source reading record,
not a bibliography padded with unread papers. Source mechanisms are
separated from direct derivations and from unproved Wilson estimates.

## S1 — determinant/permutation cancellation for EX1

Samuel Karlin and James McGregor, **Coincidence probabilities**, Pacific
Journal of Mathematics 9 (1959), 1141–1164.
[Original publisher PDF](https://msp.org/pjm/1959/9-4/pjm-v9-n4-p13-p.pdf).

Read the opening determinant interpretation; §5 Theorem 1 and its full
paired-permutation cancellation proof (printed pp.1149–1150); the scope
discussion in §7 and the circle example near the end. Used mechanism:
retain a determinant through the complete independent-copy transition
integral. Not imported: one-dimensional order, continuous noncollision
paths, total positivity, or a claim that determinants of Wilson kernels
are pointwise nonnegative. EX1's norm and source matching are proved
directly by tensor spectral calculus and the vacuum wedge.

## S2 — full Gaussian source spectrum for EX2

Jonas Teuwen, **On the integral kernels of derivatives of the
Ornstein–Uhlenbeck semigroup**, arXiv:1509.05702v2 (2016-11-18).
[Primary manuscript](https://arxiv.org/pdf/1509.05702).

Read §1–2: the precise Gaussian normalization, Mehler density, Hermite
polynomials/eigenfunctions and tensor basis. The source uses a Gaussian
normalization differing by a constant spatial rescaling; EX2 explicitly
uses covariance I. EX2 also supplies its own generating-function,
orthogonality and completeness proof so the whole source spectrum is
covered. The association affinity and the posterior saturation inequality
are calculations in EX2; they are not attributed to Teuwen.

The SU(2) single-rotor normalization and complete character spectrum are
inherited from the repository's ETD26/APO20/SMA20 full-spin work. The new
calculation is their actual two-association affinity, under the same Haar
rotor law. The rotor product is a control, not interacting 4D Wilson.

## S3 — positive conditional matrix variance for EX3

Frank Hansen and Gert K. Pedersen, **Jensen's Operator Inequality**,
arXiv:math/0204049v1 (2002).
[Primary manuscript](https://arxiv.org/pdf/math/0204049).

Read Theorem 2.1 and the complete §4 proof using unitary dilation and
pinching (printed pp.6–8); also the subsequent continuous-field
formulation. Used mechanism: averaging followed by an operator-convex
square admits a positive covariance remainder. EX3 proves the exact
ordered-product bridge variance and complete source variance without
invoking an abstract mixing theorem.

SciSpace was queried during this obstacle for noncommutative conditional
averaging, covariant Markov kernels and vector-bundle Laplacians. Its
discovery results included Carlen–Maas and conditional covariance papers.
Those discovery summaries supplied no theorem here; no uninspected PDF
proof or SciSpace answer is promoted to a proof.

Discovery-only links:

- [Non-commutative calculus, optimal transport and functional inequalities](https://scispace.com/papers/non-commutative-calculus-optimal-transport-and-functional-379ehkjwmb).
- [Conditional covariance kernels in a noncommutative setting](https://scispace.com/papers/conditional-covariance-kernels-in-a-noncommutative-setting-vgydrdm1orbq).

## S4 — actual invariant projector for EX4

Emmanuel Kowalski, **Representation theory**, ETH lecture notes,
version 2011-09-23.
[Author's complete notes](https://people.math.ethz.ch/~kowalski/representation-theory-notes.pdf).

Read §4.3.1, Proposition 4.3.1 and its full invariant-projection proof
(printed p.106; PDF around p.109). Also read the isotypic character
projection and its derivation in §4.3.6 (printed pp.117–119). Used
mechanism: the uniform average of a finite unitary group representation is
the orthogonal invariant projector; a character reduction carries its
representation-dimension normalization. EX4 proves the actual slab
posterior, exact physical norm and source isometry.

A Diaconis book record and an author lecture webpage were discovered
first; a full Diaconis PDF request failed, and the webpage left the
averaging proof as an exercise. They are not counted as proof reads;
Kowalski's full primary proof replaced that route.

## S5 — weighted replica graph for EX5

Pietro Caputo, Thomas M. Liggett and Thomas Richthammer,
**Proof of Aldous' spectral gap conjecture**,
arXiv:0906.1238v4 (2009-09-28).
[Primary manuscript](https://arxiv.org/pdf/0906.1238).

Read §1.1–1.2, including the reversible Dirichlet-form identity,
sub-process projection argument and definitions of the one-particle and
interchange generators (printed pp.1–4). Used mechanism: an actual
transposition weight produces a one-particle weighted graph quadratic
form. The full proof of Aldous' theorem was not read or used, and no
interchange spectral-gap equality is asserted for the nonuniform
permutation posterior here. EX5 derives its actual six-weight assignment
constraint, relative-support subgroup rank and exact standard-fiber
singular values directly.

## Inherited repository mechanisms and strict non-counting

Read and reuse, without assigning new events:

- SMA20 phase_message/REPORT.md, PM1–PM5: powered posteriors,
  transported source Gram, compression memory, covariant energy and CP
  loss propagation.
- ASR20 row_occupation/REPORT.md: actual killed-path, occupation and
  source-reserve controls.
- ETD31B actual Gram transport and relative capacity: paid source law and
  actual reversible transport, rather than an independent row model.
- ETD35 signed-power/source and ETD33–36 physical-transfer contracts:
  positive compact finite-lattice transfer, full source/spectral scope,
  exact Perron normalization and static magnetic background.

At the derivation checkpoint, repository searches found no earlier exterior-square full physical norm
matching or standard-replica admission theorem. An ETD35 note records
exterior-power searching as unused; it is not a previously proved result.
The scalar posterior norm bound, matrix CP map, two-axis idea and generic
finite-source norm adapters remain inherited and have zero new count.

The final fetch subsequently introduced ETD38 at
da43e85e6c456b289f5b06a260bd3ed579876578. Its root PHYSICAL-EXCHANGE.md
and MATCHING-LOCK-MASSIVE.md duplicate EX1 and EX2, respectively. Both
incoming proofs were read in full and both local event credits withdrawn.
The whole signed_neutral/REPORT.md and the root GAUSS-PARTIAL-SWAP.md
and MAGNETIC-SWAP-COMMUTATOR.md were also read to audit EX3–EX5.
The earlier source-search outcome is not an exhaustive novelty claim
against this subsequently arrived material. See LATE-INTAKE-ETD38.md.

Incoming ETD36-LER SP1–SP3 and its README were read in full after the
parent fast-forward to 1bdbe96. They concern actual signed coarea,
phase-retaining cap capacity and source-accessible signed profiles.
Their relation to EX1–EX5 is recorded in LATE-INTAKE.md, with no incoming
checker replay or event count claimed here.

The parent round owns the shared OpenAI/Anthropic/Google DeepMind public
source refresh and its provenance. This substream does not claim another
external model was run, does not recount the shared refresh, and does not
upgrade inherited public-method cards into new mathematical events.
Every primary mechanism used for EX1–EX5 above has its own explicit
source and scope. The original source laws and proof hypotheses are kept.
