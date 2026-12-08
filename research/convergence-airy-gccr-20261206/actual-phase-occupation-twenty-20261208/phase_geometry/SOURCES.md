# Targeted source ledger — phase geometry

Date: 2026-12-08. The pre-retrieval obstacle for each numbered return is
in `TRIGGERS.md`. Primary texts were read at the listed proof locations.
Search metadata and inaccessible records are distinguished from evidence.
No source below proves the Wilson typical-exterior occupation statement.

## PG1 — exact sublattice conditioning

- **Primary:** M. Luescher and P. Weisz, *Locality and exponential error
  reduction in numerical lattice gauge theory*, arXiv:hep-lat/0108014v1
  (13 August 2001), https://arxiv.org/pdf/hep-lat/0108014.
- **Read:** Sections 3.2--3.3, equations (3.6)--(3.9), including the
  normalized sublattice expectation and compatibility of nested averages.
- **Distilled:** conditional integration must retain every action factor
  involving the integrated coordinates. This led to paying the two end
  faces as well as the four transverse faces, not just the chain edges.
- **Return:** exact legal four-dimensional frozen assignment giving the
  cap-cancelled rotor action in PG1. No physical confinement claim from
  the source's later discussion is imported.
- **Discovery:** SciSpace was explicitly queried with: “How do exact
  sublattice conditional integrations and fixed boundary links preserve
  all plaquette weights in multilevel lattice gauge theory simulations?
  limit:5”. The correct 2001 source was verified against its primary PDF;
  a duplicate search record with a later year was not used.

## PG2 — sphere heat limit and projective signs

- **Primary:** F. Baudoin and M. Bonnefont, *The subelliptic heat kernel
  on SU(2): representations, asymptotics and gradient bounds*,
  arXiv:0802.3320v2, https://arxiv.org/pdf/0802.3320.
- **Read:** Section 2's distinction between the Riemannian Laplacian and
  the subelliptic operator; Section 3.2, equation (3.2), Lemma 3.3 and
  its heat-equation/initial-condition proof. Used the probability-Haar
  **Riemannian** S3 series only.
- **Primary:** D. Alonso-Oran, F. Chamizo, A. D. Martinez, A. Mas,
  *Pointwise monotonicity of heat kernels*, arXiv:1807.11072v2,
  https://arxiv.org/pdf/1807.11072.
- **Read:** Theorem 1.1 and the Section 2 proof via the radial derivative
  equation (2.3), regularized initial data and maximum principle. The
  strictness needed here is supplied separately by analyticity and a
  nonzero fundamental coefficient.
- **Official reference:** NIST DLMF 10.40.1,
  https://dlmf.nist.gov/10.40.E1. Read the fixed-order large positive
  argument expansion; it is not applied uniformly to all representation
  orders. ASR20 CR3's Riccati bound separately dominates the entire tail.
- **Return:** exact Wilson convolution monotonicity by reflection; explicit
  negative RP3 loop caps; uniform positive actual row occupation for
  w/beta in a positive compact interval.

## PG3 — finite-product distinguishability

- **Primary:** L. A. Shepp, *Distinguishing a Sequence of Random Variables
  from a Translate of Itself*, Annals of Mathematical Statistics 36(4)
  (1965), 1107--1112,
  https://faculty.wharton.upenn.edu/wp-content/uploads/2012/04/Distinguishing-a-sequence-of-rvs-from-a-translate-of-itself.pdf.
- **Read:** Section 2, equations (5)--(9), and Section 3's separating
  binary-coordinate/Hellinger argument. Distilled multiplication of
  finite-product affinity and distinction of product hypotheses.
- **Return:** PG3 proves the finite probability inequalities directly,
  then inserts the exact continuous Wilson fundamental mean. It obtains
  exponential-in-M upper bounds on actual d and kappa4 while the signed
  norm gap stays independent of M.
- **Retrieval limitation:** the AMS PDF of T. Steerneman (1983), DOI
  10.1090/S0002-9939-1983-0702299-0, was inaccessible through two URL forms.
  Groningen metadata were accessible but were not treated as proof text.
  Kakutani's original 1948 text was not obtained; no claim of reading its
  proof or using its infinite-product equivalence theorem is made.

## PG4 — true bridge normalization and length-weighted energy

- **Primary:** P. Fitzsimmons, J. Pitman, M. Yor, *Markovian Bridges:
  Construction, Palm Interpretation, and Splicing* (1993; technical
  report 1992), https://www.stat.berkeley.edu/~pitman/370.pdf.
- **Read:** Section 2, construction (2.5), Proposition 1, equations
  (2.6)--(2.8), and the disintegration proof. Distilled the endpoint
  density that normalizes a bridge, retained in PG4 and PG5.
- **Primary:** A. Sinclair, *Improved bounds for mixing rates of Markov
  chains and multicommodity flow*, Combinatorics, Probability & Computing
  1 (1992), 351--370,
  https://people.eecs.berkeley.edu/~sinclair/flow.pdf.
- **Read:** Section 2, Theorem 5 and complete telescoping/Cauchy--Schwarz
  proof; Corollary 6. Distilled the explicit cost of path length and the
  need to bound edge marginals. The source does not state our signed
  bridge-cycle theorem.
- **Return:** exact 2k-cycle law, coefficient 1/(2k²), signed endpoint
  square identity, and a concrete k=O(log M) that restores nonvanishing
  occupation for the same actual M-line Wilson conditional.

## PG5 — comparison with both marginals changed

- **Primary:** F. Barthe and B. Klartag, *Spectral gaps, symmetries and
  log-concave perturbations*, Bulletin of the Hellenic Mathematical
  Society 64 (2020), 1--31,
  https://www.weizmann.ac.il/math/klartag/sites/math.klartag/files/uploads/64-1-31.pdf.
- **Read:** Section 2.1, Proposition 5 and its complete variational
  bounded-oscillation proof. Distilled comparing a nonnegative variational
  integrand before minimizing and keeping the density ratio on the norm.
  The source's log-concavity hypotheses are not assumed for Wilson fields.
- **Return:** signed conditional-variance comparison, direct perturbation
  of actual B/D and its normalized two-bridge law, an explicit open-set
  phase occupation theorem, and its finite-energy lower price plus actual
  energy-tail obstruction to typicality.

## Inherited inputs and scope actually used

- `etd30-signed-transport-20261208/holonomy/H5-WILSON-ORBITAL-CHAIN.md`:
  Wilson Haar-convolution coefficients and their monotonicity; isolated
  chain result credited, not recounted as a new cycle.
- `actual-signed-reserve-twenty-20261208/commutator_realization/REPORT.md`,
  CR3: all-order Bessel Riccati barrier, rederived briefly in PG2. This is
  the source of beta/(beta+3/2); H5 itself uses a weaker ratio bound.
- `actual-signed-reserve-twenty-20261208/row_occupation/REPORT.md`, RO5:
  four-cycle law and coefficient 1/8; PG4 extends it and proves actual-law
  occupation at a growing cycle length. Old absolute killed-chain
  survival is not confused with this signed-cycle mechanism.
- `actual-signed-reserve-twenty-20261208/coarea_tail/REPORT.md`, AT2:
  source-free actual mean deficit with explicit finite-size C*. Its
  translation and zero-prior assumptions are preserved in PG5.12.
- `etd30-signed-transport-20261208/root/R2-COCHAIN-REFLECTION-MOMENTS.md`,
  R2.12: incoming restricted whole-set moment adapter, read with its
  cochain proof and scope. Used only for dyadic periods >=4, uniform
  coordinate-subgroup priors and no source, with t4=1/32, K4=1536.
  It is not promoted to the earlier stronger AT3 constants, arbitrary
  sources, or an outside independently audited theorem.
- Late intake at shared head `99cebc229306e1f5a07271cb5bf92b742d050fc4`:
  `etd33-actual-source-regularity-20261208/root_regularities/REPORT.md`,
  R5, Sections 5.1--5.3, read in full. Its normalized positive pair laws,
  actual marginals, four-cycle bridge denominator and relative-error
  stability overlap PG5 at k=2. That overlap is credited and adds zero
  cycles. The PG5 return counted here is growing-k occupation stability
  coupled to full original side/cap/source perturbations and the actual
  neighborhood probability/rarity result.

## Evidence policy

The checks are local exact-rational identities and continuous numerical
quadratures. They are not Gibbs samples or interval-certified numerics.
The separate SP1/SP2 proof reconstruction is a zero-count same-team
review. No new primary source is claimed as outside review of this stream.
