# Source and proof-reading record

Read date: 2026-12-09. This record distinguishes reading the complete relevant
argument from reading an entire paper. No abstract is treated as a proof.
All mathematical statements newly claimed in `REPORT.md` are proved there;
none is inferred from a paper title or search snippet.

## S1 — van Baal and Koller: torus valley, charged modes, winding potential

- P. van Baal and J. Koller, *QCD on a Torus, and Electric Flux Energies from
  Tunneling*, Annals of Physics **174** (1987), 299–371.
- Primary author archive: <https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf>
- Complete relevant sections read: §2 (journal pp. 302–305; PDF pp. 3–6),
  including the flat-holonomy classification, gauge quotient, charged
  transversality and the zero-eigenvalue obstruction; beginning of §3 through
  its explanation of nonadiabatic matching (pp. 305–306). Appendix A's
  Poisson reorganization and vacuum-minimum argument (PDF pp. 55–60) were read.
- Retrieval records include `turn508269436view1`, `turn701440839view1`,
  `turn378374591view1`, `turn690006707view2`. The crucial late read of §2
  includes lines 100–223 of the retrieved full PDF; Appendix A read includes
  lines 1566–1740. Source OCR equations were not trusted for constants.
- Mechanisms used: nontrivial commuting holonomies, charged covariant
  frequencies, positive winding reorganization, and quartic-mode retention
  when the quadratic rank changes. These are credited prior mechanisms.
- Not imported: an error bound uniform along a growing lattice sequence,
  a full actual Wilson effective Hamiltonian, or a continuum mass theorem.
  No tunneling computation in this paper is claimed to have been reproduced.

## S2 — van Baal: finite-volume review and its scale limitations

- P. van Baal, *QCD in a Finite Volume*, arXiv:hep-ph/0008206v1.
- Primary PDF: <https://arxiv.org/pdf/hep-ph/0008206>
- Read: introduction and relevant complete §3 discussion of the vacuum
  valley, Eq. (8)'s winding potential, its conic origin behavior and quartic
  breakdown, through the effective Hamiltonian (9) and its scale/coupling
  discussion. Relevant retrieval: `turn701440839view0`, `turn378374591view0`,
  `turn656756615view3`; the Eq. (8) page was also requested as a screenshot.
- Used for scope and the obstruction triggering NI3. The report derives its
  own finite-lattice/discrete-time constants. The renormalized small-volume
  coupling is not silently replaced by a bare lattice coupling.

## S3 — exact discrete heat kernel, proof read rather than heuristic transfer

- O. Ciaurri, T. A. Gillespie, L. Roncal, J. L. Torrea, J. L. Varona,
  *Harmonic Analysis associated with a discrete Laplacian*, arXiv:1401.2091v2.
- Primary PDF: <https://arxiv.org/pdf/1401.2091>
- Complete relevant argument read: §2, including Proposition 1's Fourier
  representation, heat kernel and semigroup proof (retrieved lines 279–618);
  §3's opening subordination argument was also read. Retrieval records:
  `turn871012108view0`, `turn656756615view0`, `turn656756615view1`,
  `turn690006707view0`.
- Mechanism used: `e^(-2t) I_n(2t)` and exact Fourier expansion. The particular
  Bernstein function `2 asinh(sqrt(s)/2)` and its three-dimensional torus
  winding coefficients are derived in `REPORT.md`, not asserted to be in
  this paper. The Fourier `Delta^2 f` argument also is given in full there.

## S4 — near-commuting volume versus a quantum ground state

- P. Austing and J. F. Wheater, *The Convergence of Yang–Mills Integrals*,
  arXiv:hep-th/0101071v2.
- Primary PDF: <https://arxiv.org/pdf/hep-th/0101071>
- Read: §2's setup and generic near-commuting volume estimate, all of §3's
  SU(2) proof, and all of Appendix A (including the diagonal/off-diagonal
  change of variables and divergence argument). Retrieval records:
  `turn508269436view0`, `turn737467261view2`, `turn181987672view0`,
  `turn181987672view1`. Lines 115–259 and 1045–1083 contain these complete
  relevant mechanisms. The larger-N induction was not adopted.
- Reattack used: estimate the actual Haar volume of a compact commuting
  tube before assuming a center saddle dominates. The report supplies the
  entire compact tube proof and constants. It does **not** identify the
  noncompact matrix integral with the compact Wilson model.
- NI4's late two-sided compact partition bound and actual kinetic small-ball
  lower bound are proved directly in the report. The temporal agent supplied
  the Jensen/preparation-depth suggestion; this downstream work did not trigger
  or count a fifth literature cycle.

## Inherited repository proofs read

- `etd38-physical-gram-quartic-spectrum-20261209/spatial_kinetic/REPORT.md`:
  SK1–SK5, especially the exact hypotheses of the fixed-graph cold limit,
  planar disk covariance, and the actual one-site commutator geometry.
- Same packet's `SK7-ACTUAL-CENTER-AGMON-BOUND.md`: full actual transfer-form
  and Perron first-moment argument through the center cap/electric conclusions.
  NI4 inherits only the first moment; it does not recount this as a new proof.
- `ETD42` IR5: the fixed-graph limitation of the global resolvent cold trial.
- `ETD40-CBDV` IG4 and related DV2/IG scope: the full compact Maxwell
  comparison and its `1/ell` scale do not constitute a compact-U(1) Wilson
  theorem or a growing-volume SU(2) nonlinear estimate.
- AGENTS and WORKFLOW relevant research-gate and ETD accounting instructions.

## Discovery-only and partial reading

- SciSpace search was executed for finite-volume SU(2), torons and flat
  directions. The returned abstracts/pointers were discovery material only.
- arXiv:1507.04986v1 (fractional discrete Laplacian) §5 was partially inspected.
  Its relevant multidimensional proof was **not fully read** and is not a
  theorem input. In particular no two-dimensional heat asymptotic is promoted
  to the three-dimensional assertion in NI2.
- Search results for purported recent mass-gap proofs were excluded; no
  claim rests on them.

## Shared public three-lab method refresh

Root reported actual reads of OpenAI `math/lean/docs/119.md` at
`231fff3d84657fd4e36282e32c099d048bbe6b68`, Anthropic formal-math README at
`6bb031d7ecd6f25331359cd20e5d4333f389da9b`, and DeepMind Aletheia README at
`cec5818b73529a492d37c2cdc09e45d21dd368a0`. Exact URLs and root reading records
are in the parent packet. These are public methodology/provenance refreshes,
not mathematical source mechanisms for NI1–NI4, not ETD events, and not runs
of external models or Lean verification of this report.
