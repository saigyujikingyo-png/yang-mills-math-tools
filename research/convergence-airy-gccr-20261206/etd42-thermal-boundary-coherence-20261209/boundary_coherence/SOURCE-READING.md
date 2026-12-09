# Scoped source record — ETD41 boundary coherence

All sources below were actually opened in this session. Public sources
are used for the stated mechanism, never as evidence for an unpublished
Wilson estimate. No priority claim is made for standard representation,
Schmidt, or pinching identities.

## Primary proof returns

### BC1: original-cut representation carriers

- William Donnelly, [arXiv:1109.0036v2](https://arxiv.org/pdf/1109.0036),
  *Decomposition of entanglement entropy in lattice gauge theory*.
  Read Section II's complete representation/partial-trace derivation,
  equations (14)–(32), PDF pages 2–4. This supplies the carrier,
  multiplicity, and entropy decomposition. Its extended-link convention
  is not silently substituted for our original-link split.
- Karel Van Acoleyen et al.,
  [arXiv:1511.04369](https://arxiv.org/pdf/1511.04369),
  complete Appendix A, PDF pages 5–6, including the proof through the
  invariant carrier singlet and multiplicity decomposition. This verifies
  the original-link, mixed-vertex version. Also read the main proof
  preceding equation (1), PDF pages 2–3, explaining the blindness of
  separate gauge-preserving observations to cross-sector coherence.
- Ronak M. Soni and Sandip P. Trivedi,
  [arXiv:1510.07455v2](https://arxiv.org/pdf/1510.07455), complete
  Section 2.2 representation and reduced-state derivation. Used as a
  second original derivation of the non-Abelian density-matrix structure,
  not as a second ETD event.

**Return:** BC1 applies the carrier multiplicities to every vector in the
actual kinetic Wilson spectral window, with a correlated-charge Markov
bound. The quantitative thermal-rank result is derived here from the
explicit ETD39 occupation hypothesis; none of these papers supplies it.

### BC2: overlap must control the complete low window

- [QICLean, MaximalOverlap.lean](https://github.com/LionSR/QICLean/blob/ba01733099b5a18bed5c9bfb62f95f175b4c9b57/QICLean/Channel/MaximalOverlap.lean),
  pinned commit `ba01733099b5a18bed5c9bfb62f95f175b4c9b57`.
  Read the complete source, including support-projection/Cauchy–Schwarz,
  Ky Fan upper bound and rectangular-space achievability. This is a
  public formal development, **not an executed Lean check** in this work.
- In the same pinned repository, read
  `Notes/WolfNoteTexSource/ch03_positive_not_completely.tex`, the complete
  attributed Wolf (2012) Chapter 3 Lemma 3.1 proof around equations
  (3.5)–(3.6). The original TUM PDF failed to load in both web retrieval
  and a bounded direct retrieval. Do not describe the transcription as
  direct reading of that original PDF.
- John Watrous, [TQI Chapter 1](https://cs.uwaterloo.ca/~watrous/TQI/TQI.1.pdf),
  singular-value and Schmidt proof, as a standard proof cross-check.

**Return:** BC2 uses one-irrep uncertainty plus the compulsory carrier
dimension to prove `||rho_L||<=C theta^-1 beta^-3/5`, then applies the
rank overlap bound to the entire `F_theta`, and only then splits the
actual spectral measure. The cited maximal-overlap theorem does not
already imply a Wilson Rayleigh estimate.

### BC3: identical marginals can conceal a wrong actual phase

Van Acoleyen et al.'s full local-observation argument, described above,
was read before the final return. The operator `R_L,x(-I)` is chosen on
the original Wilson graph and all gauge/electric-sector commutations are
proved directly in BC3. The source supplies a superselection mechanism,
not the quantitative wrong-phase Rayleigh no-go.

For the required massive control, read Christian Weedbrook et al.,
[arXiv:1110.3234](https://arxiv.org/pdf/1110.3234), complete Section II.B.7,
PDF page 8: two-mode squeezing, equations (39)–(43), and the thermal
marginal paragraph. The phase convention for the squeezing unitary can
be reversed; our `t=tanh^2 r` expansion fixes the convention. BC3's true
quadratic-Hamiltonian Rayleigh sum is explicitly derived, rather than
imported as a claimed statement of that review.

### BC4: positive pinching must pay its change of actual law

John Watrous, [TQI Chapter 4](https://cs.uwaterloo.ca/~watrous/TQI/TQI.4.pdf),
Definition 4.4 and complete proof of Proposition 4.6, printed pages
204–205. Read the exact mixed-unitary realization of a pinching channel.
The full-operator Wilson norm comparison in BC4 is a new deduction from
the displayed occupation input, not a norm estimate in the source.

## Discovery and inherited sources

SciSpace was actually queried for non-Abelian boundary representation,
multiplicity and entanglement decompositions; its returned paper records
served discovery only. Original PDFs, rather than that summary, were
used for the proofs. An accidental quantum-walk search result was
irrelevant and is excluded from both citations and event counts.

Read the full local ETD39 draft pinned at
`8a5d803433479bc1efd0893db475fa0bc1575880`, the full incoming ETD36 kinetic
tilt draft, repository `AGENTS.md`, the relevant workflow sections, and
the source index. The initial actual research head was
`e1a424c19cc205fcf4473c560eec08178b52f046`. The root supplied the arriving
ETD40-PKR packet at live head beginning `877e75fc`; read its first 220
main-file lines and its complete OPEN-inputs document for deduplication.
Its positive native residual, relative-frame anchor integrability and
full-physical deck support are not recounted here. No claim of a complete
independent audit of that packet is made.

The parent coordinates the three-laboratory methodological intake and
publication; this child packet does not claim a complete new three-lab
review or twenty independent research cycles.
