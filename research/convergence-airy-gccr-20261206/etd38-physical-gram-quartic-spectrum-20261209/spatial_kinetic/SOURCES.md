# Source scope and mechanism records

Date: 2026-12-09. These records distinguish a primary proof actually inspected,
a displayed reference formula, discovery metadata, and inherited repository
results. None is an external-model invocation or a Lean run. The new deductions
and proofs are in [REPORT.md](REPORT.md) and the subsequent
[SK6 proof](SK6-EIGHT-CENTER-SPECTRAL-LIMIT.md) and
[SK7 proof](SK7-ACTUAL-CENTER-AGMON-BOUND.md); their evidence is in
[CHECKS.md](CHECKS.md).

## Primary mathematical readings

| ID | Source and version | Actual scope inspected | Mechanism used and limit |
| --- | --- | --- | --- |
| S1 | [NIST DLMF §18.18](https://dlmf.nist.gov/18.18), observed 2026-12-09 | Mehler formula 18.18.28, Hermite expansion and completeness statements in §18.18(i) | Exact Gaussian integral-operator eigenvalues in SK1. The Gaussian integration and parameter matching are written in our proof; no Wilson limit follows merely from quoting Mehler. |
| S2 | [NIST DLMF §10.40](https://dlmf.nist.gov/10.40), observed 2026-12-09 | Formula 10.40.1 and its fixed-order large-argument scope | Single-link Haar normalization and fixed-order Bessel limits in SK1 and SK5. No uniform-in-growing-order asymptotic is assumed. |
| S3 | Ichinose–Tamura, [arXiv:0905.3458v1](https://arxiv.org/pdf/0905.3458), primary author manuscript | Pages 5–8: harmonic-oscillator norm estimates, Theorems 3.1–3.2, Lemma 3.3's explicit Gaussian kernel and Gaussian-integration proof; displayed proof-method discussion in §4 | Compute the discrete Gaussian transfer exactly. We do not import a general Trotter-error theorem for the Wilson operator. Our fixed-graph Hilbert–Schmidt limit is proved from the actual Haar kernel and global magnetic localization. |
| S4 | [MIT 18.330 notes, April 2014](https://math.mit.edu/icg/resources/teaching/18.330/18.330-Apr-2014.pdf) | Page 61, tridiagonal Dirichlet eigenvalues and verification by the sine addition formula | SK2 applies that complete sine calculation to the exact original face-edge matrix. This is a fixed-graph cold limit, not a joint refinement theorem. |
| S5 | Nonnenmacher, [Introduction to Spectral Theory, September 2023, chapters 1–8](https://www.imo.universite-paris-saclay.fr/~stephane.nonnenmacher/enseign/Spectral%20Theory%202023%20chap1-8.pdf) | §8.1.2, Theorem 8.1.5 and its proof on pages 128–129; preceding form-domain formulation on page 127 | Min–max on a complete two-dimensional trial subspace in every physical center sector. The full proof was reread after an initial local trial derivation and before freezing the sector argument. Earlier standard min–max knowledge is credited; this is not represented as a new theorem from that source. |
| S6 | Simon, [Some quantum operators with discrete spectrum but classically continuous spectrum](https://math.caltech.edu/SimonPapers/158.pdf), Annals of Physics 146 (1983), 209–220, DOI [10.1016/0003-4916(83)90057-X](https://doi.org/10.1016/0003-4916(83)90057-X) | §2 transverse zero-point oscillator argument; §7 Lie-algebra model and Corollary 4 proof | SK4 derives the exact Wilson quartic tangent and gives a direct cyclic fiber proof of the explicit coefficient √2. Classical valleys can have discrete quantum spectrum. That general phenomenon is source-known, not claimed as new. The linked author PDF is not copied into this package. |
| S7 | Tosatti, [Extremal Sobolev Inequalities and Applications](https://cims.nyu.edu/~vt2234/minor.pdf), author notes | Euclidean Sobolev proof on pages 3–5: fundamental-theorem/Hölder Gagliardo–Nirenberg step and power substitution | SK5 derives a finite sphere Sobolev constant by an explicit finite-chart argument, then combines it with the exact cap volume and a newly written S3 square completion. The compact-manifold section could not be fully reopened; its full proof is not claimed read or imported. No sharp Sobolev constant is needed. |
| S8 | Kuwae–Shioya, [Convergence of spectral structures](https://doi.org/10.4310/CAG.2003.v11.n4.a1), Communications in Analysis and Geometry 11 (2003), 599–673; [author-uploaded primary full paper](https://www.researchgate.net/profile/Kazuhiro-Kuwae/publication/2283696_Convergence_of_spectral_structures_a_functional_analytic_theory_and_its_applications_to_spectral_geometry/links/5613c66408aea962a77feca7/Convergence-of-spectral-structures-a-functional-analytic-theory-and-its-applications-to-spectral-geometry.pdf) | Lemma 2.8 proof, pages 617–618; Definitions 2.11–2.13; Theorem 2.4's compact-convergence proof, pages 627–629; full Theorem 2.6 proof, pages 632–634 | SK6 pays asymptotic compactness using actual Wilson smoothing, then proves the fixed-space resolvent and spectral argument directly. Finite-h Wilson generators have noncompact resolvents, whose essential value vanishes. The publisher URL failed; the author-uploaded primary PDF supplied the inspected proof. |
| S9 | Klein–Léonard–Rosenberger, [Agmon-type estimates for a class of jump processes, arXiv:1309.3918](https://arxiv.org/pdf/1309.3918), DOI [10.1002/mana.201200324](https://doi.org/10.1002/mana.201200324); also opened the author-hosted CNRS manuscript | Hypotheses 1.1–1.2; complete Lemma 2.1 proof on PDF pages 6–7, including reversibility and cosh increment bounds; complete Lemma 2.3 proof on PDF page 9. Lemma 2.2 was only partially inspected and is not imported. | SK7 derives a new exact bounded Wilson Perron identity and pays its compact-group exponential moments and barrier directly. The source's full Euclidean/Finsler theorem, nondegenerate-minimum hypotheses and optimal exponent are not asserted for this quartic compact non-Abelian problem. |

The obstacle records in [TRIGGERS.md](TRIGGERS.md) identify the requested mechanism
before each substantive source return. S1–S3 jointly supported one SK1 attempt,
not three; late ETD38 SC5/SC6 overlap reduces that entire attempt to new count
zero. The covariance calculation, physical Hermite selection and theta
constant do not create replacement credit. Repeated source openings and numerical
verification count zero.

## Actual inherited Wilson input

The complete incoming ETD36 kinetic-tilt report was read from the initial pinned
repository snapshot. Its R1 proves directly from the Bessel Riccati equation

\[
\partial_\beta\log c_n(\beta)
\ge \frac{n(n+2)}{\beta(2\beta+n+2)}.
\]

SK5 reuses this proved inequality, integrates it at each fixed n, and derives
the resolvent bound needed for an actual Wilson smoothing map. The inherited
R1 itself receives no new event credit. The new part is the global compact
uncertainty estimate together with the paid transfer-to-Hamiltonian comparison,
which establishes an actual absolute Perron-loss order in the specified
three-link commutator geometry.

The same report contains the actual adjacent-square theta graph, strict beta=1,2
certificates and floating beta=4,8,16 diagnostics. SK1 independently derives its
complete physical cold limit; the old finite-beta diagnostics are credited and
were not independently recomputed in this stream. The original shared edge is
retained throughout. The subsequently fetched ETD38 SC5/SC6 already establishes
that theta cold-spectrum conclusion; both complete proofs and the main ETD38
report were read for late deduplication, and SK1 receives no new count.

Initial snapshot:
[fec2cdf76673dd65e90b7c738928c70026acb23c](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/fec2cdf76673dd65e90b7c738928c70026acb23c).
The mid-task and late concurrent intake and deduplication decisions are recorded separately
in [CONCURRENT-INTAKE.md](CONCURRENT-INTAKE.md).
The final PST20 main report, physical-time README/ledger and complete T1–T3
proofs were also read at head `78e72c35b4196e35c9c2e6ab08cae549f28554a4`
for a subsequent deduplication check. Their exact blob pins and differences
from SK2–SK7 are recorded there. This is zero-count proof intake, not an
independent audit of the entire concurrent packet or a new primary-source cycle.

## SciSpace discovery and unavailable readings

SciSpace was queried for: “How do rescaled Wilson plaquette kernels on compact
Lie groups converge to Gaussian or harmonic oscillator integral operators in
the weak coupling limit, with operator norm spectral convergence?”

Its returned material included compact-group heat-kernel work, oscillator
product-formula references, and unrelated recent claimed mass-gap papers. These
were discovery leads only. No mass-gap abstract or uninspected claim is used.
The mathematical proof intake used the primary Gaussian/operator and quantum
valley sources above.

A UBC compact-operator notes page initially opened but requested follow-up pages
did not. The final min–max proof record uses S5 instead. A compact-manifold
section of S7 failed to reopen fully; the finite-chart derivation is therefore
provided in our report. Beckner metadata was inspected during that search but
is not counted as a primary proof read. These access failures change neither
the analytic argument nor the evidence label.

## Reused three-lab and community scope cards

The root agent refreshed these pinned records; this stream subsequently read
their complete local scope/README text. The central source index owns their
retrieval provenance. Reuse adds zero ETD events and zero external-model calls.

| Record | Pin and local capture | Applicable scope in this stream |
| --- | --- | --- |
| OpenAI scope card | 231fff3d84657fd4e36282e32c099d048bbe6b68; ../sources/OpenAI-scope.txt | The stated discrete-cube result assumes independent symmetric noise and a uniform cube. It is not an available correlated Wilson contraction theorem. Only the scope card was read here, not its Lean proof or full paper. |
| Anthropic formal-math README | 6bb031d7ecd6f25331359cd20e5d4333f389da9b; ../sources/Anthropic-scope.txt | Distinguish pinned project statements, CI claims and actual comparator runs. This stream ran no Lean/comparator and does not adopt unrelated headline results as Wilson inputs. |
| DeepMind Aletheia README | cec5818b73529a492d37c2cdc09e45d21dd368a0; ../sources/DeepMind-scope.txt | Research-output/provenance and problem-routing scope. No Aletheia or other external model was invoked and no listed proof was silently imported. |
| Community navigation | [math20.org](https://math20.org/) and [oai-math-revised](https://mathcommunity.github.io/oai-math-revised/), root live openings 2026-12-09 | Navigation/provenance only. They do not verify SK1–SK7 or replace the primary mathematical proof readings above. |

Consequently this package does not claim a full three-lab mathematical proof
audit. Its six retained new proofs, SK2–SK7, are same-team analytic drafts with the exact, floating
and review evidence kept separate.
