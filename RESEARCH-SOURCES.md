# Public mathematical research atlas / 公开数学成果与蒸馏导航

Curated 2026-12-06. Entry points, not an assertion that every listed result is correct or peer reviewed. This page is a living directory: refresh the links, versions, withdrawals and verification scope when an ETD ticket uses them. Use primary proofs, exact theorem statements and actual verification artifacts before deriving. Do not treat a model card or catalogue as a theorem.

## OpenAI — public internal-model mathematical results

| Source | Why it is useful / scope |
|---|---|
| [OpenAI math repository](https://github.com/openai/math) · [pinned Dec 5 snapshot](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68) | Full catalogue, preprints, TeX source, public reasoning summaries and Lean scopes. Results at different verification stages. |
| [CONTENTS](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/CONTENTS.md) · [overview](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/overview.tex) · [revision history](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/history.md) | Search by failure mechanism, family number and exact result; check later corrections. |
| [Public reasoning summaries](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68/reasoning_traces) · [Lean directory](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68/lean) | Released summaries only; comparator statements are not themselves completed Lean proofs. |
| [Oct 6 release](https://openai.com/index/sharing-ai-progress-in-mathematics/) · [Oct 26 academic collaboration release](https://openai.com/index/building-scientific-understanding-with-academic-communities/) | Research provenance and scope. |
| [Family 079: all-dimensional local smoothing](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Local-smoothing-for-the-Euclidean-wave-equation-October-25-2026) · [source sections](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Local-smoothing-for-the-Euclidean-wave-equation-October-25-2026/build/sections) · [Lean scope](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/079.md) | Coherent positive currents, quaternionic auxiliary Monge–Ampère, passive rank, Schur cancellation, boundary flux, critical shell and logarithmic propagation. Euclidean half-wave, NOT Wilson Markov time. |
| [Family 215: 2D classical O(n) decay](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exponential-decay-in-two-dimensional-classical-On-models-September-23-2026/build/sections) · [O(4) mass asymptotics](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/build/sections) · [Lean scope](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/215.md) | Fourth-order noncommuting rotations, sign clusters, joint integration, exact regulator comparison and winding ledgers. 2D model; Lean scope narrower than entire O(4) proof. |
| [Family 218: buffered Ising comparison](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Buffered-comparison-and-stopping-band-resolution-in-critical-Ising-September-23-2026/build/sections) · [Lean scope](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/218.md) | Common-pin likelihood ratios; ferromagnetic assumptions not automatic in gauge models. |
| [Family 119: binary information contraction](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Sharp-binary-information-contraction-on-the-discrete-cube-September-24-2026/build/sections) · [Lean scope](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/119.md) | Entropy reserve and observation noise. |
| [Family 093: dimension-free log-Sobolev for subgaussian log-concave laws](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/A-dimension-free-logarithmic-Sobolev-inequality-for-subgaussian-log-concave-measures-September-23-2026) | Convex fast-chart entropy control under actual hypotheses; no global gauge log-concavity claim. |
| [Four-dimensional YM independent review](https://github.com/yang-mills-group/YM/tree/319ecd5274241200b27bb5b143a59133fd670ea6) · [Oct 28 construction source](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) | Check construction scope, exact matched continuum theory. Mass gap remains open. Relative log-det, marked paths and connected activities are high-priority method sources; inspect hypotheses. |
| [Navier–Stokes release](https://openai.com/index/navier-stokes-solution/) · [ten advances](https://openai.com/index/ten-advances-in-mathematics/) | Public research/other methods, not imported Yang–Mills conclusions. |

## Anthropic — Claude/Fable public research and proof artifacts

| Source | Why it is useful / scope |
|---|---|
| [Anthropic research](https://www.anthropic.com/research) | Search public science/math results and subsequent revisions. |
| [Zeta progress, Aug 10](https://www.anthropic.com/research/riemann-zeta) · [formal-math repository, pinned](https://github.com/anthropics/formal-math/tree/6bb031d7ecd6f25331359cd20e5d4333f389da9b) · [expert concise note](https://assets.claude.com/23455459f8832d06bb175cc0f88d019aed962ef8.pdf) | Rank/inertia and moment techniques; reports improvement to a zeros-on-critical-line lower bound, NOT a proof of RH. Expert note discovered, not fully read in this update. |
| [Fermat formalization, Sep 4](https://www.anthropic.com/research/formalizing-fermats-last-theorem) · [pinned proof repository](https://github.com/anthropics/fermats-last-theorem/tree/6e837e75355538c7f80bab5b956861e86c4eacc2) | Proof DAG, separate statement/proof files, searchable dependency descriptions, formal statement matching. |
| [Black-hole/modular-bootstrap report, Nov 17](https://www.anthropic.com/research/claude-black-hole-physics) · [Hawking–Page preprint](https://hexagonmath.org/2611.00175v1) · [spinless modular bootstrap preprint](https://hexagonmath.org/2611.00174v1) | Cross-lab transfer of a sphere-packing proof technique, dual certificates, QFT-related methods. Inspect each precise theorem; report is not proof. |

## Google DeepMind — Gemini / Aletheia / Alpha research

| Source | Why it is useful / scope |
|---|---|
| [Accelerating mathematical and scientific discovery, Feb 11 2026](https://deepmind.google/blog/accelerating-mathematical-and-scientific-discovery-with-gemini-deep-think/) · [Aletheia paper arXiv:2602.10177](https://arxiv.org/abs/2602.10177) | Generator/verifier/reviser, literature tools, explicit failure and expert assessment. |
| [Aletheia public prompts and outputs, pinned](https://github.com/google-deepmind/superhuman/tree/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia) · [artifact index](https://github.com/google-deepmind/superhuman/tree/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/README.md) | Primary released mathematical output collection. README identifies exceptions not generated by Aletheia. |
| [FirstProof artifacts](https://github.com/google-deepmind/superhuman/tree/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/FirstProof) · [assessment arXiv:2602.21201](https://arxiv.org/abs/2602.21201) · [FirstProof community](https://1stproof.org/) | Research-level questions, candidate derivations and evaluation disagreements. Do not label all answers verified. |
| [Robust Markov chain mathematical input](https://github.com/google-deepmind/superhuman/tree/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/ACGKMP) · [paper arXiv:2601.23229](https://arxiv.org/abs/2601.23229) | Bounded dyadic scales and numerical/iterative optimization, candidate for GCCR scale control after checking actual theorem. |
| [Multivariate independence polynomial input](https://github.com/google-deepmind/superhuman/tree/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/LeeSeo26) · [paper arXiv:2602.02450](https://arxiv.org/abs/2602.02450) | Positive polynomial bounds, candidate for CB-3A/CB-4. Repository flags one illustrative non-Aletheia output. |
| [Formal Conjectures, pinned](https://github.com/google-deepmind/formal-conjectures/tree/e1528c85e79cbeb98f16943eeef9079c068c79e7) | Lean statements and comparator targets; generally NOT proofs, see project scope. |
| [AlphaEvolve, May 14 2025](https://deepmind.google/blog/alphaevolve-a-gemini-powered-coding-agent-for-designing-advanced-algorithms/) · [later impact](https://deepmind.google/blog/alphaevolve-impact/) | Search over candidate algorithms, numerical extremizers, counterexamples; evaluator and exact certificate must be separate. |
| [AlphaGeometry](https://github.com/google-deepmind/alphageometry) | Reproducible symbolic solver and geometry methods; not general RG. |
| [Gemini 4 Neon public model card](https://deepmind.google/models/model-cards/gemini-4-neon/) | Capabilities context only; no access to unpublished internal research implied. |

## Community navigation, simplifications, independent checks

- [ProofSearch](https://proofsearch.org/) · [open-source index](https://github.com/ProofSearch) · [public errata](https://github.com/ProofSearch/errata): cross-lab tracking, proof status, dependencies, withdrawals, correction reports. Automated catalogue readings must be checked against primary source.
- [Math20](https://math20.org/): visual map of the OpenAI collection, explanatory videos and primary paper links. Discovery/learning resource, not an independent verification stamp.
- [Xiangyu Wang: OpenAI's proof of local smoothing, harmonic analytic perspective](https://arxiv.org/abs/2611.30274v2): expert-oriented explanatory simplification of the quaternionic Hessian/determinant method. Use with original proof.
- [Yang–Mills independent assessment](https://github.com/yang-mills-group/YM): explicit proof scope and community review; follow the latest revision and preserve the mass-gap distinction.
- [Mathlib](https://leanprover-community.github.io/mathlib4_docs/) · [Lean community](https://leanprover-community.github.io/): theorem search, existing formal infrastructure. Check version and exact statements.
- [NIST DLMF Bessel zeros](https://dlmf.nist.gov/10.21.E15): primary formula reference for E3/STAR.
- [Tomboulis vortex/RG](https://arxiv.org/abs/0707.2179) · [Seiler critique](https://pos.sissa.it/077/034/) · [twist Fourier, de Forcrand/von Smekal](https://arxiv.org/abs/hep-lat/0107018): original gauge theory context and key U(1) obstruction.
- [Topological plaquette random-cluster model](https://doi.org/10.1007/s00220-025-05322-5): homological probability mechanisms, not a uniform bound on the SU(2) effective law.

## ETD-05 source additions — characteristic-two topology and community proof compression (2026-12-06)

| Source | Research use / verification scope |
|---|---|
| [Tomar, Homological percolation in characteristic two](https://hexagonmath.org/2611.00468v2) · [manuscript](https://hexagonmath.org/pdf/2611.00468v2) · [author-listed Zenodo v8](https://doi.org/10.5281/zenodo.24644636) | Manuscript version 8 dated Nov 28, 2026; Theorem A and Corollary B read, pages 2 and 6 visually checked. F2, q=2^r, equal-sided tori; uses electric-flux positivity to repair the characteristic-2 exclusion in Duncan–Schweinhart Theorem 8. Recent preprint, not independently re-proved. Directly relevant to ETD-05 CB-Z2; never transfer the q=2 statement to Bernoulli q=1 or a general SU(2) law without a comparison. |
| [OAI math community review](https://mathcommunity.github.io/oai-math-revised/) · [pinned community repository](https://github.com/mathcommunity/oai-math-revised/tree/a6ec047dee309f5e1348a0815e3249617edf8870) · [Proofweave family 079](https://proofweave.org/publications/openai-math/079) | Independent correction/reading groups, paper maps, explanatory versions and proof-status navigation. Consult original manuscript and actual verification before importing a theorem. |
| [Alpöge original note](https://alpo.ge/remark.pdf) · [Sernau and collaborators' compact/readable GRH proof](https://github.com/lsernau/grh-lean/tree/72fead102f663d5c7a407964a13dc0cf9d977207) · [readable dependency guide](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/GUIDE.md) | Public Claude-assisted November proof and compressed rewrite. Machine-check claims are not the same as a completed human exposition or Clay acceptance. Potential cards: theta-lift compositions, second-moment spanning, determinant exchange identities. Do not import number-theory conclusions into gauge dynamics. |
| [Rubinstein's independent checks and exposition](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/) · [GRH Polymath](https://terrytao.wordpress.com/2026/11/24/g-r-h-polymath/) · [public Polymath discussion](https://rh-polymath.zulipchat.com/) · [pinned independent proof map](https://github.com/nasqret/riemann-rev/tree/b44615af90e35c91d20138ca96b43fed674b274a) | Community extraction and simplification, source-linked theorem dependencies, and independent proof checks; partial expositions are not a substitute for full scope review. [Clay's Dec 4 status](https://www.claymath.org/news/millennium-prize-problems-update/) distinguishes formal verification and mathematical understanding/acceptance. |
| [AI Proved What?](https://aiprovedwhat.com/) · [What AI Found](https://whataifound.org/) · [Hexagon mathematical preprints](https://hexagonmath.org/) | Cross-lab and community discovery, including human-AI provenance and revisions. Secondary navigation, not theorem certification. |
| [DeepMind Aletheia released outputs](https://github.com/google-deepmind/superhuman/tree/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia) · [Google DeepMind public research](https://deepmind.google/blog/accelerating-mathematical-and-scientific-discovery-with-gemini-deep-think/) | Rechecked public source for generate/verify/revise workflow. The repository explicitly flags illustrative non-Aletheia outputs. Retain the original provenance of each output and paper. |

## How to use this atlas

### Inspected method increment: collective / neutral packet

[Selected DeepMind and author/community mechanisms](research/convergence-airy-gccr-20261206/collective-neutral-20261206/PUBLIC-MATH-NAVIGATION-INCREMENT.md): exact same-marginal entropy residual certificates from the AlphaEvolve verifier; the released Aletheia sketch → Lee–Seo corrected positive-polynomial proof → author formalization chain; and the Tao/Carter verifier-exploit correction trail. The [source manifest](research/convergence-airy-gccr-20261206/collective-neutral-20261206/SOURCE-MANIFEST.json) pins revisions and read/replay scope. A [finite affine entropy adapter](research/convergence-airy-gccr-20261206/collective-neutral-20261206/AFFINE-ENTROPY-CERTIFICATE.md) was independently derived, internally reviewed and replayed with exact rational controls. Previously inspected OpenAI relative-comparison and Anthropic failure-ledger cards are reused. No upstream full proof or Lean run is inferred from a link.

### Inspected method increment: five-cycle class/frame packet

[Public-source ledger](research/convergence-airy-gccr-20261206/five-cycle-class-frame-20261206/PUBLIC-SOURCE-LEDGER.md) records reuse of the pinned OpenAI actual-law/relative-normalization, Anthropic rank/failure/DAG, Google AlphaEvolve/Aletheia and community correction cards. New primary readings are Csiszár–Shields Theorem 3.2 (finite affine KL projection), Fuchs–van de Graaf Proposition 5 (classical affinity/TV), and Bandeira–Singer–Spielman polar/Gram/bad-vertex lemmas, with version-specific proof locations. The [five-cycle packet](research/convergence-airy-gccr-20261206/five-cycle-class-frame-20261206/README.md) supplies direct finite adaptations, hostile controls and actual exact replays; it does not import source-model physical conclusions or claim upstream Lean verification.

### Inspected method increment: ten-cycle common-measure packet

[Source guide](research/convergence-airy-gccr-20261206/ten-cycle-common-measure-20261206/PUBLIC-SOURCE-GUIDE.md) and [ten actual ETD events](research/convergence-airy-gccr-20261206/ten-cycle-common-measure-20261206/EVENT-LEDGER.json). Existing three-lab/community cards are reused with explicit scope. New targeted primary reads cover actual Doob weights, grounded path comparison, ground-state residuals, conditional Gibbs comparison, rooted relative cluster expansions, normalized lattice sublattice integration and exact SU(2) heatbath/representation formulas. Each source maps to a returned proof or countercontrol; finite controls and general comparison theorems are not Wilson physical input. The Grid Python Toolkit heatbath source is a lattice codebase, not an OpenAI GPT result. Inaccessible publisher proofs and the unhelpful SciSpace query are recorded in the packet rather than counted as verified evidence.

### Retrieval rule

Search by failed inequality rather than brand. First use the community map to locate a candidate mechanism, check withdrawals and errata, then read the actual paper/source proof and Lean scope. For each new source, record date, fixed ref, exact theorem/section, verified scope, adaptation cost and minimal counterexample in the ETD ticket. New derivations belong in the research branch, not in the source catalogue. No claim of exhaustive coverage; links are selected, public and intended to be extended.

### Inspected method increment: Neon intake and ten new common-measure returns

[New source guide](research/convergence-airy-gccr-20261206/neon-review-ten-cycles-20261206/PUBLIC-SOURCE-GUIDE.md)
and [ten new events](research/convergence-airy-gccr-20261206/neon-review-ten-cycles-20261206/EVENT-LEDGER.json).
The OpenAI 215 scope, Anthropic formal-math README and DeepMind Aletheia
index were freshly read with their pinned provenance; existing cards are
reused rather than presented as new private-model outputs. The OpenAI
scope allows nonnegative bounded nonuniform edges in its stated finite
2D theorem. Newly targeted primary mechanisms are parity I-projection/
sum-product, lower-tail conditional concentration, supported relative
cohomology, signed Peierls deletion, full connection energy, complete Lott
weighted curvature and actual conditional Gibbs avoidance. All return to
the actual common-measure gate; actual physical hypotheses remain explicit.

The [intake audit](research/convergence-airy-gccr-20261206/neon-review-ten-cycles-20261206/NEON-INTAKE-AUDIT.md)
corrects the 7.3% decoder threshold scope, hep-lat/0009013 attribution,
single-Hessian inference and unsupported probability promotions. No
Neon MC or upstream Lean replay is claimed.


Concurrent ETD09 arrived before this packet's publication. Its
[P1 mixed-response/reserve gate and the exact interval-affinity integration](research/convergence-airy-gccr-20261206/neon-review-ten-cycles-20261206/CONCURRENT-ETD09-INTEGRATION.md)
are preserved. Overlapping independent parity discoveries are explicitly
acknowledged; concurrent reviews and integration are not extra cycles.
The optimized affinity pays a change of skeleton, and the smoothed-source
alternative has different source-coverage hypotheses from the thermal trace route.

## ETD10 — marked UV response, representation projection, and local rough-field bounds

- [Chatterjee, leading Yang–Mills free energy](https://doi.org/10.1016/j.jfa.2016.04.032), HTML §§7–8: lower partition bound/action smallness. ETD10 derives its own twisted SU(2) thermal bound rather than importing the box theorem.
- [NIST DLMF §10.40](https://dlmf.nist.gov/10.40): fixed-order Bessel expansions used in the exact smooth-flux STAR stiffness calculation.
- [Background-field quadratic operators](https://qft.org/gauge-theories-standard-model/yang-mills-theory/background-field-yang-mills/), [chromomagnetic instability](https://doi.org/10.3390/sym15061137), [Landau heat-trace navigation](https://qft.org/courses/proper-time-determinants-and-thermal-traces/): reference Gaussian coefficient and local spectral structure only; ETD10 supplies explicit elementary proper-time and finite-torus remainder proofs. Not a full interacting determinant or nonperturbative Wilson RG theorem.
- [QCD on the lattice, universal beta coefficients](https://link.springer.com/chapter/10.1007/978-3-030-38207-0_5), §5.69–5.72: perturbative two-loop tuning; actual marked marginal matching still unpaid.
- [Alexandru–Haymaker sign monopoles](https://arxiv.org/abs/hep-lat/0009013), [Liggett–Steif sequential domination context](https://arxiv.org/abs/math/0504530), [Kennedy–Pendleton heatbath](https://doi.org/10.1016/0370-2693(85)91632-6): source mechanisms for ETD10 two-link conditional defect estimate. No import of FKG/independent monopoles, no continuum physical monopole claim. New R11 proof and all source scopes in [ETD10](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/edb0604cf5d0a705ed453b495078b2ac870aa65f/research/convergence-airy-gccr-20261206/ETD10-MARKED-UV-RESPONSE.md).

## ETD11 actual-law source return and concurrent review

The [new ten-return source guide](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/241e5a9ec6f9f4aa1fbd6b0f0731d2c38e42f05f/research/convergence-airy-gccr-20261206/etd11-actual-law-20261206/PUBLIC-SOURCE-GUIDE.md) records targeted SciSpace discovery, proof-reading locations, six adapted capability cards, a fresh public three-lab scope check, and community errata. Main useful mechanisms are joint-face open-set insertion, arbitrary-boundary Haar-cap normalization, covariant adjoint energy, complete Bessel representation tails, and matched-flat winding subtraction. The cards retain their original dimensional/law hypotheses; none imports an external Yang–Mills gap assertion.

The [concurrent topology review](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/241e5a9ec6f9f4aa1fbd6b0f0731d2c38e42f05f/research/convergence-airy-gccr-20261206/etd11-actual-law-20261206/CONCURRENT-ETD11-INTEGRATION.md) independently reads Biskup's closed-block chessboard proof and the repository parity-aware count; it also fixes the original-endpoint versus relocated-torus conditioning distinction and the logarithmic-refinement scope. A source-uniform density tail does not automatically extend an un-tilted RP/local-stochastic estimate to arbitrary endpoint sources.
