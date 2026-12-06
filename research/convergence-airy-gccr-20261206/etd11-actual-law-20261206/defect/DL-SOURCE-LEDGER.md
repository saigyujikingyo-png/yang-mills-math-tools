# Source and method ledger — DL1–DL3

Date 2026-12-06. Only public sources were queried. No private model,
unpublished result, external Fable/Neon session, or Lean execution occurred.
SciSpace search/extraction is discovery and scope assistance, not proof
verification. The primary passages below were opened and read separately.
No SciSpace-generated theorem claim is imported without a local proof.

## DL1: two-dimensional insertion exponent and uniform positive mass

Trigger file: DL1-TRIGGER.json, created before new retrieval. The candidate
joint-energy path had been considered; the unresolved step was a uniform
actual probability conversion and a sufficient two-dimensional exponent.

SciSpace query, tool `mcp__codex_apps__scispace_search`:

> How do uniform conditional finite-energy insertion bounds or compact-parameter Laplace principles control rare local defects in lattice Gibbs measures with arbitrary boundary conditions? limit:8

Relevant discovery: Bricmont–Lebowitz–Pfister (1979),
`on-the-equivalence-of-boundary-conditions-4279k78gkm`,
https://scispace.com/papers/on-the-equivalence-of-boundary-conditions-4279k78gkm.
Also returned a Georgii large-deviations item, not used as a theorem.

Primary proof read:

* David García-Zelada, *A large deviation principle for empirical measures
  on Polish spaces: Application to singular Gibbs measures on manifolds*,
  https://arxiv.org/pdf/1703.02680 (v3, 12 September 2018).
* Read §3.1 Lemma 3.1, Remark 3.6 pp.8–9 (positive open-set reference mass
  in an integral lower bound), and §4.1 varying-environment formulation.
* Retrieval refs: `turn194266036view1`, `turn454291503view1`,
  `turn454291503view2`, `turn454291503view3`.
* Operation extracted: retain the normalizer and positive reference mass
  instead of turning a low-energy trial point directly into probability.
* Adaptation: our finite compact parameter family admits a finite-cover
  proof, written in DL1 §3. The paper's many-particle large-deviation
  theorem is NOT applied to Wilson theory. All constants and the sharp
  conditional exponent are newly derived locally.

The Friedli–Velenik author-site chapter/index URLs attempted during this
search were unavailable; they are not represented as read proofs.

## DL2: arbitrary-exterior upper sparsity fails in actual Wilson geometry

Trigger file: DL2-TRIGGER.json. The obstacle was the missing upper estimate
after DL1's lower bound. A fresh SciSpace extraction used the Bricmont
paper ID above with the custom field **Exact comparison scope**, asking
for its energy-difference hypothesis, beta dependence and applicability
to conditional rare defects. Its answer separated fixed-beta equivalence
from a uniform-beta probability bound; it was not treated as a proof.

Primary source:

* Bricmont–Lebowitz–Pfister, *On the equivalence of boundary conditions*,
  Journal of Statistical Physics 21 (1979), 573–582,
  https://doi.org/10.1007/BF01011169.
* Author-hosted PDF:
  https://sites.math.rutgers.edu/~lebowitz/PUBLIST/bricmont_pfister_176.pdf.
* Read pp.575–576, definition (10), theorem and proof (12). The comparison
  keeps exp(±2 beta C) factors for the SAME event.
* Retrieval refs: search `turn133243676search5`, `turn133243676search6`;
  primary opened as `turn411334305view0`.
* Operation extracted: conditionals must retain the actual outer energy
  and event dependence. Identical local densities do not identify an
  exterior-dependent cube-charge event.
* New return: DL2 constructs two original-Wilson exteriors with identical
  two-link density but complementary charge events. It does not apply the
  infinite-volume equivalence theorem or infer either exterior is typical.

## DL3: actual marginal energy control plus weighted syndrome incidence

Trigger file: DL3-TRIGGER.json, created after the DL2 counterexample and
before the new SciSpace/web retrieval. Its target was the possible cheap
repair escape through near-zero trace faces.

SciSpace query:

> How do rigorous lower bounds on Wilson lattice gauge partition functions from Haar small balls imply weak coupling plaquette-energy bounds, and how does a Z2 lattice gauge monopole syndrome constrain any weighted local repair surface? limit:6

Selected discovery:

* `on-yang-mills-stability-bounds-and-plaquette-field-2kvfulhi` (duplicate
  record `on-yang-mills-stability-bounds-and-plaquette-field-25298cc9`),
  https://scispace.com/papers/on-yang-mills-stability-bounds-and-plaquette-field-2kvfulhi.
* Also returned `on-thermodynamic-and-ultraviolet-stability-of-yang-mills-23ytkl053l`
  and an unchecked paper claiming a complete mass-gap solution. Neither
  was imported or treated as established evidence.

Primary sources actually read:

1. Paulo A. Faria da Veiga and Michael O'Carroll,
   *On Yang-Mills Stability Bounds and Plaquette Field Generating Function*,
   https://arxiv.org/pdf/2205.07376, v2 dated 26 August 2024.
   Read §VI, Lemma 2 and Theorem 1 proofs (PDF pp.33–34), including the
   periodic-boundary lower bound. Refs `turn682726684view0`,
   `turn216820781view0`, `turn216820781view1`.
   Operation: quadratic plaquette action control → positive partition
   lower bound. Adaptation: DL3 proves its own elementary SU(2) Haar-cap
   estimate and uses finite-volume pressure concavity. No construction,
   spectral gap or sharp correlation result is imported.

2. Dennis–Kitaev–Landahl–Preskill, *Topological quantum memory* (2002),
   https://www.preskill.caltech.edu/pubs/preskill-2002-memory.pdf,
   https://doi.org/10.1063/1.1499754.
   Read §V A–B, equations (44)–(49), journal pp.4477–4478, on weighted
   same-syndrome repair and the combined error/repair homology criterion.
   Refs `turn682726684view1`, `turn216820781view2`.
   Operation: enforce the repair's exact boundary and distinguish total
   repair energy from a homology failure. Adaptation is elementary F2
   incidence on 4D cube boundaries. No independent-noise hypothesis,
   decoding algorithm guarantee or threshold is transferred to Wilson.

## Public model-method cards and evidence discipline

This line reused the repository's existing generator–verifier–reviser,
first-unpaid-step, and actual numerator/denominator bookkeeping methods.
The root agent refreshed the public OpenAI YM Running.lean scope,
Anthropic zeta23 README scope, and DeepMind Aletheia README scope during
this turn. This child did not reread those entire projects or claim a new
theorem imported from them. Their directory/provenance is held in the
root's common ledger. The new primary mechanisms here are identified
above; all three Wilson results are our own proof drafts.

## Review and execution provenance

* MON-INDEPENDENT-AUDIT.md: this child separately reviewed inherited R11;
  excluded from the cycle count.
* Root separately reviewed DL1's joint score, stationary path, compact
  uniformity and sharp exponent, and communicated provisional passage
  before final integration. This is same-team separate-agent review.
* `dl_exact_checks.py` ran successfully with Python standard library,
  seed 2026120611, exact Fraction acceptance arithmetic. Its source hash
  and genuine outputs are in DL-CHECKS.json / DL-CHECKS-STDOUT.txt.
* Neither finite checks nor source discovery upgrade the physical mass
  gap, fair class balance, or actual marked response gate from OPEN.
