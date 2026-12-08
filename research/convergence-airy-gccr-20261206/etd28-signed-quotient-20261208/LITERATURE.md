# ETD28 source audit: signed quotients, topology and exchange

Date: 2026-12-08. Reader: the `literature_exchange` sub-agent in this session.
Scope: source retrieval and restricted method distillation. This file does not
certify the complete source proofs, count literature searches as ETD cycles, or
claim that an external Claude/Gemini model reviewed ETD28.

## 1. Five mathematical sources actually checked

### L1 — Twist information survives the centre quotient

**Philippe de Forcrand and Oliver Jahn, _Comparison of SO(3) and SU(2) lattice
gauge theory_, Nuclear Physics B 651 (2003), 125–142.**

- Primary: <https://arxiv.org/abs/hep-lat/0211004v3>;
  <https://arxiv.org/pdf/hep-lat/0211004>.
- SciSpace discovery record:
  <https://scispace.com/papers/comparison-of-so-3-and-su-2-lattice-gauge-theory-ptvcz9bfd7ty>.
- Read: sections 2–4, especially equations (16)–(20), and section 6's definition
  of twist free energy.

The plane product of `sign Tr_F U_p` is unchanged by individual centre changes
of link lifts: each link occurs twice. Equation (16) averages this product over
parallel planes, giving an SO(3) observable. Thus forgetting the signs of SU(2)
lifts does not automatically erase centre-flux information. However lattice
monopoles allow different parallel planes to disagree; the averaged observable
can lie strictly between −1 and +1. The paper explicitly discusses this
ambiguity and an admissibility restriction that removes it, but does not impose
that restriction in its simulations.

**ETD28 use.** Inspect retained closed surfaces after band integration. A
centre-invariant statistic is a candidate detector, not automatically an exact
sector label on unrestricted Wilson configurations. Quantify its error under
the same actual marginal measure. Gauge invariance and invariance under the
specific ETD27 band transformations must each be checked separately.

### L2 — Conditional sublattice integration is exact; decay is separate

**Martin Lüscher and Peter Weisz, _Locality and exponential error reduction in
numerical lattice gauge theory_, JHEP 09 (2001), 010.**

- Primary: <https://arxiv.org/abs/hep-lat/0108014v1>;
  <https://arxiv.org/pdf/hep-lat/0108014>.
- SciSpace:
  <https://scispace.com/papers/locality-and-exponential-error-reduction-in-numerical-1wzklwoq15>.
- Read: section 3, equations (3.6)–(3.11), and the algorithmic distinction at the
  start of section 4.

With boundary spatial links fixed, interiors of Wilson-action time slices
decouple. The sublattice expectation remains a function of its boundary links;
the outer expectation still integrates the correlated boundaries. Nested
conditional integration gives exact identities. The decay estimate (3.11) is a
separate confinement input, established there in the strong-coupling setting
and otherwise motivated numerically. The numerical illustration is SU(3).

**ETD28 use.** This supports the conditional-integration architecture and a
Rao–Blackwell diagnostic. It supplies neither unconditional independence of
bands nor a lattice-spacing-uniform contraction for SU(2). Increasing the number
of thin slices does not create the missing physical decay estimate.

### L3 — Replica differences isolate connected correlations

**Martin Hasenbusch, _A variance reduced estimator of the connected two-point
function in the presence of a broken Z2 symmetry_, Phys. Rev. E 93 (2016),
032140.**

- Primary: <https://arxiv.org/abs/1512.02491>;
  <https://arxiv.org/pdf/1512.02491>.
- SciSpace:
  <https://scispace.com/papers/variance-reduced-estimator-of-the-connected-two-point-3jkuajw4hg>.
- Read: section II, especially equations (2)–(4), and model definitions.

For two independent copies of one probability law, the correlation of replica
differences is twice the connected correlation. An auxiliary Ising exchange
variable gives a cluster estimator for the Blume–Capel model. The exchange
update alone is nonergodic and is supplemented by single-system updates.

**ETD28 use.** The valid transplant is the replica-difference identity and exact
averaging over exchange symmetries. A particular spin-model bond activation
law is not a non-Abelian gauge-theory law. Gauge-coordinate locking of raw
links remains a separate obstruction; a graph's large connected component is
not by itself evidence of a long physical correlation length.

### L4 — A gauge-theory switching lemma exists, but for Z2 surfaces

**Malin P. Forsström and Fredrik Viklund, _Current expansion and couplings for
Ising lattice gauge theory_, arXiv:2502.19942v2 (17 November 2025).**

- Primary: <https://arxiv.org/abs/2502.19942v2>;
  <https://arxiv.org/pdf/2502.19942>.
- SciSpace retains the earlier title:
  <https://scispace.com/papers/a-current-expansion-for-ising-lattice-gauge-theory-p64lveiozpq7>.
- Read: model definitions, Theorem 1.1, Lemma 1.2 and the ensuing remark on
  inhomogeneous plaquette couplings.

The random currents live on plaquettes; their sources are edge loops. The
switching condition is existence of a subcurrent with the prescribed source,
so the geometric object is a surface, not an ordinary path. The expansion and
switching identity hold at every positive inverse temperature, but the cited
decay conclusions have specified small/large-coupling regimes. Nonnegative
scalar weights and mod-two source constraints are essential to this argument.

**ETD28 use.** Preserve the surface/source condition in any exchange audit.
Do not replace it by unqualified pairwise connectivity. The exact Z2 result
does not supply positivity or a switching bijection for SU(2) character
intertwiners and their signed recouplings. This is a useful control model, not
a proof of the SU(2) gate.

### L5 — Exact coarse representations can still have unmatched laws

**Takuya Kanazawa, _A theorem concerning twisted and untwisted partition
functions in U(N) and SU(N) lattice gauge theories_, arXiv:0805.2742v3
(8 January 2009).**

- Primary: <https://arxiv.org/abs/0805.2742v3>;
  <https://arxiv.org/pdf/0805.2742>.
- SciSpace:
  <https://scispace.com/papers/a-theorem-concerning-twisted-and-untwisted-partition-pa8l6w5qb5j3>.
- Read: introduction, definitions, Theorem 1 and the theorem's coupling
  discrepancy; the paper identifies further proof issues in its appendix.

The theorem relates ratios of partition functions across lattice sizes, with
a numerator/denominator coupling discrepancy. Its stated control is in a
thermodynamic limit. The Tomboulis–Yaffe inequality in the introduction requires
a specific volume-dependent smallness of the vortex free energy to obtain an
area law. Neither a formal ratio representation nor small parameter discrepancy
alone supplies the required uniform estimate.

**ETD28 use.** Maintain a single common probability law, actual normalizations,
and an explicit order of limits. An exact orbit identity can be an excellent
interface while leaving its signed average completely uncontrolled. In
particular, thermodynamic smallness cannot silently be changed into vanishing
at every fixed physical volume under cutoff removal.

## 2. Independent community criticism used as an adversarial control

**Keiichi R. Ito and Erhard Seiler, _Critical discussion of Tomboulis's approach
to the confinement problem_, PoS Confinement8 (2008), 034;
arXiv:0901.4246v1 (27 January 2009).**

Primary readable copy: <https://arxiv.org/pdf/0901.4246>.
Longer discussion: <https://arxiv.org/pdf/0803.3019>.

Sections 3–4 of the short paper isolate two relevant errors: a confinement
comparison that does not distinguish compact U(1) from SU(N) cannot be right
in the weak-coupling regime, and a local implicit-function solution does not
establish the global common interpolation parameter a ratio argument needs.
This is criticism of that specific proposed proof, not a theorem excluding
all absolute-value estimates in SU(2).

**Retrieval issue.** The atlas's <https://pos.sissa.it/077/034/> and its `/pdf`
endpoint returned access errors in this session. The arXiv copy was retrieved
successfully. No assertion is made that the atlas URL is permanently broken.

**ETD28 use.** Run the U(1), pure-gauge and fixed-volume controls before
promoting any proposed unsigned overlap bound. Do not regard a graph that
locks equally for abelian and non-Abelian flat fields as a confinement proof.

## 3. Public artifacts from all three labs: precise transplant limits

These are source-method checks, not external model dispatches or mathematical
endorsements of the current repository. No Lean kernel was run here.

### OAI-119-POSTERIOR — Preserve the actual binary channel

Pinned public source:

- <https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/119.md>
- <https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Sharp-binary-information-contraction-on-the-discrete-cube-September-24-2026/build/sections/capacity.tex>

Both files were retrieved through the GitHub connector. The scope document
concerns binary information under independent symmetric noise on a uniform
cube. The selected source lemma constructs a sign with prescribed conditional
mean, evaluates information in both posterior directions, and then uses
size-biased posterior weights. Its one-bit hypotheses include a uniform input
sign and a strictly interior affine conditional mean.

**Adaptation.** First identify the ETD quotient sigma-algebra and its true
posterior sign. Retain the actual prior weights. A Bayes-error or total-variation
identity can then be proved directly. Importing the cube contraction constant
would additionally require a proved comparison to the specified independent
noise channel; no such comparison is available here. Only the scope and this
selected lemma were inspected, not the whole family proof or Lean dependencies.

### ANTHROPIC-DAG — Separate statements, proofs and verification claims

Pinned public sources:

- <https://github.com/anthropics/fermats-last-theorem/blob/6e837e75355538c7f80bab5b956861e86c4eacc2/README.md>
- <https://github.com/anthropics/fermats-last-theorem/blob/6e837e75355538c7f80bab5b956861e86c4eacc2/FinalCheck.lean>
- <https://www.anthropic.com/research/formalizing-fermats-last-theorem>

The README and terminal checking file were read. The documented workflow
separates statement modules from proof modules, checks axiom dependencies and
matches a final statement against a comparator. The actual `FinalCheck.lean`
contains an axiom-printing guard and a conversion to Mathlib's FLT statement.
The source reports broader compilation and independent-kernel runs; those runs
were not reproduced in this session.

**Adaptation.** Keep the finite orbit algebra, lattice geometry, Wilson tail
estimate and continuum matching as distinct nodes. A successful algebra
certificate cannot mark the Wilson-probability node proved. This is a workflow
transplant; no number-theoretic conclusion is used in gauge theory.

### GDM-DYADIC — Scale counting needs a finite algebraic input

Pinned public sources:

- <https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/README.md>
- <https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/ACGKMP/ACGKMP.tex>
- <https://arxiv.org/abs/2602.10177v3>

The released ACGKMP prompt/response was read in full. For integer combinations
of `k` fixed real generators with coefficients bounded by `C`, it bounds occupied
positive dyadic intervals by
`(2k−1)(floor(log2(2kC+1))+2)`. The proof uses a bounded integer dependence and
a greedy multiplicatively separated cover. The repository's README explicitly
identifies two other illustrative outputs not produced by Aletheia; that
qualification must not be lost in attribution.

**Adaptation.** This can organize a *proved finite expansion* of signed
responses. It cannot discretize continuous Gram variables for free: one must
first pay approximation error, bound the generator count and coefficients, and
retain all cancellations. The general Aletheia generator/verifier/reviser
workflow supports adversarial proof revision but supplies no Wilson estimate.

## 4. Five obstacle-to-source routes for the coordinator

These rows are source maps. They count as genuine ETD cycles only after the
coordinator records the actual failed estimate and a substantive reattack.

| Obstruction | Source mechanism | Concrete reattack enabled | Unpaid input |
|---|---|---|---|
| Quotient assumed to erase twist | L1; OAI-119-POSTERIOR | Identify invariant observation and prove its posterior/Bayes-error relation | Wilson detector accuracy after the specified integration |
| Large band count treated as many independent trials | L2; ANTHROPIC-DAG | Condition on retained boundaries and disintegrate the exact common law | Physical-scale contraction rather than conditional factorization |
| Raw replica graph locks even for flat fields | L3; community U(1) control | Test exchanges after gauge-covariant integration and track the physical observable | A useful activation law for relative Gram action |
| Scalar switching transplanted to non-Abelian data | L4; GDM-DYADIC | Keep source surfaces and identify the missing positivity/cancellation term | Signed SU(2) intertwiner control and finite-expansion error |
| Exact comparison mistaken for a quantitative gap | L5; community common-parameter critique | Record the single-law signed statistic and explicit limit order | Uniform signed response plus source/spectral/continuum matching |

## 5. What was not found or not established

The retrieved literature does not furnish a theorem that solves the actual
four-dimensional SU(2) signed multiband-occupation gate. It also does not justify
a blanket assertion that *all* unsigned occupation estimates are impossible.
A detector-based obstruction must be proved for the precise retained
sigma-algebra and measure in this repository. Fixed physical volume and a
thermodynamic limit must remain distinct.

A useful additional control is the exactly soluble two-dimensional heat-kernel
torus: subdivision leaves its fixed-area partition function unchanged, so band
count by itself cannot force a nonzero fixed-area sector bias to vanish. Witten's
1991 source was located at DOI `10.1007/BF02100009`, but Project Euclid returned
only an iframe when the full PDF was opened in this session. Therefore this
file does not count an exact formula from that paper as a fully read source.
Any explicit heat-kernel calculation should be included as a separate derived
control with its normalization shown.

SciSpace was used for discovery, including its records for all five sources.
Primary manuscripts were used for the mathematical scope checks. Some broad
searches returned recent alleged full Yang–Mills proofs; their claims were not
adopted and no assessment of those manuscripts is asserted here.
