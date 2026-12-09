# NG source retrieval, read scope, and attribution

Date: 2026-12-09. These are public sources and direct derivations, not an
outside-model audit. Root handles the live three-laboratory/community refresh.
The existing ETD42 scope cards are reused: OpenAI actual-normalization and
formal-scope checking; Anthropic proof-dependency/failure provenance;
DeepMind generator/verifier/reviser; community errata checking. Their prior
pinned locators are in the repository file
`research/convergence-airy-gccr-20261206/etd42-thermal-boundary-coherence-20261209/SOURCES.md`.

## Primary mechanisms actually read

1. **Frédéric Ouimet, “A bridge between the circular and linear normal
   distributions,” arXiv:2312.17202v1, 2023.**
   [Full paper](https://arxiv.org/pdf/2312.17202v1).
   Read the definition/normalization, Theorem1 on printed p.3 and its complete
   proof on pp.4–5, equations8–10 through the end of the proof. Mechanism:
   expand the normalized log density, including the normalizer, then control
   a smaller bulk when exponentiating. The paper is circular; its stated
   spherical extension is not imported. Our SU(2) coefficients and optimal
   isotropic-affinity calculation are derived independently in REPORT §2.
   This is the NG1 reattack source and the explicit U(1) control.

2. **Claudia Schillings, Björn Sprungk, Philipp Wacker, “On the Convergence of
   the Laplace Approximation and Noise-Level-Robustness of Laplace-based Monte
   Carlo Methods for Bayesian Inverse Problems,” arXiv:1901.03958v4, 2020.**
   [Full HTML](https://arxiv.org/html/1901.03958v4).
   Read §2.2 Lemma1 and Theorem2 including the normalization proof; AppendixB.1
   bulk/domain/tail decomposition; §3.1 equations23–24, where a quadraticizing
   coordinate map transfers the error to its Jacobian. Only this mechanism
   is reused. The source's fixed-dimensional convergence theorem does not pay
   our increasing number of stars. NG2 uses an explicit global chord change
   of variables and independently calculates its Haar Jacobian; no general
   Morse-lemma constants are silently imported. The normalized square-root
   norm and tail bookkeeping also inform the NG1/NG2 proof.

3. **Donald J. Newman, “Rational approximation to |x|,” Michigan Mathematical
   Journal11 (1964),11–14.**
   [Original scanned paper](https://people.math.ethz.ch/~hiptmair/Seminars/RAP_22/NEW64.pdf).
   Read scanned printed pp.11–12 visually, including the explicit product,
   upper theorem(A), Lemmas1–2 and the complete upper-proof split. We use
   n>4, the product from1 to n−1 and error3exp(−sqrt(n)). The lower bound on
   rational degree is not used. NG3 makes the even rational approximant into
   an upper positive envelope for the exact Haar square-root Jacobian and
   pays the original joint normalization.

4. **Matus Telgarsky, “Neural Networks and Rational Functions,” PMLR70 (2017),
   supplementary material, §A.1, LemmaA.2.**
   [Author conference paper and supplement](https://proceedings.mlr.press/v70/telgarsky17a/telgarsky17a-supp.pdf).
   The product and positive-denominator argument were checked as a secondary
   presentation of Newman's construction. No neural-network approximation
   result, complexity theorem, or unpublished model capability is imported.

## SciSpace discovery and non-imported results

SciSpace was queried for rigorous vMF/tangent-Gaussian approximation and
Hellinger accumulation. The useful discovery record was
[Ouimet](https://scispace.com/papers/a-bridge-between-the-circular-and-linear-normal-1o6ka027ly).
It also returned Kent's1978 limiting vMF paper and high-concentration
statistical inference papers. Kent's abstract was checked at Cambridge; its
full proof was not accessible in this session, so no theorem from it is used.

A web search also found Kitagawa–Rowley, arXiv:2202.05192v2, on f-divergence
between vMF distributions, and Shun–McCullagh's high-dimensional Laplace paper.
Only discovery/introductory passages were inspected; neither supplies a
claimed proof input. The quantitative constants in this packet are derived
from elementary SU(2) Haar calculus and Gaussian moments.

## Repository mechanisms reused at zero new-event count

- `ETD27-SIGNED-GRAM-MULTIBAND-ORBIT.md`, R2–R3: exact original Wilson private
  stars, all exterior labels/sources, and source restrictions.
- `ETD42-THERMAL-BOUNDARY-COHERENCE.md`, §§4–6 and packet OPEN-INPUTS: fixed-graph
  cold order does not justify growing physical geometry or physical-time
  approximation.
- `etd42-thermal-boundary-coherence-20261209/SOURCES.md`: pinned laboratory
  scope cards. Reading/refresh and reusing them add zero events.

No inherited energy/RP/occupation theorem is needed for NG1–NG3. No full
external proof corpus, Lean kernel, Gibbs sampler or original four-dimensional
physical spectrum was evaluated.
