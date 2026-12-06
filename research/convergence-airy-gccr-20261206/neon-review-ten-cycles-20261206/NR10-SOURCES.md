# NR10 public retrieval and scope

Trigger recorded before retrieval in NR10-TRIGGER.json. Date 2026-12-06.

- Liggett and Steif, *Stochastic domination: the contact process, Ising
  models and FKG measures*, arXiv:math/0504530v1, 26 April 2005.
  https://arxiv.org/pdf/math/0504530
  Read Theorem 1.2 and its Section 4 proof, Section 2's sequential
  coupling (Proposition 2.3/Theorem 2.1), and Theorem 1.3's exchangeable
  mixture discussion. Extracted conditional exposure and the distinction
  between marginal moments and void probabilities. The Wilson proof
  NR3–NR5 is given directly; neither downward FKG nor contact-process
  assumptions are attributed to Wilson.
- Alexandru and Haymaker, *Vortices and monopole distributions in
  Z(2)×SO(3) lattice gauge theory*, hep-lat/0009013v1, 11 September 2000.
  https://arxiv.org/pdf/hep-lat/0009013
  Read the sign-variable/cube constraints on page 1 and the density
  report and scaling limitation on page 3. Corrected Neon's authorship
  attribution; no area law or continuum scaling result imported.
- SciSpace query: 'Which rigorous conditional-probability or
  stochastic-domination estimates control the absence of local defects
  in a Gibbs lattice gauge measure, rather than assuming defects form
  a Poisson process?' The returned mostly recent strong-coupling or
  conditional architectures did not supply the needed proof and were
  not used as theorem input.

Three-provider scopes were re-opened through GitHub this round:
- OpenAI math 231fff3d84657fd4e36282e32c099d048bbe6b68,
  lean/docs/215.md. Finite free-boundary two-dimensional O(n), n>=3,
  bounded nonnegative edge strengths, not an infinite-volume O(4) gap.
  https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/215.md
- Anthropic formal-math 6bb031d7ecd6f25331359cd20e5d4333f389da9b,
  README. Separate comparator statement, proof and actual CI scope.
  README refresh only; no upstream proof or Lean replay this round.
  https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/README.md
- DeepMind superhuman cec5818b73529a492d37c2cdc09e45d21dd368a0,
  aletheia/README. Provenance exceptions and generator/verifier discipline.
  Source index refreshed, not the underlying entire research corpus.
  https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/README.md

Existing public relative-normalization, failure-ledger and exact-evaluator
cards were reused. No private models, external Fable session or original
Neon computation was executed. The exact rational Wilson controls were
written and run anew in nr10_defect_checks.py.
