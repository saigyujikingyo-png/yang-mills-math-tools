# Public mathematical methods: navigation increment

Reviewed 2026-12-06. This is a source-detail supplement to the root `AGENTS.md` → `RESEARCH-WORKFLOW.md` → `RESEARCH-SOURCES.md` / `RESEARCH-STATE.json` navigation added in commit `e4dfe630c25b7db3dbd23bbcaa23f0fe70e74f49`. Those entry documents were read during this task. It does not create a parallel research protocol or replace the existing ETD/source cards and Wilson proof attack. The previously completed source audit is [PUBLIC-METHOD-SOURCES.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/research/convergence-airy-gccr-20261206/research/convergence-airy-gccr-20261206/event-rg-20261206/PUBLIC-METHOD-SOURCES.md).

## First route by the failed operation

| Current obstruction | Read first | Extractable operation | Unpaid requirement in our problem |
|---|---|---|---|
| An approximate finite optimization result lacks a rigorous error budget | G1, then `AFFINE-ENTROPY-CERTIFICATE.md` | Exact affine feasibility; cancel the constraint row span; certify the remaining entropy gradient residual | Actual positive block weights and proved Wilson marginal/support constraints |
| Products of nonuniform positive block bounds lose their common structure | G2, Lee–Seo §3.1 | Homogenize a positive polynomial; use a log-convex set of supporting-plane coefficients; take coordinatewise geometric means | A genuinely positive polynomial representation and the direction of the desired comparison |
| A verifier rewards an inadmissible or numerically invalid candidate | C1 | Validate the full admissible domain before scoring; reject solver failures; preserve the exploit as a regression example | A checked theorem connecting the evaluator to the actual target |
| A long research loop keeps revisiting disproved claims | G3 and the existing Anthropic process card | Separate generator, critic and reviser; bounded attempts; document intended statement, provenance and failed branches | Independent proof review; a model's own approval is not a proof checker |
| A relative partition estimate pays an extensive normalization or a global-good event | O1, existing RG-MATCH / LOGDET-MARK cards | Common labels and scalars; mandatory local bad inventories; joint failure prices; full winding records | Uniform Wilson linked-activity bounds, not just Gaussian estimates |

The present return-to-research target remains **joint block integration / residual non-Abelian cycle weights on the actual Wilson measure**. An entropy or polynomial card is activated only when its hypotheses can be attached to that target.

## Fixed source revisions

| Source owner | Revision inspected | Revision date | Exact material read here |
|---|---|---|---|
| Google DeepMind, `alphaevolve` | [`c42694909d50f92cb01c2d50916f022b1c7e74d1`](https://github.com/google-deepmind/alphaevolve/tree/c42694909d50f92cb01c2d50916f022b1c7e74d1) | 2026-11-11 | README; selected code and introductory cells in `omega/verification.ipynb`; the exact feasibility and residual routines below |
| Google DeepMind, `superhuman` | [`cec5818b73529a492d37c2cdc09e45d21dd368a0`](https://github.com/google-deepmind/superhuman/tree/cec5818b73529a492d37c2cdc09e45d21dd368a0) | 2026-12-03 | `aletheia/README.md`; the released LeeSeo26 raw outputs; selected sections of the March 16 Aletheia report |
| Jaehyeon Seo, `multivar-indep-formalize` | [`dd53359a6350cdf748976afd2978178cc8de3245`](https://github.com/thegreatseo/multivar-indep-formalize/tree/dd53359a6350cdf748976afd2978178cc8de3245) | 2026-04-19 | README, `MainTheorem.lean`, toolchain (`leanprover/lean4:v4.28.0`); not the entire dependency graph or kernel replay |
| Daniel Carter, `sidon` | [`a68392c2acacb5883c530596e176e3eb4ba46c69`](https://github.com/dcartermath/sidon/tree/a68392c2acacb5883c530596e176e3eb4ba46c69) | 2023-10-30 | README; `verify.py` interface and linear-program solver-status branches; no full run |

Pinned commits date the inspected snapshots, not necessarily the first discovery or publication. The Sidon code snapshot predates the later AlphaEvolve collaboration; do not label it as the revised post-exploit verifier.

## G1 — constrained entropy certificates from AlphaEvolve

**Primary source:** [official notebook](https://github.com/google-deepmind/alphaevolve/blob/c42694909d50f92cb01c2d50916f022b1c7e74d1/omega/verification.ipynb). The general agent paper is [Novikov et al., arXiv:2506.13131v1](https://arxiv.org/abs/2506.13131v1), 2025-06-16. That paper documents the evolutionary coding/evaluation architecture; the later pinned notebook is the source of this particular certificate.

**Code entry points:** `require_distribution` enforces exact normalization and positive entries; `require_same_marginals` compares all selected marginals exactly; `compute_max_derivative` bounds the discrepancy between log candidate weights and a sum of marginal multipliers. The root and recursive evaluations use this discrepancy in a maximum-entropy penalty. The published notebook separates optimizer parameters from a final verification path.

**Transfer delivered:** FE1–FE4 in `AFFINE-ENTROPY-CERTIFICATE.md` independently prove the finite affine entropy identity and a quadratic residual budget. The included executable uses rational series bounds for logarithms. Its output is a certificate for a specified finite feasible set, not a theorem that the Wilson law belongs to that set. Same marginals alone do not control correlations; the accompanying four-state countercontrol makes this explicit.

**Evidence ceiling:** we inspected selected verifier code; we did not replay the full matrix-multiplication construction, audit its entire numerical-library error model, or use its reported exponent as a theorem in Yang–Mills. The source's floating-logarithm guard is not silently inherited by our adapter.

## G2 — positive polynomial duality, with an actual correction trail

**Final mathematical source:** Joonkyung Lee and Jaehyeon Seo, [*Lower bounds for multivariate independence polynomials and their generalisations*, arXiv:2602.02450v2](https://arxiv.org/html/2602.02450v2), 2026-08-05. Read §3.1, especially Lemma 3.4, and the remark after the proof of Lemma 3.3.

Their positive homogeneous polynomial is dominated by a linear form. Rescale coordinates using the ratio of two feasible coefficient vectors, apply Cauchy–Schwarz to the nonnegative monomial expansion, and obtain feasibility of the coordinatewise geometric mean. This supplies log-convexity of the supporting-plane coefficient set. It is a candidate for preserving positive block comparisons under products. Signed character coefficients do not satisfy the same hypothesis.

**Provenance matters:** [the released Gemini/Aletheia output](https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/LeeSeo26/LeeSeo26.tex) is an idea source. The final paper explicitly says it was incomplete; the authors independently replaced the proofs of log-convexity and the symmetric reduction. Read the corrected paper, not just the raw model response.

**Author-community formalization:** [Seo's repository](https://github.com/thegreatseo/multivar-indep-formalize/tree/dd53359a6350cdf748976afd2978178cc8de3245), assisted by Harmonic Aristotle, states `semiproper_multiaff_lower_bd` for a finite simple graph and nonnegative vertex fugacities. Its [main theorem](https://github.com/thegreatseo/multivar-indep-formalize/blob/dd53359a6350cdf748976afd2978178cc8de3245/MultivarIndepFormalize/MainTheorem.lean) includes an axiom-print command. We inspected the statement and proof file without replaying Lean. This is an author-maintained derivative, not an independent blanket verification of all Aletheia outputs or of gauge-theory transplants.

## G3 — Aletheia process: usable documentation, bounded claims

**Primary sources:** [Feng et al., *Towards Autonomous Mathematics Research*, 2026-03-16](https://math.berkeley.edu/~fengt/Aletheia.pdf), especially §§2, 5 and 6, and the [pinned output index](https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/README.md).

The report describes generator–verifier–reviser orchestration with a finite attempt limit and distinguishes autonomy, novelty, intended interpretation, and correctness. The public mathematical outputs and the published workflow are inspectable artifacts. They do not expose every internal model decision. Its reported cases of technically valid but unintended interpretations make statement fidelity a useful separate gate in our ETD loop.

**Minimal integration:** retain a named failed inequality and its countercontrol; use an independent critic; let the next revision change the mathematical input rather than only its presentation; record a no-solution result when the remaining input is unpaid. Existing ETD already does most of this, so this entry adds source provenance rather than another orchestration layer.

## C1 — community verifier feedback, with honest version boundaries

**Author account:** Terence Tao, [*Mathematical exploration and discovery at scale*](https://terrytao.wordpress.com/2025/11/05/mathematical-exploration-and-discovery-at-scale/), 2025-11-05, including the discussion with Daniel Carter and Tao's subsequent report. Tao describes an AlphaEvolve search exploiting a linear-program solver failure, followed by verifier changes and a renewed improvement. Read the comments by their named authors; anonymous comments are not mathematical evidence.

**Underlying code:** Daniel Carter's [Sidon verifier](https://github.com/dcartermath/sidon/blob/a68392c2acacb5883c530596e176e3eb4ba46c69/verify.py), for work with Zach Hunter and Kevin O'Bryant. Its inspected solver branches distinguish successful optimization from infeasibility and reject other status codes. The public snapshot dates to 2023 and does not prove which 2025 fixes were deployed.

**Transfer:** a scorer must reject wrong support, signs, parity, topology, normalization, dimensions, and solver status before comparing constants. Freeze the evaluator and preserve each exploit as a regression. The rigorous acceptance path should be independent of the heuristic search. No new Sidon bound is claimed or replayed here.

## O1 / A1 — reuse existing cross-lab material by operation

**O1: OpenAI collective relative comparison.** Reuse the already inspected [O(4) RG source at the existing pinned commit](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/build/sections/05-rg.tex), especially `lem:rg-reserve`, `lem:rg-joint`, retained inventories, and the matching discussion. The accompanying `06-comparison.tex` keeps a common completed reference before estimating relative errors. Our earlier source card records the volume restriction on its final estimate and the narrower family-215 Lean scope. The [public Yang–Mills relative determinant modules](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/AnalyticBridge/RELATIVE_LOGDET_TRACE) likewise teach subtraction with common keys and marked local changes, not an already-paid Wilson cycle bound. Do not repeat the broad source sweep when these exact operations suffice.

**A1: Anthropic workflow already inspected.** Reuse the [public zeta research report](https://www.anthropic.com/research/riemann-zeta), its linked process narrative, and the [formalization workflow report](https://www.anthropic.com/research/formalizing-fermats-last-theorem) through the existing source cards. These support failure-ledger and statement/proof-DAG practices; no number-theoretic result is transplanted as a gauge estimate.

**A2: optional cross-lab method route, not yet a callable lemma.** The [Anthropic black-hole research report](https://www.anthropic.com/research/claude-black-hole-physics), 2026-11-17, links the versioned [spinless modular-bootstrap manuscript](https://hexagonmath.org/2611.00174v1), 2026-11-07, and [OpenAI's sphere-packing chapter](https://cdn.openai.com/pdf/ten-proofs-oai.pdf). It reports reuse of the latter proof strategy. This round verified those primary links and read the bootstrap abstract/provenance, not its full proof or formalization. Its stated scope is a large-central-charge, spinless 2D CFT functional problem. Activate it only for a matching functional-class/positivity obstruction; modular invariance is not a supplied identity of four-dimensional Wilson theory.

## Future-agent entry points

Use the existing root documents. This supplement is indexed by `RESEARCH-SOURCES.md` and `RESEARCH-STATE.json`. FE1–FE4 entered as **PROVED-DRAFT**; root subsequently independently rederived the KL identity and the tilted-variance bound, inspected the rational implementation, and replayed its examples. The integrated finite statements are **REVIEWED**, with an accompanying **EXACT-FINITE-CERTIFICATE** for the displayed examples; see [INTEGRATION-REVIEW.md](INTEGRATION-REVIEW.md). Actual Wilson applicability remains **CONDITIONAL**. These statuses must not be collapsed into LEAN-VERIFIED or a closed physical gate.

Suggested short source-index text: “Selected DeepMind / author-community proof mechanisms: same-marginal entropy residual certificates; corrected positive-polynomial duality; verifier exploit/correction trail. Includes exact source revisions, read/replay scope, and a finite rational adapter.”

Recommended links from this supplement: the existing ETD ledger; the existing RG source cards; `AFFINE-ENTROPY-CERTIFICATE.md`; and the replay output. No new orchestration layer or background task is needed.

## This increment's completed work

- Fixed and inspected four repository snapshots and the relevant original papers/pages.
- Linked a concrete model-sketch → author-corrected-proof → author-formalization chain.
- Delivered FE1–FE4 and an exact-rational replay with inadmissibility and correlation countercontrols.
- Left the actual Wilson joint weight estimate and mixed winding summability on the research mainline.

`SOURCE-MANIFEST.json` records exact URLs, versions, read scope and cache-only inspection keys. Those upstream manuscripts and extracted notebook code are **not packaged in this repository**. The keys identify the author's inspection cache, not downloadable packet files or evidence that upstream proofs were replayed. Source ownership and licensing remain with the original authors.
