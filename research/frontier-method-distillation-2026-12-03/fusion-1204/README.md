# Codex handoff — 2026-12-04: three complementary tool groups

## Decision
Prioritize an independent whole-trace route (Q4) alongside the existing Ward late-state route. Do not merge this conditional research into accepted mass-gap theorems. Source cutoff: face-fibre 00:04:58 UTC and PR #1 followup updated 00:22:23 UTC, fixed 26bf8c5d833ce8783c861a80f3457c8ab7ff13fb. Existing official OpenAI and Anthropic repositories were rechecked at prior pinned heads.

## A. Whole-trace Q4 route [P0]
Read [MULTI-AXIS-PURITY.md](MULTI-AXIS-PURITY.md). A proved algebraic four-axis extension of the Haldane two-purity bootstrap. Recent independent exposition of the two-axis method: [CertifiedGaps spacetime bootstrap](https://sirui-lu.com/CertifiedGaps/explainer/); the four-axis extension is separately rederived here, not asserted to be unprecedented.
- Verify the common unnormalized physical positive transfer-moment representation on all four axes, including periodic seams, gauge projection, normalization, and trace class.
- On the actual isotropic trajectory choose one physical reference length ell; calculate certified simultaneous lower bounds for the four nested-shape ratios. Use the exact positive swap-seam identity or other rigorous existing purity/heat-trace tool, with the same action and local Haar normalization. Existing one-axis 4^3 time-ring data are not these inputs.
- Gate: four Q_i≥63/64 on each sufficiently fine cutoff at fixed aN→ell. No need to simulate large cubes if this holds. Then Q4 gives full finite-volume gap ≥log(64/42)/ell and vacuum purity tending to one in comparable shapes; invoke existing thermal-limit only after matching OS state and limits.
- If a seed fails, localize cause (center flux, thermal excitations, ratio uncertainty or physical scale); failure is not a gaplessness theorem. Try neutral sector only if common multi-axis projected moment identity is proved.

## B. Multi-fibre geometry [P0/P1]
Read [MULTI-FIBRE.md](MULTI-FIBRE.md), run fibre_rank.py. Exact nonzero rational Jacobians for 3×3, 3×4 and 4×4 patches give 3,5,8 directions beyond all basic-face information. Use 3×3 first to avoid exploding support. Use covariant regularized tangent projector Q_ε, not arbitrary nullvector signs.
- Keep both E_g copies of long-short rectangle orientation orbit, freeze target symmetry/zero momentum and correct Ward renormalization; test whether true propagation matrix fills previous kernel.
- Static rank != dynamic response; test on old data only as diagnostics, then fresh holdout. Retain complete score costs, and compare the same norm denominator, same phase and physical time.
- If E_g projected response still zero, try larger support/other geometries only after price and uncertainty identify the cause.

## C. Conditional energy price [P0 for the current noisy trial]
Read [ADAPTIVE-PRICE.md](ADAPTIVE-PRICE.md). Combine old-label conditioning with full score and central conditional costs, not full static score cost alone. Within a legal common local bundle, use C_b=(1−1/(2b))K+3G0/(2b) and weighted conditional Schur certificate. Full cost G0 and opposite-arm K are different, do not substitute. Fit on independent training, freeze weights, use simultaneous validation on the complete quadratic variational certificate, including near-null target directions. If conditional M vanishes, change tangent; if nonzero but price too high, change weights/geometry. Combine different spatial bundles only with exact cross-price or valid overlap budget.

## Reproduction
```sh
python3 -B purity_cube.py --self-test
python3 -B fibre_rank.py
python3 -B purity_cube.py --seeds 63/64 63/64 63/64 63/64 --physical-time 1
```

JS exact rational and modular calculations already executed: 10404 rational checks, eight modular determinant checks, all pass; see [FUSION-CHECKS.json](FUSION-CHECKS.json). The Python entry points were written but not independently executed in this turn; a first, unnecessarily large exact-rational toy loop timed out and was reduced. No Lean build, no new Wilson production chain. The 4D theorem and local geometric consequences have been derived analytically with explicit hypotheses, not externally peer reviewed.

## Provenance
- [OpenAI Haldane full bootstrap](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/build/bootstrap.tex)
- [Anthropic ISP construction](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/paper.tex)
- [Previous distillation](../METHOD-CARDS-1204.md); [prior transfer](../YM-TRANSFER-1204.md)
- Lüscher transfer lecture [Les Houches](https://luscher.web.cern.ch/luscher/lectures/LesHouches88.pdf); [Osterwalder–Seiler](https://doi.org/10.1016/0003-4916(78)90039-8). No claim of exhaustive novelty search.
