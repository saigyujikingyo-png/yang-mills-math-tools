# CARD-YMG-CHIRAL-RP — source intake and bounded adoption

2026-12-06. Reader: `/root/etd12_chiral_repair`, a separate same-team research agent. This is source inspection and analytical scope review, not a new external Fable audit, native Lean build, Comparator replay, or verification of the underlying chiral physics.

## Pins and files actually read

Assessment repository: [yang-mills-group/chiral at d90e1031fbd7cd06372bf359678e60bb92065533](https://github.com/yang-mills-group/chiral/tree/d90e1031fbd7cd06372bf359678e60bb92065533). GitHub ref lookup gave this current main SHA. The repo's last push was recorded on 2026-11-25. The source archive assessed is [OpenAI-chiral-20261115 at 986dd35e0c0c930b90b0cd5886fb066ff7126be0](https://github.com/yang-mills-group/OpenAI-chiral-20261115/tree/986dd35e0c0c930b90b0cd5886fb066ff7126be0).

Read in full:

- [docs/assessment-1.tex](https://github.com/yang-mills-group/chiral/blob/d90e1031fbd7cd06372bf359678e60bb92065533/docs/assessment-1.tex), including Appendix A; blob 522596b83cbfabb228f8975562153e1d37730bcd. The assessment receipt records TeX SHA-256 b6c63f7ef7d0a639266ef2cc64ac8bc67d2577b2e65b15e1bbaa40d6c1d2e5da.
- [docs/su5-reflection-positivity-trace.txt](https://github.com/yang-mills-group/chiral/blob/d90e1031fbd7cd06372bf359678e60bb92065533/docs/su5-reflection-positivity-trace.txt), blob 44d95df3e427a9ba807602985fcd5090dbabf61f. Receipt SHA-256 7d931bad0582468a4d47258b5bae846f1beaf4eb283df3506c9dac594bf91f79.
- [docs/su5-review-checks.py](https://github.com/yang-mills-group/chiral/blob/d90e1031fbd7cd06372bf359678e60bb92065533/docs/su5-review-checks.py) and its JSON output.
- [docs/su5-comparator/README.md](https://github.com/yang-mills-group/chiral/blob/d90e1031fbd7cd06372bf359678e60bb92065533/docs/su5-comparator/README.md), acceptance.json, controls.json, docs/README.md, and the top README.
- Original [YM/SU5/FiniteGaugeData/Marked/Journey/Roll.lean](https://github.com/yang-mills-group/OpenAI-chiral-20261115/blob/986dd35e0c0c930b90b0cd5886fb066ff7126be0/YM/SU5/FiniteGaugeData/Marked/Journey/Roll.lean), not merely the excerpt quoted in the assessment.

## Exact RP scope

At a finite cutoff the verified route in the trace uses an auxiliary donor regulator `Q`, distinct from the actual trajectory `X`. `Ignite.solder`/`collector` read the donor; `compass`/`listen` read the actual trajectory. `Smokestack.Metered.fund` states positivity for even observables supported in a buffered band satisfying admissibility conditions. It is not a positivity theorem for arbitrary weights on the original full Weyl-field algebra at finite spacing.

`Roll.rate` compares the two NORMALIZED marked expectation functionals for an admitted `TestFamily`, using its paid envelope. The estimate tends to zero along the UV cutoff, subject to a volume-dependent entry threshold. `Roll.both` selects common limits. `Praise.lamp` passes positivity through UV and then period limits; `Praise.matrix` turns it into finite-family PSD. `Tower/Reflect.I_axial` already permits RP after the UV limit at fixed volume when torus support fits. Finally `Legion.duo_positive` identifies limiting reflection matrices with Gram matrices on the allowed positive-slab word domain `Posy`.

The logical chain is therefore:

    admitted buffered auxiliary positivity
    + paid actual/auxiliary normalized marked comparison
    + admissible limits
    => limiting RP on the specified observable algebra.

Neither the appendix nor `Roll.lean` supplies a statement for arbitrary quenched magnetic defects, nonsymmetric repair filters, all positive endpoint tilts, or arbitrary signed Wilson couplings. The finite-support/observable identification and the physical relation of the chiral measure remain open review issues in the assessment itself. We did not reconstruct every dependency below `Y.thaw` or independently establish the SU(5) RG construction.

## What the representation diagnostics actually test

The script expands polynomials in four arbitrary Cartan coordinates with the fifth fixed by tracelessness. It checks quadratic trace factors for wedge^2(5), conjugate fundamental, and adjoint, and cancellation of the cubic trace for 10 plus 5bar. With conventional normalization it gives T(10)=3/2, T(5bar)=1/2, C_adj=5, and 55/3-4=43/3 for three left-handed generations. The script explicitly disclaims any independent chiral path-integral, gauge-measure-invariance, loop-integration, or RG validation. It contains no frozen-frustration RP diagnostic.

## What Comparator actually tested

The recorded theorem is `ChiralSU5.exists_interacting_three_generation_theory_with_exact_running`. Acceptance is recorded at 2026-11-25 01:27 UTC. The logs report 16,523 source files and con-ron verified-mode acceptance of 222,008 declarations, with the Lean default kernel also accepting. Permitted axioms are propext, Classical.choice, and Quot.sound.

Seven controls test: a valid proof, statement mismatch, definition mismatch, forbidden axiom, sorryAx, forced external-checker failure, and sandbox containment. They test verification infrastructure and specification matching; they are not seven physical tests of the proposed chiral theory.

The source build/export used macOS Lean 4.32.0; replay used Linux Lean 4.35.0. It did not rebuild the source on Linux. Fresh reference and solution hashes differ from supplied hashes despite matching byte counts; the reason is unresolved. The assessment editing receipt explicitly says it performed no new Lean or Comparator run. This research turn likewise did not run those systems.

## Operation that can be adopted

Use an explicitly normalized marked comparison between an actual and an auxiliary law, with one fixed admitted observable/selector and a stated limit order. This is precisely the form needed by P1-MARKED-RENORMALIZED-RESPONSE; it does not bypass that gate. For a finite actual Wilson block, CR3 supplies one elementary paid comparison window for weighted repair support and arbitrary positive EXTERIOR sources, while retaining all center denominators. CR2 exposes the extra boundary payment if the selector is moved during interpolation.

## Independent disposition

| Claim or intended use | Disposition | Reason |
|---|---|---|
| Audit normalized marked expectations and donor/actual distinction | ADOPTABLE | Explicitly displayed by the actual source definitions and `rate`/`paid` |
| Transfer RP after a paid comparison and admissible limits | PARTIAL for our target | Useful architecture, but the comparison and observable correspondence must be established for our SU(2) Wilson law |
| Chiral appendix gives exact arbitrary frozen-frustration finite-cutoff RP | REFUTED-FOR-TARGET | Appendix expressly limits finite-cutoff RP to auxiliary buffered even tests; CR1 gives a new weak positive center-source obstruction |
| Representation script proves quenched/source RP | REFUTED-FOR-TARGET | It only computes representation polynomials and coefficient arithmetic |
| Comparator acceptance certifies source physics or physical mass gap | REFUTED-FOR-TARGET | It matches formal definitions and checks proof terms; reviewed target excludes mass gap/confinement and leaves interpretation questions |

The overall card is PARTIAL, not globally REFUTED. Its legitimate normalized-comparison mechanism has been used in the current chain. No human-review status beyond the inspected documents is inferred, and no access to unpublished internal-model reasoning is claimed.

## Sources for the return chain

- [Jaffe–Janssens, Reflection Positive Doubles, arXiv:1607.07126v1](https://arxiv.org/pdf/1607.07126v1), IV.10 and V.10, with IX.1–2 on gauge fields. These give cross-reflection cone requirements; V.10 needs the stated factorization/nondegeneracy hypotheses and concerns all nonnegative inverse temperatures.
- [Burchardt, Algebras with two multiplications and their cumulants](https://doi.org/10.1007/s10801-019-00898-3), sections 1.1–1.2, ordinary and conditional log-Laplace cumulants. The CR2 moving-selector payment is derived here, not quoted as its theorem.
- [Faria da Veiga–O'Carroll, arXiv:1903.09829v2](https://arxiv.org/pdf/1903.09829v2), section III and Lemma 1 proof. Its free-boundary stability statement is not silently extended to arbitrary sources.
- [Chatterjee, arXiv:1602.01222v6](https://arxiv.org/pdf/1602.01222v6), Theorems 7.1 and 8.1: small Haar neighborhoods pay the denominator; the normalized action-moment identity pays a tail. CR3 independently restores actual SU(2) boundary/twist/source bookkeeping and then converts action into relative minimum-repair support.
