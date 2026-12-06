# AGENTS.md — Yang–Mills mathematical research / 跨模型研究入口

Read this file whenever entering the repository from a fresh chat or agent. 这是四维纯 SU(2) Wilson 杨–米尔斯研究项目的公共协作入口。

## Start here
1. [RESEARCH-WORKFLOW.md](RESEARCH-WORKFLOW.md): the mandatory event-triggered distillation (ETD) loop, failure tickets, proof promotion and review rules.
2. [RESEARCH-SOURCES.md](RESEARCH-SOURCES.md): searchable public OpenAI, Anthropic, Google DeepMind and community proof collections; source scope and relevant techniques.
3. [RESEARCH-STATE.json](RESEARCH-STATE.json): current branch locator and machine-readable gate/entry map. **Resolve the live research branch HEAD before starting**, then read its research README and the latest gate. Pinned hashes in the state are checkpoints, not a guarantee of the current head.
4. [METHODS.md](METHODS.md): existing released methods and exact Lean/scalar tools.
5. [CAPABILITY-CHAINS.md](CAPABILITY-CHAINS.md): typed capability-chain atlas and failure router. Check each input law, source weight, geometry and error budget before composing cards.

Active integrated research branch: [research/convergence-airy-gccr-20261206](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/research/convergence-airy-gccr-20261206). Integration/review discussion: [PR #1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1). Preserve parallel work; never force-push or merge unrelated branches automatically.

## Research contract
- Each active research turn must aim for at least five genuine ETD obstacle → public-source retrieval/distillation → substantive reattack cycles. The inner construct–adversarial-check–repair loop does not by itself count. Follow RESEARCH-WORKFLOW.md §8; record actual count and any shortfall, never fabricate obstacles or outside reviews.
- An explicit higher user quota takes precedence. The 2026-12-06 common-measure round requested and completed ten genuine cycles; its [entry](research/convergence-airy-gccr-20261206/ten-cycle-common-measure-20261206/README.md) and [ledger](research/convergence-airy-gccr-20261206/ten-cycle-common-measure-20261206/EVENT-LEDGER.json) distinguish three linked workstreams from independent review/replay, which do not add cycles. Carry forward the user's current quota and named gate rather than restarting from the default.
- Target: real isotropic four-dimensional pure SU(2) Wilson law; correct Perron normalization; fixed positive physical time and volume/refinement order; dense local-vacuum matching (or all required electric sectors). The physical continuum mass gap is **OPEN**.
- Start with a named quantitative open gate. Retrieve/reuse existing cards and counterexamples; prove or compute something that advances the same gate. Do not confuse equivalent criteria with proof.
- If blocked by scale failure, counterexample, uncontrolled integration, missing source law, or proof/certification failure, activate ETD: public-source retrieval across **all three labs + community + original mathematics**, distill a mechanism with exact assumptions, adapt to the gate, adversarially check, record and re-enter.
- Never replace the actual common Wilson measure by an independent surrogate without a paid comparison. Keep k,m twists, center labels, boundary charges, all relevant spectral tails, same-source weights and normalization. The U(1) Coulomb, massive Gaussian, rare slow modes and center/tunneling counterexamples are mandatory controls where relevant.
- Label each claim: PROVED-DRAFT, REVIEWED, EXACT-FINITE-CERTIFICATE, LEAN-VERIFIED (actual kernel run and scope), CONDITIONAL, NUMERICAL-DIAGNOSTIC, or OPEN/REFUTED. These labels are distinct. Cite exact public sources and pin commits/versions. A comparator with sorry is not a completed proof.
- No private model weights, unreleased reasoning, or unauthorized account access. Published prompts/outputs and public proof artifacts are valid sources. Do not claim another model ran merely because a handoff was posted.
- Write new mathematical research on an additive research branch with stable theorem IDs, hypotheses, proof, executable checks and open dependencies. Keep the released main certificate contents and release-manifest hashes unchanged; root guidance documents are a separate governance layer. Any future automated release must reconcile these documentation-only commits with its pinned publication baseline/allowlist.
- At round end, update the live gate index when appropriate, log actual commands/results and limitations, and link exact commits. Keep failures as reusable regression gates. Do not silently overwrite others' work.

No background execution is implied by this file. Apply the loop during active user-authorized research sessions. No claim of solving Clay is permitted without the complete mathematical chain.
