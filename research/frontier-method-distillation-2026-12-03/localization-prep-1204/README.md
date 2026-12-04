# Preparatory research package: original physical localization susceptibility

2026-12-04. User requests a literature/deep proof-method distillation round BEFORE formal attack on uniform nonvacuum low-band COL-23. Prior Gaussian seam package: [COL-21–23](../gaussian-seam-1750/README.md). Original frozen stage target:
    int_0^beta(a) K_w(t) dt <= log(1/a) - beta(a)/4 + C,
uniform in actual normalized nonvacuum low-band physical w and required matched cutoff/volume family. No such bound is proved in this preparation. The goal is to exclude physical energies below a uniform positive scale, with actual continuum/phase/spectral identification; SU(2) only so far.

## Updated research and source scope

[SOURCE-REGISTER.tsv](SOURCE-REGISTER.tsv), [METHOD-CARDS-M30-M36.md](METHOD-CARDS-M30-M36.md). Four targeted OpenAI families (093,119,140,227) at the fixed Nov 25 head. Official Anthropic and Yang–Mills review heads unchanged. Read selected real TeX proof passages, in particular SK observation transfer (stop, f² tilt, exceptional cost), critical SK two mechanisms (spectral caps, signed replica reference), Gaussian prediction hierarchy, posterior-replica chain rule, cell correction and common-output thinning. Inspected SK stability/residual/terminal excerpts. This is deep targeted extraction, not independent verification of entire manuscripts, all 730 historical papers, or private model access. External search covered stochastic localization, Polchinski RG, covariance tails, Gaussian MMSE derivatives, gauge auxiliary fields and weak coupling; exact applicability limits in source cards. No new production release observed after 09:52:35 UTC.

## Preparatory mathematical tools

1. [FIXED-TERMINAL](FIXED-TERMINAL.md). Use the same terminal seam and magnetic augmentation H throughout the isotropic observation. Conditional sufficiency of Brownian bridge gives V(t)=ell+E Var(u|Z_t) with a CONSTANT local ell<=actual d=<w,(I-P)w>. Local cross covariance norm squared <=ell/4. Define aligned k(t)=E||horizontal Cov(u,m|Z_t)||²/(V-ell)<=the original K_w(t). Backward Gronwall with d as the local budget gives
       d >= exp(-J)/[sqrt(beta)/2+sqrt(1+beta/2)]² >= exp(-J)/(2+3 beta/2),
       J=int k or int K_w.
   Thus the earlier sufficient budget can be weakened to log(1/a)-log(2+3 beta/2)+C (O(log beta) instead of beta/4), without silently changing the original goal. Uniform collective estimate remains unproved.

2. [RICCATI-HERMITE](RICCATI-HERMITE.md). Mixed source covariance c, signal covariance C, centered mixed third tensor T. True dc=T dI-Cc dt, R'=E||T||²-2E c*C c. Joint Gram positivity gives relative rate g=R/V satisfying g'+g²<=E||T||²/V and gauge initial g(0)=0. Local product tensor part <=ell<=d by singleton/pair ANOVA; retain exact collective mixed terms. This is a negative-drift route, not a proven uniform production bound. Also derive exact all-order Hermite loss identity with F(s)=E_G E[w(X)|Z=sqrt(beta)s+G]:
       d=E|w(X)-F(S)|²+sum_(k>=1) beta^-k/k! E||D^k F(S)||².
   Thus every true soft state is close to one smooth gauge-invariant function of S with entire derivative hierarchy controlled by its original loss. Need actual collective geometric/anti-concentration estimate; smoothness alone not sufficient.

3. [CLOCK-AND-STOP](CLOCK-AND-STOP.md). General legal observation precision budget 0<=Bprec_t<=beta I, deterministic total beta I, retains terminal seam even for bounded predictable adaptive observation. Intermediate residual kernel positive, but nonlocal precision may break simple product geometry; gauge-equivariance and all remaining directions required. Exact Gaussian precision-step covariance, mixed-response and variance identities provide Polchinski/cap interface. SK-style stopped variance with additive d-priced local term and actual |w|² tilted observation law gives
       d >= [exp(-K)-Q^w(bad)]_+/(1+exp(-K) int exp(K_s) h(s)ds).
   Need relative weighted bad event O(a), not mere ordinary typicality. Stopped entropy identity and heat-diagonal readout give lawful estimates to attempt; no such uniform exceptional budget obtained.

4. [SPECTATOR-CONTROL](SPECTATOR-CONTROL.md). Exactly massive positive binary product with a fixed source eigenvalue and independently replicated spectator blocks (polynomial number in 1/a) gives worst posterior covariance integral >=2.1(beta-2)(1-o(1)) while log(1/a)=2beta+O(1). The same source has strictly positive physical mass and aligned rate sees no spectators. This is an abstract countermodel with trivial gauge and a different augmentation, NOT a disproof of the actual Wilson-specific K conjecture. It warns that the sufficient worst-operator bound may be overly strong. Keep original target and aligned alternative separate.

## Actual finite validation

[CHECKS.json](CHECKS.json), [check.mjs](check.mjs). Executed 21,652 exact finite rational assertions, all passed: 512 local product, 320 tower variance, 128 third tensor, 128 negative drift, 2,001 Hermite, 18,432 precision likelihood, 128 weighted bad, 3 spectator constants. Large count dominated by quadratic algebra over finite grids. No independent SDE proof verification, no Lean run, no new Wilson production, no sampled actual late physical state, no rigorous continuous sampler, no private model or new delegated agents. Script contains actual executed function; not separately invoked by Node. All analytic proposals await cold review.

## Formal attack gate (after this preparation)

A. First audit prior COL-21–23 and PRE-01–04; freeze the same original finite Wilson family and phase/physical spectrum. Reconcile exact source-aligned and worst K quantities. Use actual low-band w, not an arbitrary late-looking raw observable.
B. Primary target: derive original-action gauge-horizontal covariance or source-aligned mixed tensor production estimate, from a real multiscale decomposition of latent conditional means. Use exact Gaussian precision steps and only legal gauge-equivariant caps. Candidate proof needs a nontrivial Wilson-specific stabilization/relative curvature input, not a restated gap.
C. Prove source-square-reweighted exceptional control separately. At desired scale a use actual d or physical band heat-insertion budget; no free rare-event extrapolation. Try source-directional weak residual witnesses patterned after M30, with actual derivative and overlap cost, and keep negative drift.
D. Independent contradiction route: exploit the exact Hermite identity and gauge-invariant derivative constraints to show a normalized nonvacuum soft state cannot be almost flat on every physical coarse fibre. Need actual quantitative geometry/anti-concentration.
E. Maintain previous spectator/erasure/massive Gaussian scan/massless controls and full trace route. If an overly strong sufficient criterion fails, record which one, not a claim of no gap. Only a genuine common estimate across real refining volumes and matched physical states counts as stage success.

Main branch unchanged. No assumption Codex is currently running; archive is for resumption when available. No global novelty assertion.
