# RMC-01 — Reference-box defect transport across the real Wilson refinement

2026-12-04. Distillation source (read technical sections at fixed commit):
- [OpenAI O(3), integrated comparison](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026/build/sections/comparison.tex), blob 4cdf76b31a3d789f469cab47a58c2240fc305a33.
- [O(3), uniform trace estimates](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026/build/sections/trace.tex), blob 49b79c78b68efc7527cb1e6352a288ad8811af67.
- [Laughlin, relative error transfer](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/A-Fock-space-inequality-and-the-Laughlin-spectral-gap-September-24-2026/build/sections/05-transfer.tex), blob 2ee48bc039d212dffe573770a1d0c55e6142e788, and [tail/gap](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/A-Fock-space-inequality-and-the-Laughlin-spectral-gap-September-24-2026/build/sections/06-gap.tex).
- Prior [corner purity](../fusion-0106/CORNER-PURITY.md), [twist dominance](../ramanujan-bundle-1204/TWIST-DOMINANCE.md).

These manuscripts' technical claims are not independently re-proved in full. The useful pattern from O(3) is an integrated signed covering comparison in the *positive* reference measure, with exact bulk cancellation in a reference-box trace defect, not a pointwise relative bound on every effective configuration. The useful pattern from Laughlin is that comparison errors are controlled in the native positive energy/form, preserving kernel information rather than in arbitrary operator norm. We rederive the elementary defect budget below; not an O(3)-to-YM theorem.

## 1. Target the actual physical quantity, not an entire effective action

Fix reference physical half-cube length ell>0, refine on the same Wilson trajectory a_k, with a_k N_k→ell (choose compatible dyadic/commensurate lengths if possible). Geometry j=1 is (N_k,(2N_k)^3), j=2 is (2N_k)^4. For each j and each closed center twist w define Z_{k,j}(w). All Wilson weights positive. Put c=|center|, s=c^3; SU(2): s=8. Use phase Xi(w), |Xi|=1, the paired positive direct sum Z^-_{k,j}=s^{-1}Σ_w Xi(w) Z_{k,j}(w), and Z^+_{k,j}=s^{-1}Σ_w Z_{k,j}(w). Prior finite-lattice theorem (subject to cold audit of exact transfer conventions) gives Z^-/Z^+≥1/s.

Define log-defect
    d_k=2 log Z^-_{k,1}−log Z^-_{k,2}≥0.
The corner theorem requires d_k≤d_*=-log(63/64) (C=40) or -log(47/48) (C=43), uniformly on the selected refining trajectory. It controls neutral spectrum under prior top identification, then must pass same-state OS reconstruction.

## 2. Twist-averaged integrated RG transport lemma

For each adjacent refinement, assume the following *unnormalized* integrated error, with one common bulk scalar b_k and dimensionless reference geometry volumes V_2=2V_1:
    Z_{k+1,j}(w)=exp(b_k V_j) Z_{k,j}(w)(1+e_{k,j,w}), e>−1,
    E_{p_{k,j}} |e_{k,j,w}| ≤ δ_{k,j},  p_{k,j}(w)=Z_{k,j}(w)/Σ_w Z_{k,j}(w).
No per-twist pointwise smallness is required. One way to prove this is exact pushforward to a common blocked integration space, with signed/complex remainders integrated in each old positive twisted measure; then integrate their absolute value over the positive twist ensemble. It is crucial to pay the normalizing scalar, not only a distance between normalized distributions. A common bulk normalization exp(b_k V_j) may be huge; it cancels exactly.

Since the sign denominator is bounded:
    |Z^-_{k+1,j}/[exp(b_k V_j)Z^-_{k,j}]−1| ≤ s δ_{k,j}.
Indeed the numerator is a signed sum of e terms; divide by Z^- and use Z^+/Z^-≤s. If sδ_{k,j}<1,
    |d_{k+1}−d_k| ≤ 2[-log(1−sδ_{k,1})]+[-log(1−sδ_{k,2})].
Thus with a certified coarse reference seed d_K, it suffices that the sum of these budgets for all k≥K is ≤d_*−d_K. This is a finite seed plus an infinite, explicit error budget. If δ≤1/(2s), the bound is ≤4s δ_{k,1}+2s δ_{k,2}. For SU(2), equal errors δ_k in both geometries cost at most 48 Σδ_k.

If fixed reference cells yield δ_{k,j}≤C_j B^{-ρk}, ρ>0, then Σδ_{k,j}≤C_j B^{-ρK}/(1−B^-ρ); choose K only after paying the seed. If terminal reference size increases with K and δ≤C R_K^p B^{-ρK}, R_K∼B^{λK}, require ρ>pλ for the comparison budget to vanish. This is the actual scale-window condition highlighted in O(3), not an assertion that 4D Wilson meets it.

Example: seed Q^-=0.995 at K, threshold 63/64; margin log(.995/(63/64))≈0.010735. A geometric equal-twist-averaged budget with sum δ_k≤margin/48≈2.24e−4 suffices. The number is hypothetical, no measured Wilson seed.

### Direct signed/relative formulation
If the RG comparison uses densities F_{k,j,w} in a common terminal space, F_{k,j,w}≥0 with integral Z_{k,j}(w) after the extracted scalar, and Δ=F_{k+1,j,w}−F_{k,j,w} after aligning bulk, then sufficient is
    Σ_w ∫|Δ_{k,j,w}| / Σ_w ∫F_{k,j,w} ≤δ_{k,j}.
Even signed intermediate polymer activities can be used for the absolute error if the actual endpoint weights are positive. No need to divide pointwise by a cancellation-prone signed covering sum. Twist seams must be carried by the same block map; a different volume or twist-dependent scalar cannot be ignored.

## 3. What this buys and what still needs a new physical argument

The bottleneck becomes an explicit reference-box **relative partition-function comparison**, not general control of every coupling or a growing late-state dictionary. The O(3) proof gets its δ from rough-region energy gain + chessboard estimates + summable forests. The Yang–Mills task is to construct a real gauge-covariant block integration and a comparable bound on twist-aware residual activities, or another legitimate integrated comparison. Ultraviolet local field convergence / normalized Gibbs convergence does not alone imply this unnormalized estimate. Need actual same Wilson refinement with the exact twist and Haar convention, no assumption of confinement or physical mass gap.

Potential independent tasks:
- Locate an exact endpoint-density / scalar extraction in the 2026 OpenAI YM construction, not merely a theorem of local word convergence; verify it can control both staggered shapes and all twist sectors in the required averaged sense. The read [Nonperturbative/Continuum.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean) and [FullVolume/Discrete.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean) do not themselves state this log-defect transport.
- Gauge-invariant analog of O(3) rough-region replacement: local field-strength energy, exact block boundaries, compatible covering inventory, twist topology. Need proof of integrated support-load bound. Do not claim O(3) spin replacement yields a 4D Wilson estimate.
- At a tractable reference cutoff use [POSITIVE-TENSOR.md](POSITIVE-TENSOR.md) or prior seam estimator for the actual Q^- seed. Exact finite cutoffs alone never buy all finer cutoffs.

Negative controls: same normalized probability density but independent shape-dependent multiplicative constants can change d arbitrarily; a small per-site error multiplied by microscopic volume need not vanish; twist-average error under a uniform label rather than p can be invalid; finite reference seed with unsummable future error is insufficient.

## 4. Distillation capsules (for independent model reconstruction)

M18 / integrated covering to trace: signed local error envelope + positive endpoint law + common scalar removal + log ratio telescoping; compare at a fixed physical reference box, no pointwise division by tiny signed expression. Give a solver only that capsule and derive the sδ amplification and tail budget; then compare to full proof.

M19 / relative-form transport: align exact maps first (Laughlin annihilators via exact local diagonal conjugation), bound perturbation by the native positive quadratic form using fixed-family Bessel/summable tails, then preserve the kernel and positivity margin. For YM never replace a near-null target Gram by an absolute error assumption. This round derives a signed partition analogue and conditional correction, not a Laughlin-to-Wilson gap proof.

Priority: P0. A certified coarse seed plus an actual integrated RG budget would close the main new physical input of the overall purity path. Neither has been obtained here.
