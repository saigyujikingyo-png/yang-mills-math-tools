# RMC-04 — Conditional block-degree aggregation: pay interaction order instead of spatial volume

2026-12-04. Mathematical exploration inspired by the public Anthropic [ISP block/slot/fiber construction](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/paper.tex), OpenAI [Laughlin local energy-relative comparison](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/A-Fock-space-inequality-and-the-Laughlin-spectral-gap-September-24-2026/build/sections/05-transfer.tex), and ordinary Hoeffding projections/ANOVA ([van der Vaart, Asymptotic Statistics §11](https://www.cambridge.org/core/books/abs/asymptotic-statistics/projections/E34F3035F15527B6861A2C8690A8032C)). The analogical inspiration is not a claim that ISP or Laughlin proved this Wilson statement. Standard commuting projection mathematics is rederived below. Connect to [TUBE-THERMAL](../ramanujan-bundle-1204/TUBE-THERMAL.md). Goal: avoid a volume penalty while preserving the *actual* physical conditional law.

## 1. Exact conditional independence after fixing exterior

Work first on a finite periodic Wilson geometry or its legitimate time-vacuum path law. Release disjoint finite link blocks B_1,...,B_M in a physical time tube, each separated so no plaquette reads links from two distinct released blocks. Fix the entire exterior E, including both temporal boundary slices. The original Wilson conditional distribution of released links is a product over blocks, given E, because the exponent decomposes into terms of one block and the exterior. Within each block the interactions remain fully non-Abelian. Do not infer independence for adjacent, overlapping, gauge-constrained quotient coordinates unless this factorization has been proved in those coordinates. Work with the original link law and then restrict to gauge-invariant targets.

Let Q_i be true conditional expectation retaining E and every free block except B_i; P_E=E[.|E]. As orthogonal projections on L²(path), Q_i commute, and Q=Π_i Q_i=P_E. These identities are conditional product identities, not a statement about sequential numerical heatbath sweeps. Define R_i=I−Q_i and H_c=Σ_i R_i (the subscript is an auxiliary block count, not the Hamiltonian).

The joint orthogonal projections indexed by S⊆{1,...,M} are
    E_S=Π_(i∈S) R_i Π_(i∉S) Q_i,
    I=Σ_S E_S,   H_c=Σ_S |S| E_S,   I−Q=Σ_(S≠∅) E_S.
This gives an exact interaction-order decomposition. It is the conditional Hoeffding decomposition with the entire original exterior retained.

## 2. A finite-target moment certificate

For a row W of actual target functions (central slices, or bounded conditional propagated waves), define
    A=W*W,  V=W*(I−Q)W,  A1=W*H_c W,  A2=W*H_c²W.
Then
    V ≥ A1 A2^† A1.
Proof: (I−Q)H_c=H_c. The joint Gram of (I−Q)W and H_c W is [[V,A1],[A1,A2]]≥0. Schur variational inequality, with the kernel compatibility automatic from the joint Gram. Equivalently for any coefficient X,
    V≥A1 X+X* A1−X* A2 X.

In particular if A2≤κ A1 on the same target table, then choose X=I/κ and obtain
    V≥A1/κ.
The number of released blocks is absent. κ is the response-weighted interaction order of the actual target, not a presumed universal constant. If W consists of sums of functions each depending on at most k released blocks (conditional on E), all E_S W=0 for |S|>k by the conditional product decomposition, so A2≤k A1 exactly. This includes extensive normalized sums of local Wilson words with bounded block support. It does **not** automatically include P^n v or an arbitrary conditional bridge wave. To use it for the true late state, establish the relative second moment A2≤κ A1 or a stable approximation to bounded-degree words. The old absolute approximation error must be paid relative to the same normalized late target.

Finite-degree examples: a normalized sum of M independent centered block functions has κ=1. A product of M centered block functions has A2=M A1, demonstrating that no volume-free inequality V≥A1 can hold for arbitrary targets. Large H_c expectation alone does not prove large normalized V.

## 3. Direct physical tube assembly with a finite coloring

If several spatial blocks touch, partition blocks into χ color classes with no plaquette jointly touching two blocks of a given class. For each c, release all blocks of that class simultaneously and fix everything else, including the time boundaries. Each gives its own V_c, A1_c, A2_c from §2; no independence asserted between different colors. Let Π_full fix only the exterior of the union of all allowed blocks in the tube. Since every class-exterior contains this common exterior,
    W*(I−Π_full)W ≥ V_c    for each c,
so
    W*(I−Π_full)W ≥ (1/χ)Σ_c V_c.
The tube can have arbitrary fixed physical width provided its conditioning and block law remain genuine. A regular spatial tiling with bounded support in coarse block units has fixed χ independent of volume. Need independently specify actual geometric conflicts.

Suppose for the same target (no changing wave)
    Σ_c A1_c ≥ γ A,  and A2_c ≤κ A1_c for all c
uniformly. Then the full tube innovation ≥γ/(χκ) A. Combine with TUBE-THERMAL:
    T_F ≤ tanh(ra H_phys)
on the legitimate true vacuum physical space, where r is the tube radius in lattice time steps, H_phys the physical Hamiltonian. For a reducing nonvacuum subspace with a common form lower bound τ=γ/(χκ)∈(0,1), or a normalized same-source late sequence with liminf innovation≥τ, this yields the corresponding physical mass lower bound ≥atanh(τ)/(ra). Need fixed physical ra, coverage and same-phase continuum matching. This is a conditional sufficient theorem; no actual uniform γ or κ is established. If only a finite heat circle is available, first use exact two-wall conditioning and separate heat-vacuum comparison, not physical transfer for that auxiliary circle as though already vacuum.

## 4. Exact measurement without enumerating all subsets

The first and second moments obey
    A1=Σ_i W*R_i W,
    A2=A1+2Σ_(i<j) W*R_i R_j W.
Each is a PSD matrix; pair residual costs must be retained. Under conditional product law, redraw block i independently, retaining others. Then half the expected squared difference of W equals W*R_i W. For pair i,j, use a 2×2 Cartesian product of independent completions of the two blocks, with all other variables common. The double difference Δ_iΔ_j W has expected cross Gram equal to 4 W*R_iR_j W. This follows by conditioning and the commuting projection identities, or direct expansion. If W is a conditional mean of original path observables, evaluate the differences with two independent original future worlds per completed wall state, using the true shared-wall protocol. Do not clip indefinite cross estimates or treat an inner average as reduced *physical* cost.

An even more direct positive test uses independent Bernoulli thinning. Given E and the original free-block configuration, independently resample each block with probability p. The corresponding reversible Markov kernel is
    K_p=Π_i (Q_i+(1−p)R_i)=Σ_S (1−p)^|S| E_S.
Then for all targets
    V≥ W*(I−K_p)W
      ≥p A1−(p²/2)(A2−A1).
The second inequality is the scalar Bonferroni bound 1−(1−p)^k ≥pk−p² k(k−1)/2 on nonnegative integers. The first inequality is a consequence of Q≤K_p≤I. At p=1 equality gives full-color conditional variance. For p small, one can measure the aggregated lower bound without an O(M²) pair table. This is an exact product-kernel measurement on the original conditional law, not a claim of fast mixing. In each selected block the conditional draw may be expensive; legitimate exact or rigorously controlled updates required.

## 5. Concrete research gates

- Select blocks inside the same actual 3-layer/new-width geometry of weak-plane. Start with a few disjoint releases and one frozen two-time weak target, using actual D and exact full exterior. Compare one-block first moment, paired double differences and aggregated Bernoulli resampling. Preserve full cross target Gram. No need to estimate a worst-case whole-plane minorization first.
- In a true vacuum, extend blocks across a physical time tube and control χ, γ and κ as cutoff changes. The central wave may have high conditional degree even if the initial operator is local. Test massless Gaussian or independent-spin counterexamples to reject a false uniform bound before extrapolating.
- The bold hypothesis is that for physically coarse separated blocks the *actual normalized low-energy Ward state* either has a common first-moment innovation with bounded relative degree or lies in a quantitatively controlled blind sector. This is not a proven dichotomy. Need new Wilson dynamics to establish it. No new Wilson chains, Lean, or physical mass-gap certificate produced.

M22 capsule: conditional product structure gives commuting projections; replace volume by spectral interaction order; certify first/second joint moments before averaging a fixed number of colors; use a real physical time tube for the final spectral comparison. Explicit negative controls are mandatory.
