# Q4 corner-seed bootstrap — reduce four shape ratios to one

Date 2026-12-04 UTC. This is an independently derived refinement of the previous Q4 handoff, with an important literature correction: Tarun Grover, [Extensions of the Haldane gap proof](https://arxiv.org/abs/2611.07400), 2026-11-05, Sec III and Appendix A, already generalizes the Haldane purity bootstrap to arbitrary spatial dimensions. His staggered path/cube-ratio criterion and his symmetry-twist machinery are directly relevant. Do not claim first priority for general multiaxis purity. The narrower corner-only seed below is a conditional refinement under all-axis positive trace representations; novelty not established. It has not been physically certified.

## Assumptions

Same positive finite partition function Z(n) on even rectangular lengths n=(n0,n1,n2,n3), each ≥4, and for every fixed transverse shape a nonnegative power-sum representation along any of the four axes, including all multiplicities. Same fixed lattice cutoff, action, normalization, all directions. Write D_i for doubling axis i, Q_i(n)=Z(D_i n)/Z(n)^2 in (0,1]. Use original [Q4](../fusion-1204/MULTI-AXIS-PURITY.md) scalar own-axis squaring and exact cross identity:

    1-Q_i(D_i n) ≤ f(1-Q_i(n)), f(u)=u²/[2(1-u)²],
    Q_i(D_j n)=Q_i(n)² Q_j(D_i n)/Q_j(n)².

Only assume the FOUR final corner edges are good:
    1-Q_i(D_{all except i} n) ≤ u, for i=0,1,2,3.

If n=(N,N,N,N) and Z is invariant under coordinate permutations, these four inequalities are IDENTICAL, so only ONE seed ratio is required:
    Z(2N,2N,2N,2N)/Z(N,2N,2N,2N)² ≥ 1-u.

Unlike Grover's full cube endpoint ratio Z(2n)/Z(n)^16, this is a single half-time slab on an otherwise doubled cube. Unlike the previous handoff, no estimates of the earlier three path ratios are required. The gain in hypotheses comes with starting the larger-volume gap at twice the initial spatial length.

## Corner propagation

Let k∈{0,1,2}^4 encode lengths 2^k n. Fix direction i with k_i=0 and other coordinates in {1,2}. If r=# of twos among the other coordinates, then

    1-Q_i(k) ≤ a_r,    a_0=u,    a_{r+1}=g(a_r)=2a_r−a_r²/2.

Proof by induction on r simultaneously in all directions. Choose j≠i with k_j=2. The first cross factor Q_i(k−e_j) has r−1 twos. Q_j(k−e_j+e_i) is an own-axis doubling of Q_j(k−2e_j+e_i), which has j-coordinate 0, all others 1 or 2, and r−1 twos. Discard denominator ≤1, apply squaring to the second factor. For a in the small range used below,
    1−(1−a)²(1−f(a)) = 2a−a²/2.
This proves the induction. No edges with two or more zero coordinates were used.

The next cube based at 2n has i-coordinate 1 and others 1 or 2. Every edge is the own-axis doubling of an edge just bounded above. Thus all 32 next-cube defects, including the four final corner edges, are bounded by
    F(u)=f(g³(u)),
    g³(u)=2[1−(1−u/2)^8].
In particular, this closes an infinite recursion starting from ONLY the final corner edges.

For t=1−u/2, A(t)=1+t+...+t^7, g³(u)=u A(t), so
    F(u)/u²=A(t)²/[2(2t^8−1)²].
For 2t^8>1 this ratio is increasing in u: d log(A/(2t^8−1))/dt≤7/t−16t^7/(2t^8−1)<0. Exact rational evaluation gives:
    F(1/64)/(1/64)² < 40,
    F(1/48)/(1/48)² < 43.
Consequently u≤1/64 implies F(u)≤40u², or u≤1/48 implies F(u)≤43u². These are conservative explicit rational constants, not optimal.

Let C=40 or 43 respectively and r=C u<1. For j≥1 all cube edges based at 2^j n satisfy u_j≤r^(2^j)/C; the j=0 full-cube claim is NOT assumed. The exact nonlinear recurrence can also be used with tighter initial bounds and finite iteration. No new large-volume simulations needed after the seed.

## Physical gap on larger spatial cubes

At j≥1, use the full-cube interpolation proof of the previous Q4 handoff. For spatial lengths L_i between 2^j n_i and 2^(j+1) n_i, fixed time t_j=2^j n_0, temporal purity at least (1−u_j)^15≥1−15u_j. Largest Gibbs weight ≥purity, and ratio second/largest ≤15u_j/(1−15u_j) < r^(2^j), because 15/[C(1−15u)]<1 for both choices. Therefore for nonempty excited spectrum:
    Δ_a(L)>−log(Cu)/(a n_0).
All even spatial cubes with side ≥2N are covered for isotropic starting N. Smaller sizes N..2N are not claimed from the single seed.
Examples: seed ≥63/64 gives gap >log(64/40)/(aN)=log(8/5)/(aN). Seed ≥47/48 gives >log(48/43)/(aN).

Across the physical Wilson trajectory choose aN(a)→ell>0, prove the ONE ratio lower bound uniformly at every sufficiently fine cutoff (or the same selected refining subsequence). Then invoke same-state thermal-limit and OS reconstruction with renormalized separated local words; the cutoff-uniform finite-volume bound alone is not that transfer. Standard positive transfer/normalization must still be checked on the actual chosen partition function.

## Empirical gate
The existing 4³×224, 4³×288, 6³×288 purity and shear measurements are NOT the new seed. A long time circle with short transverse lengths is not the isotropic staggered half-cube. Need (N,2N,2N,2N) and (2N)^4, at same beta. One seed means one partition-function ratio rather than four; it does not mean computing it at weak bare coupling is cheap. Apply seam-swap or positive bridge methods with rigorous equilibrium and simultaneous error. The new paired-flux partition in FLUX-SELECTOR.md is a second option if ordinary full trace carries problematic sectors.

## Provenance
OpenAI Haldane family 268; Grover Sec III (existing higher-dimensional bootstrap) and Sec IV (symmetry twists); prior user project Q4. No external peer review, no numerical Wilson seed, no complete Lean run. 
