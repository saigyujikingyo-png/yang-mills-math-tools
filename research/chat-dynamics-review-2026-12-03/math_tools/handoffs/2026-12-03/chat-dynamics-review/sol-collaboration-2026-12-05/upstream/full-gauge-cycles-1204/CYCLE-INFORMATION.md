# COL-28 — Full-gauge cycle expansion: exact angular blind forests, and curvature-first information

2026-12-04. Continues COL-24 with BOTH gauge parities integrated, rather than replacing the remaining odd directions by an unjustified projection. Same actual finite ordinary physical Wilson path and S=X+Y, normalized Gaussian observation U=Z_t/sqrt(t) for t>0. Literature: compact-group orbit likelihoods (prior M41) and connection/holonomy geometry, plus internal-model public signed-reference, reserve and scale accounting methods (M42–45). The elementary expansion below is rederived; no novelty claim for character/graph high-temperature expansions. No uniform physical mass theorem.

## 1. Reference law removes precisely the single-edge radial information

Let s=(s_e) be a fixed possible quaternion signal, |s_e|=r_e<=2. Given its FULL gauge orbit and any invariant hidden source quantity, S is uniform on that orbit: average independently Haar g_v at every vertex, S_e=g_v s_e g_u^-1. This is disintegration of the original invariant pair/path probability, not an assertion that orbit labels are independent. It holds also given all radii R=(r_e). The physical source w reads X and is gauge invariant under simultaneous path rotations.

Choose a finite subgraph G=(V,E) of the spatial lattice and observe its U_e= sqrt(t)S_e+G_e. If desired G is the entire finite torus. It is a simple bipartite graph, degree <=6, hence shortest cycles length>=4. Let nu_R be the product of independently direction-averaged single-edge Gaussian observation laws, with the same radii r_e. For a fixed g the relative one-edge density is
    l_e(U_e,g)= exp(sqrt(t) U_e·g_v s_e g_u^-1) /
                      Z_4(sqrt(t) r_e |U_e|).
Indeed each reference edge density relative to standard Gaussian is exp(-t r_e²/2) Z_4(sqrt(t) r_e |U_e|). The actual orbit likelihood relative to nu_R is
    L_s(U)= integral prod_e l_e(U_e,g) prod_v dg_v.
All factors positive. Each l_e integrates to 1 under its observation reference and, integrating either endpoint gauge while fixing the other, has gauge average exactly 1. The latter holds pointwise in U. No small beta used, no gauge-fixing determinant inserted. This likelihood keeps the entire radial observation distribution correct: magnitudes |U_e| are independent given R and their law depends only on R. Angular information is in L_s.

## 2. Exact orthogonal expansion by edge supports

Put a_e=l_e-1. Expand and average:
    L_s=1+sum_(A nonempty subset E) F_A(U_A),
    F_A= integral prod_(e in A) a_e(U_e,g) prod_v dg_v.
If an edge set A has a leaf vertex, F_A=0 by integrating its gauge variable. Thus only subgraphs with minimum degree>=2 on their support survive. In particular any forest observation has L_s=1: it reveals no angular shape at fixed radii, exactly, for every t and all priors. This is stronger than just a vanishing first derivative.

Distinct edge supports F_A,F_B are orthogonal in L²(nu_R): an edge in their symmetric difference integrates to zero, using the one-edge observation mean identity. By Jensen over g and product reference,
    ||F_A||² <= prod_(e in A) chi²(p_e^g | nu_(r_e)).
For each edge, relative to Gaussian gamma, p_e^g=e^(sqrt(t)U·q -t r_e²/2), |q|=r_e. The reference nu/gamma>=e^(-t r_e²/2) since Z4>=1. Therefore
    chi²(p_e^g|nu_(r_e)) <= exp(3t r_e²/2)-1 <= q(t)=exp(6t)-1.
Consequently
    chi²(L_s nu_R|nu_R) <= sum_(A nonempty min-degree>=2) q(t)^|A|.
The exact orthogonality of supports retains signs; we did not approximate the interacting prior by independent stars.

## 3. Explicit finite-volume angular window without paying a minimum mixture density

Every connected surviving edge support contains at least four edges. In a graph of max degree Delta<=6, the number of connected k-edge sets is <=|V| Delta^(2k): choose a canonical rooted walk of length 2k on its doubled edges, which uniquely determines its support. A surviving support decomposes into disjoint connected cores. Summing over all collections of connected cores (even overlapping ones as an upper) gives
    1+chi² <= prod_(connected core A)(1+q^|A|)
             <= exp(|V| [Delta² q]^4/(1-Delta² q)),
provided Delta² q<1. Set
    delta_G(t)=exp(|V| (36 q(t))^4/(1-36 q(t)))-1.
If G a forest take delta_G=0 at all t. This is a uniform finite-graph bound for every signal at the same radii. Constants coarse. It is an expansion in *observation precision*, not the Wilson bare coupling. It is not uniform in spatial volume for any fixed positive t.

A relative Bayes posterior bound follows without dividing by a tiny global mixture density. If two probability densities both have chi²<=delta relative to the same reference, then their square-root L² distances to the reference are <=sqrt(delta), so mutual affinity >=[1-2delta]_+. For an arbitrary conditional prior on shapes at the fixed radii (and a hidden L² source, possibly not determined by shape), the posterior variance identity with pair kernel integral p_s p_s'/p_mix and Cauchy gives
    E Var(w|R,U_G) >= [1-2 delta_G(t)]_+² E Var(w|R)
whenever the bound holds uniformly R. This is true for all priors invariant under the gauge action and every invariant w: conditional on full orbit and w, S is Haar on that orbit. All mixture denominators handled by affinity, not a pointwise product lower. The full observation V_w(t)>=E Var(w|R,U_G) only when U_G is the full observation; for a PROPER subgraph the displayed inequality applies to the posterior of that subgraph, not as a lower on V of the full graph. Do not confuse those conditioning directions.

For the entire finite torus, this gives an angular stability window t=O(|V|^-1/4), instead of first-order or quadratic angular leakage. For example if 432t<=1/2 and t<=1/12, q<=12t, so delta_G<=exp(2|V|(432t)^4)-1. It suffices to take t<=(log(1+delta)/(2|V|))^1/4/432 for delta<=.1 and also 432t<=1/2. This is a finite-volume result and becomes very short as a shrinks. It does not prove the required uniform physical early interval. Collective radial information may already be large; the right-hand side is E Var(w|R), not necessarily ||w||². Need actual Wilson control of radial vs angular state variance. The shared-radius example of COL-24 remains a counterexample to ignoring the radial channel.

## 4. Exact leading angular response at fixed finite cutoff

Now assume a real or complex physical w satisfies E[w|R]=0 for the full vector of exact signal radii (not just E w=0). At fixed finite volume, every invariant polynomial moment of S with total degree<=3 is radial: gauge center parity forces even incidence at every vertex, and all supports of <=3 distinct edges are forests. More generally for any forest support, integrate gauges from leaves: conditional orbit directions on that forest are independent Haar with fixed edge radii. Hence E[w S^{tensor k}]=0 for k<=3. For k=4, only nonradial supports are simple four-edge cycles with each edge used once (including a winding length-four cycle if a periodic side is four). Repeated-edge forest terms are radial.

Let C be such a cycle, orient it and define B_C(S)=Re ordered product of its four signal quaternions, using conjugates on reversed edges (not inverses of nonunit signals). The space of gauge-invariant multilinear forms in the four edge quaternions is one dimensional, spanned by B_C. Proof: for nonzero edges remove their radii by homogeneity, use three tree edges of the cycle to choose gauges making their unit directions identity, and the remaining linear functional must be conjugation-invariant. A conjugation-invariant linear functional of a quaternion is its scalar part times a constant. Continuity extends to zero edges. Its real ordered coefficient tensor b_C has squared norm 4^3=64: once the first three unit basis indices are fixed there is exactly one nonzero last coefficient of magnitude 1. Reversal is an orthogonal coordinate change and does not affect the norm.

By exact full gauge average, for the tensor with one slot at each edge in C (in a fixed order),
    E[w prod-tensor S_e] = [E(w B_C(S))/64] b_C.
Different edge supports are orthogonal in the full coefficient tensor. Each four-edge set contributes its 4! ordered slot placements. Therefore
    ||E[w S^{tensor4}]||_HS² = (4!/64) sum_C |E[w B_C(S)]|².
For U=G+sqrt(t) S the actual posterior mean has Gaussian Hermite expansion of its numerator, with first nonzero term t² times the order-four Hermite tensor divided by 4!. The normalized denominator tends to one; bounded S at fixed finite box and L² w justify the L² remainder by Gaussian domination, as in PRE-02. Hence the exact start of the original physical variance clock on this radial-orthogonal class is
    V_w(t)=||w||² - (t^4/64) sum_C |E[w(X) B_C(X+Y)]|² + o(t^4).
The remainder is at fixed finite volume and fixed source; NO uniform bound asserted. For arbitrary w one can decompose w=E[w|R]+w_perp. The residual remains physical and satisfies the selection rule, but E[w|R] lives on the pair and w_perp need not be a central physical eigenstate. One cannot apply a central low-band theorem to these components separately or drop their conditional cross terms.

This identifies the exact first ANGULAR information-production mechanism: closed curvature words of the TRUE two-slice sum signal. It does not replace them by the original unit Wilson plaquettes, and gives a precise new mixed-moment table for the actual source. Main needed estimate: a scale-uniform source-relative bound on connected angular information and the separate radial response, using true correlated Wilson priors. No proof obtained. No new production data or Lean.
