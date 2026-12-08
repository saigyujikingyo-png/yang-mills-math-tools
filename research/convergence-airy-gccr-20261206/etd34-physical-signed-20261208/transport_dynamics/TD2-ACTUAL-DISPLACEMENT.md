# TD2 — accepted class reversal has an actual collective displacement cost

Status: **PROVED-DRAFT**. Original finite isotropic SU(2) Wilson common law; no RP or independent-link surrogate. A geometric obstruction, not a physical mass-gap or an entropy lower bound.

## 1. Exact law and accepted subcouplings

On a periodic four-torus with periods at least four, use the standard coordinate cocycle representative for the target bit m=h23. Its stack consists of the M=N0 N1 faces p23(x0,x1,N2−1,N3−1). The target sign multiplies precisely these faces. Every other coordinate-twist bit is retained by the comparison. Use probability Haar and the original joint normalized law μ on (m,k,U), with any displayed fixed prior; an admitted source is permitted only when the corrected-energy input below is paid in that very source-weighted law.

A **target-reversing subcoupling** is a finite positive measure Γ on pairs ((m,k,U),(m',k,V)), supported on m'=1−m, whose two marginals are both ≤μ. Write a=Γ(total). No independence, deterministic map, Jacobian assumption, or separate sector normalization is imposed.

This includes the accepted pair measure of any actual Metropolis-Hastings proposal that reverses m, even with state-dependent randomness: the accepted edge measure is symmetric and its common marginal is ≤μ. It also includes the common-overlap coupling of any measure-preserving-prior involution in ETD31B QT2. An arbitrary unaccepted pushforward is not automatically such a coupling.

Assume

    E_μ δ_p ≤ ε,  δ_p=1−Re(η_{m,k,p} U_p),

for the target-stack faces. ETD30B R1 supplies ε=O(1/β) for its original source-free pooled law and refinement regime, including all fixed prior weights with π0>0. Its exact finite ε must be used rather than a frozen-exterior estimate.

## 2. The displacement bound

Use unit quaternions and define chordal link cost

    C_ch(U,V)=Σ_positive links ||U_e−V_e||².

Then every such Γ obeys

    ∫ C_ch dΓ ≥ M (a−2ε).                                  (TD2.1)

Negative right sides are replaced by zero. More locally the sum on the left may be restricted to the 4M links of the target-stack faces: these faces have pairwise disjoint link sets.

Proof. For any face p let x=η_{m,k,p} U_p and y=η_{m',k,p} V_p. On the target stack η_{m'}=−η_m. Thus

    ||U_p−V_p||²=||x+y||²
                  =4−||x−y||²
                 ≥4−2||x−1||²−2||y−1||²
                  =4−4δ_p(U,m,k)−4δ_p(V,m',k).

Bi-invariance of quaternion chord distance, a four-factor telescoping sum, and Cauchy–Schwarz give

    ||U_p−V_p||² ≤4 Σ_{e∈∂p} ||U_e−V_e||².

Sum over the disjoint target stack and integrate. Each marginal domination pays its own energy sum by Mε. All original sector probabilities are retained. ∎

This proof permits arbitrary independent gauge transformations of U and V before comparing the links: the corrected deficits and their distance from the central ±1 are unchanged. Therefore it also bounds the gauge-quotient cost obtained by minimizing the link sum over both endpoint site gauges. The inequality is pointwise before that minimum, so no measurable minimizer assumption is needed.

For principal-angle distance d on the unit S3, chord²≤d², so the same lower bound holds for C_geo=Σ d(U_e,V_e)² and its gauge-quotient infimum. A path of duration T connecting the endpoints has

    ∫_0^T Σ_e |dot U_e(t)|² dt ≥ C_geo(U,V)/T,

by length and Cauchy–Schwarz. This is deformation time; it is not physical Euclidean transfer time. No interpolation law is claimed to remain Wilson.

## 3. Consequence and strict scope

If a class-flip algorithm has accepted mean chord movement budget D, then a≤D/M+2ε. In particular an accepted move of order-one mass cannot have o(M) total squared displacement when ε→0. This covers arbitrarily diffuse changes and therefore complements ETD11 R10's cardinality obstruction.

It does not show that any proposed collective map has small acceptance. It requires its actual movement budget D; no such budget is inferred from a local Gram mean or the action difference. A map may move far while preserving an action or probability exactly. It does not lower-bound the KL divergence of a proposal or the physical Hamiltonian gap. Benamou–Brenier's primary Proposition 1.1 motivates distinguishing transport cost and kinetic action; only the elementary path inequality above is used on the compact lattice product.

All other twist bits are preserved. If they change as well, the theorem applies whenever the target 23 representative still changes on this stack and the other changed representatives do not alter these 23 signs; the comparison must state its label contract explicitly.
